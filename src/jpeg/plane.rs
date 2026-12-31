use super::{
    byte_evidence, byte_repair, edit_vote, motifs,
    scan::{dct_basis, ext, Entry, ZIGZAG},
    Repairer,
};

#[derive(Clone, Copy)]
struct Range {
    lo: f64,
    hi: f64,
}
impl Range {
    fn slope(length: usize) -> Self {
        let max = 256. / (length - 1) as f64;
        Self { lo: -max, hi: max }
    }
    fn constrain(&mut self, scale: f64, value: f64, radius: f64) -> Option<()> {
        if scale.abs() < 1e-7 {
            return (value.abs() <= radius).then_some(());
        }
        let center = value / scale;
        let spread = radius / scale.abs();
        self.lo = self.lo.max(center - spread);
        self.hi = self.hi.min(center + spread);
        (self.lo <= self.hi).then_some(())
    }
}
#[derive(Clone, Copy)]
struct Slopes {
    x: Range,
    y: Range,
}

struct Axis {
    center: f64,
    weights: [f64; 8],
}
impl Axis {
    fn new(tile: usize, size: usize) -> Self {
        let values: [f64; 8] = std::array::from_fn(|x| (tile * 8 + x).min(size - 1) as f64);
        let center = values.iter().sum::<f64>() / 8.;
        let weights = std::array::from_fn(|k| {
            (0..8)
                .map(|i| (values[i] - center) * f64::from(dct_basis()[8 * i + k]))
                .sum::<f64>()
                * 8f64.sqrt()
        });
        Self { center, weights }
    }
}

pub(super) struct Fix {
    pub bytes: Vec<u8>,
    pub flips: Vec<(usize, u8)>,
}
struct Walk<'a> {
    r: &'a Repairer,
    x: Vec<Axis>,
    y: Vec<Axis>,
    buf: Vec<u8>,
    dc: Vec<f64>,
    axial: Vec<[i16; 16]>,
    off_axis: Vec<f64>,
    unit: f64,
    tolerance: f64,
    work: usize,
    tried: i64,
    edits: Vec<usize>,
    found: Option<Vec<usize>>,
    ambiguous: bool,
}

fn word(buf: &[u8], p: usize) -> u32 {
    u32::from_be_bytes(buf[p / 8..p / 8 + 4].try_into().unwrap()) << (p % 8)
}

fn symbol(buf: &[u8], p: &mut usize, end: usize, table: &[Entry]) -> Option<(i8, i64)> {
    let e = table[(word(buf, *p) >> 16) as usize];
    if !e.some() {
        *p += 16;
        return None;
    }
    *p += usize::from(e.n) + usize::from(e.t);
    if *p > end {
        return None;
    }
    let value = if e.t == 0 {
        i64::from(e.val)
    } else {
        ext(
            i64::from(word(buf, *p - usize::from(e.t)) >> (32 - e.t)),
            u32::from(e.t),
        )
    };
    Some((e.run, value))
}

impl Walk<'_> {
    fn block(
        &mut self,
        g: usize,
        p: &mut usize,
        end: usize,
        prev: i64,
        mut slope: Slopes,
    ) -> Option<(Slopes, i64)> {
        let ctx = &self.r.sh.ctx;
        let q = &self.r.qt[0];
        let dc = prev + symbol(&self.buf, p, end, &ctx.dcl[0])?.1;
        let mean = dc as f64 * self.unit;
        if (mean + 0.5).abs() > 127.5 + self.tolerance {
            return None;
        }
        self.dc[g] = mean;
        let (col, row) = (g % self.x.len(), g / self.x.len());
        let (x, y) = (&self.x[col], &self.y[row]);
        if col > 0 {
            for a in [col - 1, 0] {
                slope.x.constrain(
                    x.center - self.x[a].center,
                    mean - self.dc[g - col + a],
                    2. * self.tolerance,
                )?;
            }
        }
        if row > 0 {
            for a in [row - 1, 0] {
                slope.y.constrain(
                    y.center - self.y[a].center,
                    mean - self.dc[a * self.x.len() + col],
                    2. * self.tolerance,
                )?;
            }
        }
        let mut k = 1;
        let mut error = 0.;
        self.axial[g] = [0; 16];
        while k < 64 {
            let (run, v) = symbol(&self.buf, p, end, &ctx.acl[0])?;
            if run < 0 {
                break;
            }
            k += run as usize;
            let coord = *ZIGZAG.get(k)?;
            let step = f64::from(q[coord]);
            let value = v as f64 * step;
            let allowance = step * 0.5 + 0.25;
            if coord < 8 {
                slope.x.constrain(x.weights[coord], value, 4. + allowance)?;
                self.axial[g][coord] = v as i16;
            } else if coord % 8 == 0 {
                slope
                    .y
                    .constrain(y.weights[coord / 8], value, 4. + allowance)?;
                self.axial[g][8 + coord / 8] = v as i16;
            } else {
                error += (value.abs() - allowance).max(0.).powi(2);
                if error > 16. {
                    return None;
                }
            }
            k += 1;
        }
        if self.axial[g][1] == 0 {
            slope
                .x
                .constrain(x.weights[1], 0., 4.25 + f64::from(q[1]) * 0.5)?;
        }
        if self.axial[g][9] == 0 {
            slope
                .y
                .constrain(y.weights[1], 0., 4.25 + f64::from(q[8]) * 0.5)?;
        }
        self.off_axis[g] = error;
        Some((slope, dc))
    }

    fn fits(&self, slope: Slopes) -> bool {
        let n = self.dc.len() as f64;
        let center = self.dc.iter().sum::<f64>() / n;
        let estimate = |axis: &[Axis], step: usize, span: Range| {
            let mid = axis.iter().map(|a| a.center).sum::<f64>() / (axis.len() as f64);
            let mut cross = 0.;
            let mut square = 0.;
            for (i, &dc) in self.dc.iter().enumerate() {
                let x = axis[(i / step) % axis.len()].center - mid;
                cross += (dc - center) * x;
                square += x * x;
            }
            (mid, (cross / square).clamp(span.lo, span.hi))
        };
        let (mx, dx) = estimate(&self.x, 1, slope.x);
        let (my, dy) = estimate(&self.y, self.x.len(), slope.y);
        let q = &self.r.qt[0];
        let geo = self.r.geo();
        if dx.abs() * geo.x as f64 + dy.abs() * (geo.y as f64) < 8. * self.unit {
            return false;
        }
        for x in [0., (geo.x - 1) as f64] {
            for y in [0., (geo.y - 1) as f64] {
                if (center + 0.5 + dx * (x - mx) + dy * (y - my)).abs() > 127.5 + self.tolerance {
                    return false;
                }
            }
        }
        let mut residual = 0.;
        for (i, &mean) in self.dc.iter().enumerate() {
            let x = &self.x[i % self.x.len()];
            let y = &self.y[i / self.x.len()];
            let difference = center + dx * (x.center - mx) + dy * (y.center - my) - mean;
            if difference.abs() > self.tolerance {
                return false;
            }
            residual += difference * difference;
            let dc_error = (8. * difference.abs() - 0.5 * f64::from(q[0]) - 0.25).max(0.);
            let mut energy = self.off_axis[i] + dc_error * dc_error;
            for k in 1..8 {
                for (v, scale, expected) in [
                    (self.axial[i][k], q[k], dx * x.weights[k]),
                    (self.axial[i][8 + k], q[k * 8], dy * y.weights[k]),
                ] {
                    let step = f64::from(scale);
                    let error = (f64::from(v) * step - expected).abs() - (0.5 * step + 0.25);
                    energy += error.max(0.).powi(2);
                }
            }
            if energy > 16. {
                return false;
            }
        }
        residual <= n * (0.4 * self.unit + 0.125).powi(2)
    }

    fn finish(&mut self, slope: Slopes) {
        if self.edits.iter().any(|&p| self.buf[p / 8] == 255) || !self.fits(slope) {
            return;
        }
        if let Some(previous) = &self.found {
            if previous != &self.edits {
                self.ambiguous = true;
            }
        } else {
            self.found = Some(self.edits.clone());
        }
    }

    fn visit(
        &mut self,
        g: usize,
        start: usize,
        next_bit: usize,
        prev: i64,
        slope: Slopes,
        left: usize,
    ) {
        if self.work == 0 || self.ambiguous {
            return;
        }
        self.work -= 1;
        let iv = &self.r.d.iv[self.r.d.interval_of_mcu(g as i64)];
        let end = iv.bit_end as usize;
        let last = g + 1 == iv.m1 as usize;
        if start >= end {
            return;
        }
        let mut p = start;
        if let Some((updated, dc)) = self.block(g, &mut p, end, prev, slope) {
            if !last {
                self.visit(g + 1, p, p, dc, updated, left);
            } else if end - p < 8 {
                if (p..end).all(|b| self.buf[b / 8] & (128 >> (b % 8)) != 0) {
                    if g + 1 == self.dc.len() {
                        self.finish(updated);
                    } else {
                        self.visit(g + 1, end, end, 0, updated, left);
                    }
                }
                p = end;
            }
        }
        if left == 0 {
            return;
        }
        for bit in next_bit..p.min(end) {
            if self.work == 0 || self.ambiguous {
                return;
            }
            if self.r.d.buf[bit / 8] == 255 {
                continue;
            }
            self.edits.push(bit);
            self.tried += 1;
            self.buf[bit / 8] ^= 128 >> (bit % 8);
            self.visit(g, start, bit + 1, prev, slope, left - 1);
            self.buf[bit / 8] ^= 128 >> (bit % 8);
            self.edits.pop();
        }
    }
}

pub(super) fn repair(r: &Repairer, limit: usize, tries: &mut i64) -> Option<Fix> {
    let d = &r.d;
    let geo = r.geo();
    if limit == 0
        || r.ns != 1
        || geo.ncomp != 1
        || geo.mcux.min(geo.mcuy) < 4
        || d.n > 512
        || d.buf.len() > 8192
        || d.iv.len() != d.intervals.len()
        || d.eoi != r.data.len().checked_sub(2)
        || !d.bogus.is_empty()
        || r.max_tries <= 0
    {
        return None;
    }
    if d.iv
        .iter()
        .enumerate()
        .any(|(i, v)| i > 0 && v.rst != Some(((i - 1) % 8) as u8))
    {
        return None;
    }
    let q = &r.qt[0];
    let mut support = 0;
    let mut inspected = 0;
    for g in 0..d.n {
        if !d.known[g] || (geo.blk_bx[g] + 1) * 8 > geo.x || (geo.blk_by[g] + 1) * 8 > geo.y {
            continue;
        }
        let b = d.coef_block(g);
        inspected += 1;
        if (b[1] != 0. || b[8] != 0.)
            && (1..64).all(|i| {
                b[i] == 0.
                    || ((i < 8 || i % 8 == 0)
                        && (b[i].abs() - 0.5) * q[i]
                            <= 4.25 + 19. * 255. / (if i < 8 { geo.x } else { geo.y } - 1) as f32)
            })
        {
            support += 1;
        }
        if inspected >= 16 {
            break;
        }
    }
    if support < 6 || support * 2 < inspected {
        return None;
    }
    let unit = f64::from(r.qdc[0]);
    let mut buf = d.buf.clone();
    buf.extend([0; 4]);
    let start = Slopes {
        x: Range::slope(geo.x),
        y: Range::slope(geo.y),
    };
    let mut walk = Walk {
        r,
        x: (0..geo.mcux).map(|i| Axis::new(i, geo.x)).collect(),
        y: (0..geo.mcuy).map(|i| Axis::new(i, geo.y)).collect(),
        buf,
        dc: vec![0.; d.n],
        axial: vec![[0; 16]; d.n],
        off_axis: vec![0.; d.n],
        unit,
        tolerance: unit * 0.5 + 0.5 + 0.25 / 8.,
        work: 1_000_000.min((r.max_tries as usize).saturating_mul(24)),
        tried: 0,
        edits: vec![],
        found: None,
        ambiguous: false,
    };
    for budget in 0..=limit.min(2) {
        walk.visit(0, 0, 0, 0, start, budget);
        *tries += walk.tried;
        walk.tried = 0;
        if walk.work == 0 || walk.ambiguous {
            return None;
        }
        if let Some(bits) = walk.found.take() {
            if bits.is_empty() {
                return None;
            }
            let mut bytes = r.data.as_ref().clone();
            let mut flips = Vec::new();
            for p in bits {
                let at = d.start + r.raw_index()[p / 8];
                let bit = (p % 8) as u8;
                bytes[at] ^= 128 >> bit;
                flips.push((at, bit));
            }
            let check = byte_repair::decode(&bytes).ok()??;
            if !byte_repair::complete(&check)
                || check.first_conflict().is_some()
                || edit_vote::consistency(&check) == Some(false)
                || motifs::encode(&check, &check.d.coef_array())? != bytes
            {
                return None;
            }
            if d.valid && d.dc == check.d.dc && r.first_conflict().is_none() {
                let before = d.coef_array();
                let after = check.d.coef_array();
                let supported = before.iter().zip(&after).any(|(a, b)| {
                    (1..64).any(|k| {
                        b[k] != 0.
                            && a[k] != b[k]
                            && before
                                .iter()
                                .zip(&after)
                                .filter(|(u, v)| u == v && v[k] == b[k])
                                .take(2)
                                .count()
                                == 2
                    })
                });
                if !supported {
                    return None;
                }
            }
            byte_evidence::score(&check)?;
            return Some(Fix { bytes, flips });
        }
    }
    None
}
