use crate::jpeg::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible,
    scan::{ext, Block},
    Repairer,
};

type Values = [f64; 3];

#[derive(Clone, Copy, Default)]
struct Stats {
    count: f64,
    sum: Values,
    product: [Values; 3],
}

impl Stats {
    fn add(&mut self, cell: Values, weight: f64) {
        self.count += weight;
        for i in 0..3 {
            self.sum[i] += weight * cell[i];
            for j in 0..3 {
                self.product[i][j] += weight * cell[i] * cell[j];
            }
        }
    }

    fn cov(&self, a: usize, b: usize) -> f64 {
        self.product[a][b] - self.sum[a] * self.sum[b] / self.count
    }

    fn fit(&self, r: &Repairer, x: usize, y: usize) -> Option<Fit> {
        let xx = self.cov(x, x);
        let xy = self.cov(x, y);
        let yy = self.cov(y, y);
        let qx = f64::from(r.qt[x][0]);
        let qy = f64::from(r.qt[y][0]);
        if self.count < 24.
            || xx < self.count * (6. * qx).powi(2)
            || yy < self.count * (6. * qy).powi(2)
            || xy * xy < 0.99 * xx * yy
        {
            return None;
        }
        let slope = xy / xx;
        let intercept = (self.sum[y] - slope * self.sum[x]) / self.count;
        let variance = (qx * slope).powi(2) / 12. + qy * qy / 12. + 1. + slope * slope;
        if !(0.08..=12.).contains(&slope.abs()) || yy - slope * xy > 2.25 * variance * self.count {
            return None;
        }
        Some(Fit {
            x,
            y,
            slope,
            intercept,
            variance,
        })
    }
}

struct Field {
    cells: Vec<Option<Values>>,
    all: Stats,
    residual: [Values; 3],
}

impl Field {
    fn new(r: &Repairer, skip_row: Option<usize>) -> Option<Self> {
        let geo = r.geo();
        let (w, h) = (geo.x / 8, geo.y / 8);
        if w.min(h) < 5 || w * h < 36 {
            return None;
        }
        let mut all = Stats::default();
        let mut cells = vec![None; r.d.n];
        let (mut dx, mut dy) = ([0.; 3], [0.; 3]);
        let (mut xx, mut yy) = (0., 0.);
        let center = match skip_row {
            Some(y) => ((h - 1) * h / 2 - y) as f64 / (h - 1) as f64,
            None => (h - 1) as f64 / 2.,
        };
        for y in 0..h {
            if Some(y) == skip_row {
                continue;
            }
            for x in 0..w {
                let m = y * geo.mcux + x;
                let v = std::array::from_fn(|s| r.d.dc[m * 3 + s] as f64 * f64::from(r.qt[s][0]));
                all.add(v, 1.);
                cells[m] = Some(v);
                let a = x as f64 - (w - 1) as f64 / 2.;
                let b = y as f64 - center;
                xx += a * a;
                yy += b * b;
                for s in 0..3 {
                    dx[s] += a * v[s];
                    dy[s] += b * v[s];
                }
            }
        }
        let residual = std::array::from_fn(|i| {
            std::array::from_fn(|j| all.cov(i, j) - dx[i] * dx[j] / xx - dy[i] * dy[j] / yy)
        });
        Some(Self {
            cells,
            all,
            residual,
        })
    }

    fn controls(&self, r: &Repairer, a: usize, b: usize) -> bool {
        let m = self.residual;
        [a, b]
            .iter()
            .all(|&s| m[s][s] >= self.all.count * (4. * f64::from(r.qt[s][0])).powi(2))
            && m[a][b].powi(2) >= 0.99 * m[a][a] * m[b][b]
            && self.all.fit(r, a, b).is_some()
    }
}

#[derive(Clone, Copy)]
struct Fit {
    x: usize,
    y: usize,
    slope: f64,
    intercept: f64,
    variance: f64,
}

impl Fit {
    fn needed(self, v: Values) -> f64 {
        self.intercept + self.slope * v[self.x] - v[self.y]
    }

    fn supports(self, r: &Repairer, f: &Field, blocks: &[Block], shift: Step) -> bool {
        let mut xx = 0.;
        let mut xy = 0.;
        let mut yy = 0.;
        let (mut votes, mut inside) = (0usize, 0usize);
        let sigma = self.variance.sqrt();
        let amount = shift.amount(r);
        let factor = self.slope.abs();
        for (m, cell) in f.cells.iter().enumerate() {
            let Some(v) = cell else {
                continue;
            };
            let affected = (shift.start..shift.end).contains(&m);
            let needed = self.needed(*v);
            if affected {
                if (needed - amount).abs() > (3. * sigma).min(0.4 * amount.abs())
                    || needed.abs() < 3. * sigma
                {
                    return false;
                }
            } else if needed.abs() > 4. * sigma {
                return false;
            }
            let mut excess = 0.;
            let mut strong = false;
            for k in 1..64 {
                let (qx, qy) = (f64::from(r.qt[self.x][k]), f64::from(r.qt[self.y][k]));
                let x = f64::from(blocks[m * 3 + self.x][k]) * qx;
                let y = f64::from(blocks[m * 3 + self.y][k]) * qy;
                let radius = 0.5 * (qy + factor * qx) + 0.75 * (1. + factor);
                excess += ((y - self.slope * x).abs() - radius).max(0.).powi(2);
                if x.abs() > 2. * qx && y.abs() > 2. * qy {
                    strong = true;
                    if !affected {
                        xx += x * x;
                        xy += x * y;
                        yy += y * y;
                    }
                }
            }
            if excess > (2. * (1. + factor)).powi(2) {
                return false;
            }
            if affected {
                inside += usize::from(strong);
            } else {
                votes += usize::from(strong);
            }
        }
        votes >= 8
            && inside >= 2
            && xx > 0.
            && yy > 0.
            && xy * xy >= 0.96 * xx * yy
            && (xy / xx - self.slope).abs() <= 0.12 * factor
    }
}

#[derive(Clone, Copy)]
struct Step {
    start: usize,
    end: usize,
    channel: usize,
    offset: usize,
    bit: u8,
    delta: i64,
    fits: [Fit; 2],
}

impl Step {
    fn amount(self, r: &Repairer) -> f64 {
        self.delta as f64 * f64::from(r.qt[self.channel][0])
    }
}

#[derive(Default)]
struct Vote {
    best: Option<Step>,
    gain: f64,
    next: f64,
}

impl Vote {
    fn add(&mut self, step: Step, gain: f64) {
        if gain > self.gain {
            self.best = Some(step);
            self.next = self.gain;
            self.gain = gain;
        } else {
            self.next = self.next.max(gain);
        }
    }

    fn pick(self) -> Option<Step> {
        (self.gain >= 36. && self.gain - self.next >= 12.).then_some(self.best?)
    }
}

fn search(r: &Repairer, field: &Field, tries: &mut i64) -> Option<Step> {
    let mut answer = None;
    for s in 0..3 {
        let (a, b) = ((s + 1) % 3, (s + 2) % 3);
        if !field.controls(r, a, b) {
            continue;
        }
        let mut votes = [Vote::default(), Vote::default()];
        for &(lo, hi) in &r.d.iv_mcus {
            let end = hi as usize;
            let mut outside = field.all;
            for start in (lo as usize..end).rev().take(32) {
                let Some(v) = field.cells[start] else {
                    break;
                };
                outside.add(v, -1.);
                let count = (end - start) as f64;
                if count * 4. > field.all.count {
                    break;
                }
                let (Some(x), Some(y)) = (outside.fit(r, a, s), outside.fit(r, b, s)) else {
                    continue;
                };
                let mean = std::array::from_fn(|k| (field.all.sum[k] - outside.sum[k]) / count);
                let (p, n) = r.dc_amplitude(start * 3 + s);
                if n == 0 || n > 11 {
                    continue;
                }
                let value = (p - n..p).fold(0i64, |acc, k| {
                    (acc << 1) | i64::from((r.d.buf[k / 8] >> (7 - k % 8)) & 1)
                });
                for k in p - n..p {
                    if *tries >= r.max_tries {
                        return None;
                    }
                    *tries += 1;
                    let offset = r.d.start + *r.raw_index().get(k / 8)?;
                    let bit = (k % 8) as u8;
                    if r.data[offset] == 255 || r.data[offset] ^ (128 >> bit) == 255 {
                        continue;
                    }
                    let delta = ext(value ^ (1 << (p - k - 1)), n as u32) - ext(value, n as u32);
                    let step = Step {
                        start,
                        end,
                        channel: s,
                        offset,
                        bit,
                        delta,
                        fits: [x, y],
                    };
                    let d = step.amount(r);
                    for (vote, fit) in votes.iter_mut().zip(step.fits) {
                        let saved = count * d * (2. * fit.needed(mean) - d);
                        vote.add(step, saved / fit.variance);
                    }
                }
            }
        }
        let [one, two] = votes;
        if let (Some(x), Some(y)) = (one.pick(), two.pick()) {
            if (x.offset, x.bit) != (y.offset, y.bit) || answer.replace(x).is_some() {
                return None;
            }
        }
    }
    answer
}

fn seams(r: &Repairer, f: &Field, step: Step) -> bool {
    let w = r.geo().mcux;
    let span = step.start..step.end;
    let shift = step.amount(r) / 8.;
    let mut gain = [0.; 2];
    let mut n = [0usize; 2];
    for m in span.clone() {
        let mut support = 0;
        for (axis, j, stride, prev) in [
            (0, m - 1, 1, true),
            (0, m + 1, 1, false),
            (1, m - w, 8, true),
            (1, m + w, 8, false),
        ] {
            if span.contains(&j) || f.cells[j].is_none() {
                continue;
            }
            let a = &r.pix[m * 3 + step.channel];
            let b = &r.pix[j * 3 + step.channel];
            let mut residual = 0.;
            for i in 0..8 {
                let low = i * (8 / stride);
                let high = low + 7 * stride;
                let (u, v, x, y) = if prev {
                    (low, low + stride, high, high - stride)
                } else {
                    (high, high - stride, low, low + stride)
                };
                residual += f64::from(a[u] - b[x] - 0.5 * (a[v] - a[u] + b[x] - b[y])) / 8.;
            }
            let improvement = residual.abs() - (residual + shift).abs();
            gain[axis] += improvement;
            n[axis] += 1;
            support += usize::from(improvement > 0.25 * shift.abs());
        }
        if support == 0 {
            return false;
        }
    }
    (0..2).all(|i| n[i] > 0 && gain[i] > 0.15 * shift.abs() * n[i] as f64)
}

pub(in crate::jpeg) fn repair(r: &Repairer, tries: &mut i64) -> Option<Correction> {
    if !byte_repair::complete(r)
        || r.max_tries <= 0
        || r.d.hdr().ri < 3
        || r.d.iv.len() < 2
        || r.d.ac.is_empty()
        || r.d.n > 512
        || r.data.len() > 2 << 20
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !r.d.hdr().comps.iter().map(|c| c.id).eq([1, 2, 3])
        || r.geo().hv != [(1, 1); 3]
        || r.qt.iter().flatten().any(|&q| !(1.0..=255.).contains(&q))
    {
        return None;
    }
    let scan = r.color_scan()?;
    let geo = r.geo();
    if !r.d.iv_mcus.iter().any(|&(lo, hi)| {
        if hi - lo < 3 {
            return false;
        }
        let last = hi as usize - 1;
        let (x, y) = (last % geo.mcux, last / geo.mcux);
        x >= 3 && x + 1 < geo.x / 8 && y > 0 && y + 1 < geo.y / 8
    }) {
        return None;
    }
    let field = Field::new(r, None)?;
    let step = search(r, &field, tries)?;
    let w = r.geo().mcux;
    let (x, y) = (step.start % w, step.start / w);
    let length = step.end - step.start;
    if length < 3
        || step.delta.abs() < 3
        || x == 0
        || x + length >= r.geo().x / 8
        || y == 0
        || y + 1 >= r.geo().y / 8
    {
        return None;
    }
    let held_out = Field::new(r, Some(y))?;
    if !held_out.controls(r, step.fits[0].x, step.fits[1].x) {
        return None;
    }
    let blocks = r.d.coef_array();
    let gradient = |m: usize| {
        let b = &blocks[m * 3 + step.channel];
        [b[1], b[8]]
    };
    if (step.start + 1..step.end).all(|m| gradient(m) == gradient(step.start))
        || !step
            .fits
            .iter()
            .all(|fit| fit.supports(r, &field, &blocks, step))
    {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[step.offset] ^= 128 >> step.bit;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.ac != r.d.ac
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    for (g, (&a, &b)) in r.d.dc.iter().zip(&fixed.d.dc).enumerate() {
        let moved = (step.start..step.end).contains(&(g / 3)) && g % 3 == step.channel;
        if b - a != if moved { step.delta } else { 0 } {
            return None;
        }
    }
    let checked = fixed.color_scan()?;
    let mut hard = false;
    for m in step.start..step.end {
        if checked.conflict(checked.frame(m)) {
            return None;
        }
        hard |= scan.conflict(scan.frame(m));
    }
    let after = byte_evidence::score(&fixed)?;
    if !hard && (!seams(r, &field, step) || byte_evidence::score(r)? + 4. < after) {
        return None;
    }
    Some(Correction {
        bytes,
        offset: step.offset,
        bit: step.bit,
    })
}
