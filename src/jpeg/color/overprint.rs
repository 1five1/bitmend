use crate::jpeg::{
    ac_repeat::Correction,
    byte_repair,
    edit_review::{self, Change},
    scan::{dct_basis, Block},
    Repairer,
};

const WIDTH: usize = 14;
type Terms = [f64; WIDTH];
const INK: usize = 9;
const MAX_PHASES: usize = 6;

fn levels(p: &Block) -> Option<Block> {
    let min = p.iter().copied().fold(f32::INFINITY, f32::min);
    let range = p.iter().copied().fold(f32::NEG_INFINITY, f32::max) - min;
    if range < 64. {
        return None;
    }
    let mut counts = [0; 3];
    let mut result = [0.; 64];
    for (i, &v) in p.iter().enumerate() {
        let t = (v - min) * 2. / range;
        if (t - t.round()).abs() > 0.3 {
            return None;
        }
        result[i] = t.round();
        counts[result[i] as usize] += 1;
    }
    counts.iter().all(|&n| n >= 3).then_some(result)
}

struct Region {
    x: usize,
    row: usize,
    reference: usize,
    phases: Vec<usize>,
}

fn locate(b: &[Block], w: usize, h: usize) -> Option<Region> {
    let line = |y: usize| &b[y * w * 4..(y + 1) * w * 4];
    let mut groups = Vec::<(usize, usize)>::new();
    for y in 0..h {
        if let Some((_, n)) = groups.iter_mut().find(|(i, _)| line(*i) == line(y)) {
            *n += 1;
        } else {
            if groups.len() > MAX_PHASES {
                return None;
            }
            groups.push((y, 1));
        }
    }
    let mut unique = groups.iter().filter(|(_, n)| *n == 1);
    let row = unique.next()?.0;
    if unique.next().is_some() {
        return None;
    }
    let phases: Vec<_> = groups
        .into_iter()
        .filter_map(|(i, n)| (n >= 2).then_some(i))
        .collect();
    if phases.len() < 3 {
        return None;
    }
    let mut hit = None;
    for (j, &y) in phases.iter().enumerate() {
        let mut changed =
            (0..w).filter(|&x| line(y)[x * 4..x * 4 + 4] != line(row)[x * 4..x * 4 + 4]);
        let x = changed.next()?;
        if changed.next().is_none() && hit.replace((x, j)).is_some() {
            return None;
        }
    }
    let (x, reference) = hit?;
    Some(Region {
        x,
        row,
        reference,
        phases,
    })
}

impl Region {
    fn index(&self, r: &Repairer, y: usize) -> usize {
        (y * r.geo().mcux + self.x) * 4
    }

    fn ink(&self, r: &Repairer, c: usize) -> Option<[[bool; 2]; 64]> {
        let a = self.index(r, self.row);
        let b = self.index(r, self.phases[self.reference]);
        let delta = |s: usize, k: usize| r.pix[a + s][k] - r.pix[b + s][k];
        let peak = (0..2)
            .flat_map(|s| (0..64).map(move |k| delta(s, k)))
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))?;
        if peak.abs() < 16. {
            return None;
        }
        let mut ink = [[false; 2]; 64];
        let (mut left, mut right, mut top, mut bottom, mut size) = (16, 0, 8, 0, 0);
        for y in 0..8 {
            for x in 0..16 {
                let t = delta(x / 8, y * 8 + x % 8) / peak;
                if t.abs() < 0.2 {
                    continue;
                }
                if t < 0.7 {
                    return None;
                }
                ink[y * 8 + x / 2][x % 2] = true;
                size += 1;
                left = left.min(x);
                right = right.max(x);
                top = top.min(y);
                bottom = bottom.max(y);
            }
        }
        if !(8..=64).contains(&size)
            || (right + 1 - left) * (bottom + 1 - top) != size
            || top == bottom
            || right - left < 2
            || self.x * 16 + left + 2 >= r.geo().x
        {
            return None;
        }
        let (mut outside, mut inside, mut sign) = (0f32, f32::INFINITY, 0.);
        for (i, pair) in ink.iter().enumerate() {
            let t = delta(4 - c, i);
            if pair[0] || pair[1] {
                if sign * t < 0. {
                    return None;
                }
                sign = t;
                inside = inside.min(t.abs());
            } else {
                outside = outside.max(t.abs());
            }
        }
        (inside > outside && inside > 4.).then_some(ink)
    }

    fn masks(&self, r: &Repairer, c: usize) -> Option<Vec<Block>> {
        let mut out = Vec::new();
        for &y in &self.phases {
            let row = &r.pix[y * r.geo().mcux * 4..];
            let pattern = levels(&row[c + 1])?;
            for x in 1..r.geo().mcux {
                if levels(&row[x * 4 + c + 1])? != pattern {
                    return None;
                }
            }
            out.push(pattern);
        }
        Some(out)
    }
}

fn in_range(pixels: &[Terms; 64], params: &Terms) -> bool {
    pixels
        .iter()
        .all(|row| (-128.5..=127.5).contains(&dot(row, params)))
}

fn background(labels: &Block) -> [Terms; 64] {
    std::array::from_fn(|i| {
        let mut p = [0.; WIDTH];
        p[i % 8] = 1.;
        p[8] = f64::from(labels[i]);
        p
    })
}

fn painted(labels: &Block, ink: &[[bool; 2]; 64]) -> Option<([Terms; 64], Vec<Terms>)> {
    let mut pixels = background(labels);
    let mut edges = Vec::new();
    for (i, &pair) in ink.iter().enumerate() {
        if pair == [false, false] {
            continue;
        }
        pixels[i] = [0.; WIDTH];
        if pair == [true, true] {
            pixels[i][INK] = 1.;
            continue;
        }
        let x = i % 8;
        let mut level = labels[i];
        if level == 1. {
            if x == 0 || x == 7 || (labels[i - 1] - labels[i + 1]).abs() != 2. {
                return None;
            }
            level = if pair[0] {
                labels[i + 1]
            } else {
                labels[i - 1]
            };
        }
        if !labels.iter().skip(x).step_by(8).any(|&l| l == level) {
            return None;
        }
        let mut row = [0.; WIDTH];
        row[x] = -0.5;
        row[8] = -0.5 * f64::from(level);
        row[INK] = -0.5;
        let j = if let Some(j) = edges.iter().position(|a| a == &row) {
            j
        } else {
            if edges.len() >= WIDTH - INK - 1 {
                return None;
            }
            edges.push(row);
            edges.len() - 1
        };
        pixels[i][INK + 1 + j] = 1.;
    }
    for (i, edge) in edges.iter_mut().enumerate() {
        edge[INK + 1 + i] = 1.;
    }
    Some((pixels, edges))
}

fn dot(a: &Terms, b: &Terms) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn append(rows: &mut Vec<Terms>, pixels: &[Terms; 64], q: &Block) {
    let d = dct_basis();
    for k in 0..64 {
        let mut v = [0.; WIDTH];
        let radius = f64::from(q[k]) * 0.5 + 0.375;
        for (i, p) in pixels.iter().enumerate() {
            let w = f64::from(d[i / 8 * 8 + k / 8]) * f64::from(d[i % 8 * 8 + k % 8]) / radius;
            for j in 0..WIDTH {
                v[j] += p[j] * w;
            }
        }
        rows.push(v);
    }
}
fn center(out: &mut Vec<f64>, b: &Block, q: &Block) {
    out.extend(
        (0..64).map(|i| f64::from(b[i]) * f64::from(q[i]) / (0.5 * f64::from(q[i]) + 0.375)),
    );
}

struct System {
    rows: Vec<Terms>,
    cols: Vec<(Vec<f64>, Terms)>,
}
impl System {
    fn new(rows: Vec<Terms>, n: usize) -> Option<Self> {
        let mut cols = Vec::<(Vec<f64>, Terms)>::new();
        for j in 0..n {
            let mut v: Vec<_> = rows.iter().map(|row| row[j]).collect();
            let mut coeff = [0.; WIDTH];
            coeff[j] = 1.;
            for _ in 0..2 {
                for (q, t) in &cols {
                    let s = q.iter().zip(&v).map(|(x, y)| x * y).sum::<f64>();
                    for (a, b) in v.iter_mut().zip(q) {
                        *a -= s * b;
                    }
                    for i in 0..n {
                        coeff[i] -= s * t[i];
                    }
                }
            }
            let norm = v.iter().map(|v| v * v).sum::<f64>().sqrt();
            if !norm.is_finite() || norm < 1e-7 {
                return None;
            }
            for x in &mut v {
                *x /= norm;
            }
            for x in &mut coeff {
                *x /= norm;
            }
            cols.push((v, coeff));
        }
        Some(Self { rows, cols })
    }

    fn fit(&self, z: &[f64]) -> Terms {
        let mut x = [0.; WIDTH];
        for (q, t) in &self.cols {
            let s = q.iter().zip(z).map(|(u, v)| u * v).sum::<f64>();
            for i in 0..self.cols.len() {
                x[i] += s * t[i];
            }
        }
        x
    }

    fn agrees(&self, x: &Terms, z: &[f64]) -> bool {
        self.rows.len() == z.len()
            && self
                .rows
                .iter()
                .zip(z)
                .all(|(a, &c)| (dot(a, x) - c).abs() <= 1. + 1e-8)
    }

    fn feasible(&self, z: &[f64], work: &mut usize) -> Option<Option<Terms>> {
        if z.len() != self.rows.len() {
            return None;
        }
        let mut x = self.fit(z);
        let mut prev = x;
        let mut delta = vec![0.; z.len()];
        for i in 1..=768 {
            *work = work.checked_sub(self.rows.len() * self.cols.len())?;
            let mut fits = true;
            for ((a, &c), e) in self.rows.iter().zip(z).zip(&mut delta) {
                let d = dot(a, &x) - c;
                fits &= d.abs() <= 1. + 1e-8;
                *e = d - d.clamp(-1., 1.);
            }
            if fits {
                if x.iter().any(|v| !v.is_finite() || v.abs() > 256.) {
                    return None;
                }
                return Some(Some(x));
            }
            let step = self.fit(&delta);
            let mut adjoint = [0.; WIDTH];
            let mut margin = 0.;
            for ((a, &c), e) in self.rows.iter().zip(z).zip(&delta) {
                let v = dot(a, &step) - e;
                margin += c * v - v.abs();
                for j in 0..self.cols.len() {
                    adjoint[j] += a[j] * v;
                }
            }
            if margin > 1e-8 + 256. * adjoint.iter().map(|s| s.abs()).sum::<f64>() {
                return Some(None);
            }
            let rate = (i - 1) as f64 / (i + 2) as f64;
            for j in 0..self.cols.len() {
                let next = x[j] - step[j];
                x[j] = next + rate * (next - prev[j]);
                prev[j] = next;
            }
        }
        None
    }
}

fn directional(
    ink: &[[bool; 2]; 64],
    old: &Block,
    base: &Block,
    q: &Block,
    k: usize,
    proposed: f32,
) -> bool {
    let d = dct_basis();
    for vertical in [false, true] {
        let mut affected = [false; 8];
        for (i, &mask) in ink.iter().enumerate() {
            if mask[0] || mask[1] {
                affected[if vertical { i / 8 } else { i % 8 }] = true;
            }
        }
        let pos: Vec<_> = (0..8).filter(|&x| affected[x]).collect();
        if !(2..=6).contains(&pos.len()) {
            return false;
        }
        let mut gram = [[0.; 6]; 6];
        let mut rhs = [0.; 6];
        let mut held = [0.; 6];
        for i in 0..8 {
            let bin = if vertical {
                i * 8 + k % 8
            } else {
                k / 8 * 8 + i
            };
            let weight = 1. / (f64::from(q[bin]).powi(2) + 1.);
            for (j, &x) in pos.iter().enumerate() {
                let v = f64::from(d[x * 8 + i]);
                if bin == k {
                    held[j] = v;
                    continue;
                }
                rhs[j] += v * weight * f64::from((old[bin] - base[bin]) * q[bin]);
                for (s, &y) in pos.iter().enumerate() {
                    gram[j][s] += weight * v * f64::from(d[y * 8 + i]);
                }
            }
        }
        for i in pos.len()..6 {
            gram[i][i] = 1.;
        }
        let Some(inv) = crate::jpeg::surface::inverse(gram) else {
            return false;
        };
        let contrast = inv
            .iter()
            .zip(held)
            .map(|(row, v)| v * row.iter().zip(rhs).map(|(a, b)| a * b).sum::<f64>())
            .sum::<f64>();
        let predicted = f64::from(base[k]) + contrast / f64::from(q[k]);
        if !predicted.is_finite()
            || (predicted - f64::from(proposed)).abs() > 0.35
            || (predicted - f64::from(old[k])).abs() < 0.65
        {
            return false;
        }
    }
    true
}

pub(in crate::jpeg) fn repair(r: &mut Repairer, tries: &mut i64) -> Option<Correction> {
    let geo = r.geo();
    let hdr = r.d.hdr();
    if *tries >= r.max_tries
        || !byte_repair::complete(r)
        || r.ns != 4
        || geo.hv != [(2, 1), (1, 1), (1, 1)]
        || !hdr.allow_ycbcr
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|c| c.id).eq([1, 2, 3])
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !(4..=16).contains(&geo.mcux)
        || !(7..=32).contains(&(geo.y / 8))
        || geo.x % 16 != 0 && geo.x % 16 < 8
        || r.pix.len() > 1024
        || r.data.len() > 1 << 20
        || r.d.buf.len() > 32768
        || r.qt.iter().flatten().any(|v| !(1.0..=255.).contains(v))
        || r.d.ac.len() < 12 * r.d.n
    {
        return None;
    }
    let b = r.d.coef_array();
    let region = locate(&b, geo.mcux, geo.y / 8)?;
    let mut carriers = (1..3).filter_map(|c| region.masks(r, c).map(|m| (c, m)));
    let (c, masks) = carriers.next()?;
    if carriers.next().is_some() {
        return None;
    }
    let ink = region.ink(r, c)?;
    let q = r.qt[c];
    let mut rows = Vec::new();
    for mask in &masks {
        append(&mut rows, &background(mask), &q);
    }
    let clean = System::new(rows, 9)?;
    let mut measurements = Vec::new();
    let mut reference = Vec::new();
    let mut contrast = 0.;
    for x in 0..geo.mcux {
        measurements.clear();
        for &y in &region.phases {
            center(&mut measurements, &b[(y * geo.mcux + x) * 4 + c + 1], &q);
        }
        let params = clean.fit(&measurements);
        if !clean.agrees(&params, &measurements)
            || masks
                .iter()
                .any(|mask| !in_range(&background(mask), &params))
            || params[8] < 32.
            || (x > 0 && (params[8] - contrast / x as f64).abs() > 1.5)
        {
            return None;
        }
        contrast += params[8];
        if x == region.x {
            reference.clone_from(&measurements);
        }
    }
    contrast /= geo.mcux as f64;
    let (patch, boundary) = painted(&masks[region.reference], &ink)?;
    let n = INK + 1 + boundary.len();
    let mut rows = clean.rows;
    let offset = rows.len();
    append(&mut rows, &patch, &q);
    rows.extend(boundary);
    let system = System::new(rows, n)?;
    let g = region.index(r, region.row) + c + 1;
    let base = region.index(r, region.phases[region.reference]) + c + 1;
    let len = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
    if !(1..=1024).contains(&len) || tries.checked_add(len)? > r.max_tries {
        return None;
    }
    let mut work = 1usize << 24;
    let mut possible = |block: &Block| {
        reference.truncate(offset);
        center(&mut reference, block, &q);
        reference.resize(system.rows.len(), 0.);
        system.feasible(&reference, &mut work)
    };
    if possible(&b[g])?.is_some() {
        return None;
    }
    r.blkpos_init();
    let (bits, blocks, charge) = r.aligned_ac_options(g, r.raw_index());
    *tries += charge;
    let mut found = None;
    for (site, block) in bits.into_iter().zip(blocks) {
        let Some(params) = possible(&block)? else {
            continue;
        };
        let mut diff = (0..64).filter(|&k| block[k] != b[g][k]);
        let k = diff.next()?;
        if diff.next().is_some()
            || k < 9
            || k % 8 == 0
            || found.is_some()
            || !in_range(&patch, &params)
            || masks
                .iter()
                .any(|mask| !in_range(&background(mask), &params))
            || (params[8] - contrast).abs() > 1.5
            || !directional(&ink, &b[g], &b[base], &q, k, block[k])
        {
            return None;
        }
        found = Some((
            site,
            Change {
                g,
                k,
                value: block[k],
            },
        ));
    }
    let (site, change) = found?;
    let fix = edit_review::replay(r, b, change, false, tries)?;
    (site == (fix.offset, fix.bit)).then_some(fix)
}
