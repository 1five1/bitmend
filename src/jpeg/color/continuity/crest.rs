use super::{idct_block, Block, Budget, Correction, Repairer};
use crate::jpeg::{byte_repair, edit_review, feasible, resize};

type Row = [f64; 4];

fn dot(a: Row, b: Row) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

struct Envelope {
    centre: Row,
    radius: f64,
}

impl Envelope {
    fn fit(rows: &[(Row, f64)]) -> Option<Self> {
        if rows.len() < 1024 {
            return None;
        }
        let mut gram = vec![vec![0.; 4]; 4];
        let mut unit = vec![[0.; 4]; 4];
        let mut rhs = [0.; 4];
        for j in 0..4 {
            unit[j][j] = 1.;
            for &(x, y) in rows {
                rhs[j] += x[j] * y;
                for k in 0..4 {
                    gram[j][k] += x[j] * x[k];
                }
            }
        }
        let inv = resize::solve(gram, unit)?;
        let project = |v| -> Row { std::array::from_fn(|i| dot(inv[i], v)) };
        let mut centre = project(rhs);
        let mut residual: Vec<_> = rows.iter().map(|&(x, y)| y - dot(x, centre)).collect();
        let mut magnitudes = Vec::with_capacity(rows.len());
        let mut quantile = |values: &[f64]| {
            magnitudes.clear();
            magnitudes.extend(values.iter().map(|v| v.abs()));
            *magnitudes
                .select_nth_unstable_by(values.len() * 89 / 100, f64::total_cmp)
                .1
        };
        let mut radius = quantile(&residual);
        for _ in 0..16 {
            let mut pressure = [0.; 4];
            for (&(x, _), &d) in rows.iter().zip(&residual) {
                if d.abs() > radius {
                    let shift = d.signum() * (d.abs() - radius).min(3.) * 8.;
                    for j in 0..4 {
                        pressure[j] += x[j] * shift;
                    }
                }
            }
            let step = project(pressure);
            for j in 0..4 {
                centre[j] += step[j];
            }
            for (&(x, _), d) in rows.iter().zip(&mut residual) {
                *d -= dot(x, step);
            }
            radius = quantile(&residual);
        }
        if !(24.0..=92.).contains(&radius)
            || centre.iter().any(|v| !v.is_finite() || v.abs() > 128.)
        {
            return None;
        }
        let n = rows.len() as f64;
        let near = residual.iter().filter(|v| v.abs() < 0.25 * radius).count() as f64 / n;
        let fraction = |sign: f64| {
            residual
                .iter()
                .filter(|&&v| v * sign > 0.8 * radius)
                .count() as f64
                / n
        };
        let power = residual.iter().map(|d| d * d).sum::<f64>() / (n * radius * radius);
        ((0.09..=0.23).contains(&near)
            && (0.12..=0.30).contains(&fraction(1.))
            && (0.12..=0.30).contains(&fraction(-1.))
            && (0.42..=0.60).contains(&power))
        .then_some(Self { centre, radius })
    }
}

fn row(r: &Repairer, m: usize, i: usize) -> Row {
    let geo = r.geo();
    let x = (m % geo.mcux) * 8 + i % 8;
    let y = (m / geo.mcux) * 8 + i / 8;
    [
        1.,
        x as f64 / geo.x as f64 - 0.5,
        y as f64 / geo.y as f64 - 0.5,
        r.pix[3 * m + 1][i] as f64 / 64.,
    ]
}

fn train(r: &Repairer, held: &[usize], split: Option<usize>) -> Option<Envelope> {
    let geo = r.geo();
    let mut rows = Vec::with_capacity(r.d.n * 64);
    for m in 0..r.d.n {
        let iv = m / r.d.hdr().ri;
        if m % geo.mcux >= geo.x / 8
            || m / geo.mcux >= geo.y / 8
            || held.contains(&iv)
            || split.is_some_and(|s| iv % 2 != s)
        {
            continue;
        }
        for i in 0..64 {
            rows.push((row(r, m, i), r.pix[3 * m + 2][i] as f64));
        }
    }
    Envelope::fit(&rows)
}

#[derive(Default, Clone, Copy)]
struct Excess([f64; 2]);

impl Excess {
    fn add(&mut self, delta: f64, radius: f64) {
        self.0[usize::from(delta > 0.)] += (delta.abs() - radius).max(0.).powi(2);
    }
    fn total(self) -> f64 {
        self.0[0] + self.0[1]
    }
    fn clear(self, after: Self, rival: f64) -> bool {
        3. * after.total() < self.total()
            && 1.75 * after.total() < rival
            && (0..2).all(|i| self.0[i] > 0.15 * self.total() && 2. * after.0[i] < self.0[i])
    }
}

fn locate(r: &Repairer, model: &Envelope, pilot: bool) -> Option<usize> {
    let geo = r.geo();
    let mut pick = None;
    let (mut best, mut next) = (0_f64, 0_f64);
    let mut peak = (0., 0);
    for m in 0..r.d.n {
        let w = (geo.x - 8 * (m % geo.mcux)).min(8);
        let h = (geo.y - 8 * (m / geo.mcux)).min(8);
        let mut excess = Excess::default();
        for y in 0..h {
            for x in 0..w {
                let i = 8 * y + x;
                let v = r.pix[3 * m + 2][i] as f64 - dot(model.centre, row(r, m, i));
                if v.abs() > peak.0 {
                    peak = (v.abs(), m);
                }
                excess.add(v, model.radius);
            }
        }
        if excess.total() > best {
            next = best;
            best = excess.total();
            pick = Some(m);
        } else {
            next = next.max(excess.total());
        }
    }
    (best > 2. * next && best > 0.09 * model.radius.powi(2) && (!pilot || pick == Some(peak.1)))
        .then_some(pick?)
}

fn choose(r: &Repairer, m: usize, model: &Envelope, options: &[Block]) -> Option<usize> {
    let centre: [f64; 64] = std::array::from_fn(|i| dot(row(r, m, i), model.centre));
    let loss = |pixels: &Block| {
        let mut excess = Excess::default();
        for i in 0..64 {
            excess.add(pixels[i] as f64 - centre[i], model.radius);
        }
        excess
    };
    let before = loss(&r.pix[3 * m + 2]);
    let mut pick = None;
    let mut best = before;
    let mut rival = before.total();
    for (i, pixels) in options.iter().enumerate() {
        let cost = loss(pixels);
        if cost.total() < best.total() {
            rival = best.total();
            best = cost;
            pick = Some(i);
        } else {
            rival = rival.min(cost.total());
        }
    }
    before.clear(best, rival).then_some(pick?)
}

pub(super) fn seam(r: &Repairer, g: usize, pixels: &Block) -> f64 {
    let stride = 3 * r.geo().mcux;
    let (edge, prev) = r.neighbour_edges(g - stride, g + stride, g - 3, g + 3);
    let mut cost = 0.;
    for (side, (start, inner, across)) in [(0, 8, 1), (56, 48, 1), (0, 1, 8), (7, 6, 8)]
        .into_iter()
        .enumerate()
    {
        for i in 0..8 {
            let at = start + i * across;
            let a = pixels[at];
            let b = edge[side][i];
            let slope = pixels[inner + i * across] - a + b - prev[side][i];
            cost += f64::from(a - b - 0.5 * slope).powi(2);
        }
    }
    cost
}

pub(super) fn repair(r: &mut Repairer, budget: &mut Budget) -> Option<Correction> {
    let geo = r.geo();
    let ri = r.d.hdr().ri;
    if !byte_repair::complete(r)
        || r.ns != 3
        || geo.hv != [(1, 1); 3]
        || !(64..=224).contains(&r.d.n)
        || !(1..=16).contains(&ri)
        || r.d.iv.len() < 8
        || r.qt[2][0] > 8.
        || r.qt[2][63] > 32.
    {
        return None;
    }
    let mut energy = [0.; 2];
    let mut textured = 0;
    for tile in r.pix.chunks_exact(3) {
        for c in 0..2 {
            let p = &tile[1 + c];
            let mean = p.iter().sum::<f32>() / 64.;
            let e = p.iter().map(|v| (v - mean).powi(2)).sum::<f32>() / 64.;
            energy[c] += e;
            textured += usize::from(c == 1 && e > 20. * 20.);
        }
    }
    if textured * 4 < 3 * r.d.n || energy[1] < 4. * energy[0] {
        return None;
    }
    budget.fits(1)?;
    let pilot = train(r, &[], None)?;
    let m = locate(r, &pilot, true)?;
    let w = geo.mcux;
    let (x, y) = (m % w, m / w);
    if x == 0 || y == 0 || x * 8 + 10 > geo.x || y * 8 + 10 > geo.y {
        return None;
    }
    let held: [usize; 9] = std::array::from_fn(|j| ((y - 1 + j / 3) * w + x - 1 + j % 3) / ri);
    let a = train(r, &held, Some(0))?;
    let b = train(r, &held, Some(1))?;
    if locate(r, &a, false) != Some(m)
        || locate(r, &b, false) != Some(m)
        || (a.radius - b.radius).abs() > 0.05 * pilot.radius
    {
        return None;
    }
    let g = 3 * m + 2;
    let (bits, blocks) = budget.options(r, g)?;
    let pixels: Vec<_> = blocks.iter().map(|b| idct_block(b, &r.qt[2])).collect();
    let i = choose(r, m, &a, &pixels)?;
    if choose(r, m, &b, &pixels) != Some(i) || 1.2 * seam(r, g, &pixels[i]) >= seam(r, g, &r.pix[g])
    {
        return None;
    }
    let old = r.d.coef_block(g);
    let mut changed = (0..64).filter(|&k| old[k] != blocks[i][k]);
    let k = changed.next()?;
    let value = blocks[i][k];
    if changed.next().is_some()
        || k == 0
        || old[k] * value <= 0.
        || (old[k] - value).abs() < 4.
        || (old[k] - value).abs() * r.qt[2][k] < 20.
    {
        return None;
    }
    let change = edit_review::Change { g, k, value };
    budget.fits(2)?;
    let fix = edit_review::replay(r, r.d.coef_array(), change, true, budget.tries)?;
    if bits[i] != (fix.offset, fix.bit) {
        return None;
    }
    *budget.tries += 1;
    let check = Repairer::from_shared(fix.bytes.clone(), r.sh.clone(), false);
    (!feasible::conflicts(&check, m)).then_some(fix)
}
