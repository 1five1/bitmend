use super::{
    add, cubic, dot,
    normal::{likelihood, log_probability},
    Block, Repairer,
};
use crate::jpeg::factor::Factor;

type Row = [f64; 64];
type Axis = [[f64; 8]; 8];
const LOCAL: usize = 96;
const MAX_KNOTS: usize = 256;

#[derive(Clone, Copy, Debug)]
pub(in crate::jpeg) struct Prediction {
    pub mean: f64,
    pub sd: f64,
}

fn transform() -> Axis {
    std::array::from_fn(|x| {
        std::array::from_fn(|k| {
            let angle = ((2 * x + 1) * k) as f64 * std::f64::consts::PI / 16.;
            angle.cos() * if k == 0 { 0.5_f64.sqrt() / 2. } else { 0.5 }
        })
    })
}

fn broad(t: f64, count: usize, exterior: bool) -> Vec<f64> {
    let n = (count as f64).sqrt().round() as usize;
    let mut knots = vec![0.; 3];
    knots.extend((0..=n).map(|i| i as f64 / n as f64));
    knots.extend([1.; 3]);
    let mut b: Vec<_> = knots
        .windows(2)
        .map(|w| if w[0] <= t && t < w[1] { 1. } else { 0. })
        .collect();
    for d in 1..=3 {
        let weight = |i: usize| {
            let span = knots[i + d] - knots[i];
            if span == 0. {
                0.
            } else {
                (t - knots[i]) / span
            }
        };
        for i in 0..b.len() - 1 {
            b[i] = weight(i) * b[i] + (1. - weight(i + 1)) * b[i + 1];
        }
        b.pop();
    }
    if exterior {
        let rate = -(count as f64);
        b.extend([(rate * t).exp(), (rate * (1. - t)).exp()]);
    }
    b
}

struct Column {
    index: usize,
    pixels: [f64; 8],
    modes: [f64; 8],
}

struct Span {
    fine: Vec<Column>,
    wide: Vec<Column>,
    variance: [f64; 8],
}

fn spans(length: usize, count: usize, exterior: bool, dct: &Axis) -> Vec<Span> {
    let compress = |cols: Vec<[f64; 8]>| {
        cols.into_iter()
            .enumerate()
            .filter_map(|(index, pixels)| {
                if pixels == [0.; 8] {
                    return None;
                }
                let modes = std::array::from_fn(|u| (0..8).map(|i| pixels[i] * dct[i][u]).sum());
                Some(Column {
                    index,
                    pixels,
                    modes,
                })
            })
            .collect()
    };
    (0..length)
        .step_by(8)
        .map(|start| {
            let visible = (length - start).min(8);
            let mut fine = vec![[0.; 8]; count];
            let mut wide = vec![[0.; 8]; broad(0., count, exterior).len()];
            for i in 0..8 {
                let t = ((start + i.min(visible - 1)) as f64 + 0.5) / length as f64;
                let pos = t * count as f64 - 0.5;
                let mut total = 0.;
                for (j, col) in fine.iter_mut().enumerate() {
                    col[i] = cubic(pos - j as f64);
                    total += col[i];
                }
                for col in &mut fine {
                    col[i] /= total;
                }
                for (col, value) in wide.iter_mut().zip(broad(t, count, exterior)) {
                    col[i] = value;
                }
            }
            let variance = std::array::from_fn(|k| {
                let mut w = [0.; 8];
                for i in 0..8 {
                    w[i.min(visible - 1)] += dct[i][k];
                }
                dot(&w, &w)
            });
            Span {
                fine: compress(fine),
                wide: compress(wide),
                variance,
            }
        })
        .collect()
}

struct Tile {
    indices: Vec<usize>,
    pixels: Vec<f64>,
    modes: Vec<f64>,
    data: Block,
    noise: Row,
}

impl Tile {
    fn new(
        x: &Span,
        y: &Span,
        fine: usize,
        wide: usize,
        offset: usize,
        data: Block,
    ) -> Option<Self> {
        let n = x.fine.len() * y.fine.len() + x.wide.len() * y.wide.len();
        if !(1..=LOCAL).contains(&n) {
            return None;
        }
        let mut indices = Vec::with_capacity(n);
        let mut pixels = vec![0.; n * 64];
        let mut modes = vec![0.; n * 64];
        for (xs, ys, stride, base) in [
            (&x.fine, &y.fine, fine, 0),
            (&x.wide, &y.wide, wide, offset),
        ] {
            for a in ys {
                for b in xs {
                    let j = indices.len();
                    indices.push(base + a.index * stride + b.index);
                    for k in 0..64 {
                        pixels[k * n + j] = a.pixels[k / 8] * b.pixels[k % 8];
                        modes[k * n + j] = a.modes[k / 8] * b.modes[k % 8];
                    }
                }
            }
        }
        let noise = std::array::from_fn(|k| {
            (0.09 * 0.09 + 0.30 * 0.30 * y.variance[k / 8] * x.variance[k % 8]).sqrt()
        });
        Some(Self {
            indices,
            pixels,
            modes,
            data,
            noise,
        })
    }

    fn gather(&self, values: &[f64]) -> [f64; LOCAL] {
        let mut result = [0.; LOCAL];
        for (j, &k) in self.indices.iter().enumerate() {
            result[j] = values[k];
        }
        result
    }

    fn evaluate(&self, theta: &[f64], basis: &[Row], mut jac: Option<&mut [f64]>) -> Row {
        let n = self.indices.len();
        let local = self.gather(theta);
        let mut mu = std::array::from_fn(|i| dot(&self.modes[n * i..n * (i + 1)], &local));
        if let Some(j) = &mut jac {
            j.copy_from_slice(&self.modes);
        }
        for (sample, coeff) in self.pixels.chunks_exact(n).zip(basis) {
            let value = dot(sample, &local);
            if value > -128. && value < 127. {
                continue;
            }
            add(&mut mu, coeff, value.clamp(-128., 127.) - value);
            if let Some(j) = &mut jac {
                for (row, &weight) in j.chunks_exact_mut(n).zip(coeff) {
                    add(row, sample, -weight);
                }
            }
        }
        mu
    }
}

struct Surface {
    tiles: Vec<Tile>,
    basis: Vec<Row>,
    q: Row,
    n: usize,
    ridge: f64,
    omit: Option<usize>,
}

struct Step {
    factor: Factor,
    delta: Vec<f64>,
    value: f64,
}

impl Surface {
    fn new(
        r: &Repairer,
        cols: usize,
        rows: usize,
        exterior: bool,
        omit: Option<usize>,
    ) -> Option<Self> {
        let geo = r.geo();
        let (w, h) = (geo.x, geo.y);
        if !r.d.valid
            || r.ns != 1
            || geo.ncomp != 1
            || !(2..=128).contains(&r.d.n)
            || w.div_ceil(8) * h.div_ceil(8) != r.d.n
            || omit.is_some_and(|g| g >= r.d.n)
            || !(4..=24.min(w / 4)).contains(&cols)
            || !(4..=24.min(h / 4)).contains(&rows)
            || r.qt[0].iter().any(|q| !(1.0..=255.).contains(q))
        {
            return None;
        }
        let wide = broad(0., cols, exterior).len();
        let n = cols * rows + wide * broad(0., rows, exterior).len();
        if n > MAX_KNOTS {
            return None;
        }
        let dct = transform();
        let basis = (0..64)
            .map(|i| std::array::from_fn(|k| dct[i / 8][k / 8] * dct[i % 8][k % 8]))
            .collect();
        let q = r.qt[0].map(f64::from);
        let blocks = r.d.coef_array();
        let xs = spans(w, cols, exterior, &dct);
        let ys = spans(h, rows, exterior, &dct);
        let mut tiles = Vec::with_capacity(blocks.len());
        let mut power = 0.;
        let mut count = 0;
        let mut work = 48_000_000usize;
        for y in &ys {
            for x in &xs {
                let g = tiles.len();
                if omit != Some(g) {
                    power += (f64::from(blocks[g][0]) * q[0] / 8.).powi(2);
                    count += 1;
                }
                let t = Tile::new(x, y, cols, wide, cols * rows, blocks[g])?;
                work = work.checked_sub(64 * t.indices.len().pow(2))?;
                tiles.push(t);
            }
        }
        let ridge = (power / count as f64).max(1.).recip();
        Some(Self {
            tiles,
            basis,
            q,
            n,
            ridge,
            omit,
        })
    }

    fn objective(&self, theta: &[f64]) -> Option<f64> {
        let mut value = -0.5 * self.ridge * dot(theta, theta);
        for (g, t) in self.tiles.iter().enumerate() {
            if self.omit == Some(g) {
                continue;
            }
            let mu = t.evaluate(theta, &self.basis, None);
            for k in 0..64 {
                value += log_probability(f64::from(t.data[k]), self.q[k], mu[k], t.noise[k]);
            }
        }
        value.is_finite().then_some(value)
    }

    fn step(&self, theta: &[f64], initial: bool) -> Option<Step> {
        let mut matrix = vec![0.; self.n * self.n];
        let mut grad = vec![0.; self.n];
        let mut value = -0.5 * self.ridge * dot(theta, theta);
        for i in 0..self.n {
            matrix[i * self.n + i] = self.ridge;
            grad[i] = -self.ridge * theta[i];
        }
        let mut local = vec![0.; LOCAL * LOCAL];
        let mut jac = vec![0.; LOCAL * 64];
        for (g, t) in self.tiles.iter().enumerate() {
            if self.omit == Some(g) {
                continue;
            }
            let n = t.indices.len();
            let jac = &mut jac[..n * 64];
            let mu = if initial {
                jac.copy_from_slice(&t.modes);
                [0.; 64]
            } else {
                t.evaluate(theta, &self.basis, Some(&mut *jac))
            };
            let mut rhs = [0.; LOCAL];
            local[..n * n].fill(0.);
            for (k, row) in jac.chunks_exact(n).enumerate() {
                let (v, q) = (f64::from(t.data[k]), self.q[k]);
                let (slope, curvature) = if initial {
                    let weight = 1. / (0.10 + q * q / 12.);
                    (weight * v * q, weight)
                } else {
                    let (lp, a, b) = likelihood(v, q, mu[k], t.noise[k]);
                    if !a.is_finite() || !b.is_finite() || b < 0. {
                        return None;
                    }
                    value += lp;
                    (a, b)
                };
                add(&mut rhs[..n], row, slope);
                if curvature == 0. {
                    continue;
                }
                for (j, &v) in row.iter().enumerate() {
                    add(&mut local[j * n..=j * n + j], &row[..=j], curvature * v);
                }
            }
            for (i, &a) in t.indices.iter().enumerate() {
                grad[a] += rhs[i];
                let dst = &mut matrix[a * self.n..(a + 1) * self.n];
                for (j, &b) in t.indices[..=i].iter().enumerate() {
                    dst[b] += local[i * n + j];
                }
            }
        }
        if !value.is_finite() {
            return None;
        }
        let factor = Factor::new(matrix, self.n)?;
        let delta = factor.solve(grad)?;
        Some(Step {
            factor,
            delta,
            value,
        })
    }

    fn predict(&self, theta: &[f64], step: Step) -> Option<Vec<Prediction>> {
        let inverse = step.factor.inverse();
        let mut local = vec![0.; LOCAL * LOCAL];
        let mut jac = vec![0.; LOCAL * 64];
        let mut result = Vec::with_capacity(64 * self.tiles.len());
        for (g, t) in self.tiles.iter().enumerate() {
            let n = t.indices.len();
            let jac = &mut jac[..n * 64];
            let mu = t.evaluate(theta, &self.basis, Some(&mut *jac));
            let delta = t.gather(&step.delta);
            for (i, &a) in t.indices.iter().enumerate() {
                for (j, &b) in t.indices[..=i].iter().enumerate() {
                    let v = inverse[a * self.n + b];
                    local[i * n + j] = if i == j { v } else { 2. * v };
                }
            }
            for (k, row) in jac.chunks_exact(n).enumerate() {
                let mut leverage = 0.;
                for (i, &x) in row.iter().enumerate() {
                    leverage += x * dot(&local[i * n..=i * n + i], &row[..=i]);
                }
                let (slope, curvature) = if self.omit == Some(g) {
                    (0., 0.)
                } else {
                    let (_, a, b) = likelihood(f64::from(t.data[k]), self.q[k], mu[k], t.noise[k]);
                    (a, b)
                };
                let den = 1. - leverage * curvature;
                if !den.is_finite() || den < 1e-7 || leverage < -1e-7 {
                    return None;
                }
                let mean = mu[k] + (dot(row, &delta) - slope * leverage) / den;
                let sd = (t.noise[k].powi(2) + leverage.max(0.) / den).sqrt();
                if !mean.is_finite() || !sd.is_finite() || sd <= 0. {
                    return None;
                }
                result.push(Prediction { mean, sd });
            }
        }
        Some(result)
    }
}

pub(in crate::jpeg) fn fit(
    r: &Repairer,
    cols: usize,
    rows: usize,
    exterior: bool,
    omit: Option<usize>,
) -> Option<Vec<Prediction>> {
    let surface = Surface::new(r, cols, rows, exterior, omit)?;
    let mut theta = surface.step(&vec![0.; surface.n], true)?.delta;
    for iteration in 0..=6 {
        let step = surface.step(&theta, false)?;
        if iteration == 6 {
            return surface.predict(&theta, step);
        }
        let mut moved = false;
        for rate in [1., 0.5, 0.25, 0.125] {
            let mut trial = theta.clone();
            add(&mut trial, &step.delta, rate);
            if surface.objective(&trial)? > step.value + 1e-6 {
                theta = trial;
                moved = true;
                break;
            }
        }
        if !moved {
            return surface.predict(&theta, step);
        }
    }
    None
}
