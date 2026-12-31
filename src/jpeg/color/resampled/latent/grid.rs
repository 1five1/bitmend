use super::{dct, dot, Factor, Grid, Input, Repairer, YCC};

const BLUE: f64 = 1.772;
const MAX_MCUS: usize = 64;
type Coordinates = [[f64; 3]; 64];

fn coordinates(input: &Input, m: usize) -> Coordinates {
    let mut result = [[0.; 3]; 64];
    let x = (m % input.stride) * 8;
    let y = (m / input.stride) * 8;
    let edge_x = (input.w - 1) / 2;
    let edge_y = (input.h - 1) / 2;
    for i in 0..8 {
        for k in 0..8 {
            let a = 8f64.sqrt() * dct(i, k);
            result[k][0] += a * (x + i).min(edge_x) as f64;
            result[8 * k][1] += a * (y + i).min(edge_y) as f64;
        }
    }
    result[0][2] = 8.;
    result
}

fn plane(input: &Input, coords: &[Coordinates]) -> Option<[f64; 6]> {
    let mut beta = [0., 0., 0., 0., 0., 1.];
    for _ in 0..5 {
        let mut gram = vec![0.; 25];
        let mut rhs = vec![0.; 5];
        for (m, positions) in coords.iter().enumerate() {
            if Some(m) == input.prior {
                continue;
            }
            for (k, &[x, y, one]) in positions.iter().enumerate() {
                let v = (input.var[m][k]
                    + (beta[3] * input.q[256 + k]).powi(2)
                    + (beta[4] * input.q[320 + k]).powi(2))
                    / 12.
                    + 0.35;
                let z = [x, y, one, input.raw[m][256 + k], input.raw[m][320 + k]];
                for i in 0..5 {
                    let w = z[i] / v;
                    rhs[i] -= w * input.y[m][k];
                    for j in 0..=i {
                        gram[5 * i + j] += w * z[j];
                    }
                }
            }
        }
        let solution = Factor::new(gram, 5)?.solve(rhs)?;
        if solution.len() != 5 || !solution.iter().all(|x| x.is_finite()) {
            return None;
        }
        beta[..5].copy_from_slice(&solution);
    }
    Some(beta)
}

fn pool(y_var: f64, cb_q: f64, cr_q: f64, lambda: f64, b: f64) -> Option<([f64; 2], f64)> {
    let shared = y_var / 12.;
    let blue = (BLUE * cb_q).powi(2) / 12. + 0.5;
    let smooth = (lambda * cr_q).powi(2) / 12. + 0.5;
    let det = blue * smooth + shared * (blue + smooth);
    let norm = smooth + b * b * blue + shared * (1. - b).powi(2);
    let a0 = (smooth + shared * (1. - b)) / norm;
    let a1 = (b * blue + shared * (b - 1.)) / norm;
    let sd = (det / norm).sqrt();
    (sd.is_finite() && sd > 0. && a0.is_finite() && a1.is_finite()).then_some(([a0, a1], sd))
}

fn cubic(t: f64) -> f64 {
    let x = t.abs();
    if x < 1. {
        1. + x * x * (1.5 * x - 2.5)
    } else if x < 2. {
        -0.5 * (x - 1.) * (2. - x).powi(2)
    } else {
        0.
    }
}

fn basis(length: usize, count: usize) -> Option<Vec<Vec<f64>>> {
    let padded = length.div_ceil(16) * 16;
    let mut grid = Vec::with_capacity(padded);
    for i in 0..padded {
        let t = (i.min(length.checked_sub(1)?) as f64 + 0.5) / length as f64;
        let pos = t * count as f64 - 0.5;
        let mut row: Vec<_> = (0..count).map(|j| cubic(pos - j as f64)).collect();
        let sum: f64 = row.iter().sum();
        if !sum.is_finite() || sum <= 0. {
            return None;
        }
        for v in &mut row {
            *v /= sum;
        }
        grid.push(row);
    }
    Some(grid)
}

fn design(length: usize, b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let count = b[0].len();
    let size = b.len() / 2;
    let end = (length - 1) / 2;
    let mut columns = vec![vec![0.; size]; count + 2];
    for i in 0..size {
        let t = (i.min(end) as f64 + 0.5) / size as f64 - 0.5;
        for j in 0..8 {
            let weight = dct(i % 8, j);
            let k = i / 8 * 8 + j;
            for c in 0..count {
                columns[c][k] += weight * 0.5 * (b[2 * i][c] + b[2 * i + 1][c]);
            }
            columns[count][k] += weight * t;
            columns[count + 1][k] += weight * t * t;
        }
    }
    columns
}

struct Band {
    weight: [f64; 8],
    lines: Vec<Vec<f64>>,
}

impl Band {
    fn new(obs: &[[f64; 64]], sd: &[f64; 64], stride: usize, vertical: bool, k: usize) -> Self {
        let rows = obs.len() / stride;
        let (along, across) = if vertical {
            (rows, stride)
        } else {
            (stride, rows)
        };
        let freq = |j: usize| if vertical { j * 8 + k } else { k * 8 + j };
        let weight: [f64; 8] = std::array::from_fn(|j| sd[freq(j)].recip());
        let mut lines = vec![vec![0.; along * 8]; across];
        for (j, line) in lines.iter_mut().enumerate() {
            for i in 0..along {
                let m = if vertical {
                    i * stride + j
                } else {
                    j * stride + i
                };
                for u in 0..8 {
                    line[8 * i + u] = obs[m][freq(u)] * weight[u];
                }
            }
        }
        Self { weight, lines }
    }

    fn loss(&self, design: &[Vec<f64>]) -> Option<f64> {
        let mut q = design.to_vec();
        let mut left = vec![1.0f64; self.lines[0].len()];
        for i in 0..q.len() {
            let (prev, tail) = q.split_at_mut(i);
            let col = &mut tail[0];
            for (j, v) in col.iter_mut().enumerate() {
                *v *= self.weight[j % 8];
            }
            for _ in 0..2 {
                for old in prev.iter() {
                    let t = dot(old, col);
                    for (v, &w) in col.iter_mut().zip(old) {
                        *v -= t * w;
                    }
                }
            }
            let norm = dot(col, col).sqrt();
            if norm < 1e-10 || !norm.is_finite() {
                return None;
            }
            for (v, l) in col.iter_mut().zip(&mut left) {
                *v /= norm;
                *l -= *v * *v;
            }
        }
        let mut sum = 0.;
        let mut residual = vec![0.; left.len()];
        for y in &self.lines {
            residual.copy_from_slice(y);
            for col in &q {
                let a = dot(col, y);
                for (z, &w) in residual.iter_mut().zip(col) {
                    *z -= a * w;
                }
            }
            for (&e, &p) in residual.iter().zip(&left) {
                sum += (e / p.max(0.02)).powi(2).ln_1p();
            }
        }
        sum.is_finite()
            .then_some(sum / (left.len() * self.lines.len()) as f64)
    }
}

fn spacing(
    obs: &[[f64; 64]],
    sd: &[f64; 64],
    stride: usize,
    vertical: bool,
    length: usize,
) -> Option<Vec<Vec<f64>>> {
    let bands: Vec<_> = (0..3)
        .map(|k| Band::new(obs, sd, stride, vertical, k))
        .collect();
    let mut best = f64::INFINITY;
    let mut second = f64::INFINITY;
    let mut result = None;
    for n in 4..=24.min(length / 4) {
        let b = basis(length, n)?;
        let columns = design(length, &b);
        let mut error = 0.;
        for band in &bands {
            error += band.loss(&columns)?;
        }
        if error < best {
            second = best;
            best = error;
            result = Some((n, b));
        } else {
            second = second.min(error);
        }
    }
    let (n, b) = result?;
    if 4 * (n + 2) > length || !second.is_finite() || second - best <= 1e-8 * best.max(1.) {
        return None;
    }
    Some(b)
}

pub(super) fn infer(input: &Input) -> Option<Grid> {
    estimate(input, None, |_, _| true)
}

pub(super) fn coherent(r: &Repairer, input: &Input) -> Option<Grid> {
    estimate(input, Some(r), |_, _| true)
}

pub(super) fn detail(
    input: &Input,
    eligible: impl FnOnce(&[f64; 6], &[Coordinates]) -> bool,
) -> Option<Grid> {
    estimate(input, None, |beta, coords| {
        super::screen::quiet(input, beta, coords, 0.5) && eligible(beta, coords)
    })
}

fn estimate(
    input: &Input,
    pair: Option<&Repairer>,
    eligible: impl FnOnce(&[f64; 6], &[Coordinates]) -> bool,
) -> Option<Grid> {
    let n = input.raw.len();
    if !(2..=MAX_MCUS).contains(&n)
        || !(24..=16 * MAX_MCUS).contains(&input.w)
        || !(24..=16 * MAX_MCUS).contains(&input.h)
        || input.stride != input.w.div_ceil(16)
        || input.stride * input.h.div_ceil(16) != n
        || input.y.len() != n
        || input.var.len() != n
        || input.prior.is_some_and(|m| m >= n)
        || input.q.iter().any(|q| !(1.0..=255.).contains(q))
        || input
            .var
            .iter()
            .flatten()
            .any(|x| !x.is_finite() || *x < 0.)
        || input
            .raw
            .iter()
            .flatten()
            .chain(input.y.iter().flatten())
            .any(|x| !x.is_finite())
    {
        return None;
    }
    let coords: Vec<_> = (0..n).map(|i| coordinates(input, i)).collect();
    let beta = plane(input, &coords)?;
    if !eligible(&beta, &coords) {
        return None;
    }
    if let Some(r) = pair {
        if !super::screen::suitable(input, &beta, &coords)
            || (input.prior.is_none() && !super::screen::offset(r, input, &beta, &coords)?)
        {
            return None;
        }
    }
    let [r, g, b] = std::array::from_fn(|j| YCC[0][j] + beta[3] * YCC[1][j] + beta[4] * YCC[2][j]);
    let den = 1. - beta[3] / BLUE;
    if ![r, g, b, den].iter().all(|x| x.is_finite())
        || g.abs() < 0.03
        || b.abs() < 0.03
        || den.abs() < 1e-6
    {
        return None;
    }
    let tilt = [-beta[0] / b, -beta[1] / b];
    let gr = -r / g;
    let lambda = beta[4] / den;
    let coeff = -beta[3] / (BLUE - beta[3]);
    let mut obs = vec![[0.; 64]; n];
    let mut sd = [0.; 64];
    for k in 0..64 {
        let (weights, error) = pool(
            input.var[0][k],
            input.q[256 + k],
            input.q[320 + k],
            lambda,
            coeff,
        )?;
        sd[k] = error;
        for m in 0..n {
            let blue = input.y[m][k] + BLUE * input.raw[m][256 + k];
            let smooth = input.y[m][k] + lambda * input.raw[m][320 + k];
            let bg = -dot(&coords[m][k], &beta[..3]) / den;
            obs[m][k] = weights[0] * blue + weights[1] * (smooth - bg);
            if !obs[m][k].is_finite() {
                return None;
            }
        }
    }
    let x = spacing(&obs, &sd, input.stride, false, input.w)?;
    let y = spacing(&obs, &sd, input.stride, true, input.h)?;
    if x[0].len() * y[0].len() > 256 {
        return None;
    }
    Some(Grid {
        x,
        y,
        beta,
        tilt,
        gr,
        obs,
        sd,
    })
}
