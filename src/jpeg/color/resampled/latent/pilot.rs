use super::{dot, mean_clip, project, response, Factor, Grid, Input, Pilot, Tile, YCC};
use crate::jpeg::normal::log_probability;

const RED_CR: f64 = 1.402;
const RESPONSE: usize = 11;
const LEVELS: usize = 32;
type Modes = [f64; 64];

struct Equations {
    lower: Vec<f64>,
    rhs: Vec<f64>,
}

impl Equations {
    fn new(n: usize, ridge: f64) -> Self {
        let mut lower = vec![0.; n * n];
        for i in 0..n {
            lower[i * n + i] = ridge;
        }
        Self {
            lower,
            rhs: vec![0.; n],
        }
    }

    fn add(&mut self, ids: &[usize], cols: &[Modes], y: &Modes) -> Option<()> {
        let n = self.rhs.len();
        if ids.len() != cols.len() {
            return None;
        }
        for (j, &a) in ids.iter().enumerate() {
            if a >= n || ids[..j].contains(&a) {
                return None;
            }
            self.rhs[a] += dot(&cols[j], y);
            for (k, &b) in ids[..=j].iter().enumerate() {
                self.lower[a.max(b) * n + a.min(b)] += dot(&cols[j], &cols[k]);
            }
        }
        Some(())
    }

    fn solve(self) -> Option<Vec<f64>> {
        let n = self.rhs.len();
        let result = Factor::new(self.lower, n)?.solve(self.rhs)?;
        (result.len() == n && result.iter().all(|v| v.is_finite())).then_some(result)
    }
}

pub(super) fn field(tile: &Tile, t: &[f64]) -> [f64; 256] {
    let mut out = [0.; 256];
    for (&j, column) in tile.ids.iter().zip(&tile.cols) {
        for (v, &x) in out.iter_mut().zip(column) {
            *v += t[j] * x;
        }
    }
    out
}

fn shape(values: &mut [f64]) -> Option<([f64; 9], f64)> {
    if values.is_empty() || values.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let var = values.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n;
    if !var.is_finite() {
        return None;
    }
    values.sort_unstable_by(f64::total_cmp);
    let knots = std::array::from_fn(|i| {
        let pos = (n - 1.) * (0.04 + i as f64 * (0.92 / 8.));
        let lo = pos.floor() as usize;
        let hi = pos.ceil() as usize;
        values[lo] + (values[hi] - values[lo]) * (pos - lo as f64)
    });
    Some((knots, (0.45 * var.sqrt()).max(1.)))
}

fn red_fit(
    input: &Input,
    tiles: &[Tile],
    t: &[f64],
    knots: &[f64; 9],
    width: f64,
) -> Option<Vec<f64>> {
    let mut equations = Equations::new(RESPONSE, 0.05);
    let ids: [usize; RESPONSE] = std::array::from_fn(|i| i);
    let mut basis = vec![[0.; 256]; RESPONSE];
    for (m, tile) in tiles.iter().enumerate() {
        if Some(m) == input.prior {
            continue;
        }
        for (p, x) in field(tile, t).into_iter().enumerate() {
            let values = response(x, knots, width).0;
            for j in 0..RESPONSE {
                basis[j][p] = values[j];
            }
        }
        let cols: Vec<_> = basis.iter().map(project).collect();
        let red = std::array::from_fn(|k| input.y[m][k] + RED_CR * input.raw[m][320 + k]);
        equations.add(&ids, &cols, &red)?;
    }
    equations.solve()
}

fn scatter(i: usize) -> f64 {
    100_f64.powf(i as f64 / (LEVELS - 1) as f64)
}

fn bracket(best: [usize; 2]) -> Option<[f64; 2]> {
    let lo = best[0].min(best[1]);
    let hi = best[0].max(best[1]);
    if lo == 0 || hi >= LEVELS - 1 || scatter(hi) > 2. * scatter(lo) {
        return None;
    }
    Some([0.85 * scatter(lo), 1.15 * scatter(hi)])
}

fn calibrate(
    input: &Input,
    tiles: &[Tile],
    t: &[f64],
    knots: &[f64; 9],
    width: f64,
    coeff: &[f64],
    load: f64,
) -> Option<[f64; 2]> {
    let mut costs = [[0.; LEVELS]; 2];
    let mut counts = [0usize; 2];
    for (m, tile) in tiles.iter().enumerate() {
        if Some(m) == input.prior {
            continue;
        }
        let side = m % 2;
        counts[side] += 1;
        let red = field(tile, t).map(|x| dot(&response(x, knots, width).0, coeff));
        let qy = input.var[m].map(|v| v / (12. * RED_CR * RED_CR) + 0.35);
        for (i, cost) in costs[side].iter_mut().enumerate() {
            let scale = scatter(i);
            let projected = project(&red.map(|x| mean_clip(x, scale).0));
            let texture = (0.5 * scale * load).powi(2);
            for k in 1..64 {
                let q = input.q[320 + k];
                let observed = (input.raw[m][320 + k] / q).round();
                let predicted = (projected[k] - input.y[m][k]) / RED_CR;
                let logp = log_probability(observed, q, predicted, (qy[k] + texture).sqrt());
                if !logp.is_finite() {
                    return None;
                }
                *cost += (-logp).min(24.);
            }
        }
    }
    if counts.contains(&0) {
        return None;
    }
    let best = costs.map(|row| {
        let mut pick = 0;
        for i in 1..LEVELS {
            if row[i] < row[pick] {
                pick = i;
            }
        }
        pick
    });
    bracket(best)
}

pub(super) fn learn(input: &Input, grid: &Grid, tiles: &[Tile]) -> Option<Pilot> {
    let n = grid.x.first()?.len().checked_mul(grid.y.first()?.len())?;
    let count = tiles.len();
    if !(1..=256).contains(&n)
        || !(3..=64).contains(&count)
        || input.prior.is_some_and(|m| m >= count)
        || input.raw.len() != count
        || input.y.len() != count
        || input.var.len() != count
        || grid.obs.len() != count
        || grid.sd.iter().any(|v| !v.is_finite() || *v <= 0.)
    {
        return None;
    }
    let mut equations = Equations::new(n, 0.002);
    for (m, tile) in tiles.iter().enumerate() {
        if Some(m) == input.prior {
            continue;
        }
        if !(1..=64).contains(&tile.ids.len()) || tile.cols.len() != tile.ids.len() {
            return None;
        }
        let cols: Vec<Modes> = tile
            .cols
            .iter()
            .map(|column| {
                let projected = project(column);
                std::array::from_fn(|k| projected[k] / grid.sd[k])
            })
            .collect();
        let slope = project(&tile.slope);
        let y = std::array::from_fn(|k| (grid.obs[m][k] - slope[k]) / grid.sd[k]);
        equations.add(&tile.ids, &cols, &y)?;
    }
    let mut t = equations.solve()?;
    let mut values = Vec::with_capacity(256 * (count - 1));
    for (m, tile) in tiles.iter().enumerate() {
        if Some(m) != input.prior {
            values.extend(field(tile, &t));
        }
    }
    let center = values.iter().sum::<f64>() / values.len() as f64;
    if !center.is_finite() {
        return None;
    }
    for x in &mut t {
        *x -= center;
    }
    for v in &mut values {
        *v -= center;
    }
    let (knots, width) = shape(&mut values)?;
    let coeff = red_fit(input, tiles, &t, &knots, width)?;
    let beta = grid.beta;
    let normal = |i: usize| beta[5] * YCC[0][i] + beta[3] * YCC[1][i] + beta[4] * YCC[2][i];
    let (g, b) = (normal(1), normal(2));
    if !g.is_finite() || !b.is_finite() || g.abs().min(b.abs()) < 0.03 {
        return None;
    }
    let load = YCC.map(|v| v[0] + grid.gr * v[1]);
    let scales = calibrate(input, tiles, &t, &knots, width, &coeff, load[2])?;
    let mut theta = t;
    theta.extend(coeff);
    theta.extend([-beta[0] / g, -beta[1] / g, -beta[2] / g, grid.gr, -b / g]);
    if theta.iter().chain(&load).any(|v| !v.is_finite()) {
        return None;
    }
    Some(Pilot {
        theta,
        center,
        knots,
        width,
        load,
        scales,
    })
}

pub(super) fn high_band(input: &Input, tiles: &[Tile], pilot: &Pilot) -> Option<f64> {
    let count = tiles.len();
    let n = pilot.theta.len().checked_sub(RESPONSE + 5)?;
    if !(1..=256).contains(&n)
        || !(3..=64).contains(&count)
        || input.stride == 0
        || input.stride != input.w.div_ceil(16)
        || input.stride.checked_mul(input.h.div_ceil(16))? != count
        || input.raw.len() != count
        || input.prior.is_some_and(|m| m >= count)
        || !pilot.center.is_finite()
        || !pilot.width.is_finite()
        || pilot.width <= 0.
        || pilot
            .theta
            .iter()
            .chain(&pilot.knots)
            .any(|v| !v.is_finite())
    {
        return None;
    }
    let (weights, shared) = pilot.theta.split_at(n);
    let (curve, green) = shared.split_at(RESPONSE);
    let (gr, gb) = (green[3], green[4]);
    let [yr, yg, yb] = YCC[2];
    let gain = yr + gr * yg;
    let scales: [f64; LEVELS] = std::array::from_fn(scatter);
    let sd = scales.map(|tau| (0.35 + (0.5 * gain * tau).powi(2)).sqrt());
    let mut scores = Vec::with_capacity(count);
    for (m, tile) in tiles.iter().enumerate() {
        if Some(m) == input.prior
            || m % input.stride >= input.w / 16
            || m / input.stride >= input.h / 16
        {
            continue;
        }
        if !(1..=64).contains(&tile.ids.len())
            || tile.ids.len() != tile.cols.len()
            || tile.ids.iter().any(|&id| id >= n)
        {
            return None;
        }
        let mut rgb = [[0.; 3]; 256];
        for (i, x) in field(tile, weights).into_iter().enumerate() {
            let r = dot(&response(x, &pilot.knots, pilot.width).0, curve);
            let b = x + tile.slope[i] + pilot.center;
            let g = dot(&tile.coords[i], &green[..3]) + gr * r + gb * b;
            if !r.is_finite() || !g.is_finite() || !b.is_finite() {
                return None;
            }
            rgb[i] = [r, g, yb * b.clamp(-128., 127.)];
        }
        let mut row = [0.; LEVELS];
        for (i, &tau) in scales.iter().enumerate() {
            let green_sd = gr.abs() * tau;
            let cr = std::array::from_fn(|p| {
                let [r, g, blue] = rgb[p];
                yr * mean_clip(r, tau).0 + yg * mean_clip(g, green_sd).0 + blue
            });
            for (k, mu) in project(&cr).into_iter().enumerate() {
                if k / 8 + k % 8 < 5 {
                    continue;
                }
                let q = input.q[320 + k];
                let bin = (input.raw[m][320 + k] / q).round();
                row[i] += log_probability(bin, q, mu, sd[i]);
            }
            if !row[i].is_finite() {
                return None;
            }
        }
        scores.push(row);
    }
    high_band_peak(&scores)
}

fn high_band_peak(scores: &[[f64; LEVELS]]) -> Option<f64> {
    if !(2..=64).contains(&scores.len()) {
        return None;
    }
    let mut totals = [0.; LEVELS];
    for row in scores {
        for (total, &v) in totals.iter_mut().zip(row) {
            *total += v;
            if !total.is_finite() {
                return None;
            }
        }
    }
    let peak = |values: &[f64; LEVELS]| {
        let mut j = 0;
        for i in 1..LEVELS {
            if values[i] > values[j] {
                j = i;
            }
        }
        j
    };
    let best = peak(&totals);
    let (mut lo, mut hi) = (best, best);
    for (i, &total) in totals.iter().enumerate() {
        if total >= totals[best] - 2. {
            lo = lo.min(i);
            hi = hi.max(i);
        }
    }
    for row in scores {
        let removed = std::array::from_fn(|i| totals[i] - row[i]);
        let j = peak(&removed);
        lo = lo.min(j);
        hi = hi.max(j);
    }
    bracket([lo, hi])?;
    Some(scatter(best))
}
