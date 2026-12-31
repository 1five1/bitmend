use super::{
    dot, mean_clip, project, response, transform, Factor, Grid, Input, Pilot, Stats, Tile, YCC,
};

pub(super) mod sensor_fit;
pub(super) use sensor_fit::Local;

const SHARED: usize = 16;
const MAX_PARAMS: usize = 272;
const MAX_LOCAL: usize = 96;
type Samples = [f64; 256];
type Spectrum = [f64; 384];

fn add(dst: &mut [f64], x: &[f64], w: f64) {
    for (a, b) in dst.iter_mut().zip(x) {
        *a += w * b;
    }
}

fn encode(channels: &[Samples; 3]) -> Spectrum {
    let mut output = [0.; 384];
    output[..256].copy_from_slice(&transform(&channels[0]));
    output[256..320].copy_from_slice(&project(&channels[1]));
    output[320..].copy_from_slice(&project(&channels[2]));
    output
}

fn weights(q: &Spectrum, load: &[f64; 3], tau: f64) -> Option<Spectrum> {
    let scatter = [
        (load[0] * tau).powi(2),
        (load[1] * tau).powi(2) / 4.,
        (load[2] * tau).powi(2) / 4.,
    ];
    let mut w = [0.; 384];
    for (k, &step) in q.iter().enumerate() {
        let channel = (k / 64).saturating_sub(3);
        w[k] = (step * step / 12. + 0.35 + scatter[channel]).recip();
        if !(step > 0. && w[k] > 0.) {
            return None;
        }
    }
    Some(w)
}

struct Pixel {
    bells: [f64; 11],
    green_terms: [f64; 5],
    field: [f64; 3],
    red: [f64; 3],
    green: [f64; 3],
}

fn linearize(
    tile: &Tile,
    theta: &[f64],
    pilot: &Pilot,
    tau: f64,
    green_sd: f64,
    derivatives: bool,
) -> (Spectrum, Vec<f64>) {
    let n = theta.len() - SHARED;
    let count = tile.ids.len();
    let globals = &theta[n..];
    let (gr, gb) = (globals[14], globals[15]);
    let mut texture = [0.; 256];
    for (&id, col) in tile.ids.iter().zip(&tile.cols) {
        add(&mut texture, col, theta[id]);
    }
    let mut rgb_terms = Vec::with_capacity(if derivatives { 256 } else { 0 });
    let mut values = [[0.; 256]; 3];
    for (j, &x) in texture.iter().enumerate() {
        let (bells, derivative) = response(x, &pilot.knots, pilot.width);
        let r = dot(&bells, &globals[..11]);
        let b = x + tile.slope[j] + pilot.center;
        let coord = &tile.coords[j];
        let g = dot(coord, &globals[11..14]) + gr * r + gb * b;
        let (rm, rr) = mean_clip(r, tau);
        let (gm, gg) = mean_clip(g, green_sd);
        let (bm, bb) = mean_clip(b, 0.);
        for (c, &[yr, yg, yb]) in YCC.iter().enumerate() {
            values[c][j] = yr * rm + yg * gm + yb * bm;
        }
        if !derivatives {
            continue;
        }
        let dr = dot(&derivative, &globals[..11]);
        let mut d = Pixel {
            bells,
            green_terms: [coord[0], coord[1], coord[2], r, b],
            field: [0.; 3],
            red: [0.; 3],
            green: [0.; 3],
        };
        for (c, &[yr, yg, yb]) in YCC.iter().enumerate() {
            d.green[c] = yg * gg;
            d.red[c] = yr * rr + gr * d.green[c];
            d.field[c] = dr * d.red[c] + gb * d.green[c] + yb * bb;
        }
        rgb_terms.push(d);
    }

    let prediction = encode(&values);
    if !derivatives {
        return (prediction, Vec::new());
    }
    let dim = count + SHARED;
    let mut jac = vec![0.; 384 * dim];
    for index in 0..dim {
        for (p, d) in rgb_terms.iter().enumerate() {
            let (scale, basis) = if index < count {
                (tile.cols[index][p], &d.field)
            } else if index < count + 11 {
                (d.bells[index - count], &d.red)
            } else {
                (d.green_terms[index - count - 11], &d.green)
            };
            for c in 0..3 {
                values[c][p] = scale * basis[c];
            }
        }
        for (row, v) in jac.chunks_exact_mut(dim).zip(encode(&values)) {
            row[index] = v;
        }
    }
    (prediction, jac)
}

fn accumulate(
    ids: &[usize],
    jac: &mut [f64],
    errors: &Spectrum,
    weights: &Spectrum,
    matrix: &mut [f64],
    rhs: &mut [f64],
) {
    let (size, n) = (ids.len(), rhs.len());
    let mut local = vec![0.; size * size];
    let mut grad = [0.; MAX_LOCAL];
    for (k, row) in jac.chunks_exact_mut(size).enumerate() {
        let w = weights[k];
        add(&mut grad[..size], row, w * errors[k]);
        for (i, &u) in row.iter().enumerate() {
            if u != 0. {
                add(&mut local[i * size..=i * size + i], &row[..=i], w * u);
            }
        }
        for u in row {
            *u *= w;
        }
    }
    for (i, &a) in ids.iter().enumerate() {
        rhs[a] += grad[i];
        for (j, &b) in ids[..=i].iter().enumerate() {
            matrix[a.max(b) * n + a.min(b)] += local[i * size + j];
        }
    }
}

fn regularize(theta: &[f64], init: &[f64], width: f64, matrix: &mut [f64], rhs: &mut [f64]) {
    let n = theta.len();
    let knots = n - SHARED;
    let field_weight = (width / 0.45).max(1.).powi(-2);
    for i in 0..n {
        let (w, center) = if i < knots {
            (field_weight, 0.)
        } else if i < n - 5 {
            (1.0e-4, init[i])
        } else {
            ([1., 1., 0.01, 100., 100.][i - (n - 5)], init[i])
        };
        matrix[i * n + i] += w;
        rhs[i] -= w * (theta[i] - center);
    }
}

struct Active {
    ids: Vec<usize>,
    residual: Spectrum,
    v: Vec<f64>,
}

fn forecast(
    tile: Active,
    w: &Spectrum,
    inv: &[f64],
    delta: &[f64],
    output: &mut Vec<Stats>,
) -> Option<()> {
    let (d, n) = (tile.ids.len(), delta.len());
    let mut local = vec![0.; d * d];
    let mut step = [0.; MAX_LOCAL];
    for (i, &a) in tile.ids.iter().enumerate() {
        step[i] = delta[a];
        for (j, &b) in tile.ids.iter().enumerate() {
            local[i * d + j] = inv[a.max(b) * n + a.min(b)];
        }
    }
    let mut tmp = [0.; MAX_LOCAL];
    for s in 0..4 {
        let v = &tile.v[s * 64 * d..(s + 1) * 64 * d];
        let mut stats = Stats {
            gradient: [0.; 64],
            precision: vec![[0.; 64]; 64],
        };
        for (k, row) in v.chunks_exact(d).enumerate() {
            let pos = s * 64 + k;
            let value = w[pos] * tile.residual[pos] - dot(row, &step[..d]);
            if !value.is_finite() {
                return None;
            }
            stats.gradient[k] = value;
            tmp[..d].fill(0.);
            for (&u, column) in row.iter().zip(local.chunks_exact(d)) {
                add(&mut tmp[..d], column, u);
            }
            for (j, other) in v.chunks_exact(d).take(k + 1).enumerate() {
                let x = if j == k { w[pos] } else { 0. };
                let z = x - dot(&tmp[..d], other);
                if !z.is_finite() || (k == j && z <= 0.) {
                    return None;
                }
                stats.precision[k][j] = z;
                stats.precision[j][k] = z;
            }
        }
        output.push(stats);
    }
    Some(())
}

struct Step {
    w: Spectrum,
    active: Vec<Active>,
    factor: Factor,
    delta: Vec<f64>,
}

fn step(
    input: &Input,
    grid: &Grid,
    tiles: &[Tile],
    pilot: &Pilot,
    tau: f64,
    theta: &[f64],
    luma_only: bool,
) -> Option<Step> {
    let n = pilot.theta.len();
    if !(SHARED + 1..=MAX_PARAMS).contains(&n)
        || !(1..=64).contains(&tiles.len())
        || input.raw.len() != tiles.len()
        || input.prior.is_some_and(|m| m >= tiles.len())
        || theta.len() != n
        || !(tau > 0. && tau.is_finite())
        || !(pilot.width > 0. && pilot.width.is_finite())
    {
        return None;
    }
    let knots = n - SHARED;
    for tile in tiles {
        if tile.cols.len() != tile.ids.len()
            || tile.ids.is_empty()
            || tile.ids.len() > MAX_LOCAL - SHARED
            || tile
                .ids
                .iter()
                .enumerate()
                .any(|(i, &id)| id >= knots || tile.ids[..i].contains(&id))
        {
            return None;
        }
    }
    let w = weights(&input.q, &pilot.load, tau)?;
    let green_sd = grid.gr.abs() * tau;

    let mut mat = vec![0.; n * n];
    let mut rhs = vec![0.; n];
    let mut active = Vec::with_capacity(tiles.len());
    for (m, tile) in tiles.iter().enumerate() {
        if Some(m) == input.prior {
            continue;
        }
        let (mu, mut jac) = linearize(tile, theta, pilot, tau, green_sd, true);
        let e: Spectrum = std::array::from_fn(|i| input.raw[m][i] - mu[i]);
        let mut ids = tile.ids.clone();
        ids.extend(knots..n);
        accumulate(&ids, &mut jac, &e, &w, &mut mat, &mut rhs);
        if luma_only {
            jac.truncate(256 * ids.len());
        }
        active.push(Active {
            ids,
            residual: e,
            v: jac,
        });
    }
    regularize(theta, &pilot.theta, pilot.width, &mut mat, &mut rhs);
    let factor = Factor::new(mat, n)?;
    let delta = factor.solve(rhs)?;
    Some(Step {
        w,
        active,
        factor,
        delta,
    })
}

pub(super) fn compute(
    input: &Input,
    grid: &Grid,
    tiles: &[Tile],
    pilot: &Pilot,
    tau: f64,
    theta: &mut [f64],
) -> Option<Vec<Stats>> {
    let Step {
        w,
        active,
        factor,
        delta,
    } = step(input, grid, tiles, pilot, tau, theta, true)?;
    let inv = factor.inverse();
    let mut output = Vec::with_capacity(4 * tiles.len());
    let mut active = active.into_iter();
    for m in 0..tiles.len() {
        if Some(m) == input.prior {
            output.extend((0..4).map(|_| Stats {
                gradient: [0.; 64],
                precision: vec![[0.; 64]; 64],
            }));
        } else {
            forecast(active.next()?, &w, &inv, &delta, &mut output)?;
        }
    }
    add(theta, &delta, 1.);
    Some(output)
}

pub(super) struct Evidence {
    pub weights: [f64; 384],
    pub local: Option<Local>,
    pub gradient: Vec<f64>,
    pub basis: Vec<f64>,
    pub n: usize,
}

fn inverse_transpose(factor: &Factor, n: usize) -> Option<Vec<f64>> {
    let lower = factor.lower();
    if !(1..=MAX_PARAMS).contains(&n) || lower.len() != n * n {
        return None;
    }
    let mut u = vec![0.; n * n];
    for i in (0..n).rev() {
        let (prefix, done) = u.split_at_mut((i + 1) * n);
        let row = &mut prefix[i * n..];
        row[i] = 1.;
        for (j, later) in done.chunks_exact(n).enumerate() {
            let k = i + 1 + j;
            let scale = lower[k * n + i];
            if scale != 0. {
                add(&mut row[k..], &later[k..], -scale);
            }
        }
        for x in &mut row[i..] {
            *x /= lower[i * n + i];
        }
    }
    u.iter().all(|v| v.is_finite()).then_some(u)
}

fn project_rows(
    tile: &Active,
    bands: std::ops::Range<usize>,
    weights: &Spectrum,
    u: &[f64],
    delta: &[f64],
    gradient: &mut [f64],
    basis: &mut [f64],
) -> Option<()> {
    let (n, d) = (delta.len(), tile.ids.len());
    if !(1..=MAX_LOCAL).contains(&d)
        || tile.v.len() != 384 * d
        || gradient.len() != 384
        || basis.len() != 384 * n
    {
        return None;
    }
    let mut local = [0.; MAX_LOCAL];
    for (j, &a) in tile.ids.iter().enumerate() {
        local[j] = delta[a];
    }
    for i in bands {
        let v = &tile.v[i * d..(i + 1) * d];
        let row = &mut basis[i * n..(i + 1) * n];
        let g = weights[i] * tile.residual[i] - dot(v, &local[..d]);
        if !g.is_finite() {
            return None;
        }
        gradient[i] = g;
        for (&a, &x) in tile.ids.iter().zip(v) {
            if x != 0. {
                add(&mut row[a..], &u[a * n + a..(a + 1) * n], x);
            }
        }
        if !(dot(row, row) < weights[i]) {
            return None;
        }
    }
    Some(())
}

pub(super) fn evidence(
    input: &Input,
    grid: &Grid,
    tiles: &[Tile],
    pilot: &Pilot,
    tau: f64,
    theta: &mut [f64],
    possible: impl FnOnce(&Evidence) -> bool,
) -> Option<Evidence> {
    let Step {
        w,
        active,
        factor,
        delta,
    } = step(input, grid, tiles, pilot, tau, theta, false)?;
    let n = delta.len();
    let u = inverse_transpose(&factor, n)?;
    let mut result = Evidence {
        weights: w,
        local: None,
        gradient: vec![0.; 384 * tiles.len()],
        basis: vec![0.; 384 * tiles.len() * n],
        n,
    };
    let band = if input.prior.is_none() {
        320..321
    } else {
        0..256
    };
    let project = |result: &mut Evidence, range: std::ops::Range<usize>| -> Option<()> {
        if range.is_empty() {
            return Some(());
        }
        let mut rows = active.iter();
        for (m, (g, b)) in result
            .gradient
            .chunks_exact_mut(384)
            .zip(result.basis.chunks_exact_mut(384 * n))
            .enumerate()
        {
            if Some(m) != input.prior {
                project_rows(rows.next()?, range.clone(), &w, &u, &delta, g, b)?;
            }
        }
        Some(())
    };
    project(&mut result, band.clone())?;
    if !possible(&result) {
        return None;
    }
    project(&mut result, 0..band.start)?;
    project(&mut result, band.end..384)?;
    if let Some(m) = input.prior {
        let (mu, _) = linearize(&tiles[m], theta, pilot, tau, grid.gr.abs() * tau, false);
        for k in 0..384 {
            let g = w[k] * (input.raw[m][k] - mu[k]);
            if !g.is_finite() {
                return None;
            }
            result.gradient[384 * m + k] = g;
        }
    }
    add(theta, &delta, 1.);
    Some(result)
}

#[derive(Default)]
struct Nomination {
    best: f64,
    runner: f64,
    pick: Option<(usize, usize, f64)>,
}

impl Nomination {
    fn cutoff(&self) -> f64 {
        self.runner.max(100f64.ln() - 1.)
    }

    fn offer(&mut self, m: usize, j: usize, new: f64, gain: f64) {
        if gain > self.best {
            self.runner = self.best;
            self.best = gain;
            self.pick = Some((m, j, new));
        } else {
            self.runner = self.runner.max(gain);
        }
    }

    fn finish(self) -> Option<(usize, usize, f64)> {
        let (m, j, new) = self.pick?;
        let k = j % 64;
        (k / 8 < 4 && k % 8 < 4 && self.best > 100f64.ln() && self.best - self.runner > 1.)
            .then_some((m, j, new))
    }
}

pub(super) fn low_y(input: &Input, m: usize) -> impl Iterator<Item = (usize, f64, f64)> + '_ {
    let complete = Some(m) != input.prior
        && m % input.stride < input.w / 16
        && m / input.stride < input.h / 16;
    input.raw[m][..256]
        .iter()
        .enumerate()
        .filter_map(move |(j, &y)| {
            if !complete || j % 64 == 0 {
                return None;
            }
            let old = (y / input.q[j]).round();
            if !(2.0..=1023.).contains(&old.abs()) {
                return None;
            }
            let new = old.signum() * f64::from((old.abs() as u16) ^ 1);
            Some((j, old, new))
        })
}

fn leverage(factor: &Factor, ids: &[usize], row: &[f64], scratch: &mut [f64]) -> f64 {
    scratch.fill(0.);
    for (&id, &v) in ids.iter().zip(row) {
        scratch[id] = v;
    }
    for (i, line) in factor.lower().chunks_exact(scratch.len()).enumerate() {
        scratch[i] = (scratch[i] - dot(&line[..i], &scratch[..i])) / line[i];
    }
    dot(scratch, scratch)
}

pub(super) fn nominate(
    input: &Input,
    grid: &Grid,
    tiles: &[Tile],
    pilot: &Pilot,
) -> Option<(usize, usize, f64)> {
    use crate::jpeg::normal::log_probability;
    if input.stride == 0
        || input.stride != input.w.div_ceil(16)
        || input.stride.checked_mul(input.h.div_ceil(16))? != input.raw.len()
        || !(0..input.raw.len()).any(|m| low_y(input, m).next().is_some())
    {
        return None;
    }
    let Step {
        w,
        active,
        factor,
        delta,
    } = step(
        input,
        grid,
        tiles,
        pilot,
        pilot.scales[1],
        &pilot.theta,
        true,
    )?;
    let mut active = active.into_iter();
    let mut scratch = vec![0.; delta.len()];
    let mut local = [0.; MAX_LOCAL];
    let mut scores = Nomination::default();
    for m in 0..input.raw.len() {
        if Some(m) == input.prior {
            continue;
        }
        let tile = active.next()?;
        let d = tile.ids.len();
        for (i, &a) in tile.ids.iter().enumerate() {
            local[i] = delta[a];
        }
        for (j, old, new) in low_y(input, m) {
            let q = input.q[j];
            let shift = q * (new - old);
            let row = &tile.v[j * d..(j + 1) * d];
            let gradient = w[j] * tile.residual[j] - dot(row, &local[..d]);
            let cutoff = scores.cutoff();
            if -shift * gradient <= cutoff {
                continue;
            }
            let precision = w[j] - leverage(&factor, &tile.ids, row, &mut scratch);
            if !precision.is_finite() || precision <= 0. {
                return None;
            }
            let quadratic = -shift * (gradient + 0.5 * shift * precision);
            if quadratic <= cutoff {
                continue;
            }
            let mean = input.raw[m][j] - gradient / precision;
            let sd = (precision.recip() - q * q / 12.).sqrt();
            let bins = log_probability(new, q, mean, sd) - log_probability(old, q, mean, sd);
            if !quadratic.is_finite() || !bins.is_finite() {
                return None;
            }
            scores.offer(m, j, new, quadratic.min(bins));
        }
    }
    scores.finish()
}
