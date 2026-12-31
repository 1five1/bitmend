use super::super::*;
use super::{Row, Surface};
use crate::jpeg::{
    factor::{add, dot as inner, Factor},
    normal::{likelihood, log_probability},
};
use std::sync::OnceLock;

const MODES: usize = 64;
const CHANNELS: usize = 3 * MODES;
const TARGET: usize = 2 * MODES;

fn root(cov: &[Row]) -> Option<Vec<Row>> {
    if cov.len() != MODES {
        return None;
    }
    let mut rest = cov.to_vec();
    let mut scale = 1f64;
    for i in 0..MODES {
        if rest[i][..=i].iter().any(|v| !v.is_finite()) {
            return None;
        }
        scale = scale.max(rest[i][i]);
        for j in 0..i {
            rest[j][i] = rest[i][j];
        }
    }
    let eps = 1e-10 * scale;
    let mut cols = Vec::new();
    for _ in 0..MODES {
        let p = (0..MODES).max_by(|&i, &j| rest[i][i].total_cmp(&rest[j][j]))?;
        let pivot = rest[p][p];
        if pivot <= eps {
            break;
        }
        let v = rest[p].map(|x| x / pivot.sqrt());
        for (row, &a) in rest.iter_mut().zip(&v) {
            add(row, &v, -a);
        }
        cols.push(v);
    }
    rest.iter()
        .flatten()
        .all(|x| x.is_finite() && x.abs() <= 100. * eps)
        .then_some(cols)
}

fn inverse_rgb() -> [Triple; 3] {
    let (red, blue) = (RGB[0][2], RGB[2][1]);
    let a = -RGB[1][2] / red;
    let b = -RGB[1][1] / blue;
    let y = [a, 1., b].map(|v| v / (1. + a + b));
    let mut cb = y.map(|v| -v / blue);
    let mut cr = y.map(|v| -v / red);
    cb[2] += 1. / blue;
    cr[0] += 1. / red;
    [y, cb, cr]
}

fn noise() -> Triple {
    inverse_rgb().map(|v| 0.09 * 0.09 + (1. + dot(v, v)) / 12.)
}

fn pixels() -> &'static [Row] {
    static BASIS: OnceLock<Vec<Row>> = OnceLock::new();
    BASIS.get_or_init(|| {
        let d: Row = std::array::from_fn(|j| {
            let k = j % 8;
            if k == 0 {
                return 1. / 8f64.sqrt();
            }
            0.5 * (((2 * (j / 8) + 1) * k) as f64 * std::f64::consts::PI / 16.).cos()
        });
        (0..MODES)
            .map(|i| std::array::from_fn(|k| d[(i / 8) * 8 + k / 8] * d[(i % 8) * 8 + k % 8]))
            .collect()
    })
}

#[derive(Clone)]
struct Model {
    base: [f64; CHANNELS],
    rows: Vec<Vec<f64>>,
}

impl Model {
    fn new(s: &Surface, plane: Plane, trend: &Row) -> Option<Self> {
        let [_, b, c] = plane.normal;
        if !b.is_finite() || b.abs() < 1e-8 || !s.scatter.is_finite() || s.scatter <= 0. {
            return None;
        }
        let l = root(&s.cov)?;
        let n = l.len() + MODES;
        let mut base = [0.; CHANNELS];
        let mut rows = vec![vec![0.; n]; CHANNELS];
        for k in 0..MODES {
            let v = s.center[k] + s.gamma * s.mean[k];
            let y = s.mean[k] + s.loading * v;
            base[k] = y;
            base[MODES + k] = (trend[k] - y - c * v) / b;
            base[TARGET + k] = v;
            for j in 0..=l.len() {
                let (i, ds, dv) = if j == l.len() {
                    (j + k, 0., s.scatter)
                } else {
                    (j, l[j][k], s.gamma * l[j][k])
                };
                let dy = ds + s.loading * dv;
                rows[k][i] = dy;
                rows[MODES + k][i] = (-dy - c * dv) / b;
                rows[TARGET + k][i] = dv;
            }
        }
        if !base
            .iter()
            .chain(rows.iter().flatten())
            .all(|x| x.is_finite())
        {
            return None;
        }
        Some(Self { base, rows })
    }

    fn clip(&self, mean: &[f64]) -> Option<Self> {
        let mut result = self.clone();
        let predicted: [f64; CHANNELS] =
            std::array::from_fn(|i| self.base[i] + inner(&self.rows[i], mean));
        let inverse = inverse_rgb();
        let mut direction = vec![0.; mean.len()];
        for d in pixels() {
            let source: Triple =
                std::array::from_fn(|c| inner(d, &predicted[64 * c..64 * (c + 1)]));
            for (c, value) in rgb(source).into_iter().enumerate() {
                if !value.is_finite() {
                    return None;
                }
                let dist = 127.5 - (value + 0.5).abs();
                if dist >= 2. {
                    continue;
                }
                let change = (0.5 + 0.25 * dist).clamp(0., 1.) - 1.;
                direction.fill(0.);
                for a in 0..3 {
                    if RGB[c][a] == 0. {
                        continue;
                    }
                    for k in 0..MODES {
                        add(&mut direction, &self.rows[64 * a + k], d[k] * RGB[c][a]);
                    }
                }
                let intercept = value.clamp(-128., 127.) - value - change * inner(&direction, mean);
                for a in 0..3 {
                    for k in 0..MODES {
                        let i = 64 * a + k;
                        let v = d[k] * inverse[a][c];
                        result.base[i] += v * intercept;
                        add(&mut result.rows[i], &direction, v * change);
                    }
                }
            }
        }
        Some(result)
    }

    fn solve(&self, measurement: &[SiteTerm]) -> Option<(Factor, Vec<f64>)> {
        let n = self.rows[0].len();
        let mut gram = vec![0.; n * n];
        let mut rhs = vec![0.; n];
        for i in 0..n {
            gram[i * n + i] = 1.;
        }
        for ((row, base), term) in self.rows.iter().zip(&self.base).zip(measurement) {
            if term.weight == 0. && term.linear == 0. {
                continue;
            }
            add(&mut rhs, row, term.linear - term.weight * base);
            if term.weight == 0. {
                continue;
            }
            for (i, &x) in row.iter().enumerate() {
                if x != 0. {
                    add(&mut gram[i * n..=i * n + i], &row[..=i], term.weight * x);
                }
            }
        }
        let factor = Factor::new(gram, n)?;
        let mean = factor.solve(rhs)?;
        Some((factor, mean))
    }
}

struct SiteTerm {
    bin: f64,
    step: f64,
    noise: f64,
    weight: f64,
    linear: f64,
}

impl SiteTerm {
    fn cavity(&self, estimate: f64, spread: f64) -> Option<(f64, f64)> {
        let den = 1. - self.weight * spread;
        if !den.is_finite() || den < 1e-10 {
            return None;
        }
        let variance = spread / den;
        let center = (estimate - spread * self.linear) / den;
        (center.is_finite() && variance.is_finite()).then_some((center, variance))
    }

    fn update(&mut self, estimate: f64, spread: f64) -> Option<()> {
        let (center, variance) = self.cavity(estimate, spread)?;
        let (lp, g, h) = likelihood(self.bin, self.step, center, (variance + self.noise).sqrt());
        let local = 1. - h * variance;
        if !lp.is_finite() || !local.is_finite() || local <= 0. {
            return None;
        }
        self.weight = 0.45 * self.weight + 0.55 * h / local;
        self.linear = 0.45 * self.linear + 0.55 * (g + h * center) / local;
        (self.weight.is_finite() && self.weight >= 0. && self.linear.is_finite()).then_some(())
    }
}

fn variance(factor: &Factor, row: &[f64], scratch: &mut [f64]) -> Option<f64> {
    for (i, l) in factor.lower().chunks_exact(row.len()).enumerate() {
        scratch[i] = (row[i] - inner(&l[..i], &scratch[..i])) / l[i];
    }
    let v = inner(scratch, scratch);
    v.is_finite().then_some(v)
}

struct Posterior {
    model: Model,
    factor: Factor,
    mean: Vec<f64>,
    terms: Vec<SiteTerm>,
}

fn fit(model: Model, obs: &[Block; 3], q: &[Block], omit: Option<usize>) -> Option<Posterior> {
    if q.len() != 3 {
        return None;
    }
    let n = model.rows[0].len();
    let noise = noise();
    let mut terms = Vec::with_capacity(CHANNELS);
    for i in 0..CHANNELS {
        let (c, j) = (i / 64, i % 64);
        let step = f64::from(q[c][j]);
        if !(1.0..=255.).contains(&step) {
            return None;
        }
        let (bin, weight, linear) = if Some(i) == omit {
            (0., 0., 0.)
        } else {
            let value = f64::from(obs[c][j]);
            if !value.is_finite() {
                return None;
            }
            let w = (step * step / 12. + noise[c]).recip();
            ((value / step).round(), w, w * value)
        };
        terms.push(SiteTerm {
            bin,
            step,
            noise: noise[c],
            weight,
            linear,
        });
    }
    let mut estimate = vec![0.; n];
    let mut active = None;
    let mut scratch = vec![0.; n];
    for pass in 0..=8 {
        if pass == 2 || pass == 5 {
            active = Some(model.clip(&estimate)?);
        }
        let current = active.as_ref().unwrap_or(&model);
        let (factor, post) = current.solve(&terms)?;
        estimate = post;
        if pass == 8 {
            return Some(Posterior {
                model: active.unwrap_or(model),
                factor,
                mean: estimate,
                terms,
            });
        }
        for (i, term) in terms.iter_mut().enumerate() {
            if Some(i) == omit {
                continue;
            }
            let row = &current.rows[i];
            let spread = variance(&factor, row, &mut scratch)?;
            term.update(current.base[i] + inner(row, &estimate), spread)?;
        }
    }
    None
}

pub(super) fn prediction(
    s: &Surface,
    plane: Plane,
    trend: Row,
    obs: &[Block; 3],
    q: &[Block],
    k: usize,
) -> Option<(f64, f64, f64, f64)> {
    if k == 0 || k >= 64 {
        return None;
    }
    omit(s, plane, trend, obs, q, TARGET + k)
}

pub(super) fn omit(
    s: &Surface,
    plane: Plane,
    trend: Row,
    obs: &[Block; 3],
    q: &[Block],
    target: usize,
) -> Option<(f64, f64, f64, f64)> {
    if target >= CHANNELS || q.len() != 3 {
        return None;
    }
    let model = Model::new(s, plane, &trend)?;
    let prior = model.base[target];
    let prior_sd =
        (inner(&model.rows[target], &model.rows[target]) + noise()[target / MODES]).sqrt();
    if !prior_sd.is_finite() {
        return None;
    }
    let post = fit(model, obs, q, Some(target))?;
    let mut scratch = vec![0.; post.mean.len()];
    let x = &post.model.rows[target];
    let mu = post.model.base[target] + inner(x, &post.mean);
    let sd = (post.terms[target].noise + variance(&post.factor, x, &mut scratch)?).sqrt();
    (mu.is_finite() && sd.is_finite() && sd > 0.).then_some((mu, sd, prior, prior_sd))
}

pub(super) fn evidence(
    s: &Surface,
    plane: Plane,
    trend: Row,
    obs: &[Block; 3],
    q: &[Block],
) -> Option<f64> {
    let post = fit(Model::new(s, plane, &trend)?, obs, q, None)?;
    summarize(&post, None)
}

type Forecast = [(f64, f64); CHANNELS];

fn summarize(post: &Posterior, mut forecast: Option<&mut Forecast>) -> Option<f64> {
    let n = post.mean.len();
    let mut scratch = vec![0.; n];
    let mut total = -0.5 * inner(&post.mean, &post.mean);
    for (i, row) in post.factor.lower().chunks_exact(n).enumerate() {
        total -= row[i].ln();
    }
    for (i, term) in post.terms.iter().enumerate() {
        let row = &post.model.rows[i];
        let estimate = post.model.base[i] + inner(row, &post.mean);
        let spread = variance(&post.factor, row, &mut scratch)?;
        let (center, v) = term.cavity(estimate, spread)?;
        let sd = (v + term.noise).sqrt();
        if !sd.is_finite() || sd <= 0. {
            return None;
        }
        if let Some(out) = forecast.as_mut() {
            out[i] = (center, sd);
        }
        let lp = log_probability(term.bin, term.step, center, sd);

        let d = term.linear - term.weight * estimate;
        let log_site = -0.5 * ((term.weight * v).ln_1p() + v * d * d);
        total += lp - log_site;
    }
    total.is_finite().then_some(total)
}

pub(super) fn cavities(
    s: &Surface,
    plane: Plane,
    trend: Row,
    obs: &[Block; 3],
    q: &[Block],
) -> Option<(Forecast, f64)> {
    let post = fit(Model::new(s, plane, &trend)?, obs, q, None)?;
    let mut result = [(0., 0.); CHANNELS];
    let score = summarize(&post, Some(&mut result))?;
    Some((result, score))
}
