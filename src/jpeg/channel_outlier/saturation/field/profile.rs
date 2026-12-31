use super::{Block, Observation, Prediction};
use crate::jpeg::{
    factor::{add, dot, Factor},
    normal::{likelihood, log_probability},
    scan::dct_basis,
};

const SHARED: usize = 7;
const MAX_PARAMS: usize = 400;
const MAX_LOCAL: usize = 64 + SHARED + 64;
const BLUE: f64 = 1.772;
type Pair = [[f64; 64]; 2];

struct Tile {
    ids: Vec<usize>,
    first: usize,
    clips: usize,
    design: Vec<f64>,
    bins: Pair,
}

impl Tile {
    fn new(
        site: &Observation,
        knots: usize,
        normal: f64,
        q: &Pair,
        penalty: &mut Vec<f64>,
        work: &mut usize,
    ) -> Option<Self> {
        let n = site.ids.len();
        let clips = site.clipped.len();
        let first = penalty.len();
        if !(1..=64).contains(&n)
            || n != site.cols.len()
            || clips > 64
            || first + clips > MAX_PARAMS
            || site
                .ids
                .iter()
                .enumerate()
                .any(|(j, &id)| id >= knots || site.ids[..j].contains(&id))
        {
            return None;
        }
        let d = n + SHARED + clips;
        *work = work.checked_sub(128 * d * d)?;
        let mut ids = site.ids.clone();
        ids.extend(knots..knots + SHARED);
        let mut used = 0u64;
        for &(p, dist) in &site.clipped {
            if p >= 64 || !dist.is_finite() || used & (1u64 << p) != 0 {
                return None;
            }
            used |= 1u64 << p;
            let scale = 0.4 + 2. * (1.5 - dist).clamp(0., 6.);
            penalty.push(scale.powi(-2));
        }
        let mut design = vec![0.; 128 * d];
        let mut bins = [[0.; 64]; 2];
        let basis = dct_basis();
        for (i, row) in design.chunks_exact_mut(d).enumerate() {
            let (c, k) = (i / 64, i % 64);
            let scale = if c == 0 { 1. } else { -1. / normal };
            for (a, v) in row[..n].iter_mut().zip(&site.cols) {
                *a = scale * v[k];
            }
            for j in 0..(2 + c) {
                row[n + 2 * c + j] = site.coords[j][k];
            }
            row[n + 5 + c] = f64::from(site.coeff[2][k]);
            let clip_weight = if c == 0 { 1. } else { -1. / BLUE };
            for (j, &(p, _)) in site.clipped.iter().enumerate() {
                row[n + SHARED + j] = clip_weight
                    * f64::from(basis[(p / 8) * 8 + k / 8])
                    * f64::from(basis[(p % 8) * 8 + k % 8]);
            }
            bins[c][k] = (f64::from(site.coeff[c][k]) / q[c][k]).round();
            if !bins[c][k].is_finite() || row.iter().any(|v| !v.is_finite()) {
                return None;
            }
        }
        Some(Self {
            ids,
            first,
            clips,
            design,
            bins,
        })
    }

    fn gather(&self, values: &[f64]) -> [f64; MAX_LOCAL] {
        let mut v = [0.; MAX_LOCAL];
        for (i, &id) in self.ids.iter().enumerate() {
            v[i] = values[id];
        }
        v[self.ids.len()..self.ids.len() + self.clips]
            .copy_from_slice(&values[self.first..self.first + self.clips]);
        v
    }
}

struct Local {
    inverse: Vec<f64>,
    cross: Vec<f64>,
    shift: Vec<f64>,
}

impl Local {
    fn reduce(
        ids: &[usize],
        h: &[f64],
        grad: &[f64],
        matrix: &mut [f64],
        rhs: &mut [f64],
    ) -> Option<Self> {
        let (n, d, g) = (rhs.len(), grad.len(), ids.len());
        let c = d - g;
        let mut inverse = vec![0.; c * c];
        let mut cross = vec![0.; c * g];
        let mut shift = vec![0.; c];
        let block = |i: usize| &h[(g + i) * d..(g + i) * d + g];
        if c != 0 {
            let mut lower = vec![0.; c * c];
            for i in 0..c {
                let start = (g + i) * d + g;
                lower[i * c..=i * c + i].copy_from_slice(&h[start..=start + i]);
            }
            inverse = Factor::new(lower, c)?.inverse();
            for i in 0..c {
                for j in 0..c {
                    let a = inverse[i.max(j) * c + i.min(j)];
                    shift[i] += a * grad[g + j];
                    add(&mut cross[i * g..(i + 1) * g], block(j), a);
                }
            }
        }
        let mut row = [0.; MAX_LOCAL];
        for (i, &a) in ids.iter().enumerate() {
            let mut v = grad[i];
            row[..=i].copy_from_slice(&h[i * d..=i * d + i]);
            for j in 0..c {
                let u = block(j)[i];
                v -= u * shift[j];
                add(&mut row[..=i], &cross[j * g..=j * g + i], -u);
            }
            rhs[a] += v;
            for (j, &b) in ids[..=i].iter().enumerate() {
                matrix[a.max(b) * n + a.min(b)] += row[j];
            }
        }
        Some(Self {
            inverse,
            cross,
            shift,
        })
    }

    fn restore(&self, tile: &Tile, delta: &mut [f64]) {
        let active = tile.gather(delta);
        let g = tile.ids.len();
        for i in 0..tile.clips {
            delta[tile.first + i] =
                self.shift[i] - dot(&self.cross[i * g..(i + 1) * g], &active[..g]);
        }
    }

    fn covariance(&self, ids: &[usize], shared: &[f64], n: usize) -> Vec<f64> {
        let (g, c) = (ids.len(), self.shift.len());
        let d = g + c;
        let mut v = vec![0.; d * d];
        for (i, &a) in ids.iter().enumerate() {
            for (j, &b) in ids.iter().enumerate() {
                v[i * d + j] = shared[a.max(b) * n + a.min(b)];
            }
        }
        for i in 0..c {
            let begin = (g + i) * d;
            for j in 0..g {
                v[begin + j] = -dot(&self.cross[i * g..(i + 1) * g], &v[j * d..j * d + g]);
            }
            for j in 0..=i {
                v[begin + g + j] = self.inverse[i * c + j]
                    - dot(&self.cross[j * g..(j + 1) * g], &v[begin..begin + g]);
            }
        }
        v
    }
}

pub(super) struct System {
    cr: Block,
    tiles: Vec<Tile>,
    shared: usize,
    penalty: Vec<f64>,
    q: Pair,
    sd: Pair,
}

struct Step {
    value: f64,
    factor: Factor,
    locals: Vec<Local>,
    delta: Vec<f64>,
}

impl System {
    fn prior(&self, theta: &[f64]) -> f64 {
        -0.5 * theta
            .iter()
            .zip(&self.penalty)
            .map(|(&x, &w)| w * x * x)
            .sum::<f64>()
    }

    fn objective(&self, theta: &[f64]) -> Option<f64> {
        let mut total = self.prior(theta);
        for tile in &self.tiles {
            let t = tile.gather(theta);
            let d = tile.ids.len() + tile.clips;
            for (i, row) in tile.design.chunks_exact(d).enumerate() {
                let (c, k) = (i / 64, i % 64);
                total +=
                    log_probability(tile.bins[c][k], self.q[c][k], dot(row, &t), self.sd[c][k]);
            }
        }
        total.is_finite().then_some(total)
    }

    fn step(&self, theta: &[f64], initial: bool) -> Option<Step> {
        let n = self.shared;
        let mut matrix = vec![0.; n * n];
        let mut rhs = vec![0.; n];
        for i in 0..n {
            matrix[i * n + i] = self.penalty[i];
            rhs[i] = -self.penalty[i] * theta[i];
        }
        let mut locals = Vec::with_capacity(self.tiles.len());
        let mut value = self.prior(theta);
        let mut h = Vec::new();
        for tile in &self.tiles {
            let t = tile.gather(theta);
            let g = tile.ids.len();
            let d = g + tile.clips;
            let mut grad = [0.; MAX_LOCAL];
            h.resize(d * d, 0.);
            h.fill(0.);
            for i in 0..tile.clips {
                let w = self.penalty[tile.first + i];
                h[(g + i) * d + g + i] = w;
                grad[g + i] = -w * t[g + i];
            }
            for (i, row) in tile.design.chunks_exact(d).enumerate() {
                let (c, k) = (i / 64, i % 64);
                let q = self.q[c][k];
                let y = tile.bins[c][k];
                let sd = self.sd[c][k];
                let (slope, curvature) = if initial {
                    let w = (q * q / 12. + sd * sd).recip();
                    (y * q * w, w)
                } else {
                    let (lp, a, b) = likelihood(y, q, dot(row, &t), sd);
                    value += lp;
                    (a, b)
                };
                if !slope.is_finite() || !curvature.is_finite() || curvature < 0. {
                    return None;
                }
                add(&mut grad[..d], row, slope);
                if curvature != 0. {
                    for (j, &a) in row.iter().enumerate() {
                        if a != 0. {
                            add(&mut h[j * d..=j * d + j], &row[..=j], curvature * a);
                        }
                    }
                }
            }
            locals.push(Local::reduce(
                &tile.ids,
                &h,
                &grad[..d],
                &mut matrix,
                &mut rhs,
            )?);
        }
        if !value.is_finite() {
            return None;
        }
        let factor = Factor::new(matrix, n)?;
        let mut delta = factor.solve(rhs)?;
        delta.resize(self.penalty.len(), 0.);
        for (tile, local) in self.tiles.iter().zip(&locals) {
            local.restore(tile, &mut delta);
        }
        delta.iter().all(|x| x.is_finite()).then_some(Step {
            value,
            factor,
            locals,
            delta,
        })
    }

    fn predict(&self, theta: &[f64], step: Step) -> Option<Vec<Prediction>> {
        let inv = step.factor.inverse();
        let mut result = Vec::with_capacity(self.tiles.len());
        for (tile, local) in self.tiles.iter().zip(step.locals) {
            let t = tile.gather(theta);
            let shift = tile.gather(&step.delta);
            let d = tile.ids.len() + tile.clips;
            let mut v = local.covariance(&tile.ids, &inv, self.shared);
            for i in 0..d {
                for x in &mut v[i * d..i * d + i] {
                    *x *= 2.;
                }
            }
            let mut out = Prediction {
                mean: [[0.; 64]; 2],
                sd: [[0.; 64]; 2],
            };
            for (i, row) in tile.design.chunks_exact(d).enumerate() {
                let (c, k) = (i / 64, i % 64);
                let mut leverage = 0.;
                for (j, &x) in row.iter().enumerate() {
                    leverage += x * dot(&row[..=j], &v[j * d..=j * d + j]);
                }
                if !leverage.is_finite() || leverage < -1e-7 {
                    return None;
                }
                let leverage = leverage.max(0.);
                let mu = dot(row, &t);
                let sd = self.sd[c][k];
                let (_, slope, curvature) = likelihood(tile.bins[c][k], self.q[c][k], mu, sd);
                let den = 1. - curvature * leverage;
                if !den.is_finite() || den < 1e-7 {
                    return None;
                }
                let mean = mu + (dot(row, &shift) - slope * leverage) / den;
                let sigma = (sd * sd + leverage / den).sqrt();
                if !mean.is_finite() || !sigma.is_finite() || sigma <= 0. {
                    return None;
                }
                out.mean[c][k] = mean;
                out.sd[c][k] = sigma;
            }
            result.push(out);
        }
        Some(result)
    }
}

pub(super) fn prepare(
    sites: &[Observation],
    knots: usize,
    q: &[Block],
    normal: f64,
) -> Option<System> {
    if !(1..=256).contains(&sites.len())
        || !(1..=MAX_PARAMS - SHARED).contains(&knots)
        || q.len() != 3
        || q.iter().flatten().any(|v| !(1.0..=255.).contains(v))
        || !(0.01..=2.).contains(&normal.abs())
    {
        return None;
    }
    let shared = knots + SHARED;
    let mut penalty = vec![1e-6; shared];
    let q0 = [q[0].map(f64::from), q[1].map(f64::from)];
    let mut tiles = Vec::with_capacity(sites.len());
    let mut work = 48_000_000usize;
    for site in sites {
        tiles.push(Tile::new(
            site,
            knots,
            normal,
            &q0,
            &mut penalty,
            &mut work,
        )?);
    }
    Some(System {
        tiles,
        shared,
        penalty,
        q: q0,
        sd: [[0.; 64]; 2],
        cr: q[2],
    })
}

impl System {
    pub(super) fn fit(&mut self, noise: f64) -> Option<Vec<Prediction>> {
        if !noise.is_finite() || noise <= 0. {
            return None;
        }
        self.sd = [[noise; 64]; 2];
        let shared = self.shared;
        let mut theta = self.step(&vec![0.; self.penalty.len()], true)?.delta;
        for c in 0..2 {
            for k in 0..64 {
                let z = theta[shared - 2 + c] * f64::from(self.cr[k]);
                let sd = (noise * noise + z * z / 12.).sqrt();
                if !sd.is_finite() || sd <= 0. {
                    return None;
                }
                self.sd[c][k] = sd;
            }
        }
        for iteration in 0..=6 {
            let step = self.step(&theta, false)?;
            if iteration == 6 {
                return self.predict(&theta, step);
            }
            let mut advanced = false;
            for rate in [1., 0.5, 0.25, 0.125, 0.0625] {
                let mut trial = theta.clone();
                add(&mut trial, &step.delta, rate);
                if self.objective(&trial)? > step.value + 1e-5 {
                    theta = trial;
                    advanced = true;
                    break;
                }
            }
            if !advanced {
                return self.predict(&theta, step);
            }
        }
        None
    }
}
