use super::super::*;
use crate::jpeg::{
    factor::{dot as inner, Factor},
    normal::log_probability,
    scan::ZIGZAG,
};

type Spectrum = [f64; 64];
const MARGIN: f64 = 0.5;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Hit {
    pub m: usize,
    pub k: usize,
    pub from: f32,
    pub to: f32,
}

fn group(interval: usize) -> usize {
    ((interval ^ (interval >> 1)) & 1) | ((interval >> 1) & 2)
}

fn mixed(k: usize) -> bool {
    k / 8 != 0 && k % 8 != 0
}

fn median(x: &mut [f64]) -> f64 {
    x.sort_unstable_by(f64::total_cmp);
    0.5 * (x[(x.len() - 1) / 2] + x[x.len() / 2])
}

struct Calibration {
    slope: f64,
    center: Spectrum,
    variance: Spectrum,
}

fn smooth(tile: &[Block], k: usize, slope: f64) -> f64 {
    f64::from(tile[0][k]) - slope * f64::from(tile[2][k])
}

impl Calibration {
    fn learn(noise: &Noise, coef: &[Block], cells: &[Site], side: usize) -> Option<Self> {
        let train: Vec<_> = cells
            .iter()
            .copied()
            .filter(|s| group(s.interval) == side)
            .collect();
        let [_, b, c] = Plane::learn(noise, coef, train.clone())?.normal;
        let blue = RGB[2][1];
        if (blue - b).abs() < 1e-6 {
            return None;
        }
        let slope = -blue * c / (blue - b);
        let mut center = [0.; 64];
        let mut variance = [0.; 64];
        let mut sample = Vec::with_capacity(train.len());
        for k in 0..64 {
            sample.clear();
            for s in &train {
                sample.push(smooth(&coef[3 * s.m..], k, slope));
            }
            if !mixed(k) {
                center[k] = median(&mut sample);
            }
            for v in &mut sample {
                *v = (*v - center[k]).abs();
            }
            let spread = 1.4826 * median(&mut sample);
            let floor = noise.freq[k][0] + slope * slope * noise.freq[k][2] + 0.1;
            variance[k] = floor.max(spread * spread);
            if !variance[k].is_finite() || variance[k] <= 0. {
                return None;
            }
        }
        Some(Self {
            slope,
            center,
            variance,
        })
    }

    fn residual(&self, tile: &[Block], axes: &[Spectrum]) -> Option<Residual> {
        let mut terms = Residual {
            error: std::array::from_fn(|k| smooth(tile, k, self.slope) - self.center[k]),
            variance: self.variance,
        };
        terms.project(axes)?;
        Some(terms)
    }
}

fn clip_axes(pixels: &[Block], noise: &Noise) -> Vec<Spectrum> {
    let d = dct_basis();
    let red = RGB[0].map(|v| v * v);
    let mut axes = Vec::new();
    for i in 0..64 {
        let r = dot(sample(pixels, i), RGB[0]);
        let sd = dot(noise.spatial[i], red).sqrt();
        if (r + 0.5).abs() > 127.5 - 1.5 * sd {
            axes.push(std::array::from_fn(|k| {
                f64::from(d[i / 8 * 8 + k / 8]) * f64::from(d[i % 8 * 8 + k % 8])
            }));
        }
    }
    axes
}

struct Residual {
    error: Spectrum,
    variance: Spectrum,
}

impl Residual {
    fn project(&mut self, axes: &[Spectrum]) -> Option<()> {
        let n = axes.len();
        if n == 0 {
            return Some(());
        }
        if n > 64 {
            return None;
        }
        let mut lower = vec![0.; n * n];
        let mut rhs = vec![0.; n];
        for (i, axis) in axes.iter().enumerate() {
            let weighted: Spectrum = std::array::from_fn(|k| axis[k] / self.variance[k]);
            rhs[i] = inner(&weighted, &self.error);
            for j in 0..=i {
                lower[i * n + j] = inner(&weighted, &axes[j]);
            }
            lower[i * n + i] += 1. / 64.;
        }
        let fit = Factor::new(lower, n)?;
        let weights = fit.solve(rhs)?;
        let inverse = fit.inverse();
        for k in 0..64 {
            let mut prediction = 0.;
            let mut leverage = 0.;
            for (i, axis) in axes.iter().enumerate() {
                let a = axis[k];
                prediction += a * weights[i];
                let row = &inverse[i * n..];
                let mut part = a * row[i];
                for j in 0..i {
                    part += 2. * axes[j][k] * row[j];
                }
                leverage += a * part;
            }
            let left = (1. - leverage / self.variance[k]).max(0.02);
            self.error[k] = (self.error[k] - prediction) / left;
            self.variance[k] /= left;
        }
        Some(())
    }

    fn gaussian(&self, k: usize, delta: f64) -> f64 {
        -delta * (self.error[k] + 0.5 * delta) / self.variance[k]
    }

    fn interval(&self, k: usize, delta: f64, y: f64, q: f64) -> f64 {
        let level = (y / q).round();
        let mu = y - self.error[k];
        let sd = (self.variance[k] - q * q / 12.).sqrt();
        log_probability(level, q, mu - delta, sd) - log_probability(level, q, mu, sd)
    }
}

fn reverse(from: f32) -> Option<(f32, usize)> {
    if !(1.0..=1023.).contains(&from.abs()) || from.fract() != 0. {
        return None;
    }
    let width = (32 - (from.abs() as u32).leading_zeros()) as usize;
    let step = (3 * (1 << (width - 1)) - 1) as f32;
    Some((from - from.signum() * step, width))
}

fn physical(r: &Repairer, hit: Hit, width: usize) -> Option<bool> {
    let g = 3 * hit.m + 2;
    let (mut p, _) = r.dc_amplitude(g);
    let mut scan = 1;
    while scan < 64 {
        let peek = (r.d.w.get(p / 8)? >> (16 - p % 8)) & 65535;
        let symbol = r.sh.ctx.acl[2][peek as usize];
        if !symbol.some() || symbol.run < 0 {
            return None;
        }
        scan += symbol.run as usize;
        p += usize::from(symbol.n) + usize::from(symbol.t);
        if *ZIGZAG.get(scan)? == hit.k {
            let pos = p.checked_sub(width)?;
            let at = r.d.start.checked_add(*r.raw_index().get(pos / 8)?)?;
            let byte = *r.data.get(at)?;
            return Some(byte != 255 && byte ^ (128 >> (pos % 8)) != 255);
        }
        scan += 1;
    }
    None
}

#[derive(Default)]
struct Leaders {
    top: f64,
    next: f64,
    pick: Option<Hit>,
}

impl Leaders {
    fn offer(&mut self, hit: Hit, active_y: bool, gain: f64) {
        if gain > self.top {
            self.next = self.top;
            self.top = gain;
            self.pick = (active_y && (hit.to - hit.from).abs() >= 4.).then_some(hit);
        } else {
            self.next = self.next.max(gain);
        }
    }

    fn finish(self) -> Option<Hit> {
        (self.top > 100f64.ln() && self.top - self.next > MARGIN).then_some(self.pick?)
    }
}

pub(super) fn nominate(r: &Repairer, noise: &Noise, coef: &[Block], cells: &[Site]) -> Option<Hit> {
    if r.ns != 3
        || r.qt.len() != 3
        || r.geo().hv != [(1, 1); 3]
        || !byte_repair::complete(r)
        || coef.len() != r.d.n.checked_mul(3)?
        || cells.iter().any(|s| s.m >= r.d.n)
    {
        return None;
    }
    let mut leaders = Leaders::default();
    for side in 0..2 {
        let fits = [
            Calibration::learn(noise, coef, cells, side ^ 1)?,
            Calibration::learn(noise, coef, cells, (side ^ 1) + 2)?,
        ];
        for s in cells.iter().filter(|s| group(s.interval) % 2 == side) {
            let tile = &coef[3 * s.m..];
            let axes = clip_axes(&r.pix[3 * s.m..], noise);
            let error = [
                fits[0].residual(tile, &axes)?,
                fits[1].residual(tile, &axes)?,
            ];
            for k in 1..64 {
                if !mixed(k) || tile[2][k] == 0. {
                    continue;
                }
                let from = tile[2][k] / r.qt[2][k];
                let (to, width) = reverse(from)?;
                let hit = Hit {
                    m: s.m,
                    k,
                    from,
                    to,
                };
                let shift = f64::from(to - from) * f64::from(r.qt[2][k]);
                let delta = [-fits[0].slope * shift, -fits[1].slope * shift];
                let mut gain = error[0]
                    .gaussian(k, delta[0])
                    .min(error[1].gaussian(k, delta[1]));
                let floor = leaders.next.max(100f64.ln() - MARGIN);
                if gain <= floor {
                    continue;
                }
                let y = f64::from(tile[0][k]);
                for i in 0..2 {
                    let z = error[i].interval(k, delta[i], y, f64::from(r.qt[0][k]));
                    if !z.is_finite() {
                        return None;
                    }
                    gain = gain.min(z);
                }
                if gain > floor && physical(r, hit, width)? {
                    leaders.offer(hit, y != 0., gain);
                }
            }
        }
    }
    leaders.finish()
}
