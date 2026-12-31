use super::super::fit::Evidence;
use super::sensor::{compressed, JOINT};
use crate::jpeg::{
    byte_repair,
    color::resampled::coupled::Restart,
    factor::{add, dot, Factor},
    motifs,
    normal::log_probability,
    scan::Block,
    Repairer,
};

const SLOTS: usize = 6;
const MODES: usize = 64 * SLOTS;
const MAX_JOINT: usize = 64;

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Reading {
    pub flip: (usize, u8),
    pub g: usize,
    pub k: usize,
    pub old: i64,
    pub new: i64,
    pub count: usize,
    pub gain: f64,
}

#[derive(Debug, Default)]
pub(super) struct Rank {
    pub best: Reading,
    pub runner: f64,
}

impl Rank {
    fn record(&mut self, reading: Reading) {
        if reading.gain > self.best.gain {
            self.runner = self.best.gain;
            self.best = reading;
        } else {
            self.runner = self.runner.max(reading.gain);
        }
    }
}

pub(super) struct Change {
    pub(super) t: usize,
    pub(super) old: f64,
    pub(super) new: f64,
    pub(super) q: f64,
}

impl Change {
    fn row<'a>(&self, model: &'a Evidence) -> &'a [f64] {
        &model.basis[self.t * model.n..(self.t + 1) * model.n]
    }

    fn delta(&self) -> f64 {
        (self.new - self.old) * self.q
    }

    fn bin(&self, shift: f64, variance: f64) -> Option<f64> {
        let mean = self.old * self.q - shift;
        let sd = (variance - self.q * self.q / 12.).sqrt();
        if !mean.is_finite() || !sd.is_finite() || sd <= 0. {
            return None;
        }
        let gain = log_probability(self.new, self.q, mean, sd)
            - log_probability(self.old, self.q, mean, sd);
        gain.is_finite().then_some(gain)
    }
}

fn changes(
    first: usize,
    original: &[Block],
    decoded: &[Block],
    qt: &[Block],
    omit: Option<usize>,
    out: &mut Vec<Change>,
) -> Reading {
    out.clear();
    let mut reading = Reading::default();
    for (i, (a, b)) in original.iter().zip(decoded).enumerate() {
        if a == b {
            continue;
        }
        let g = first + i;
        for k in 0..64 {
            if a[k] == b[k] {
                continue;
            }
            if reading.count == 0 {
                reading.g = g;
                reading.k = k;
                reading.old = a[k] as i64;
                reading.new = b[k] as i64;
            }
            reading.count += 1;
            if omit != Some(g / SLOTS) {
                out.push(Change {
                    t: g * 64 + k,
                    old: f64::from(a[k]),
                    new: f64::from(b[k]),
                    q: f64::from(qt[(g % SLOTS).saturating_sub(3)][k]),
                });
            }
        }
    }
    reading
}

fn diagonal(model: &Evidence, c: &Change) -> f64 {
    match &model.local {
        Some(local) => local.diagonals[c.t],
        None => model.weights[c.t % MODES],
    }
}

fn cross(model: &Evidence, c: &Change, other: &Change) -> f64 {
    let Some(local) = &model.local else {
        return 0.;
    };
    let m = c.t / MODES;
    if other.t / MODES != m {
        return 0.;
    }
    match (compressed(c.t % MODES), compressed(other.t % MODES)) {
        (Some(i), Some(j)) => local.blocks[m][i * JOINT + j],
        _ => 0.,
    }
}

fn precision(model: &Evidence, c: &Change) -> f64 {
    let row = c.row(model);
    diagonal(model, c) - dot(row, row)
}

pub(super) fn gaussian(model: &Evidence, edits: &[Change], scratch: &mut [f64]) -> Option<f64> {
    let gain = if let [c] = edits {
        let d = c.delta();
        -d * (model.gradient[c.t] + 0.5 * d * precision(model, c))
    } else {
        let z = &mut scratch[..model.n];
        z.fill(0.);
        let mut gain = 0.;
        for c in edits {
            let d = c.delta();
            gain -= d * (model.gradient[c.t] + 0.5 * d * diagonal(model, c));
            add(z, c.row(model), d);
        }
        if model.local.is_some() {
            let mut previous = None;
            for tile in edits.chunk_by(|a, b| a.t / MODES == b.t / MODES) {
                let m = tile[0].t / MODES;
                if previous.replace(m).is_some_and(|last| last >= m) {
                    return None;
                }
                for (i, c) in tile.iter().enumerate().skip(1) {
                    let d = c.delta();
                    for other in &tile[..i] {
                        gain -= d * cross(model, c, other) * other.delta();
                    }
                }
            }
        }
        gain + 0.5 * dot(z, z)
    };
    gain.is_finite().then_some(gain)
}

pub(super) fn bins(model: &Evidence, edits: &[Change]) -> Option<f64> {
    if let [c] = edits {
        let variance = precision(model, c).recip();
        return c.bin(variance * model.gradient[c.t], variance);
    }
    let m = edits.len();
    let mut lower = vec![0.; m * m];
    for (i, c) in edits.iter().enumerate() {
        for (j, other) in edits[..i].iter().enumerate() {
            lower[i * m + j] = cross(model, c, other) - dot(c.row(model), other.row(model));
        }
        lower[i * m + i] = precision(model, c);
    }
    let factor = Factor::new(lower, m)?;
    let shift = factor.solve(edits.iter().map(|c| model.gradient[c.t]).collect())?;
    let covariance = factor.inverse();
    let mut gain = 0.;
    for (i, c) in edits.iter().enumerate() {
        gain += c.bin(shift[i], covariance[i * m + i])?;
    }
    gain.is_finite().then_some(gain)
}

fn score(
    stats: &[Evidence],
    edits: &[Change],
    count: usize,
    runner: f64,
    scratch: &mut [f64],
    budget: &mut usize,
) -> Option<f64> {
    if edits.is_empty() {
        return Some(0.);
    }
    let m = edits.len();
    let mut pairs = 0usize;
    if m > 1 && stats.iter().any(|s| s.local.is_some()) {
        for tile in edits.chunk_by(|a, b| a.t / MODES == b.t / MODES) {
            pairs = pairs.checked_add(tile.len().checked_mul(tile.len() - 1)? / 2)?;
        }
    }
    let mut gain = f64::INFINITY;
    for model in stats {
        *budget = budget.checked_sub((m + 1) * model.n)?;
        if model.local.is_some() {
            *budget = budget.checked_sub(pairs)?;
        }
        gain = gain.min(gaussian(model, edits, scratch)?);
        if gain <= runner {
            return Some(gain);
        }
    }
    if count > MAX_JOINT {
        return Some(gain);
    }
    for model in stats {
        *budget = budget.checked_sub(m * m * (model.n + m))?;
        if model.local.is_some() {
            *budget = budget.checked_sub(pairs)?;
        }
        gain = gain.min(bins(model, edits)?);
        if gain <= runner {
            break;
        }
    }
    Some(gain)
}

pub(super) fn rank(
    r: &Repairer,
    blocks: &[Block],
    stats: &[Evidence],
    omit: Option<usize>,
    tries: &mut i64,
) -> Option<Rank> {
    if !byte_repair::complete(r)
        || r.ns != SLOTS
        || r.geo().hv != [(2, 2), (1, 1), (1, 1)]
        || !(1..=64).contains(&r.d.n)
        || blocks.len() != SLOTS * r.d.n
        || r.qt.len() != 3
        || omit.is_some_and(|m| m >= r.d.n)
    {
        return None;
    }
    let rows = MODES * r.d.n;
    let width = stats.iter().map(|s| s.n).max()?;
    if width > 512
        || stats.iter().any(|s| {
            s.n == 0
                || s.gradient.len() != rows
                || s.basis.len() != rows * s.n
                || s.local.as_ref().is_some_and(|w| {
                    w.diagonals.len() != rows
                        || w.blocks.len() != r.d.n
                        || w.blocks.iter().any(|b| b.len() != JOINT * JOINT)
                })
        })
    {
        return None;
    }
    let runs = motifs::restart_runs(r)?;
    let bits = (r.data.len() - r.d.start - 2 * runs.len()).checked_mul(8)?;
    if bits > 32_768 || tries.checked_add(bits as i64)? > r.max_tries {
        return None;
    }
    let mut result = Rank::default();
    let mut scratch = vec![0.; width];
    let mut edits = Vec::new();
    let mut at = r.d.start;
    let mut budget = 512usize << 20;
    for (index, raw) in runs.iter().enumerate() {
        let iv = r.d.iv.get(index)?;
        let first = usize::try_from(iv.m0).ok()? * SLOTS;
        let count = usize::try_from(iv.m1 - iv.m0).ok()?;
        let original = blocks.get(first..first + count * SLOTS)?;
        if count == 0 || raw.is_empty() {
            return None;
        }
        budget = budget.checked_sub(8 * raw.len() * (64 * original.len() + raw.len()))?;
        let mut restart = Restart::new(r, index, raw, original);
        let mut decoded = vec![[0.; 64]; original.len()];
        for i in 0..raw.len() {
            let u = usize::try_from(r.d.u_of(at + i) - iv.ub).ok();
            for bit in 0..8 {
                *tries += 1;
                if !restart.trial(r, i, bit, u, count, &mut decoded)? {
                    continue;
                }
                let mut reading = changes(first, original, &decoded, &r.qt, omit, &mut edits);
                reading.flip = (at + i, bit);
                reading.gain = score(
                    stats,
                    &edits,
                    reading.count,
                    result.runner,
                    &mut scratch,
                    &mut budget,
                )?;
                result.record(reading);
            }
        }
        at += raw.len() + 2;
    }
    (result.best.count <= MAX_JOINT && result.best.gain > result.runner).then_some(result)
}
