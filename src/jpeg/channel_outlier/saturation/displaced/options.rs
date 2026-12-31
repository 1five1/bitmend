use super::super::*;
use super::screen;
use crate::jpeg::{noisy_restart, normal::log_probability};

const MODES: usize = 3 * 64;
const MODELS: usize = 4;
type Forecast = [(f64, f64); MODES];

fn mass(model: &Forecast, qt: &[Block], tile: &[Block], j: usize) -> Option<f64> {
    let (c, k) = (j / 64, j % 64);
    let (mu, sd) = model[j];
    let value = log_probability(f64::from(tile[c][k]), f64::from(qt[c][k]), mu, sd);
    value.is_finite().then_some(value)
}

struct Scores<'a> {
    stats: &'a [Forecast],
    qt: &'a [Block],
    old: [[f64; MODES]; MODELS],
}

impl<'a> Scores<'a> {
    fn new(stats: &'a [Forecast], qt: &'a [Block], tile: &[Block]) -> Option<Self> {
        if stats.len() != MODELS || qt.len() != 3 || tile.len() != 3 {
            return None;
        }
        let mut old = [[0.; MODES]; MODELS];
        for (model, bins) in stats.iter().zip(&mut old) {
            for (j, lp) in bins.iter_mut().enumerate() {
                *lp = mass(model, qt, tile, j)?;
            }
        }
        Some(Self { stats, qt, old })
    }

    fn gain(
        &self,
        tile: &[Block],
        changed: &[usize],
        cutoff: Option<f64>,
        work: &mut usize,
    ) -> Option<f64> {
        let mut best_bound = f64::INFINITY;
        for (model, old) in self.stats.iter().zip(&self.old) {
            *work = work.checked_sub(changed.len())?;
            let mut gain = 0.;
            for &j in changed {
                gain += mass(model, self.qt, tile, j)? - old[j];
            }
            if !gain.is_finite() {
                return None;
            }
            best_bound = best_bound.min(gain);
            if cutoff.is_some_and(|v| best_bound <= v) {
                break;
            }
        }
        Some(best_bound)
    }
}

fn amplitude(r: &Repairer, g: usize, (at, bit): Flip) -> Option<bool> {
    let mask = 128u8.checked_shr(u32::from(bit))?;
    let byte = *r.data.get(at)?;
    if byte == 255 || byte ^ mask == 255 || containing_block(r, at, bit) != Some(g) {
        return Some(false);
    }
    let p = usize::try_from(r.d.u_of(at)).ok()? * 8 + usize::from(bit);
    Some(
        p >= r.dc_amplitude(g).0
            && p < usize::try_from(r.ac_block_stop(g)).ok()?
            && bit_consensus::amplitudes(r, at)? & mask != 0,
    )
}

pub(super) struct Ranking {
    pub bit: Flip,
    pub gain: f64,
    pub rival: f64,
    pub contenders: Vec<[Block; 3]>,
}

pub(super) fn rank(
    r: &Repairer,
    blocks: &[Block],
    m: usize,
    hit: screen::Hit,
    stats: &[Forecast],
    tries: &mut i64,
) -> Option<Ranking> {
    if r.ns != 3
        || r.geo().hv != [(1, 1); 3]
        || !byte_repair::complete(r)
        || blocks.len() != 3 * r.d.n
        || m >= r.d.n
        || m != hit.m
        || !(1..64).contains(&hit.k)
        || !(hit.from * hit.to < 0.)
        || blocks[3 * m + 2][hit.k] != hit.from
    {
        return None;
    }
    let index = r.d.interval_of_mcu(i64::try_from(m).ok()?);
    let iv = r.d.iv.get(index)?;
    let (lo, hi) = (usize::try_from(iv.m0).ok()?, usize::try_from(iv.m1).ok()?);
    if hi > r.d.n || !(lo..hi).contains(&m) {
        return None;
    }
    let runs = motifs::restart_runs(r)?;
    let raw = *runs.get(index)?;
    let start = r.d.start + runs[..index].iter().map(|s| s.len() + 2).sum::<usize>();
    let original = &blocks[3 * lo..3 * hi];
    let local = 3 * (m - lo);
    let old = &original[local..local + 3];
    let scores = Scores::new(stats, &r.qt, old)?;
    let mut contenders = Vec::new();
    let mut chosen = None;
    let mut rival = 0f64;
    let mut changed = Vec::with_capacity(MODES);
    let mut work = 1usize << 20;
    noisy_restart::candidates(r, hi - lo, start, raw, tries, true, |bit, trial| {
        let tile = &trial[local..local + 3];
        changed.clear();
        for c in 0..3 {
            if old[c] != tile[c] {
                for k in 0..64 {
                    if old[c][k] != tile[c][k] {
                        changed.push(c * 64 + k);
                    }
                }
            }
        }
        if changed.is_empty() {
            return Some(());
        }
        let accept = chosen.is_none()
            && changed.as_slice() == [128 + hit.k]
            && tile[2][hit.k] == hit.to
            && original[..local] == trial[..local]
            && original[local + 3..] == trial[local + 3..]
            && amplitude(r, 3 * m + 2, bit)?;
        let threshold = 100f64.ln();
        let gain = scores.gain(
            tile,
            &changed,
            (!accept).then_some(rival.min(threshold)),
            &mut work,
        )?;
        if accept {
            chosen = Some((bit, gain));
        } else {
            if gain > threshold {
                if contenders.len() >= 6 {
                    return None;
                }
                contenders.push([tile[0], tile[1], tile[2]]);
            }
            rival = rival.max(gain);
        }
        Some(())
    })?;
    let (bit, score) = chosen?;
    Some(Ranking {
        bit,
        gain: score,
        rival,
        contenders,
    })
}
