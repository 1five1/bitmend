use super::super::*;
use crate::jpeg::noisy_restart;

#[derive(Clone, Copy, Debug)]
pub(super) struct Choice {
    pub(super) bit: Flip,
    pub(super) cr: Block,
    pub(super) eligible: bool,
}

fn red_scale(noise: &Noise) -> Option<BlockScale> {
    let red = RGB[0].map(|v| v * v);
    let scale = noise.spatial.map(|v| dot(v, red).sqrt().recip());
    scale
        .iter()
        .all(|v| v.is_finite() && *v > 0.)
        .then_some(scale)
}

type BlockScale = [f64; 64];

fn excursion(tile: &[Block], scale: &BlockScale) -> Option<f64> {
    let mut peak = 0f64;
    for (i, &s) in scale.iter().enumerate() {
        let red = dot(sample(tile, i), RGB[0]);
        if !red.is_finite() {
            return None;
        }
        peak = peak.max(outside(red) * s);
    }
    Some(peak)
}

pub(super) fn locate(r: &Repairer, noise: &Noise, cells: &[Site]) -> Option<Site> {
    let scale = red_scale(noise)?;
    let (mut top, mut next) = (0., 0f64);
    let mut site = None;
    for &s in cells {
        let start = s.m.checked_mul(3)?;
        let tile = r.pix.get(start..start.checked_add(3)?)?;
        let cost = excursion(tile, &scale)?;
        if cost > top {
            next = top;
            top = cost;
            site = Some(s);
        } else {
            next = next.max(cost);
        }
    }
    (top > 6. && top > 2. * next).then_some(site?)
}

const LIMIT: usize = 12;
const WINDOW: f64 = 6.;

#[derive(Clone, Copy)]
struct Reading {
    joint: f64,
    choice: Option<Choice>,
}

#[derive(Default)]
struct Ranking {
    entries: Vec<Reading>,
}

impl Ranking {
    fn add(&mut self, joint: f64, choice: Option<Choice>) {
        let at = self.entries.partition_point(|v| v.joint <= joint);
        if at > LIMIT {
            return;
        }
        self.entries.truncate(LIMIT);
        self.entries.insert(at, Reading { joint, choice });
    }

    fn union(ranks: [Self; 2]) -> Option<Vec<Choice>> {
        let mut out: Vec<Choice> = Vec::with_capacity(LIMIT);
        for rank in ranks {
            let best = rank.entries.first()?.joint;
            for entry in rank.entries {
                if entry.joint - best > WINDOW {
                    break;
                }
                let candidate = entry.choice?;
                if let Err(at) = out.binary_search_by_key(&candidate.bit, |v| v.bit) {
                    if out.len() == LIMIT {
                        return None;
                    }
                    out.insert(at, candidate);
                }
            }
        }
        Some(out)
    }
}

fn finite(cost: Cost) -> bool {
    cost.joint.is_finite() && cost.peak.is_finite() && cost.overflow.is_finite()
}

fn isolated(original: &[Block], trial: &[Block], g: usize) -> bool {
    original.len() == trial.len()
        && g < trial.len()
        && original[..g] == trial[..g]
        && original[g + 1..] == trial[g + 1..]
        && original[g][0] == trial[g][0]
        && original[g] != trial[g]
}

fn reading(bit: Flip, old: &Block, cr: Block, before: [Cost; 2], costs: [Cost; 2]) -> Choice {
    let eligible = (1..64).filter(|&k| old[k] != cr[k]).take(4).count() == 4
        && costs
            .iter()
            .zip(before)
            .all(|(cost, base)| cost.peak < 4. && cost.joint <= 0.5 * base.joint);
    Choice { bit, cr, eligible }
}

fn is_code(r: &Repairer, g: usize, (at, bit): Flip) -> Option<bool> {
    let mask = 128u8.checked_shr(u32::from(bit))?;
    let old = *r.data.get(at)?;
    if old == 255 || old ^ mask == 255 || containing_block(r, at, bit) != Some(g) {
        return None;
    }
    let pos = usize::try_from(r.d.u_of(at)).ok()? * 8 + usize::from(bit);
    if pos < r.dc_amplitude(g).0 || pos >= usize::try_from(r.ac_block_stop(g)).ok()? {
        return None;
    }
    Some(bit_consensus::amplitudes(r, at)? & mask == 0)
}

pub(super) fn choices(
    r: &Repairer,
    s: Site,
    noise: &Noise,
    models: &[Model; 2],
    blocks: &[Block],
    tries: &mut i64,
) -> Option<Vec<Choice>> {
    let iv = r.d.iv.get(s.interval)?;
    let (lo, hi) = (usize::try_from(iv.m0).ok()?, usize::try_from(iv.m1).ok()?);
    if r.ns != 3 || hi > r.d.n || !(lo..hi).contains(&s.m) || blocks.len() != 3 * r.d.n {
        return None;
    }
    let runs = motifs::restart_runs(r)?;
    let raw = *runs.get(s.interval)?;
    let start = r.d.start
        + runs[..s.interval]
            .iter()
            .map(|v| v.len() + 2)
            .sum::<usize>();
    let original = &blocks[3 * lo..3 * hi];
    let local = 3 * (s.m - lo);
    let first = 3 * s.m;
    let tile = &r.pix[first..first + 3];
    if excursion(tile, &red_scale(noise)?)? <= 6. {
        return None;
    }
    let baseline = models.each_ref().map(|fit| fit.score(s, tile));
    if !baseline.iter().copied().all(finite) {
        return None;
    }
    let mut ranks = [Ranking::default(), Ranking::default()];

    noisy_restart::candidates(r, hi - lo, start, raw, tries, true, |bit, trial| {
        let new = &trial[local..local + 3];
        let costs = if new == &original[local..local + 3] {
            baseline
        } else {
            let pixels: [Block; 3] = std::array::from_fn(|c| {
                if new[c] == original[local + c] {
                    tile[c]
                } else {
                    idct_block(&new[c], &r.qt[c])
                }
            });
            models.each_ref().map(|fit| fit.score(s, &pixels))
        };
        if !costs.iter().copied().all(finite) {
            return None;
        }
        let choice = isolated(original, trial, local + 2)
            .then(|| reading(bit, &original[local + 2], new[2], baseline, costs));
        for (rank, cost) in ranks.iter_mut().zip(costs) {
            rank.add(cost.joint, choice);
        }
        Some(())
    })?;
    let mut options = Ranking::union(ranks)?;
    for v in &mut options {
        v.eligible &= is_code(r, first + 2, v.bit)?;
    }
    Some(options)
}
