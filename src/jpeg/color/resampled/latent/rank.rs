use super::{Factor, Stats};
use crate::jpeg::{
    bit_consensus, byte_repair, edge_extension::Side, normal::log_probability, scan::Block,
    Repairer,
};

const NS: usize = 6;
const Y: usize = 4;
const MAX_CHOICES: usize = 32_768;

pub(super) struct Choice {
    pub g: usize,
    pub flip: (usize, u8),
    pub block: Block,
    pub permutation: bool,
    pub changes: usize,
}

pub(super) struct Ranking {
    pub best: usize,
    pub gain: f64,
    pub next: f64,
}

fn compare(a: &Block, b: &Block) -> (usize, bool) {
    let mut left = [0f32; 64];
    let mut right = [0f32; 64];
    let mut count = 0;
    for k in 1..64 {
        if a[k] != b[k] {
            left[count] = a[k];
            right[count] = b[k];
            count += 1;
        }
    }
    if count < 2 {
        return (count, false);
    }
    left[..count].sort_unstable_by(f32::total_cmp);
    right[..count].sort_unstable_by(f32::total_cmp);
    (count, left[..count] == right[..count])
}

fn code(r: &Repairer, g: usize, (at, bit): (usize, u8)) -> Option<bool> {
    let byte = *r.data.get(at)?;
    let mask = 128u8.checked_shr(u32::from(bit))?;
    if byte == 255 || byte ^ mask == 255 {
        return Some(false);
    }
    let p = usize::try_from(r.d.u_of(at)).ok()? * 8 + usize::from(bit);
    Some(
        p >= r.dc_amplitude(g).0
            && p < usize::try_from(r.ac_block_stop(g)).ok()?
            && bit_consensus::amplitudes(r, at)? & mask == 0,
    )
}

pub(super) fn options(
    r: &mut Repairer,
    blocks: &[Block],
    prior: usize,
    tries: &mut i64,
) -> Option<Vec<Choice>> {
    if !byte_repair::complete(r)
        || r.ns != NS
        || prior >= r.d.n
        || r.geo().hv != [(2, 2), (1, 1), (1, 1)]
        || blocks.len() != NS * r.d.n
        || *tries >= r.max_tries
    {
        return None;
    }
    r.blkpos_init();
    let q = &r.qt[0];
    let sides: Vec<_> = [
        Side::new(r.geo().x, 1, false, q),
        Side::new(r.geo().y, 1, true, q),
    ]
    .into_iter()
    .flatten()
    .collect();
    let raw = r.raw_index();
    let mut result = Vec::new();
    for m in 0..r.d.n {
        if m == prior {
            continue;
        }
        for s in 0..Y {
            let g = NS * m + s;
            let span = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
            if span <= 0 || tries.checked_add(span)? > r.max_tries {
                return None;
            }
            let (flips, values, used) = r.aligned_ac_options(g, raw);
            *tries = tries.checked_add(used)?;
            if *tries > r.max_tries || flips.len() != values.len() {
                return None;
            }
            for (flip, block) in flips.into_iter().zip(values) {
                if block[0] != blocks[g][0] {
                    return None;
                }
                if sides
                    .iter()
                    .any(|side| side.covers(r, g) && side.excess(&block) > 1e-6)
                {
                    continue;
                }
                let (changes, same) = compare(&blocks[g], &block);
                if changes == 0 {
                    continue;
                }
                if result.len() >= MAX_CHOICES {
                    return None;
                }
                result.push(Choice {
                    g,
                    flip,
                    block,
                    changes,
                    permutation: same && code(r, g, flip)?,
                });
            }
        }
    }
    Some(result)
}

fn gaussian(stats: &Stats, indices: &[usize], delta: &[f64]) -> Option<f64> {
    let mut gain = 0.;
    for (i, &k) in indices.iter().enumerate() {
        let row = stats.precision.get(k)?;
        let mut v = stats.gradient[k] + 0.5 * row[k] * delta[i];
        for j in 0..i {
            v += row[indices[j]] * delta[j];
        }
        gain -= delta[i] * v;
    }
    gain.is_finite().then_some(gain)
}

fn bin(old: f32, new: f32, q: f32, shift: f64, variance: f64) -> Option<f64> {
    let q = f64::from(q);
    let mu = f64::from(old) * q - shift;
    let sd = (variance - q * q / 12.).sqrt();
    let gain =
        log_probability(f64::from(new), q, mu, sd) - log_probability(f64::from(old), q, mu, sd);
    gain.is_finite().then_some(gain)
}

fn bins(stats: &Stats, indices: &[usize], q: &Block, old: &Block, new: &Block) -> Option<f64> {
    let n = indices.len();
    if let &[k] = indices {
        let variance = stats.precision.get(k)?[k].recip();
        return bin(old[k], new[k], q[k], variance * stats.gradient[k], variance);
    }
    let mut lower = vec![0.; n * n];
    for (i, &k) in indices.iter().enumerate() {
        for (j, &l) in indices[..=i].iter().enumerate() {
            lower[i * n + j] = stats.precision.get(k)?[l];
        }
    }
    let factor = Factor::new(lower, n)?;
    let shift = factor.solve(indices.iter().map(|&k| stats.gradient[k]).collect())?;
    let inv = factor.inverse();
    let mut gain = 0.;
    for (i, &k) in indices.iter().enumerate() {
        gain += bin(old[k], new[k], q[k], shift[i], inv[i * n + i])?;
    }
    gain.is_finite().then_some(gain)
}

impl Ranking {
    fn empty() -> Self {
        Self {
            best: usize::MAX,
            gain: 0.,
            next: 0.,
        }
    }
    fn add(&mut self, i: usize, value: f64) {
        if value > self.gain {
            self.next = self.gain;
            self.gain = value;
            self.best = i;
        } else {
            self.next = self.next.max(value);
        }
    }
    fn winner(self, choices: &[Choice]) -> Option<Self> {
        let pick = choices.get(self.best)?;
        (pick.permutation && pick.changes >= 4 && self.gain > self.next).then_some(self)
    }
}

pub(super) fn order(
    r: &Repairer,
    blocks: &[Block],
    choices: &[Choice],
    stats: [&[Stats]; 2],
) -> Option<Ranking> {
    if choices.len() > MAX_CHOICES || stats.iter().any(|x| x.len() != Y * r.d.n) {
        return None;
    }
    let q = &r.qt[0];
    let mut ranking = Ranking::empty();
    let mut work = 64usize << 20;
    for (i, c) in choices.iter().enumerate() {
        let slot = c.g % NS;
        let old = blocks.get(c.g)?;
        if slot >= Y || c.block[0] != old[0] {
            return None;
        }
        let j = Y * (c.g / NS) + slot;
        let mut modes = [0; 64];
        let mut d = [0.; 64];
        let mut n = 0;
        for k in 1..64 {
            if old[k] != c.block[k] {
                modes[n] = k;
                d[n] = f64::from(c.block[k] - old[k]) * f64::from(q[k]);
                n += 1;
            }
        }
        if n == 0 || n != c.changes {
            return None;
        }
        let indices = &modes[..n];
        work = work.checked_sub(2 * n * n)?;
        let mut value = f64::INFINITY;
        for scale in stats {
            value = value.min(gaussian(scale.get(j)?, indices, &d[..n])?);
        }
        if value <= ranking.next {
            continue;
        }
        work = work.checked_sub(2 * n * n * n)?;
        for scale in stats {
            value = value.min(bins(scale.get(j)?, indices, q, old, &c.block)?);
        }
        ranking.add(i, value);
    }
    ranking.winner(choices)
}
