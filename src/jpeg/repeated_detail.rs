use super::{
    ac_repeat::Correction,
    byte_repair,
    edge_extension::containing_block,
    edit_review::{self, Change},
    scan::Block,
    Repairer,
};

struct Grid<'a> {
    blocks: &'a [Block],
    slots: usize,
    excluded: Option<usize>,
    length: usize,
    step: usize,
    width: usize,
    stride: usize,
}

fn mixed(k: usize) -> bool {
    k >= 8 && k % 8 != 0
}

impl Grid<'_> {
    fn tile(&self, m: usize) -> &[Block] {
        &self.blocks[m * self.slots..(m + 1) * self.slots]
    }

    fn predict(&self, x: usize, y: usize, pitch: usize) -> Option<Change> {
        let at = |x, y| x * self.stride + y * self.step;
        let m = at(x, y);
        let phase = (y % pitch..self.length).step_by(pitch).filter(|&j| j != y);
        let mut others = phase.clone().filter(|&j| Some(at(x, j)) != self.excluded);
        let donor = at(x, others.next()?);
        if self.tile(m) == self.tile(donor) || others.clone().next().is_none() {
            return None;
        }
        if others.any(|j| self.tile(at(x, j)) != self.tile(donor)) {
            return None;
        }

        let mut change = None;
        for (slot, (current, expected)) in self.tile(m).iter().zip(self.tile(donor)).enumerate() {
            if current == expected {
                continue;
            }
            for (k, (&a, &b)) in current.iter().zip(expected).enumerate() {
                if a == b {
                    continue;
                }
                if change.is_some() || !mixed(k) || a == 0. || b == 0. || (a - b).abs() < 2. {
                    return None;
                }
                change = Some(Change {
                    g: m * self.slots + slot,
                    k,
                    value: b,
                });
            }
        }
        let change = change?;
        let slot = change.g % self.slots;
        let target = &self.tile(donor)[slot];
        let modes = (9..64).filter(|&k| mixed(k) && k != change.k);
        if modes.clone().filter(|&k| target[k] != 0.).count() < 12
            || modes.clone().filter(|&k| target[k].abs() >= 3.).count() < 2
        {
            return None;
        }
        let similar = |other: &Block| {
            let mut distance = 0.;
            modes.clone().all(|k| {
                let delta = (other[k] - target[k]).abs();
                distance += delta;
                delta <= 2. && distance <= 6.
            })
        };
        let mut aligned = 0;
        let mut support = 0;
        for i in 0..self.width {
            if i == x || Some(at(i, y)) == self.excluded {
                continue;
            }
            let witness = self.tile(at(i, y));
            let other = &witness[slot];
            if similar(other) {
                if other[change.k] != change.value {
                    return None;
                }
                let mut same = true;
                for j in phase.clone() {
                    if Some(at(i, j)) == self.excluded {
                        same = false;
                        continue;
                    }
                    let peer = self.tile(at(i, j));
                    if peer != witness {
                        same = false;
                        if peer[slot][change.k] != change.value && similar(&peer[slot]) {
                            return None;
                        }
                    }
                }
                aligned += usize::from(same);
                support += 1;
            }
        }
        (aligned >= 2 && support >= 3).then_some(change)
    }

    fn search(&self, choice: &mut Option<Change>) -> Option<()> {
        for pitch in 1..=16.min((self.length.saturating_sub(1)) / 2) {
            let mut compared = 0;
            let mut identical = 0;
            for y in pitch..self.length {
                for x in 0..self.width {
                    let b = y * self.step + x * self.stride;
                    let a = b - pitch * self.step;
                    if Some(a) == self.excluded || Some(b) == self.excluded {
                        continue;
                    }
                    compared += 1;
                    if self.tile(a) == self.tile(b) {
                        identical += 1;
                    }
                }
            }
            if identical < 6 || identical == compared || 3 * identical < 2 * compared {
                continue;
            }
            for y in 0..self.length {
                for x in 0..self.width {
                    if Some(x * self.stride + y * self.step) == self.excluded {
                        continue;
                    }
                    if let Some(c) = self.predict(x, y, pitch) {
                        if choice.is_some_and(|v| v != c) {
                            return None;
                        }
                        *choice = Some(c);
                    }
                }
            }
        }
        Some(())
    }
}

fn predict(r: &Repairer, prior: Option<(usize, u8)>) -> Option<(Vec<Block>, Change)> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || r.d.n > 512
        || r.pix.len() > 2048
        || r.data.len() > 2 << 20
        || r.d.buf.len() > 65536
        || geo.mcux.min(geo.mcuy) < 4
        || !matches!(geo.ncomp, 1 | 3)
        || r.d.ac.len() < 12 * geo.nmcu
        || geo.nmcu * r.ns != r.pix.len()
    {
        return None;
    }
    let excluded = match prior {
        Some((at, bit)) => Some(containing_block(r, at, bit)? / r.ns),
        None => None,
    };
    let (dx, dy) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let blocks = r.d.coef_array();
    let mut choice = None;
    for (length, step, width, stride) in [
        (geo.y / (8 * dy), geo.mcux, geo.mcux, 1),
        (geo.x / (8 * dx), 1, geo.mcuy, geo.mcux),
    ] {
        Grid {
            blocks: &blocks,
            slots: r.ns,
            excluded,
            length,
            step,
            width,
            stride,
        }
        .search(&mut choice)?;
    }
    let change = choice?;
    let g = change.g;
    let (h, v) = geo.hv[geo.blk_comp[g]];
    if (geo.x * h).div_ceil(dx) < 8 * geo.blk_bx[g] + 4
        || (geo.y * v).div_ceil(dy) < 8 * geo.blk_by[g] + 4
    {
        return None;
    }
    Some((blocks, change))
}

pub(super) fn repair(
    r: &Repairer,
    prior: Option<(usize, u8)>,
    tries: &mut i64,
) -> Option<Correction> {
    if *tries >= r.max_tries {
        return None;
    }
    let (blocks, change) = predict(r, prior)?;
    let g = change.g;
    let same_sign = blocks[g][change.k].signum() == change.value.signum();
    let fix = edit_review::replay(r, blocks, change, same_sign, tries)?;
    if prior.is_some_and(|(at, _)| at == fix.offset) {
        return None;
    }
    Some(fix)
}

pub(super) fn second(
    r: &Repairer,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    let fix = repair(r, Some(prior), tries)?;
    if fix.offset >= prior.0 || original.len() != r.data.len() || prior.1 > 7 {
        return None;
    }
    let mut received = r.data.as_ref().clone();
    *received.get_mut(prior.0)? ^= 128 >> prior.1;
    if received != original {
        return None;
    }
    let before = byte_repair::decode(original).ok()??;
    let (blocks, change) = predict(&before, None)?;
    if containing_block(&before, fix.offset, fix.bit) != Some(change.g)
        || containing_block(r, fix.offset, fix.bit) != Some(change.g)
        || before.d.blk_pos[change.g] != r.d.blk_pos[change.g]
        || before.d.u_of(fix.offset) != r.d.u_of(fix.offset)
        || blocks[change.g] != r.d.coef_block(change.g)
    {
        return None;
    }
    let mut expected = blocks;
    expected[change.g][change.k] = change.value;
    let mut changed = received;
    changed[fix.offset] ^= 128 >> fix.bit;
    if super::motifs::encode(&before, &expected)? != changed {
        return None;
    }
    let old = before.d.coef_block(change.g)[change.k];
    if old.signum() == change.value.signum() {
        if *tries >= r.max_tries {
            return None;
        }
        *tries += 1;
        let after = Repairer::from_shared(changed, before.sh.clone(), false);
        let m = change.g / before.ns;
        if super::byte_evidence::score_range(&before, m, m + 1)?
            <= super::byte_evidence::score_range(&after, m, m + 1)?
        {
            return None;
        }
    }
    Some(fix)
}
