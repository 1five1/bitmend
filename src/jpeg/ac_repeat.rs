use super::{byte_evidence, byte_repair, edit_vote, feasible, motifs, scan::Block, Repairer};

struct Grid<'a> {
    r: &'a Repairer,
    affected: usize,
    blocks: Vec<Block>,
}

impl Grid<'_> {
    fn tile(&self, m: usize) -> &[Block] {
        let n = self.r.ns;
        &self.blocks[m * n..(m + 1) * n]
    }

    fn predict(&self, m: usize, vertical: bool, period: usize) -> Option<(usize, Block)> {
        let geo = self.r.geo();
        let (x, y) = (m % geo.mcux, m / geo.mcux);
        let (along, length, step, across, width, stride) = if vertical {
            (y, geo.y / (8 * geo.vmax), period * geo.mcux, x, geo.mcux, 1)
        } else {
            (x, geo.x / (8 * geo.hmax), period, y, geo.mcuy, geo.mcux)
        };
        if width < 3 || along >= length || m == self.affected {
            return None;
        }
        let before = (along / period).min(3);
        let after = ((length - 1 - along) / period).min(3);
        if before + after < 2 {
            return None;
        }
        let donor = if before > 0 { m - step } else { m + step };
        if donor == self.affected {
            return None;
        }
        let mut mismatch = None;
        for (slot, (current, target)) in self.tile(m).iter().zip(self.tile(donor)).enumerate() {
            if current[0] != target[0] {
                return None;
            }
            if current != target {
                if mismatch.is_some() {
                    return None;
                }
                let diffs = current[1..]
                    .iter()
                    .zip(&target[1..])
                    .filter(|(a, b)| a != b)
                    .count();
                if diffs == 1 && before + after < 3 {
                    return None;
                }
                if target[1..].iter().filter(|&&v| v != 0.).take(4).count() < 4 {
                    return None;
                }
                mismatch = Some((m * self.r.ns + slot, target));
            }
        }
        let (block, value) = mismatch?;
        let offset = across.saturating_sub(1).min(width - 3);
        let line = |k: usize| k - (across - offset) * stride;
        let first = line(m);
        for j in 0..3 {
            if first + j * stride == self.affected {
                return None;
            }
        }
        for k in (1..=before)
            .map(|n| m - n * step)
            .chain((1..=after).map(|n| m + n * step))
        {
            if self.tile(k) != self.tile(donor) {
                return None;
            }
            let neighbor = line(k);
            for j in 0..3 {
                let pos = neighbor + j * stride;
                if pos == self.affected
                    || (pos != k && self.tile(pos) != self.tile(first + j * stride))
                {
                    return None;
                }
            }
        }
        Some((block, *value))
    }
}

fn position(r: &Repairer, at: usize, bit: u8) -> Option<(usize, usize)> {
    if bit > 7 || at < r.d.start || at >= r.d.eoi? {
        return None;
    }
    let p = usize::try_from(r.d.u_of(at)).ok()? * 8 + usize::from(bit);
    let g = r.d.blk_pos[..r.pix.len()]
        .partition_point(|&pos| pos <= p as i64)
        .checked_sub(1)?;
    Some((g, p))
}

pub(super) struct Correction {
    pub bytes: Vec<u8>,
    pub offset: usize,
    pub bit: u8,
}

pub(super) fn additional(r: &Repairer, at: usize, bit: u8) -> Option<(Correction, &'static str)> {
    if r.pix.len() > 8192 || !byte_repair::complete(r) {
        return None;
    }
    let conflict = r.first_conflict().is_some();
    let mut answer: Option<(Correction, &'static str)> = None;
    for (fix, reason) in [
        (
            super::ac_context::second(r, at, bit),
            "one AC bit restores repeated detail and two adjacent edges",
        ),
        (
            super::color::drift::repair(r, Some(at)),
            "one DC bit restores the color relationship through the next reset",
        ),
        (
            super::color::coupled::second(r, at, bit),
            "one AC bit restores color agreement and spatial continuity",
        ),
        (
            second(r, at, bit),
            "one AC bit restores exact repeated neighboring blocks",
        ),
        (
            super::dc_series::second(r, at, bit),
            "one DC bit restores the predictor through its next reset",
        ),
        (
            conflict
                .then(|| super::padding_evidence::second(r, at, bit))
                .flatten(),
            "one feasible AC edit agrees with the extended frame edge",
        ),
        (
            conflict
                .then(|| super::coefficient_line::second(r, at, bit))
                .flatten(),
            "repeated coefficient profiles restore an impossible block",
        ),
        (
            conflict
                .then(|| super::ac_feasible::second(r, at, bit))
                .flatten(),
            "unique feasible amplitude agrees with neighboring samples",
        ),
    ] {
        if let Some(proposal) = fix {
            if answer
                .as_ref()
                .is_some_and(|(prior, _)| prior.bytes != proposal.bytes)
            {
                return None;
            }
            answer = Some((proposal, reason));
        }
    }
    answer
}

pub(super) fn second(r: &Repairer, at: usize, bit: u8) -> Option<Correction> {
    if !byte_repair::complete(r)
        || r.pix.len() > 8192
        || r.data.len() > 2 << 20
        || r.d.ac.is_empty()
        || !matches!(r.geo().ncomp, 1 | 3)
        || r.geo().mcux.min(r.geo().mcuy) < 3
    {
        return None;
    }
    let affected = position(r, at, bit)?.0 / r.ns;
    let mut grid = Grid {
        r,
        affected,
        blocks: r.d.coef_array(),
    };
    let mut proposals = Vec::new();
    for vertical in [false, true] {
        let len = if vertical { r.geo().mcuy } else { r.geo().mcux };
        for period in 1..=((len - 1) / 2).min(32) {
            for m in 0..r.d.n {
                if let Some(prediction) = grid.predict(m, vertical, period) {
                    if !proposals.contains(&prediction) {
                        if proposals.len() >= 8 {
                            return None;
                        }
                        proposals.push(prediction);
                    }
                }
            }
        }
    }
    if proposals.is_empty() || motifs::encode(r, &grid.blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    let mut found = None;
    for (g, expected) in proposals {
        let previous = std::mem::replace(&mut grid.blocks[g], expected);
        let encoded = motifs::encode(r, &grid.blocks);
        grid.blocks[g] = previous;
        let Some(bytes) = encoded else {
            continue;
        };
        if bytes.len() != r.data.len() {
            continue;
        }
        let mut differences = bytes
            .iter()
            .zip(r.data.iter())
            .enumerate()
            .filter(|(_, (a, b))| a != b);
        let Some((offset, (&a, &b))) = differences.next() else {
            continue;
        };
        let change = a ^ b;
        if !change.is_power_of_two()
            || differences.next().is_some()
            || offset == at
            || a == 255
            || b == 255
        {
            continue;
        }
        let bit = change.leading_zeros() as u8;
        let (changed, p) = position(r, offset, bit)?;
        if changed != g || p < r.dc_amplitude(g).0 {
            continue;
        }
        if found.is_some() {
            return None;
        }
        found = Some(Correction { bytes, offset, bit });
    }
    let fix = found?;
    let checked = byte_repair::decode(&fix.bytes).ok()??;
    if !byte_repair::complete(&checked)
        || checked.first_conflict().is_some()
        || (0..checked.d.n).any(|m| feasible::conflicts(&checked, m))
        || edit_vote::consistency(&checked) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&checked)?;
    Some(fix)
}
