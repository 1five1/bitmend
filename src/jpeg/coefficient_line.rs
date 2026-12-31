use super::{
    ac_repeat::Correction, byte_evidence, byte_repair, edit_vote, feasible, motifs, scan::Block,
    Repairer,
};

fn reflect(c: &mut Block, vertical: bool) {
    let odd = if vertical { 8 } else { 1 };
    for (k, v) in c.iter_mut().enumerate() {
        if k & odd != 0 {
            *v = -*v;
        }
    }
}

struct Line<'a> {
    r: &'a Repairer,
    blocks: &'a [Block],
    g: usize,
    excluded: usize,
}

impl Line<'_> {
    fn predict(&self, vertical: bool, step: usize, mirror: bool) -> Option<Block> {
        let geo = self.r.geo();
        let si = geo.blk_comp[self.g];
        let (h, v) = geo.hv[si];
        let (hm, vm) = if geo.ncomp == 1 {
            (1, 1)
        } else {
            (geo.hmax, geo.vmax)
        };
        let (w, height) = (geo.x * h / (8 * hm), geo.y * v / (8 * vm));
        let (x, y) = (geo.blk_bx[self.g], geo.blk_by[self.g]);
        let (pos, limit) = if vertical { (y, height) } else { (x, w) };
        if x >= w
            || y >= height
            || step < if vertical { v } else { h }
            || pos < 2 * step
            || pos + 2 * step >= limit
        {
            return None;
        }
        let first = geo.slot_comp.iter().position(|&s| s == si)?;
        let mut expected: Option<Block> = None;
        let mut common_dc = true;
        for (p, inverse) in [
            (pos - 2 * step, false),
            (pos - step, mirror),
            (pos + step, mirror),
            (pos + 2 * step, false),
        ] {
            let (a, b) = if vertical { (x, p) } else { (p, y) };
            let m = b / v * geo.mcux + a / h;
            if m == self.excluded {
                return None;
            }
            let index = m * self.r.ns + first + b % v * h + a % h;
            let mut donor = self.blocks[index];
            if inverse {
                reflect(&mut donor, vertical);
            }
            if let Some(c) = &expected {
                if donor[1..] != c[1..] {
                    return None;
                }
                common_dc &= c[0] == donor[0];
            } else {
                expected = Some(donor);
            }
        }
        let mut target = expected?;
        if target[1..].iter().filter(|&&v| v != 0.).take(2).count() < 2 {
            return None;
        }
        let old = &self.blocks[self.g];
        if old[1..] != target[1..] {
            target[0] = old[0];
        } else {
            let iv = self.r.d.interval_of_mcu((self.g / self.r.ns) as i64);
            let end = self.r.d.iv_mcus[iv].1 as usize * self.r.ns;
            if !common_dc || target[0] == old[0] || geo.blk_comp[self.g + 1..end].contains(&si) {
                return None;
            }
        }
        Some(target)
    }
}

fn single_bit(r: &Repairer, bytes: Vec<u8>, g: usize, at: usize, dc: bool) -> Option<Correction> {
    if bytes.len() != r.data.len() {
        return None;
    }
    let mut edits = bytes
        .iter()
        .zip(r.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let (offset, (&a, &b)) = edits.next()?;
    let mask = a ^ b;
    if edits.next().is_some() || !mask.is_power_of_two() || offset == at || a == 255 || b == 255 {
        return None;
    }
    let bit = mask.leading_zeros() as u8;
    let p = usize::try_from(r.d.u_of(offset)).ok()? * 8 + usize::from(bit);
    let (ac, width) = r.dc_amplitude(g);
    if (dc && !(ac - width..ac).contains(&p))
        || (!dc && (p < ac || (g + 1 < r.pix.len() && p >= r.d.blk_pos[g + 1] as usize)))
    {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}

pub(super) fn second(r: &Repairer, at: usize, bit: u8) -> Option<Correction> {
    if !byte_repair::complete(r)
        || bit > 7
        || at < r.d.start
        || at >= r.d.eoi?
        || r.pix.len() > 8192
        || r.data.len() > 2 << 20
        || !matches!(r.geo().ncomp, 1 | 3)
    {
        return None;
    }
    let g = r.first_conflict()?;
    let p = r.d.u_of(at);
    if p < 0 {
        return None;
    }
    let excluded = r.d.blk_pos[..r.pix.len()]
        .partition_point(|&b| b <= p * 8 + i64::from(bit))
        .checked_sub(1)?
        / r.ns;
    if excluded == g / r.ns {
        return None;
    }
    let mut blocks = r.d.coef_array();
    let line = Line {
        r,
        blocks: &blocks,
        g,
        excluded,
    };
    let mut candidates = Vec::new();
    for vertical in [false, true] {
        for step in 1..=32 {
            for mirror in [false, true] {
                if let Some(c) = line.predict(vertical, step, mirror) {
                    if !candidates.contains(&c) {
                        if candidates.len() >= 4 {
                            return None;
                        }
                        candidates.push(c);
                    }
                }
            }
        }
    }
    if candidates.is_empty() || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    let mut found = None;
    for c in candidates {
        let prior = std::mem::replace(&mut blocks[g], c);
        let encoded = motifs::encode(r, &blocks);
        blocks[g] = prior;
        if let Some(fix) = encoded.and_then(|b| single_bit(r, b, g, at, c[0] != prior[0])) {
            if found.replace(fix).is_some() {
                return None;
            }
        }
    }
    let fix = found?;
    let check = byte_repair::decode(&fix.bytes).ok()??;
    if !byte_repair::complete(&check)
        || check.d.blk_pos != r.d.blk_pos
        || check.first_conflict().is_some()
        || (0..check.d.n).any(|m| feasible::conflicts(&check, m))
        || edit_vote::consistency(&check) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&check)?;
    Some(fix)
}
