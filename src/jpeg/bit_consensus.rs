use super::{byte_evidence, byte_repair, detect::bit_length, edit_vote, feasible, Repairer};
use crate::byte_repair::Edit;

pub(super) fn amplitudes(r: &Repairer, at: usize) -> Option<u8> {
    let d = &r.d;
    if !d.valid || at < d.start || at >= d.eoi? {
        return None;
    }
    let left = usize::try_from(d.u_of(at)).ok()? * 8;
    let right = left + 8;
    let mut mask = 0u8;
    let mut mark = |end: usize, width: usize| {
        for p in left.max(end - width)..right.min(end) {
            mask |= 128 >> (p - left);
        }
    };
    let starts = &d.blk_pos[..r.pix.len()];
    let first = starts
        .partition_point(|&p| p <= left as i64)
        .checked_sub(1)?;
    for g in first..starts.len() {
        if starts[g] >= right as i64 {
            break;
        }
        let (mut pos, width) = r.dc_amplitude(g);
        mark(pos, width);
        let mut k = 1;
        while pos < right && k < 64 {
            let peek = (d.w[pos / 8] >> (16 - pos % 8)) & 65535;
            let entry = r.sh.ctx.acl[g % r.ns][peek as usize];
            if !entry.some() {
                return None;
            }
            if entry.run < 0 {
                break;
            }
            pos += usize::from(entry.n) + usize::from(entry.t);
            mark(
                pos,
                if entry.t == 0 {
                    bit_length(i64::from(entry.val)) as usize
                } else {
                    usize::from(entry.t)
                },
            );
            k += entry.run as usize + 1;
        }
    }
    Some(mask)
}

fn delta(edit: &Edit) -> Option<u8> {
    match (&edit.remove[..], &edit.insert[..]) {
        ([from], [to]) if *from != 255 && *to != 255 => Some(from ^ to),
        _ => None,
    }
}

pub(super) fn choose(r: &Repairer, scored: &[(Edit, f64)]) -> Option<Edit> {
    if scored.len() < 3 || r.pix.len() > 32768 || scored.iter().any(|(_, c)| !c.is_finite()) {
        return None;
    }
    let best = scored.iter().map(|(_, c)| *c).fold(f64::INFINITY, f64::min);
    let (pick, score) = scored
        .iter()
        .find(|(e, c)| *c - best <= 1. && delta(e).is_some_and(u8::is_power_of_two))?;
    let bit = delta(pick)?;
    let mut incidental = 0;
    let mut near = 0;
    for (alternative, cost) in scored {
        if cost - score > byte_evidence::MIN_MARGIN {
            continue;
        }
        let mask = delta(alternative)?;
        if alternative.offset != pick.offset || mask & bit == 0 {
            return None;
        }
        if cost - best <= 1. {
            incidental |= mask ^ bit;
            near += 1;
        }
    }
    if near < 3 || incidental.count_ones() < 2 || r.d.iv.iter().filter(|x| !x.valid).count() != 1 {
        return None;
    }
    let fixed = byte_repair::decode(&pick.apply(&r.data)).ok()??;
    if !byte_repair::complete(&fixed) {
        return None;
    }
    let free = amplitudes(&fixed, pick.offset)?;
    if bit & free != 0
        || incidental & !free != 0
        || fixed.first_conflict().is_some()
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
        || edit_vote::consistency(&fixed) == Some(false)
    {
        return None;
    }
    Some(pick.clone())
}
