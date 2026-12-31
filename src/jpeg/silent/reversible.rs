use super::{byte_evidence, byte_repair, Block, Edit, Evidence, Interval, Repairer};
use crate::jpeg::{byte_scan, edit_vote, motifs};

const MAX_WORK: usize = 48 << 20;
const MAX_RIVALS: usize = 24;

fn improves(old: [f64; 5], new: [f64; 5]) -> bool {
    [0, 2, 3, 4].iter().all(|&i| new[i] < old[i]) && old[1] >= new[1]
}

fn candidates(r: &Repairer, iv: &Interval, bad: usize, limit: usize) -> Option<Vec<(Edit, f64)>> {
    let mut trials = Vec::new();
    let mut cost = byte_repair::Evaluator::new(iv, r);
    let raw = &r.data[iv.offset..iv.end];
    let last = usize::try_from(r.ac_block_stop(bad).checked_sub(1)?).ok()?;
    let starts = (r.d.start + *r.raw_index().get(last / 8)? + 1).checked_sub(iv.offset)?;
    if starts > raw.len() || starts * 20 > r.max_tries as usize {
        return None;
    }
    let mut remaining = limit;
    let complete = byte_scan::reversible_interval(
        raw,
        &r.sh,
        iv.count * r.ns,
        starts,
        |at, remove, insert| {
            if remaining == 0 {
                return false;
            }
            remaining -= 1;
            let e = Edit {
                offset: iv.offset + at,
                remove: raw[at..at + remove].to_vec(),
                insert: insert.to_vec(),
            };
            if let Some(c) = cost.cost(&e) {
                trials.push((e, c));
            }
            true
        },
    );
    if !complete {
        return None;
    }
    trials.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
    if let Some((winner, best)) = trials.first() {
        if winner.remove.len() == 1 {
            if starts * 20 + 247 > r.max_tries as usize {
                return None;
            }
            let offset = winner.offset;
            let original = winner.remove[0];
            let best = *best;
            for mask in 1..=255u8 {
                if mask.is_power_of_two() {
                    continue;
                }
                remaining = remaining.checked_sub(1)?;
                let edit = Edit {
                    offset,
                    remove: vec![original],
                    insert: vec![original ^ mask],
                };
                if let Some(score) = cost.cost(&edit) {
                    if score <= best {
                        return None;
                    }
                    if score - best <= byte_evidence::MIN_MARGIN {
                        trials.push((edit, score));
                    }
                }
            }
            trials.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
        }
    }
    Some(trials)
}

fn independent(
    r: &Repairer,
    iv: &Interval,
    original: &[Block],
    fixed: &[Block],
    ranked: &[(Edit, f64)],
    restores: bool,
) -> Option<()> {
    let before = edit_vote::boundaries(r, iv, original)?;
    let after = edit_vote::boundaries(r, iv, fixed)?;
    if !improves(before, after)
        || before[2] - after[2] < 4.
        || !crate::jpeg::reversible::predicts(r, iv.mcu * r.ns, fixed, original)
    {
        return None;
    }
    let (winner, cost) = ranked.first()?;
    if winner.remove.len() == 1 && !restores {
        return None;
    }
    let end = ranked.partition_point(|(_, score)| score - cost <= byte_evidence::MIN_MARGIN);
    if end > MAX_RIVALS {
        return None;
    }
    if end > 1 && !restores {
        return None;
    }
    for (candidate, score) in &ranked[1..end] {
        let gap = score - cost;
        if gap < 4. {
            return None;
        }
        let (_, pixels) = iv.decode_interval(r, candidate)?;
        let other = edit_vote::boundaries(r, iv, &pixels)?;
        if !improves(other, after) {
            return None;
        }
        if edit_vote::compatible(r, iv, candidate) && gap < 0.75 * byte_evidence::MIN_MARGIN {
            return None;
        }
    }
    Some(())
}

pub(in crate::jpeg) fn repair(r: &Repairer) -> Option<Vec<u8>> {
    if r.data.len() > 2 << 20
        || r.d.buf.len() > 8192
        || r.pix.len() > 2048
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !(1..=3).contains(&r.geo().ncomp)
        || r.max_tries <= 0
    {
        return None;
    }
    let (iv, bad) = Evidence::new(r)?.suspect()?;
    let geo = r.geo();
    let (h, v) = geo.hv[geo.blk_comp[bad]];
    if geo.ncomp > 1
        && ((geo.blk_bx[bad] + 1) * 8 * geo.hmax > geo.x * h
            || (geo.blk_by[bad] + 1) * 8 * geo.vmax > geo.y * v)
    {
        return None;
    }
    if geo.ncomp == 1 && ((geo.blk_bx[bad] + 1) * 8 > geo.x || (geo.blk_by[bad] + 1) * 8 > geo.y) {
        return None;
    }
    let blocks = iv.count * r.ns;
    let width = iv.end - iv.offset;
    if width > 4096
        || blocks > 512
        || blocks < 4
        || motifs::encode(r, &r.d.coef_array())?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    let charge = width + 64 * blocks + 1;
    let limit = (MAX_WORK / charge).min(4096).min(r.max_tries as usize);
    let order = candidates(r, &iv, bad, limit)?;
    let (edit, _) = order.first()?;
    if edit.remove.len() > 8 {
        return None;
    }
    let bytes = edit.apply(&r.data);
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.iv_mcus != r.d.iv_mcus
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || motifs::encode(&fixed, &fixed.d.coef_array())? != bytes
    {
        return None;
    }
    let vote = edit_vote::consistency(&fixed);
    if vote == Some(false) {
        return None;
    }
    let restores = vote == Some(true) && edit_vote::consistency(r) == Some(false);
    let range = iv.mcu * r.ns..(iv.mcu + iv.count) * r.ns;
    independent(
        r,
        &iv,
        &r.pix[range.clone()],
        &fixed.pix[range],
        &order,
        restores,
    )?;
    byte_evidence::score(&fixed)?;
    Some(bytes)
}
