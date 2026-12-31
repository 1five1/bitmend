use super::{
    byte_evidence, byte_repair, byte_restarts, color::rgb_conflicts, edit_vote, motifs, Repairer,
};
use std::ops::Range;

const MAX_UNIT: usize = 4096;
const MAX_MATCHES: usize = 64;

fn tandem(raw: &[u8]) -> Option<Vec<Range<usize>>> {
    let mut head = vec![usize::MAX; 16384];
    let mut previous = vec![usize::MAX; MAX_UNIT + 1];
    let mut budget = 8usize << 20;
    let mut matches = vec![];
    for (right, prefix) in raw.windows(3).enumerate() {
        let key =
            (usize::from(prefix[0]) * 257 + usize::from(prefix[1])) * 257 + usize::from(prefix[2]);
        let bucket = key % head.len();
        let mut left = head[bucket];
        let max = MAX_UNIT.min(raw.len() - right);
        while left != usize::MAX && right - left <= max {
            let n = right - left;
            budget = budget.checked_sub(1)?;
            if n >= 3
                && (left == 0 || raw[left - 1] != raw[right - 1])
                && &raw[left..left + 3] == prefix
            {
                budget = budget.checked_sub(n)?;
                if raw[left..right] == raw[right..right + n] {
                    if matches.len() == MAX_MATCHES {
                        return None;
                    }
                    matches.push(left..right);
                }
            }
            left = previous[left % previous.len()];
        }
        previous[right % (MAX_UNIT + 1)] = head[bucket];
        head[bucket] = right;
    }
    Some(matches)
}

fn distinctive(raw: &[u8], unit: &[u8]) -> bool {
    let Some(&other) = unit.iter().find(|&&x| x != unit[0]) else {
        return false;
    };
    if !unit.iter().any(|&x| x != other && x != unit[0]) {
        return false;
    }
    let mut budget = 8usize << 20;
    let mut count = 0;
    for part in raw.windows(unit.len()) {
        if part[..3] != unit[..3] {
            continue;
        }
        let Some(rest) = budget.checked_sub(unit.len()) else {
            return false;
        };
        budget = rest;
        if part == unit {
            count += 1;
            if count > 2 {
                return false;
            }
        }
    }
    count == 2
}

fn region(r: &Repairer) -> Option<Range<usize>> {
    let d = &r.d;
    let scan = d.start..r.data.len().checked_sub(2)?;
    if d.valid || d.iv.len() != d.intervals.len() {
        return Some(scan);
    }
    let Some(runs) = motifs::restart_runs(r) else {
        return Some(scan);
    };
    let mut bad = d.iv.iter().filter(|iv| !iv.valid);
    let k = bad.next()?.k;
    if bad.next().is_some() {
        return None;
    }
    let start = d.start + runs[..k].iter().map(|s| s.len() + 2).sum::<usize>();
    Some(start..start + runs[k].len())
}

fn contradiction(r: &Repairer, fixed: &Repairer) -> bool {
    let geo = r.geo();
    for (g, p) in r.pix.iter().enumerate() {
        if fixed.pix[g] == *p {
            continue;
        }
        let (h, v) = geo.hv[geo.blk_comp[g]];
        let (hm, vm) = if geo.ncomp == 1 {
            (1, 1)
        } else {
            (geo.hmax, geo.vmax)
        };
        if (geo.blk_bx[g] + 1) * 8 * hm <= geo.x * h
            && (geo.blk_by[g] + 1) * 8 * vm <= geo.y * v
            && r.impossible_blocks(&[g], std::slice::from_ref(p))
        {
            return true;
        }
    }
    if geo.ncomp != 3
        || !r.d.hdr().allow_ycbcr
        || geo.hv[1..] != [(1, 1), (1, 1)]
        || !matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || edit_vote::consistency(r) != Some(false)
        || edit_vote::consistency(fixed) != Some(true)
    {
        return false;
    }
    let (h, v) = geo.hv[0];
    let tables: Vec<_> = geo.slot_comp.iter().map(|&s| r.qt[s]).collect();
    let mut resolved = false;
    for (m, (old, new)) in r
        .pix
        .chunks_exact(r.ns)
        .zip(fixed.pix.chunks_exact(r.ns))
        .enumerate()
    {
        if (m % geo.mcux + 1) * 8 * h <= geo.x && (m / geo.mcux + 1) * 8 * v <= geo.y {
            if rgb_conflicts(new, &tables, h, v) {
                return false;
            }
            if old != new && rgb_conflicts(old, &tables, h, v) {
                resolved = true;
            }
        }
    }
    resolved
}

pub(super) fn repair(r: &Repairer) -> Option<Vec<u8>> {
    if r.data.len() > 2 << 20
        || r.pix.len() > 32768
        || !matches!(r.geo().ncomp, 1 | 3)
        || !r.data.ends_with(&[255, 217])
        || (r.d.valid && !byte_repair::complete(r))
        || byte_restarts::valid_with_fill(&r.data, &r.sh)
    {
        return None;
    }
    let scope = region(r)?;
    let raw = r.data.get(scope.clone())?;
    let matches = tandem(raw)?;
    if matches.is_empty() {
        return None;
    }
    let mut trial: Option<Repairer> = None;
    let mut winner = None;
    let mut budget = 32usize << 20;
    for range in matches {
        budget = budget.checked_sub(r.data.len() + 64 * r.pix.len())?;
        let mut bytes = r.data.as_ref().clone();
        bytes.drain(scope.start + range.start..scope.start + range.end);
        let checked = match &mut trial {
            Some(t) => {
                t.load(bytes);
                t
            }
            None => trial.insert(Repairer::new(bytes, false).ok()?),
        };
        if !byte_repair::complete(checked)
            || checked.first_conflict().is_some()
            || byte_evidence::score(checked).is_none()
        {
            continue;
        }
        if winner.is_some()
            || !distinctive(raw, &raw[range])
            || (r.d.valid && !contradiction(r, checked))
            || motifs::encode(checked, &checked.d.coef_array())? != *checked.data
        {
            return None;
        }
        winner = Some(checked.data.as_ref().clone());
    }
    winner
}
