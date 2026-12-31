use super::{byte_evidence, byte_repair, byte_restarts, edit_vote, motifs, Repairer};
use std::ops::Range;

const FLANK: usize = 12;
const MAX_ERASURE: usize = 32;
const MAX_GAPS: usize = 4;
const MAX_BROKEN: usize = 4;

struct Patch {
    span: Range<usize>,
    replacement: Vec<u8>,
    donors: Vec<(usize, usize)>,
}

fn informative(bytes: &[u8]) -> bool {
    bytes.windows(2).filter(|p| p[0] != p[1]).take(6).count() == 6
        && bytes
            .windows(2)
            .any(|p| p[0] != 0 && p[0] != 255 && p[1] != 0 && p[1] != 255)
}

fn positions(at: usize, len: usize, other: usize) -> impl Iterator<Item = usize> {
    std::iter::once(at).chain(other.checked_sub(len - at).filter(|&j| j != at))
}

fn context(raw: &[u8], i: usize, other: &[u8], j: usize, n: usize, flank: usize) -> bool {
    i >= flank
        && j >= flank
        && i + n + flank <= raw.len()
        && j + n + flank <= other.len()
        && raw[i - flank..i] == other[j - flank..j]
        && raw[i + n..i + n + flank] == other[j + n..j + n + flank]
}

fn gaps(runs: &[&[u8]], valid: &[bool], k: usize) -> Option<Vec<Range<usize>>> {
    let raw = runs[k];
    let mut spans = Vec::new();
    for h in k.saturating_sub(8)..(k + 9).min(runs.len()) {
        if !valid[h] {
            continue;
        }
        let donor = runs[h];
        let mut i = FLANK;
        while i + FLANK < raw.len() {
            let mut n = 1;
            if matches!(raw[i], 0 | 255) {
                while i + n < raw.len() && raw[i + n] == raw[i] {
                    n += 1;
                }
            }
            if n == 2 {
                n = 1;
            }
            if n <= MAX_ERASURE
                && i + n + FLANK <= raw.len()
                && positions(i, raw.len(), donor.len()).any(|j| {
                    context(raw, i, donor, j, n, FLANK) && raw[i..i + n] != donor[j..j + n]
                })
                && informative(&raw[i - FLANK..i])
                && informative(&raw[i + n..i + n + FLANK])
                && !spans.contains(&(i..i + n))
            {
                if spans.len() == MAX_GAPS {
                    return None;
                }
                spans.push(i..i + n);
            }
            i += n;
        }
    }
    spans.sort_unstable_by_key(|s| s.start);
    if spans.windows(2).any(|w| w[0].end + FLANK > w[1].start) {
        return None;
    }
    Some(spans)
}

fn witnesses(runs: &[&[u8]], valid: &[bool], k: usize, span: Range<usize>) -> Option<Patch> {
    let raw = runs[k];
    let (i, n) = (span.start, span.len());
    let mut donors = Vec::new();
    let mut expected = None;
    let mut strong = 0;
    for (h, &other) in runs.iter().enumerate() {
        if !valid[h] {
            continue;
        }
        let mut seen = false;
        for j in positions(i, raw.len(), other.len()) {
            if !context(raw, i, other, j, n, FLANK) {
                continue;
            }
            let proposed = &other[j..j + n];
            if seen
                || expected
                    .replace(proposed)
                    .is_some_and(|prior| prior != proposed)
            {
                return None;
            }
            seen = true;
            if h.abs_diff(k) <= 8 {
                donors.push((h, j));
                if context(raw, i, other, j, n, 2 * FLANK) {
                    strong += 1;
                }
            }
        }
    }
    let replacement = expected?;
    if replacement == &raw[span.clone()] {
        return None;
    }
    if n == 1 {
        if donors.len() < 3 {
            return None;
        }
    } else if (donors.len() < 3 && strong < 2)
        || replacement.iter().filter(|&&b| b != raw[i]).count() < 3
        || !replacement.windows(2).any(|p| p[0] != p[1])
    {
        return None;
    }
    Some(Patch {
        span,
        replacement: replacement.to_vec(),
        donors,
    })
}

fn apply(raw: &mut [u8], patches: &[Patch], mask: usize) {
    for (j, patch) in patches.iter().enumerate() {
        if mask & (1 << j) != 0 {
            raw[patch.span.clone()].copy_from_slice(&patch.replacement);
        }
    }
}

fn necessary(r: &Repairer, raw: &[u8], patches: &[Patch]) -> Option<usize> {
    let mut reader = byte_restarts::Interval::default();
    let mut trial = raw.to_vec();
    let mut valid = 0u32;
    let mut required = (1usize << patches.len()) - 1;
    for mask in 1..=required {
        trial.copy_from_slice(raw);
        apply(&mut trial, patches, mask);
        if reader.boundary(&trial, &r.sh, r.d.hdr().ri) == Some(raw.len()) {
            valid |= 1 << mask;
            required &= mask;
        }
    }
    (required != 0 && valid & (1 << required) != 0).then_some(required)
}

fn aligned(r: &Repairer, starts: &[usize], k: usize, patch: &Patch) -> Option<()> {
    let d = &r.d;
    let len = d.hdr().ri * r.ns;
    let anchor = |h: usize, pos: usize| {
        let at = starts[h] + pos;
        let u = d.u_of(at);
        if u >= 0 {
            Some(u * 8)
        } else {
            let last = d.u_of(at - 1);
            (last >= 0).then_some(last * 8)
        }
    };
    let from = anchor(k, patch.span.start)?;
    let last = anchor(k, patch.span.end - 1)? + 8;
    let base = k * len;
    let positions = &d.blk_pos[base..base + len];
    let lo = positions.partition_point(|&v| v <= from).checked_sub(1)?;
    let hi = positions.partition_point(|&v| v < last);
    let geo = r.geo();
    let (w, h) = if geo.ncomp == 1 {
        (8, 8)
    } else {
        (8 * geo.hmax, 8 * geo.vmax)
    };
    let visible = |g: usize| {
        let m = g / r.ns;
        (m % geo.mcux + 1) * w <= geo.x && (m / geo.mcux + 1) * h <= geo.y
    };
    for &(donor, at) in &patch.donors {
        let pivot = anchor(donor, at)?;
        for slot in lo..hi {
            let a = base + slot;
            let b = donor * len + slot;
            if !visible(a)
                || !visible(b)
                || d.blk_pos[a] - from != d.blk_pos[b] - pivot
                || d.coef_block(a) != d.coef_block(b)
            {
                return None;
            }
        }
    }
    Some(())
}

fn unresolved(runs: &[&[u8]]) -> Option<bool> {
    let mut budget = 8usize << 20;
    for (i, &left) in runs.iter().enumerate() {
        for &right in &runs[..i] {
            if left.len() != right.len() {
                continue;
            }
            budget = budget.checked_sub(left.len())?;
            if left != right
                && left
                    .iter()
                    .zip(right)
                    .filter(|(x, y)| x != y)
                    .take(2)
                    .count()
                    == 1
            {
                return Some(true);
            }
        }
    }
    Some(false)
}

pub(super) fn repair(r: &Repairer) -> Option<Vec<u8>> {
    let d = &r.d;
    let ri = d.hdr().ri;
    if d.valid
        || ri == 0
        || d.iv.len() < 4
        || d.iv.len() > 256
        || r.data.len() > 2 << 20
        || r.pix.len() > 32768
        || !matches!(r.geo().ncomp, 1 | 3)
    {
        return None;
    }
    let runs = motifs::restart_runs(r)?;
    let mut reader = byte_restarts::Interval::default();
    let mut starts = Vec::new();
    let mut valid = vec![false; runs.len()];
    let mut failed = Vec::new();
    let mut pos = d.start;
    let mut budget = 32768usize;
    for (k, &raw) in runs.iter().enumerate() {
        starts.push(pos);
        pos += raw.len() + 2;
        let count = ri.min(d.n - k * ri);
        if let Some(n) = reader.boundary(raw, &r.sh, count) {
            if n == raw.len() {
                valid[k] = count == ri;
                continue;
            }
            if raw[n..].iter().all(|&b| b == 255) {
                return None;
            }
        }
        if count != ri || raw.len() <= 2 * FLANK || failed.len() == MAX_BROKEN {
            return None;
        }
        budget = budget.checked_sub(raw.len())?;
        failed.push(k);
    }
    if failed.is_empty() || valid.iter().filter(|&&ok| ok).count() < 2 {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    let mut changes = Vec::new();
    let mut unresolved_point = false;
    for k in failed {
        let patches: Vec<_> = gaps(&runs, &valid, k)?
            .into_iter()
            .filter_map(|span| witnesses(&runs, &valid, k, span))
            .collect();
        let selected = necessary(r, runs[k], &patches)?;
        let at = starts[k];
        apply(&mut bytes[at..at + runs[k].len()], &patches, selected);
        for (j, patch) in patches.into_iter().enumerate() {
            if selected & (1 << j) != 0 {
                changes.push((k, patch));
            } else if patch.span.len() == 1 {
                unresolved_point = true;
            }
        }
    }
    if let [(k, patch)] = changes.as_slice() {
        if patch.span.len() == 1 {
            let pos = patch.span.start;
            let agrees = |h: usize, j: usize| context(runs[*k], pos, runs[h], j, 1, 2 * FLANK);
            if unresolved_point
                || !(runs[*k][pos] ^ patch.replacement[0]).is_power_of_two()
                || !patch.donors.iter().any(|&(h, j)| h < *k && agrees(h, j))
                || !patch.donors.iter().any(|&(h, j)| h > *k && agrees(h, j))
            {
                return None;
            }
        }
    }
    let checked = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&checked) || checked.first_conflict().is_some() {
        return None;
    }
    if changes.iter().any(|(_, p)| p.span.len() == 1)
        && unresolved(&motifs::restart_runs(&checked)?)?
    {
        return None;
    }
    for (k, patch) in &changes {
        aligned(&checked, &starts, *k, patch)?;
    }
    if motifs::encode(&checked, &checked.d.coef_array())? != bytes
        || edit_vote::consistency(&checked) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&checked)?;
    Some(bytes)
}
