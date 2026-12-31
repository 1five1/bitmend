use super::{byte_evidence, byte_repair, byte_restarts, edit_vote, motifs, Repairer};
use std::collections::BTreeMap;
use std::ops::Range;

const MAX_GROUPS: usize = 256;
const MAX_SPAN: usize = 16;

enum Passage {
    Pattern,
    Overwrite(Range<usize>),
}

fn passage(observed: &[u8], expected: &[u8], valid: bool, copies: usize) -> Option<Passage> {
    if observed.len() != expected.len() || observed.len() < 40 || copies < 2 {
        return None;
    }
    let n = observed.len();
    let first = observed
        .iter()
        .zip(expected)
        .take_while(|(a, b)| a == b)
        .count();
    if first < 4 || first >= n - 4 {
        return None;
    }
    let last = n - observed
        .iter()
        .rev()
        .zip(expected.iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    let count = last - first;
    if n - last < 4 || count > MAX_SPAN || count < 2 || first + n - last < 32 {
        return None;
    }
    let context = expected[..first].iter().chain(&expected[last..]);
    let mut seen = [false; 256];
    for v in context {
        seen[*v as usize] = true;
    }
    if seen.iter().filter(|&&v| v).count() < 12 {
        return None;
    }
    let a = &observed[first..last];
    let b = &expected[first..last];
    let inverted = a.iter().zip(b).all(|(&x, &y)| x == !y);
    let fill = matches!(a[0], 0 | 255) && a.iter().all(|&v| v == a[0]);
    if valid {
        return (count >= 4
            && first >= 8
            && n - last >= 8
            && (inverted || fill)
            && b.windows(2).filter(|w| w[0] != w[1]).count() >= 3
            && a.iter().zip(b).filter(|(x, y)| x != y).count() >= 4)
            .then_some(Passage::Pattern);
    }
    let swap = count == 2 && a[0] == b[1] && a[1] == b[0];
    if inverted || swap || (count >= 3 && fill) {
        return Some(Passage::Pattern);
    }
    ((3..=8).contains(&count)
        && a.iter().zip(b).all(|(x, y)| x != y)
        && (copies >= 3 || first.min(n - last) >= 32))
        .then_some(Passage::Overwrite(first..last))
}

pub(super) fn necessary(r: &Repairer, raw: &[u8], expected: &[u8], span: Range<usize>) -> bool {
    if !(2..=8).contains(&span.len()) {
        return false;
    }
    let ri = r.d.hdr().ri;
    let all = (1usize << span.len()) - 1;
    if raw.len() + 64 * ri * r.ns > (4 << 20) / (all - 1) {
        return false;
    }
    let mut trial = raw.to_vec();
    let mut reader = byte_restarts::Interval::default();
    for mask in 1..all {
        for (bit, i) in span.clone().enumerate() {
            trial[i] = if mask & (1 << bit) == 0 {
                raw[i]
            } else {
                expected[i]
            };
        }
        if let Some(n) = reader.boundary(&trial, &r.sh, ri) {
            if trial[n..].iter().all(|&b| b == 255) {
                return false;
            }
        }
    }
    true
}

fn supported(r: &Repairer, k: usize, fixed: &Repairer) -> bool {
    let iv = &r.d.iv[k];
    let geo = r.geo();
    let (mx, my) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let blocks = iv.m0 as usize * r.ns..iv.m1 as usize * r.ns;
    if blocks.into_iter().any(|g| {
        let (h, v) = geo.hv[geo.blk_comp[g]];
        geo.blk_bx[g] * 8 * mx < geo.x * h
            && geo.blk_by[g] * 8 * my < geo.y * v
            && r.impossible_blocks(&[g], &r.pix[g..=g])
    }) {
        return true;
    }
    edit_vote::consistency(r) == Some(false)
        && edit_vote::consistency(fixed) == Some(true)
        && motifs::encode(r, &r.d.coef_array()).as_deref() == Some(r.data.as_slice())
}

pub(super) fn repair(r: &Repairer) -> Option<Vec<u8>> {
    let d = &r.d;
    let ri = d.hdr().ri;
    if ri == 0
        || !(4..=MAX_GROUPS).contains(&d.iv.len())
        || r.data.len() > 2 << 20
        || r.pix.len() > 32768
        || !matches!(r.geo().ncomp, 1 | 3)
    {
        return None;
    }
    let runs = motifs::restart_runs(r)?;
    let full = d.n / ri;
    if full < 3 || runs.len() != d.n.div_ceil(ri) {
        return None;
    }
    let mut copies = BTreeMap::new();
    let mut reader = byte_restarts::Interval::default();
    let mut failure = None;
    let mut starts = Vec::new();
    let mut offset = d.start;
    for (k, &run) in runs.iter().enumerate() {
        starts.push(offset);
        offset += run.len() + 2;
        let count = (d.n - k * ri).min(ri);
        if !d.valid && reader.boundary(run, &r.sh, count) != Some(run.len()) {
            if count != ri || failure.replace(k).is_some() {
                return None;
            }
            continue;
        }
        if count == ri && run.len() >= 40 {
            *copies.entry(run).or_insert(0usize) += 1;
        }
    }
    if !d.valid && failure.is_none() {
        return None;
    }
    let mut work = 8usize << 20;
    let mut found = None;
    for (&expected, &votes) in copies.iter().filter(|(_, n)| **n >= 2) {
        for (k, &run) in runs[..full].iter().enumerate() {
            if failure.is_some_and(|j| j != k) || run.len() != expected.len() {
                continue;
            }
            work = work.checked_sub(run.len())?;
            if run == expected || copies.get(run).is_some_and(|n| *n > 1) {
                continue;
            }
            let Some(change) = passage(run, expected, d.valid, votes) else {
                continue;
            };
            if found.replace((k, expected, change)).is_some() {
                return None;
            }
        }
    }
    let (k, expected, change) = found?;
    if let Passage::Overwrite(span) = change {
        if !necessary(r, runs[k], expected, span) {
            return None;
        }
    }
    let mut bytes = r.data.as_ref().clone();
    let start = starts[k];
    bytes[start..start + expected.len()].copy_from_slice(expected);
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || motifs::encode(&fixed, &fixed.d.coef_array())? != bytes
    {
        return None;
    }
    byte_evidence::score(&fixed)?;
    if d.valid && !supported(r, k, &fixed) {
        return None;
    }
    Some(bytes)
}
