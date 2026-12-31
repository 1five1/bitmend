use super::{
    bit_consensus, byte_evidence, byte_repair, byte_restarts, edit_vote, motifs,
    scan::{dct_basis, idct_block, Block},
    Repairer,
};
use crate::numpy::mm8;
use std::collections::BTreeMap;

pub(super) struct Pair {
    pub first: Vec<u8>,
    pub bytes: Vec<u8>,
    pub flips: [(usize, u8); 2],
}

#[derive(Clone, Copy)]
struct Hit {
    group: usize,
    donor: usize,
    at: usize,
    mask: u8,
}

fn one_bit(a: &[u8], b: &[u8]) -> Option<(usize, u8)> {
    if a.len() != b.len() {
        return None;
    }
    let mut changes = a.iter().zip(b).enumerate().filter(|(_, (x, y))| x != y);
    let (at, (&x, &y)) = changes.next()?;
    let mask = x ^ y;
    if !mask.is_power_of_two()
        || changes.next().is_some()
        || x == 255
        || y == 255
        || at < 8
        || a.len() - at <= 8
        || a[at - 1] == 255
    {
        return None;
    }
    Some((at, mask))
}

fn locate(r: &Repairer) -> Option<[Hit; 2]> {
    let mut bad = r.d.iv.iter().filter(|iv| !iv.valid);
    let failed = bad.next()?.k;
    if bad.next().is_some() {
        return None;
    }
    let runs = motifs::restart_runs(r)?;
    let full = r.d.n / r.d.hdr().ri;
    if failed >= full || full < 5 || full > runs.len() {
        return None;
    }
    let mut groups = BTreeMap::new();
    let mut reader = byte_restarts::Interval::default();
    let mut start = Vec::new();
    let mut pos = r.d.start;
    for (i, &row) in runs[..full].iter().enumerate() {
        start.push(pos);
        pos += row.len() + 2;
        if !(48..=4096).contains(&row.len()) {
            continue;
        }
        if i == failed {
            if reader.boundary(row, &r.sh, r.d.hdr().ri) == Some(row.len()) {
                return None;
            }
            continue;
        }
        groups.entry(row).or_insert((i, 0usize)).1 += 1;
    }
    let mut hits = [None; 2];
    let mut budget = 4usize << 20;
    for (pattern, (donor, votes)) in groups.iter() {
        if *votes < 2 || pattern.windows(2).filter(|w| w[0] != w[1]).take(8).count() < 8 {
            continue;
        }
        for (i, &row) in runs[..full].iter().enumerate() {
            if pattern.len() != row.len() {
                continue;
            }
            budget = budget.checked_sub(row.len())?;
            let Some((at, mask)) = one_bit(row, pattern) else {
                continue;
            };
            let slot = usize::from(i != failed);
            if slot == 1 && (*votes < 3 || groups.get(row)?.1 != 1) {
                return None;
            }
            if hits[slot]
                .replace(Hit {
                    group: i,
                    donor: *donor,
                    at: start[i] + at,
                    mask,
                })
                .is_some()
            {
                return None;
            }
        }
    }
    Some([hits[0]?, hits[1]?])
}

fn two_levels(old: &Block, fixed: &Block, q: &Block, k: usize) -> bool {
    let mut held_out = *old;
    held_out[k] = 0.;
    let pixels = idct_block(&held_out, q);
    let (min, max) = pixels
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(l, h), &p| {
            (l.min(p), h.max(p))
        });
    let gap = max - min;
    if gap < 48. || pixels.iter().any(|&p| (p - min).min(max - p) > 0.22 * gap) {
        return false;
    }
    let mask = pixels.map(|p| if p > (min + max) * 0.5 { 1. } else { 0. });
    let labels = |b: &Block| {
        idct_block(b, q)
            .iter()
            .zip(mask)
            .all(|(&p, label)| (p > (min + max) * 0.5) == (label == 1.))
    };
    if !(8.0..=56.0).contains(&mask.iter().sum::<f32>()) || !labels(old) || !labels(fixed) {
        return false;
    }
    let a = dct_basis();
    let spectrum = mm8(&mm8(a, true, &mask, false), false, a, false);
    let (mut lo, mut hi) = (0.6 * f64::from(gap), 255f64);
    let mut witnesses = 0;
    for j in 1..64 {
        if j == k {
            continue;
        }
        let val = f64::from(old[j] * q[j]);
        let delta = 0.5 * f64::from(q[j]) + 0.375;
        let slope = f64::from(spectrum[j]);
        if slope.abs() < 1e-5 {
            if val.abs() > delta {
                return false;
            }
            continue;
        }
        witnesses += usize::from(old[j] != 0.);
        let a = (val - delta) / slope;
        let b = (val + delta) / slope;
        lo = lo.max(a.min(b));
        hi = hi.min(a.max(b));
        if lo > hi {
            return false;
        }
    }
    if witnesses < 6 || hi - lo > 0.1 * lo {
        return false;
    }
    let estimate = |contrast: f64| contrast * f64::from(spectrum[k]);
    [lo, hi]
        .into_iter()
        .all(|x| (estimate(x) - f64::from(fixed[k] * q[k])).abs() + 0.375 < 0.5 * f64::from(q[k]))
        && (fixed[k] - old[k]).abs() >= 2.
}

fn independent(before: &Repairer, after: &Repairer, hit: Hit, anchor: usize) -> Option<()> {
    if !byte_repair::complete(before)
        || before.d.blk_pos != after.d.blk_pos
        || before.d.dc != after.d.dc
        || bit_consensus::amplitudes(before, hit.at)? & hit.mask == 0
    {
        return None;
    }
    let iv = &before.d.iv[hit.group];
    let mut changed = (iv.m0 as usize * before.ns..iv.m1 as usize * before.ns)
        .filter(|&g| before.pix[g] != after.pix[g]);
    let g = changed.next()?;
    if changed.next().is_some() {
        return None;
    }
    let geo = before.geo();
    if geo.blk_comp[g] != 0 || (geo.blk_bx[g] + 1) * 8 > geo.x || (geo.blk_by[g] + 1) * 8 > geo.y {
        return None;
    }
    let donor = g - iv.m0 as usize * before.ns + before.d.iv[hit.donor].m0 as usize * before.ns;
    let runs = motifs::restart_runs(before)?;
    let visible = |idx: usize| {
        let j = idx * before.d.hdr().ri * before.ns + (g - iv.m0 as usize * before.ns);
        j < before.pix.len() && (geo.blk_bx[j] + 1) * 8 <= geo.x && (geo.blk_by[j] + 1) * 8 <= geo.y
    };
    if runs
        .iter()
        .enumerate()
        .filter(|(idx, bytes)| **bytes == runs[hit.donor] && *idx != anchor && visible(*idx))
        .take(3)
        .count()
        < 3
    {
        return None;
    }
    let old = before.d.coef_block(g);
    let fixed = after.d.coef_block(g);
    let mut changes = (1..64).filter(|&k| old[k] != fixed[k]);
    let k = changes.next()?;
    if changes.next().is_some()
        || old[k] == 0.
        || fixed[k] == 0.
        || before.d.coef_block(donor) != fixed
    {
        return None;
    }
    if !before.impossible_blocks(&[g], &before.pix[g..=g])
        && !two_levels(&old, &fixed, &before.qt[0], k)
    {
        return None;
    }
    Some(())
}

pub(super) fn repair(r: &Repairer) -> Option<Pair> {
    if r.d.valid
        || r.d.hdr().ri == 0
        || !(5..=128).contains(&r.d.iv.len())
        || r.d.eoi != r.data.len().checked_sub(2)
        || r.data.len() > 2 << 20
        || r.pix.len() > 4096
        || r.max_tries < 2
        || !matches!(r.geo().ncomp, 1 | 3)
        || (r.geo().ncomp == 3
            && (r.geo().hv[0] != (r.geo().hmax, r.geo().vmax)
                || !r.d.hdr().allow_ycbcr
                || r.geo().hv[1..] != [(1, 1), (1, 1)]))
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !r
            .d
            .hdr()
            .scan
            .iter()
            .map(|s| s.id)
            .eq(1..=r.geo().ncomp as u8)
    {
        return None;
    }
    let [a, b] = locate(r)?;
    let mut first = r.data.as_ref().clone();
    first[a.at] ^= a.mask;
    let mid = byte_repair::decode(&first).ok()??;
    if !byte_repair::complete(&mid) || motifs::encode(&mid, &mid.d.coef_array())? != first {
        return None;
    }
    let mut bytes = first.clone();
    bytes[b.at] ^= b.mask;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || edit_vote::contradiction(&fixed)
        || motifs::encode(&fixed, &fixed.d.coef_array())? != bytes
    {
        return None;
    }
    independent(&mid, &fixed, b, a.group)?;
    byte_evidence::score(&fixed)?;
    Some(Pair {
        first,
        bytes,
        flips: [a, b].map(|h| (h.at, h.mask.leading_zeros() as u8)),
    })
}
