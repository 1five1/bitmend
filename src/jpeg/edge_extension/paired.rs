use super::*;
use crate::jpeg::scan::idct_block;

fn aligned_options(
    r: &Repairer,
    checks: &Checks,
    g: usize,
    tries: &mut i64,
) -> Option<Vec<(usize, u8)>> {
    let (bits, coeff, work) = r.aligned_ac_options(g, r.raw_index());
    *tries += work;
    if *tries > r.max_tries {
        return None;
    }
    let q = &r.qt[r.geo().blk_comp[g]];
    let mut options = Vec::new();
    for ((at, bit), block) in bits.into_iter().zip(coeff) {
        if r.data[at] == 255
            || r.data[at] ^ (128 >> bit) == 255
            || checks.excess(r, g, &block) > 1e-5
        {
            continue;
        }
        let pix = idct_block(&block, q);
        if !r.impossible_blocks(&[g], std::slice::from_ref(&pix)) {
            options.push((at, bit));
        }
    }
    (!options.is_empty()).then_some(options)
}

pub(super) fn isolated(r: &Repairer, g: usize, other: usize, mut candidate: Block) -> Block {
    let geo = r.geo();
    let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
    let (u, v) = (geo.blk_bx[other], geo.blk_by[other]);
    let (stride, start) = if x == u && y.abs_diff(v) == 1 {
        (8, if y < v { 6 } else { 0 })
    } else if y == v && x.abs_diff(u) == 1 {
        (1, if x < u { 6 } else { 0 })
    } else {
        return candidate;
    };
    for i in 0..8 {
        for j in start..start + 2 {
            let k = i * (8 / stride) + j * stride;
            candidate[k] = r.pix[g][k];
        }
    }
    candidate
}

pub(super) fn paired(
    r: &Repairer,
    checks: &Checks,
    first: usize,
    last: usize,
    tries: &mut i64,
) -> Option<Pair> {
    if first / r.ns == last / r.ns || r.geo().blk_comp[first] != r.geo().blk_comp[last] {
        return None;
    }
    let si = r.geo().blk_comp[first];
    let side = checks.sides[si].iter().find(|s| {
        [first, last]
            .iter()
            .all(|&g| s.covers(r, g) && s.excess(&r.d.coef_block(g)) >= 3.)
    })?;
    let mut peers = 0;
    for &g in &checks.edge {
        if g == first || g == last {
            continue;
        }
        let b = r.d.coef_block(g);
        if checks.excess(r, g, &b) > 1e-5 {
            return None;
        }
        if r.geo().blk_comp[g] == si && side.covers(r, g) && b[1..].iter().any(|&x| x != 0.) {
            peers += 1;
        }
    }
    if peers < 3 {
        return None;
    }
    let left = aligned_options(r, checks, first, tries)?;
    let right = aligned_options(r, checks, last, tries)?;
    let count = left.len().checked_mul(right.len())?;
    if count > (65536 / r.pix.len()).min(32) || *tries + count as i64 > r.max_tries {
        return None;
    }
    if edit_vote::contradiction(r) {
        return None;
    }
    let mut winner = None;
    for &a in &left {
        for &b in &right {
            if a.0 == b.0 {
                return None;
            }
            *tries += 1;
            let mut bytes = r.data.as_ref().clone();
            for (at, bit) in [a, b] {
                bytes[at] ^= 128 >> bit;
            }
            let check = byte_repair::decode(&bytes).ok()??;
            if !byte_repair::complete(&check)
                || check.d.dc != r.d.dc
                || check.d.blk_pos != r.d.blk_pos
                || edit_vote::consistency(&check) == Some(false)
                || (0..r.pix.len()).any(|g| g != first && g != last && r.pix[g] != check.pix[g])
                || checks
                    .edge
                    .iter()
                    .any(|&g| checks.excess(&check, g, &check.d.coef_block(g)) > 1e-5)
                || check.first_conflict().is_some()
                || motifs::encode(&check, &check.d.coef_array())? != bytes
            {
                continue;
            }
            if winner.replace(([a, b], check)).is_some() {
                return None;
            }
        }
    }
    let (flips, check) = winner?;
    let full = byte_repair::Interval {
        offset: r.d.start,
        end: r.d.eoi?,
        mcu: 0,
        count: r.d.n,
    };
    let original = edit_vote::boundaries(r, &full, &r.pix)?;
    let mut scratch = r.pix.clone();
    for (g, other) in [(first, last), (last, first)] {
        if r.impossible_blocks(&[g], &r.pix[g..=g]) {
            continue;
        }
        scratch[g] = isolated(r, g, other, check.pix[g]);
        let local = edit_vote::boundaries(r, &full, &scratch)?;
        scratch[g] = r.pix[g];
        if original.iter().zip(local).filter(|(a, b)| **a > *b).count() < 4
            || (original[2] - local[2] < 1. && edit_vote::consistency(r) != Some(false))
        {
            return None;
        }
    }
    let score = byte_evidence::score(&check)?;
    if r.first_conflict().is_none() && byte_evidence::score(r)? - score < 4. {
        return None;
    }
    Some(Pair {
        bytes: check.data.as_ref().clone(),
        flips,
    })
}
