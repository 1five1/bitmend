use super::{
    byte_evidence, byte_repair, byte_restarts, edge_extension::Side, edit_vote, motifs,
    scan::Block, Repairer,
};
use std::ops::Range;

const LIMIT: &str = "JPEG interchange verification exceeded its work limit";
const CONFLICT: &str = "competing JPEG interchange explanations";

fn exchange(raw: &[u8], proposed: &[u8]) -> Option<Range<usize>> {
    if raw.len() != proposed.len() {
        return None;
    }
    let mut changes = raw
        .iter()
        .zip(proposed)
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let lo = changes.next()?.0;
    let hi = changes.next_back()?.0 + 1;
    let size = hi - lo;
    if !(2..=16).contains(&size) || size % 2 != 0 || lo < 8 || hi + 4 > raw.len() {
        return None;
    }
    let (a, b) = raw[lo..hi].split_at(size / 2);
    let (c, d) = proposed[lo..hi].split_at(size / 2);
    if a != d || b != c || raw[lo..hi].contains(&255) || raw[lo - 1] == 255 {
        return None;
    }
    let distance: u32 = a.iter().zip(b).map(|(x, y)| (x ^ y).count_ones()).sum();
    (distance >= 3).then_some(lo..hi)
}

fn source(blocks: &[Block], stride: usize, row: usize, x: usize, slots: usize) -> Option<usize> {
    let start = row * stride + x * slots;
    let anchor = &blocks[start - 2 * slots..start];
    let mut source = None;
    let mut count = 0;
    let mut above = false;
    let mut below = false;
    for (i, other) in blocks.chunks_exact(stride).enumerate() {
        if i == row || &other[(x - 2) * slots..x * slots] != anchor {
            continue;
        }
        let from = i * stride + x * slots;
        let n = stride - x * slots;
        if let Some(old) = source {
            if blocks[old..old + n] != blocks[from..from + n] {
                return None;
            }
        }
        source = Some(from);
        above |= i < row;
        below |= i > row;
        count += 1;
    }
    source.filter(|_| count >= 3 && above && below)
}

fn plausible(r: &Repairer) -> bool {
    byte_repair::complete(r)
        && r.first_conflict().is_none()
        && edit_vote::consistency(r) != Some(false)
        && !edit_vote::contradiction(r)
        && byte_evidence::score(r).is_some()
}

fn shorter(r: &Repairer, fixed: &Repairer, row: usize, span: Range<usize>) -> bool {
    let mid = span.start + span.len() / 2;
    for half in [span.start..mid, mid..span.end] {
        let mut data = r.data.as_ref().clone();
        data[half.clone()].copy_from_slice(&fixed.data[half]);
        let alt = Repairer::from_shared(data, r.sh.clone(), false);
        if !plausible(&alt) {
            continue;
        }
        let geo = r.geo();
        if geo.ncomp != 1 || r.data.get(6..11) != Some(b"JFIF\0") {
            return true;
        }
        let Some(edge) = Side::new(geo.x, 1, false, &r.qt[0]) else {
            return true;
        };
        let right = |i: usize| (i + 1) * geo.mcux - 1;
        if (0..geo.mcuy).any(|i| edge.excess(&fixed.d.coef_block(right(i))) > 1e-5)
            || edge.excess(&alt.d.coef_block(right(row))) <= 1e-5
        {
            return true;
        }
    }
    false
}

pub(super) fn resolve(r: &Repairer) -> Result<Option<Vec<u8>>, &'static str> {
    let d = &r.d;
    let geo = r.geo();
    let w = geo.mcux;
    if d.valid
        || d.hdr().ri != w
        || !(3..=64).contains(&w)
        || !(4..=128).contains(&geo.mcuy)
        || d.iv.len() != geo.mcuy
        || d.iv.len() != d.intervals.len()
        || d.eoi != r.data.len().checked_sub(2)
        || !d.bogus.is_empty()
        || !matches!(geo.ncomp, 1 | 3)
        || r.pix.len() > 2048
        || r.data.len() > 512 << 10
    {
        return Ok(None);
    }
    let mut bad = d.iv.iter().filter(|v| !v.valid);
    let Some(iv) = bad.next() else {
        return Ok(None);
    };
    let height = if geo.ncomp == 1 { 8 } else { 8 * geo.vmax };
    let rows = geo.y / height;
    let row = iv.k;
    if row == 0 || row + 1 >= rows || rows < 4 || bad.next().is_some() {
        return Ok(None);
    }
    let Some(runs) = motifs::restart_runs(r) else {
        return Ok(None);
    };
    let raw = runs[row];
    if !(24..=4096).contains(&raw.len()) || byte_restarts::valid_with_fill(&r.data, &r.sh) {
        return Ok(None);
    }
    let at = d.start + runs[..row].iter().map(|p| p.len() + 2).sum::<usize>();
    let end = at + raw.len();
    let stride = w * r.ns;
    let mut blocks = d.coef_array();
    let last = (row + 1) * stride;
    let mut winner = None;
    let mut budget = 16usize
        .min((8 << 20) / r.data.len())
        .min(16384 / blocks.len());
    for x in 2..w {
        let first = row * stride + x * r.ns;
        if !d.known[first - 2 * r.ns..first].iter().all(|&v| v) {
            continue;
        }
        let Some(from) = source(&blocks[..rows * stride], stride, row, x, r.ns) else {
            continue;
        };
        if blocks[first..first + r.ns] == blocks[from..from + r.ns]
            && d.known[first..first + r.ns].iter().all(|&v| v)
            && d.blk_pos[first + r.ns] >= 0
            && first + r.ns < last
        {
            continue;
        }
        budget = budget.checked_sub(1).ok_or(LIMIT)?;
        let saved = blocks[first..last].to_vec();
        blocks.copy_within(from..from + last - first, first);
        let predicted = motifs::encode(r, &blocks);
        blocks[first..last].copy_from_slice(&saved);
        let Some(bytes) = predicted else { continue };
        if bytes.len() != r.data.len()
            || bytes[..at] != r.data[..at]
            || bytes[end..] != r.data[end..]
        {
            continue;
        }
        let Some(span) = exchange(raw, &bytes[at..end]) else {
            continue;
        };
        let fixed = Repairer::from_shared(bytes, r.sh.clone(), false);
        if !plausible(&fixed) {
            continue;
        }
        let p = fixed.d.u_of(at + span.start) * 8;
        let q = (fixed.d.u_of(at + span.end - 1) + 1) * 8;
        if p < fixed.d.blk_pos[first]
            || q + 24 > fixed.d.iv[row].end_pos
            || p >= fixed.ac_block_stop(first + r.ns - 1)
            || p - fixed.d.blk_pos[first - 2 * r.ns] < 64
        {
            continue;
        }
        let (hx, hy) = if geo.ncomp == 1 {
            (1, 1)
        } else {
            (geo.hmax, geo.vmax)
        };
        if (first..last)
            .take_while(|&g| fixed.d.blk_pos[g] < q)
            .any(|g| {
                let (dx, dy) = geo.hv[geo.blk_comp[g]];
                fixed.ac_block_stop(g) > p
                    && (8 * geo.blk_bx[g] * hx >= geo.x * dx
                        || 8 * geo.blk_by[g] * hy >= geo.y * dy)
            })
        {
            continue;
        }
        let restored = fixed.d.coef_array();
        if restored[first..last] != blocks[from..from + last - first]
            || restored[first - 2 * r.ns..first] != blocks[first - 2 * r.ns..first]
            || restored[first..first + r.ns]
                .iter()
                .flat_map(|v| &v[1..])
                .filter(|&&v| v != 0.)
                .count()
                < 8
            || motifs::encode(&fixed, &restored).as_deref() != Some(fixed.data.as_slice())
        {
            continue;
        }
        if shorter(r, &fixed, row, at + span.start..at + span.end) {
            return Err(CONFLICT);
        }
        if winner
            .as_ref()
            .is_some_and(|v: &Vec<u8>| v.as_slice() != fixed.data.as_slice())
        {
            return Err(CONFLICT);
        }
        winner = Some(fixed.data.as_ref().clone());
    }
    Ok(winner)
}
