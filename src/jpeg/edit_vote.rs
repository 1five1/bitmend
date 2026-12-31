mod guard;
mod recover;
pub(super) use guard::guard;
pub(super) use recover::{contradiction, eligible, recover, recover_hidden};

use super::{
    byte_repair::Interval,
    repair::Repairer,
    scan::{dct_basis, Block, HuffTable, ZIGZAG},
};
use crate::{byte_repair::Edit, numpy::mm8};
use std::{cmp::Reverse, collections::BinaryHeap};

fn optimal(freq: &[u32; 256], table: &HuffTable) -> bool {
    let mut q = BinaryHeap::new();
    for (i, &v) in freq.iter().enumerate() {
        if v > 0 {
            q.push((Reverse(v), i));
        }
    }
    if q.is_empty() || q.len() != table.vals.len() {
        return false;
    }
    q.push((Reverse(1), 256));
    let mut depths = [0usize; 257];
    let mut next = [None; 257];
    while q.len() > 1 {
        let (Reverse(a), i) = q.pop().unwrap();
        let (Reverse(b), j) = q.pop().unwrap();
        let mut node = i;
        loop {
            depths[node] += 1;
            if let Some(n) = next[node] {
                node = n;
            } else {
                break;
            }
        }
        next[node] = Some(j);
        node = j;
        loop {
            depths[node] += 1;
            if let Some(n) = next[node] {
                node = n;
            } else {
                break;
            }
        }
        q.push((Reverse(a + b), i));
    }
    let mut counts = [0i16; 257];
    for d in depths {
        counts[d] += 1;
    }
    for d in (17..=256).rev() {
        while counts[d] > 0 {
            let Some(k) = (1..d - 1).rev().find(|&k| counts[k] > 0) else {
                return false;
            };
            counts[d] -= 2;
            counts[d - 1] += 1;
            counts[k] -= 1;
            counts[k + 1] += 2;
        }
    }
    let Some(k) = (1..=16).rev().find(|&k| counts[k] > 0) else {
        return false;
    };
    counts[k] -= 1;
    if !counts[1..=16]
        .iter()
        .zip(table.bits)
        .all(|(&a, b)| a == i16::from(b))
    {
        return false;
    }
    let mut syms: Vec<_> = (0..256).filter(|&k| depths[k] > 0).collect();
    syms.sort_unstable_by_key(|&k| (depths[k], k));
    syms.iter().zip(&table.vals).all(|(&a, &b)| a == b as usize)
}

fn category(v: i64) -> usize {
    (64 - v.unsigned_abs().leading_zeros()) as usize
}

#[derive(Clone)]
struct Histogram {
    dc: [[u32; 12]; 4],
    ac: [[u32; 256]; 4],
}

impl Histogram {
    fn base(r: &Repairer, exclude: std::ops::Range<usize>) -> Option<Self> {
        let hdr = r.d.hdr();
        if hdr.scan.len() > 4
            || hdr.scan.iter().any(|s| {
                s.td >= 4
                    || s.ta >= 4
                    || hdr.ac[s.ta as usize]
                        .as_ref()
                        .is_none_or(|t| t.vals.len() >= 162)
            })
        {
            return None;
        }
        let mut h = Self {
            dc: [[0; 12]; 4],
            ac: [[0; 256]; 4],
        };
        let mut pred = [0i64; 4];
        let mut packed = &r.d.ac[..];
        for g in 0..r.pix.len() {
            if hdr.ri != 0 && g % (hdr.ri * r.ns) == 0 {
                pred.fill(0);
            }
            if exclude.contains(&g) {
                continue;
            }
            if !r.d.known[g] {
                return None;
            }
            let si = r.geo().blk_comp[g];
            let slot = &hdr.scan[si];
            let dc = r.d.dc[g];
            *h.dc[slot.td as usize].get_mut(category(dc - pred[si]))? += 1;
            pred[si] = dc;
            let table = &mut h.ac[slot.ta as usize];
            let mut start = 1;
            while let Some((&code, tail)) = packed.split_first() {
                let block = (code >> 17) as usize;
                if block > g {
                    break;
                }
                packed = tail;
                if block < g {
                    continue;
                }
                let pos = ((code >> 11) & 63) as usize;
                let zeros = pos.checked_sub(start)?;
                let value = (code & 2047) - 1024;
                table[240] += (zeros / 16) as u32;
                table[(zeros % 16) * 16 + category(value)] += 1;
                start = pos + 1;
            }
            if start < 64 {
                table[0] += 1;
            }
        }
        Some(h)
    }
    fn matches(&self, r: &Repairer) -> bool {
        self.matches_changed(r, None)
    }

    fn matches_changed(&self, r: &Repairer, prior: Option<(&Self, u8)>) -> bool {
        let hdr = r.d.hdr();
        let mut checked = [false; 8];
        for slot in &hdr.scan {
            let (d, a) = (slot.td as usize, slot.ta as usize);
            if !checked[d] {
                if !self.table_matches(r, prior, d) {
                    return false;
                }
                checked[d] = true;
            }
            if !checked[4 + a] {
                if !self.table_matches(r, prior, 4 + a) {
                    return false;
                }
                checked[4 + a] = true;
            }
        }
        true
    }

    fn table_matches(&self, r: &Repairer, prior: Option<(&Self, u8)>, index: usize) -> bool {
        let hdr = r.d.hdr();
        if let Some((old, passed)) = prior {
            let same = if index < 4 {
                old.dc[index] == self.dc[index]
            } else {
                old.ac[index - 4] == self.ac[index - 4]
            };
            if same {
                return passed & (1 << index) != 0;
            }
        }
        if index < 4 {
            let mut counts = [0; 256];
            counts[..12].copy_from_slice(&self.dc[index]);
            optimal(&counts, hdr.dc[index].as_ref().unwrap())
        } else {
            optimal(&self.ac[index - 4], hdr.ac[index - 4].as_ref().unwrap())
        }
    }

    fn table_results(&self, r: &Repairer) -> u8 {
        let mut done = 0;
        let mut passed = 0;
        for s in &r.d.hdr().scan {
            for index in [s.td as usize, 4 + s.ta as usize] {
                let bit = 1 << index;
                if done & bit == 0 && self.table_matches(r, None, index) {
                    passed |= bit;
                }
                done |= bit;
            }
        }
        passed
    }
    fn with_patch(&self, r: &Repairer, dc: &[i64], pixels: &[Block]) -> Option<Self> {
        let mut h = self.clone();
        let a = dct_basis();
        let mut pred = [0i64; 4];
        for (g, (&value, pix)) in dc.iter().zip(pixels).enumerate() {
            let si = r.geo().slot_comp[g % r.ns];
            let slot = &r.d.hdr().scan[si];
            *h.dc[slot.td as usize].get_mut(category(value - pred[si]))? += 1;
            pred[si] = value;
            let table = &mut h.ac[slot.ta as usize];
            let b = mm8(&mm8(a, true, pix, false), false, a, false);
            let mut z = 0usize;
            for &k in &ZIGZAG[1..] {
                let v = (b[k] / r.qt[si][k]).round() as i64;
                if v == 0 {
                    z += 1;
                    continue;
                }
                table[240] += (z / 16) as u32;
                let n = category(v);
                if n > 10 {
                    return None;
                }
                table[(z % 16) * 16 + n] += 1;
                z = 0;
            }
            if z > 0 {
                table[0] += 1;
            }
        }
        Some(h)
    }
}

pub(super) fn compatible(r: &Repairer, iv: &Interval, edit: &Edit) -> bool {
    let start = iv.mcu * r.ns;
    let Some(hist) = Histogram::base(r, start..start + iv.count * r.ns) else {
        return true;
    };
    iv.decode_interval(r, edit)
        .and_then(|(dc, px)| hist.with_patch(r, &dc, &px))
        .is_some_and(|h| h.matches(r))
}

pub(super) fn consistency(r: &Repairer) -> Option<bool> {
    if !r.d.valid {
        return None;
    }
    Some(Histogram::base(r, 0..0)?.matches(r))
}

pub(super) fn boundaries(r: &Repairer, iv: &Interval, px: &[Block]) -> Option<[f64; 5]> {
    let geo = r.geo();
    let start = iv.mcu * r.ns;
    let stop = start + px.len();
    let sample = |i: usize| {
        if (start..stop).contains(&i) {
            Some(&px[i - start])
        } else if r.d.known[i] {
            Some(&r.pix[i])
        } else {
            None
        }
    };
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let mut sums = [0.; 5];
    let noise: Vec<_> = (0..r.qt.len())
        .map(|si| f64::from(r.noise_base(si)))
        .collect();
    for g in start..stop {
        let si = geo.blk_comp[g];
        let (h, v) = geo.hv[si];
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let width = (geo.x * h).div_ceil(hm);
        let height = (geo.y * v).div_ceil(vm);
        let across = r.ns - h + 1;
        let down = r.ns * geo.mcux - (v - 1) * h;
        let w = width.saturating_sub(x * 8);
        let t = height.saturating_sub(y * 8);
        if w == 0 || t == 0 {
            continue;
        }
        let p = sample(g)?;
        let mut accumulate = |a: &Block, b: &Block, stride: usize, len: usize| {
            for i in 0..len.min(8) {
                let first = i * (8 / stride);
                let last = first + 7 * stride;
                let jump = f64::from(b[first] - a[last]);
                let left = f64::from(a[last] - a[last - stride]);
                let right = f64::from(b[first + stride] - b[first]);
                let floor = noise[si];
                let raw = jump.abs() / floor;
                sums[0] += raw;
                sums[1] += raw * raw;
                sums[2] += raw.ln_1p();
                sums[3] += ((jump - 0.5 * (left + right)).abs() / floor).ln_1p();
                sums[4] += ((jump - left).abs() / (floor + left.abs())).ln_1p()
                    + ((jump - right).abs() / (floor + right.abs())).ln_1p();
            }
        };
        if x > 0 && w > 1 {
            let left = g - if x % h == 0 { across } else { 1 };
            accumulate(sample(left)?, p, 1, t);
        }
        if y > 0 && t > 1 {
            let above = g - if y % v == 0 { down } else { h };
            accumulate(sample(above)?, p, 8, w);
        }
        if w > 9 && (x + 1) % h == 0 && g + across >= stop {
            accumulate(p, sample(g + across)?, 1, t);
        }
        if t > 9 && (y + 1) % v == 0 && g + down >= stop {
            accumulate(p, sample(g + down)?, 8, w);
        }
    }
    sums.iter().all(|v| v.is_finite()).then_some(sums)
}

fn surplus(r: &Repairer, iv: &Interval, order: &[&(Edit, f64)]) -> Option<Edit> {
    let (pick, score) = order[0];
    let n = pick.remove.len();
    if !(2..=16).contains(&n) || order.len() < 3 || iv.count * r.ns > 4096 {
        return None;
    }
    let gap = order[1].1 - score;
    let normal = super::byte_evidence::MIN_MARGIN;
    if gap < normal / 3.
        || order[1..]
            .iter()
            .any(|(e, s)| (!e.insert.is_empty() || e.remove.len() < n) && s - score < normal)
    {
        return None;
    }
    let start = iv.mcu * r.ns;
    let (dc, px) = iv.decode_interval(r, pick)?;
    if let Some(hist) = Histogram::base(r, start..start + px.len()) {
        if !hist.with_patch(r, &dc, &px)?.matches(r) {
            return None;
        }
    } else {
        if n > 8
            || gap < normal / 2.
            || order[1..]
                .iter()
                .any(|(e, _)| !e.insert.is_empty() || e.remove.len() < n)
        {
            return None;
        }
    }
    let geo = r.geo();
    if geo.ncomp == 3
        && r.d.hdr().allow_ycbcr
        && geo.hv[1..] == [(1, 1), (1, 1)]
        && r.d.hdr().scan.iter().map(|c| c.id).eq([1, 2, 3])
    {
        let (h, v) = geo.hv[0];
        if !matches!((h, v), (1, 1) | (2, 1) | (2, 2)) {
            return None;
        }
        let tables: Vec<_> = geo.slot_comp.iter().map(|&si| r.qt[si]).collect();
        for frame in px.chunks_exact(r.ns) {
            if super::color::rgb_overflow(frame, h, v) > 1.
                && super::color::rgb_conflicts(frame, &tables, h, v)
            {
                return None;
            }
        }
    }
    let best = boundaries(r, iv, &px)?;
    let end = order
        .partition_point(|(_, s)| s - score <= normal * 2.)
        .max(2);
    if end > 64 || end * px.len() > 65536 {
        return None;
    }
    for (other, _) in &order[1..end] {
        let (_, blocks) = iv.decode_interval(r, other)?;
        let test = boundaries(r, iv, &blocks)?;
        if test.iter().zip(best).any(|(other, x)| *other <= x) {
            return None;
        }
    }
    Some(pick.clone())
}

pub(super) fn choose(r: &Repairer, iv: &Interval, scored: &[(Edit, f64)]) -> Option<Edit> {
    if scored.len() < 2 || scored.iter().any(|(_, score)| !score.is_finite()) {
        return None;
    }
    let mut order: Vec<_> = scored.iter().collect();
    order.sort_by(|a, b| a.1.total_cmp(&b.1));
    let (pick, score) = order[0];
    if pick.insert.is_empty() {
        return surplus(r, iv, &order);
    }
    if pick.remove.is_empty() || pick.insert.len() != pick.remove.len() {
        return None;
    }
    let lead = order[1].1 - score;
    if lead < 6. {
        return None;
    }
    let end = order.partition_point(|(_, s)| s - score <= super::byte_evidence::MIN_MARGIN);
    let blocks = iv.count * r.ns;
    if end < 2 || end > 128 || blocks > 65_536 / end {
        return None;
    }
    let start = iv.mcu * r.ns;
    let base = Histogram::base(r, start..start + blocks);
    let (dc, px) = iv.decode_interval(r, pick)?;
    let optimized = if let Some(hist) = &base {
        if !hist.with_patch(r, &dc, &px)?.matches(r) {
            return None;
        }
        true
    } else {
        false
    };
    let best = boundaries(r, iv, &px)?;
    let mut sole_table_match = optimized;
    for (other, _) in &order[1..end] {
        let (d, p) = iv.decode_interval(r, other)?;
        let scores = boundaries(r, iv, &p)?;
        if (0..5).any(|i| scores[i] <= best[i]) {
            return None;
        }
        if sole_table_match {
            sole_table_match = !base.as_ref()?.with_patch(r, &d, &p)?.matches(r);
        }
    }
    if pick.insert.len() == 1 && lead < 12. && !sole_table_match {
        return None;
    }
    Some(pick.clone())
}
