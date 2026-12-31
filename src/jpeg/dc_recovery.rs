use super::{bit_consensus, byte_evidence, byte_repair, edit_vote, feasible, scan::ext, Repairer};
use crate::byte_repair::Edit;
use std::ops::Range;

struct Plane<'a> {
    r: &'a Repairer,
    si: usize,
    first_slot: usize,
    width: usize,
    height: usize,
}

impl Plane<'_> {
    fn index(&self, x: usize, y: usize) -> Option<usize> {
        if x >= self.width || y >= self.height {
            return None;
        }
        let geo = self.r.geo();
        let (h, v) = geo.hv[self.si];
        let m = (y / v) * geo.mcux + x / h;
        Some(m * self.r.ns + self.first_slot + (y % v) * h + x % h)
    }

    fn supports(&self, affected: Range<usize>, shift: f32) -> bool {
        let r = self.r;
        let geo = r.geo();
        let amount = shift.abs();
        let mut first = false;
        let mut agreeing_blocks = 0;
        let mut checked = 0;
        let mut total = [0f64; 2];
        for g in affected.clone() {
            if geo.blk_comp[g] != self.si {
                continue;
            }
            let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
            if self.index(x, y) != Some(g) {
                continue;
            }
            let mut agrees = false;
            for (other, stride, forward) in [
                (self.index(x.wrapping_sub(1), y), 1, false),
                (self.index(x + 1, y), 1, true),
                (self.index(x, y.wrapping_sub(1)), 8, false),
                (self.index(x, y + 1), 8, true),
            ] {
                let Some(neighbor) = other.filter(|n| !affected.contains(n)) else {
                    continue;
                };
                let a = &r.pix[g];
                let b = &r.pix[neighbor];
                let mut gain = [0f32; 2];
                for i in 0..8 {
                    let near = i * (8 / stride);
                    let far = near + 7 * stride;
                    let (ai, aj, bi, bj) = if forward {
                        (far, far - stride, near, near + stride)
                    } else {
                        (near, near + stride, far, far - stride)
                    };
                    let jump = a[ai] - b[bi];
                    let slope = ((a[ai] - a[aj]) + (b[bj] - b[bi])) * 0.5;
                    for (sum, residual) in gain.iter_mut().zip([jump, jump + slope]) {
                        *sum += residual.abs() - (residual + shift).abs();
                    }
                }
                for i in 0..2 {
                    total[i] += f64::from(gain[i]);
                }
                checked += 8;
                let supported = gain.iter().all(|&d| d >= 4. * amount);
                if g == affected.start && !supported {
                    return false;
                }
                agrees |= supported;
            }
            if agrees {
                first |= g == affected.start;
                agreeing_blocks += 1;
            }
        }
        first
            && agreeing_blocks >= 3
            && total
                .iter()
                .all(|&v| v >= 0.5 * f64::from(amount) * f64::from(checked))
    }
}

fn exclude_code_slips(
    r: &mut Repairer,
    interval: usize,
    first: usize,
    fixed: &Repairer,
) -> Option<()> {
    r.blkpos_init();
    let iv = &r.d.iv[interval];
    let raw = r.raw_index();
    let (start, end) = (iv.ub as usize, iv.ue as usize);
    let span = byte_repair::Interval {
        offset: r.d.start + *raw.get(start)?,
        end: if interval + 1 == r.d.iv.len() {
            r.d.eoi?
        } else {
            (r.d.start + *raw.get(end)?).checked_sub(2)?
        },
        mcu: iv.m0 as usize,
        count: (iv.m1 - iv.m0) as usize,
    };
    let limit = if first + 1 < iv.m1 as usize * r.ns {
        usize::try_from(r.d.blk_pos[first + 1]).ok()?
    } else {
        end * 8
    };
    let mut eval = byte_repair::Evaluator::new(&span, r);
    let bound = byte_evidence::score_range(fixed, span.mcu, span.mcu + span.count)?
        + byte_evidence::MIN_MARGIN;
    let mut work = 64usize << 20;
    let mut decoded = 262_144usize;
    let unit = span.count * r.ns * 64 + span.end.checked_sub(span.offset)?;
    let mut trial = None;
    for j in start..limit.div_ceil(8) {
        let offset = r.d.start + *raw.get(j)?;
        let old = r.data[offset];
        let free = bit_consensus::amplitudes(r, offset)?;
        for bit in 0..8 {
            let mask = 128 >> bit;
            let new = old ^ mask;
            if j * 8 + bit >= limit || (free & mask != 0 && old != 255 && new != 255) {
                continue;
            }
            let local = r.trial_flip(&mut trial, offset, bit as u8, (iv.m0, iv.m1));
            decoded = decoded.checked_sub(1 + local.nrec())?;
            match local.status {
                super::repair::Status::Pending => return None,
                super::repair::Status::Valid => {}
                _ => continue,
            }
            if local.shift == 0
                && local.g_sync.is_some_and(|g| g <= first as i64)
                && !local.any_delta()
            {
                continue;
            }
            work = work.checked_sub(unit)?;
            let edit = Edit {
                offset,
                remove: vec![old],
                insert: vec![new],
            };
            if eval.cost(&edit).is_some_and(|v| v <= bound)
                && edit_vote::compatible(r, &span, &edit)
            {
                return None;
            }
        }
    }
    Some(())
}

pub(super) fn repair(r: &mut Repairer, first: usize) -> Option<Vec<u8>> {
    if !byte_repair::complete(r) || r.pix.len() > 32768 || !matches!(r.geo().ncomp, 1 | 3) {
        return None;
    }
    let geo = r.geo();
    let si = geo.blk_comp[first];
    let interval = r.d.interval_of_mcu((first / r.ns) as i64);
    let (begin, stop) = r.d.iv_mcus[interval];
    let (begin, stop) = (begin as usize * r.ns, stop as usize * r.ns);
    let (h, v) = geo.hv[si];
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let plane = Plane {
        r,
        si,
        first_slot: geo.slot_comp.iter().position(|&j| j == si)?,
        width: geo.x * h / (8 * hm),
        height: geo.y * v / (8 * vm),
    };
    let mut impossible = 0;
    for g in first..stop {
        if geo.blk_comp[g] == si
            && plane.index(geo.blk_bx[g], geo.blk_by[g]) == Some(g)
            && r.impossible_blocks(&[g], &r.pix[g..=g])
        {
            impossible += 1;
            if impossible >= 2 {
                break;
            }
        }
    }
    if impossible < 2 {
        return None;
    }
    let q = r.qdc[si];
    let min_shift = 4. * r.noise_base(si);
    let mut lo = i64::MAX;
    let mut hi = i64::MIN;
    let mut candidate = None;
    let mut budget = 1_000_000usize;
    let raw = r.raw_index();
    for g in (begin..stop).rev() {
        if geo.blk_comp[g] != si {
            continue;
        }
        lo = lo.min(r.d.dc[g]);
        hi = hi.max(r.d.dc[g]);
        if g > first {
            continue;
        }
        let (end, width) = r.dc_amplitude(g);
        if width == 0 || width > 11 {
            continue;
        }
        let start = end - width;
        let value = (start..end).fold(0i64, |v, p| {
            (v << 1) + i64::from((r.d.buf[p / 8] >> (7 - p % 8)) & 1)
        });
        let original = ext(value, width as u32);
        for p in start..end {
            let delta = ext(value ^ (1 << (end - p - 1)), width as u32) - original;
            let shift = delta as f32 * q;
            if shift.abs() < min_shift
                || [lo, hi]
                    .iter()
                    .any(|&x| ((x + delta) as f32 * q + 0.5).abs() > 127.5 + q / 2. + 0.25 / 8.)
            {
                continue;
            }
            let offset = r.d.start + *raw.get(p / 8)?;
            let mask = 128 >> (p % 8);
            if r.data[offset] == 255 || r.data[offset] ^ mask == 255 {
                continue;
            }
            budget = budget.checked_sub(stop - g)?;
            if plane.supports(g..stop, shift)
                && candidate.replace((offset, mask, g, delta)).is_some()
            {
                return None;
            }
        }
    }
    let (offset, mask, from, delta) = candidate?;
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= mask;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.ac != r.d.ac
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.first_conflict().is_some()
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
        || edit_vote::consistency(&fixed) == Some(false)
    {
        return None;
    }
    for (i, (&a, &b)) in r.d.dc.iter().zip(&fixed.d.dc).enumerate() {
        let expected = if (from..stop).contains(&i) && geo.blk_comp[i] == si {
            delta
        } else {
            0
        };
        if b - a != expected {
            return None;
        }
    }
    byte_evidence::score(&fixed)?;
    exclude_code_slips(r, interval, first, &fixed)?;
    Some(bytes)
}
