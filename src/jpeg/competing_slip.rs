use super::{
    bit_consensus, byte_evidence, byte_repair, color, edit_vote, feasible, motifs,
    repair::{Cand, KindTag, Status},
    scan::{idct_block, Block, ZIGZAG},
    Repairer,
};

fn full(r: &Repairer, g: usize) -> bool {
    let geo = r.geo();
    let (h, v) = geo.hv[geo.blk_comp[g]];
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    (geo.blk_bx[g] + 1) * 8 * hm <= geo.x * h && (geo.blk_by[g] + 1) * 8 * vm <= geo.y * v
}

fn costs(p: &Block, n: &Block, step: usize, prev: bool, noise: f64) -> [f64; 2] {
    let mut sums = [0.; 2];
    for i in 0..8 {
        let lo = i * (8 / step);
        let hi = lo + 7 * step;
        let (a, b, c, d) = if prev {
            (lo, lo + step, hi, hi - step)
        } else {
            (hi, hi - step, lo, lo + step)
        };
        let jump = f64::from(p[a] - n[c]);
        let slope = 0.5 * f64::from(p[b] - p[a] + n[c] - n[d]);
        for (sum, diff) in sums.iter_mut().zip([jump, jump - slope]) {
            *sum += (diff.abs() / noise).ln_1p();
        }
    }
    sums
}

fn pixels(r: &Repairer, c: &Cand, i: usize) -> Block {
    let mut coeff = [0.; 64];
    coeff[0] = c.rec.rd[i - c.g0() as usize] as f32;
    let first = c.rec.ra.partition_point(|a| (*a >> 17) < i as i64);
    for &a in &c.rec.ra[first..] {
        if (a >> 17) as usize != i {
            break;
        }
        coeff[ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
    }
    idct_block(&coeff, &r.qt[r.geo().blk_comp[i]])
}

struct Cache {
    noise: Vec<Option<f64>>,
    sides: [Option<([f64; 2], [f64; 2])>; 4],
}

fn independent(r: &Repairer, g: usize, local: &Block, slip: &Cand, cache: &mut Cache) -> bool {
    let geo = r.geo();
    let first = slip.g0() as usize;
    let stop = first + slip.nrec();
    let end = r.iv_end_block(first);
    for i in std::iter::once(g).chain((first..stop).filter(|&i| i != g)) {
        if !full(r, i) {
            continue;
        }
        let p = pixels(r, slip, i);
        if p == r.pix[i] {
            if i == g {
                return false;
            }
            continue;
        }
        let si = geo.blk_comp[i];
        let (h, v) = geo.hv[si];
        let (x, y) = (geo.blk_bx[i], geo.blk_by[i]);
        let across = r.ns - h + 1;
        let down = geo.mcux * r.ns - (v - 1) * h;
        let mut gain = [0.; 2];
        let mut incumbent = [0.; 2];
        let mut good = 0;
        let noise = *cache.noise[si].get_or_insert_with(|| f64::from(r.noise_base(si)));
        for (side, (present, offset, step, prev)) in [
            (x > 0, if x % h == 0 { across } else { 1 }, 1, true),
            (
                x + 1 < geo.bw[si],
                if (x + 1) % h == 0 { across } else { 1 },
                1,
                false,
            ),
            (y > 0, if y % v == 0 { down } else { h }, 8, true),
            (
                y + 1 < geo.bh[si],
                if (y + 1) % v == 0 { down } else { h },
                8,
                false,
            ),
        ]
        .into_iter()
        .enumerate()
        {
            if !present {
                continue;
            }
            let j = if prev { i - offset } else { i + offset };
            if (first..stop).contains(&j)
                || ((stop..end).contains(&j) && slip.delta.as_ref().is_some_and(|d| d[si] != 0))
                || !full(r, j)
            {
                continue;
            }
            let measure = |b: &Block| costs(b, &r.pix[j], step, prev, noise);
            let (before, prior) = if i == g {
                *cache.sides[side].get_or_insert_with(|| (measure(&r.pix[i]), measure(local)))
            } else {
                let cost = measure(&r.pix[i]);
                (cost, cost)
            };
            let after = measure(&p);
            good += usize::from((0..2).all(|t| before[t] - after[t] > 1.));
            for t in 0..2 {
                gain[t] += before[t] - after[t];
                incumbent[t] += prior[t] - after[t];
            }
        }
        if i == g {
            if gain.iter().any(|&d| d <= 4.) || incumbent.iter().any(|&d| d < -2.) {
                return false;
            }
        } else if good >= 2 && gain.iter().all(|&d| d > 8.) {
            return true;
        }
    }
    super::false_local::suffix(r, g, slip)
}

fn replay(r: &Repairer, c: &Cand) -> Option<Repairer> {
    let mut data = r.data.as_ref().clone();
    data[c.rb] ^= 128 >> c.bit;
    let test = byte_repair::decode(&data).ok()??;
    byte_repair::complete(&test).then_some(test)
}

fn terminal_prefix(r: &Repairer, g: usize, slip: &Cand) -> bool {
    let geo = r.geo();
    let first = slip.g0() as usize;
    let end = r.iv_end_block(first);
    let row = geo.mcux * r.ns;
    if first >= g
        || end - first > 64
        || first < row
        || first / row != (end - 1) / row
        || (end - 1) / r.ns - first / r.ns < 3
        || slip
            .rec
            .rp
            .get(g - first)
            .is_none_or(|&p| p == r.d.blk_pos[g])
        || geo.blk_by[g] % geo.hv[geo.blk_comp[g]].1 != 0
    {
        return false;
    }
    let mut changed = None;
    for (j, &dc) in slip.rec.rd.iter().enumerate() {
        let i = first + j;
        let si = geo.blk_comp[i];
        if i / r.ns == g / r.ns || !full(r, i) || dc.abs_diff(r.d.dc[i]) as f32 * r.qdc[si] < 3. {
            continue;
        }
        if changed.is_some_and(|m| m != i / r.ns) {
            return true;
        }
        changed = Some(i / r.ns);
    }
    false
}

fn coherent_tail(r: &Repairer, g: usize, local: &Block, slip: &Cand, cache: &mut Cache) -> bool {
    let geo = r.geo();
    let first = slip.g0() as usize;
    let end = r.iv_end_block(first);
    if first + slip.nrec() != end || !matches!(geo.ncomp, 1 | 3) {
        return false;
    }
    let mut totals = [[0.; 2]; 3];
    let mut votes = [0; 3];
    let mut shifted = [0; 3];
    for m in first / r.ns..end / r.ns {
        let mut column = [[0.; 2]; 3];
        let mut moved = [false; 3];
        for i in first.max(m * r.ns)..(m + 1) * r.ns {
            if m == g / r.ns && i != g {
                continue;
            }
            let si = geo.blk_comp[i];
            let (h, v) = geo.hv[si];
            if geo.blk_by[i] % v != 0 || !full(r, i) {
                continue;
            }
            let j = i - (geo.mcux * r.ns - (v - 1) * h);
            let noise = *cache.noise[si].get_or_insert_with(|| f64::from(r.noise_base(si)));
            let measure = |p: &Block| costs(p, &r.pix[j], 8, true, noise);
            let before = measure(&r.pix[i]);
            let after = measure(&pixels(r, slip, i));
            if i == g {
                let incumbent = measure(local);
                if (0..2).any(|k| before[k] - after[k] <= 2. || after[k] > incumbent[k] + 2.) {
                    return false;
                }
                continue;
            }
            let shifted_block = slip.rec.rd[i - first].abs_diff(r.d.dc[i]) as f32 * r.qdc[si] >= 3.;
            moved[si] |= shifted_block;
            for k in 0..2 {
                let gain = before[k] - after[k];
                column[si][k] += if shifted_block { gain } else { gain.min(0.) };
            }
        }
        for si in 0..geo.ncomp {
            shifted[si] += usize::from(moved[si]);
            votes[si] += usize::from(moved[si] && column[si].iter().all(|&v| v > 3.));
            for k in 0..2 {
                totals[si][k] += column[si][k];
            }
        }
    }
    (0..geo.ncomp).any(|si| {
        votes[si] >= 3
            && 2 * votes[si] >= shifted[si]
            && totals[si].iter().all(|&v| v >= byte_evidence::MIN_MARGIN)
    })
}

fn rgb_conflict(r: &Repairer, other: &Repairer, start: usize, stop: usize) -> bool {
    let geo = r.geo();
    let hdr = r.d.hdr();
    if geo.ncomp != 3
        || !hdr.allow_ycbcr
        || geo.hv[1..] != [(1, 1), (1, 1)]
        || !matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
    {
        return false;
    }
    let (h, v) = geo.hv[0];
    let tables: Vec<_> = geo.slot_comp.iter().map(|&si| r.qt[si]).collect();
    (start..stop).any(|m| {
        let span = m * r.ns..(m + 1) * r.ns;
        (m % geo.mcux + 1) * 8 * h <= geo.x
            && (m / geo.mcux + 1) * 8 * v <= geo.y
            && r.pix[span.clone()] != other.pix[span.clone()]
            && color::rgb_conflicts(&other.pix[span], &tables, h, v)
    })
}

fn dominates(r: &Repairer, local: &Repairer, slip: &Cand) -> Option<bool> {
    let other = replay(r, slip)?;
    let start = slip.g0() as usize / r.ns;
    let stop = if slip.any_delta() || slip.kind == Some(KindTag::End) {
        r.iv_end_block(slip.g0() as usize) / r.ns
    } else {
        (slip.g_sync? as usize).div_ceil(r.ns)
    };
    let a = byte_evidence::score_range(local, start, stop)?;
    let b = byte_evidence::score_range(&other, start, stop)?;
    if a - b < byte_evidence::MIN_MARGIN || (start..stop).any(|m| feasible::conflicts(&other, m)) {
        return Some(false);
    }
    if edit_vote::consistency(&other) == Some(false)
        && (edit_vote::consistency(local) != Some(false) || edit_vote::consistency(r) == Some(true))
    {
        return Some(false);
    }
    Some(
        !rgb_conflict(r, &other, start, stop)
            && motifs::encode(&other, &other.d.coef_array())?.as_slice() == other.data.as_slice(),
    )
}

fn search(r: &Repairer, c: &Cand, g: usize, tries: &mut i64) -> Option<bool> {
    let iv = &r.d.iv[r.d.interval_of_mcu((g / r.ns) as i64)];
    let first = (iv.m0 as usize * r.ns).max(g.saturating_sub(2 * r.ns));
    let start = usize::try_from(r.d.blk_pos[first]).ok()?;
    let stop = usize::try_from(r.d.blk_pos[g + 1]).ok()?;
    let raw = r.raw_index();
    let local_pixel = pixels(r, c, g);
    let mut cache = Cache {
        noise: vec![None; r.geo().ncomp],
        sides: [None; 4],
    };
    let mut incumbent = None;
    let mut budget = r.max_tries.min(4096);
    let mut replays = 4usize;
    let mut extensions = 8usize;
    let mut terminal_checks = 16usize;
    for u in start / 8..stop.div_ceil(8) {
        let at = r.d.start + *raw.get(u)?;
        if r.data[at] == 255 {
            continue;
        }
        let magnitude = bit_consensus::amplitudes(r, at)?;
        for pos in start.max(u * 8)..stop.min(u * 8 + 8) {
            let bit = (pos % 8) as u8;
            let mask = 128 >> bit;
            if magnitude & mask != 0 || r.data[at] ^ mask == 255 || (at == c.rb && bit == c.bit) {
                continue;
            }
            if budget <= 0 {
                return None;
            }
            budget -= 1;
            *tries += 1;
            let mut slip = r.eval_flip(at, bit, (iv.m0, iv.m1));
            if slip.status == Status::Pending
                && budget > 0
                && extensions > 0
                && slip.g0.is_some()
                && terminal_prefix(r, g, &slip)
            {
                extensions -= 1;
                budget -= 1;
                *tries += 1;
                r.finish_pending(&mut slip, (iv.m0, iv.m1));
                if slip.kind != Some(KindTag::End) {
                    continue;
                }
            }
            if slip.status != Status::Valid
                || slip.shift != 0
                || slip.nrec() < 2
                || slip.g0.is_none()
            {
                continue;
            }
            let lo = slip.g0() as usize;
            let hi = lo + slip.nrec();
            if !(lo..hi).contains(&g) || slip.rec.rp == r.d.blk_pos[lo..hi] {
                continue;
            }
            let confirmed = match slip.kind {
                Some(KindTag::End) if terminal_checks != 0 && terminal_prefix(r, g, &slip) => {
                    terminal_checks -= 1;
                    coherent_tail(r, g, &local_pixel, &slip, &mut cache)
                }
                Some(KindTag::Sync) => {
                    slip.g_sync == Some(hi as i64)
                        && independent(r, g, &local_pixel, &slip, &mut cache)
                }
                _ => false,
            };
            if !confirmed {
                continue;
            }
            replays = replays.checked_sub(1)?;
            if incumbent.is_none() {
                incumbent = Some(replay(r, c)?);
            }
            if dominates(r, incumbent.as_ref()?, &slip) == Some(true) {
                return Some(true);
            }
        }
    }
    Some(false)
}

pub(super) fn veto(r: &mut Repairer, c: &Cand, tries: &mut i64) -> bool {
    let Some(g) = c.g0.and_then(|v| usize::try_from(v).ok()) else {
        return false;
    };
    if !byte_repair::complete(r)
        || r.max_tries <= 0
        || r.data.len() > 2 << 20
        || r.pix.len() > 2048
        || g >= r.pix.len()
        || g + 1 >= r.iv_end_block(g)
        || c.status != Status::Valid
        || c.shift != 0
        || c.g_sync != Some(g as i64 + 1)
        || c.nrec() != 1
        || c.any_delta()
        || c.rec.rd[0] != r.d.dc[g]
        || c.bit > 7
        || !(r.d.start..r.d.eoi.unwrap_or(0)).contains(&c.rb)
        || r.data[c.rb] == 255
        || r.data[c.rb] ^ (128 >> c.bit) == 255
        || !full(r, g)
    {
        return false;
    }
    let Ok(byte) = usize::try_from(r.d.u_of(c.rb)) else {
        return false;
    };
    let p = byte * 8 + c.bit as usize;
    if p < r.dc_amplitude(g).0 || p >= r.d.blk_pos[g + 1] as usize {
        return false;
    }
    if r.blkidx.len() != r.pix.len() || r.blkpos.len() != r.pix.len() {
        r.blkpos_init();
    }
    let previous = r.pending_blocks.replace((4 * r.ns).max(8) as i64);
    let result = search(r, c, g, tries);
    r.pending_blocks.set(previous);
    result == Some(true)
}
