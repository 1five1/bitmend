use super::{
    bit_consensus, byte_evidence, byte_repair,
    driver::Verified,
    edge_extension::containing_block,
    edit_vote, feasible, motifs,
    repair::Status,
    scan::{decode_span, toggle_bit as toggle, Kind, Rec, FAR, ZIGZAG},
    Repairer,
};

type Flip = (usize, u8);

#[derive(Clone, Copy, Default)]
struct Cell {
    carrier: f64,
    wave: f64,
    overtone: f64,
    background: f64,
}

fn mean(n: usize, f: impl Fn(usize) -> f64) -> f64 {
    (0..n).map(f).sum::<f64>() / n as f64
}

fn line(n: usize, f: impl Fn(usize) -> f64) -> (f64, f64) {
    let middle = (n - 1) as f64 / 2.;
    let slope = 12. * mean(n, |i| (i as f64 - middle) * f(i)) / (n * n - 1) as f64;
    (mean(n, f) - slope * middle, slope)
}

fn coherent(grid: &[Cell], stride: usize, width: usize, tolerance: f64) -> bool {
    let (level, slope) = line(width, |x| grid[x].background);
    if slope.abs() < 2. * tolerance {
        return false;
    }
    let mut anchor = None;
    let mut power = 16.;
    for row in grid.chunks_exact(stride).skip(1).take(2) {
        let center = mean(width, |x| row[x].wave);
        let energy = mean(width, |x| (row[x].wave - center).powi(2));
        if energy > power {
            anchor = Some((row, center));
            power = energy;
        }
    }
    let Some((basis, center)) = anchor else {
        return false;
    };
    let mut supporting = 0;
    for row in grid.chunks_exact(stride) {
        let mid = mean(width, |x| row[x].wave);
        let beta = mean(width, |x| (basis[x].wave - center) * (row[x].wave - mid)) / power;
        if beta.abs() > 2. {
            return false;
        }
        supporting += usize::from(beta.abs() >= 0.25);
        let (a, b) = line(width, |x| row[x].carrier - beta * basis[x].carrier);
        let mut loss = 0.;
        for x in 0..width {
            let e = &row[x];
            let r = &basis[x];
            let u = e.wave - mid - beta * (r.wave - center);
            let v = e.overtone - beta * r.overtone;
            let w = e.carrier - beta * r.carrier - a - b * x as f64;
            if (e.background - level - slope * x as f64).abs() > tolerance
                || u.abs() > 1.6
                || v.abs() > 1.8
                || w.abs() > 2.2
            {
                return false;
            }
            loss += u * u + v * v + w * w;
        }
        if loss > 1.6 * width as f64 {
            return false;
        }
    }
    supporting * 2 >= grid.len() / stride
}

fn low(v: i64) -> bool {
    let k = ZIGZAG[((v >> 11) & 63) as usize];
    k / 8 + k % 8 <= 3
}

fn smooth(ac: &[i64]) -> bool {
    ac.iter().copied().all(low)
}

fn model(r: &Repairer, dc: &[i64], ac: &[i64], slot: usize) -> bool {
    if !smooth(ac) {
        return false;
    }
    let other = 3 - slot;
    let y = f64::from(r.qt[0][0]);
    let weight = f64::from(r.qt[other][0]) * if other == 1 { 1.772 } else { 1.402 };
    let mut cells = dc
        .chunks_exact(3)
        .map(|v| Cell {
            background: y * v[0] as f64 + weight * v[other] as f64,
            carrier: v[slot] as f64,
            ..Cell::default()
        })
        .collect::<Vec<_>>();
    for &v in ac {
        let g = (v >> 17) as usize;
        if g % 3 != slot {
            continue;
        }
        let value = ((v & 2047) - 1024) as f64;
        match ZIGZAG[(v as usize >> 11) & 63] {
            1 => cells[g / 3].wave = value,
            2 => cells[g / 3].overtone = value,
            _ => (),
        }
    }
    coherent(
        &cells,
        r.geo().mcux,
        r.geo().x / 8,
        0.85 * (y + weight) + 4.,
    )
}

fn parse(r: &Repairer, words: &[u32], end: usize, rec: &mut Rec) -> bool {
    rec.rp.clear();
    rec.rd.clear();
    rec.ra.clear();
    let stop = decode_span(
        words,
        0,
        0,
        0,
        &mut [0; 3],
        end as i64,
        end as i64,
        (8 * r.d.buf.len()) as i64,
        &r.sh.ctx,
        rec,
        0,
        None,
        FAR,
        None,
    );
    matches!(stop.kind, Kind::End)
}

fn flip(r: &Repairer, p: usize) -> Option<Flip> {
    let b = r.d.buf[p / 8];
    let bit = (p % 8) as u8;
    if b == 255 || b ^ (128 >> bit) == 255 {
        return None;
    }
    Some((r.d.start + r.raw_index()[p / 8], bit))
}

fn code(r: &Repairer, change: Flip) -> Option<usize> {
    let (at, b) = change;
    let g = containing_block(r, at, b)?;
    let p = 8 * r.d.u_of(at) + i64::from(b);
    (p >= r.dc_amplitude(g).0 as i64
        && p < r.ac_block_stop(g)
        && bit_consensus::amplitudes(r, at)? & (128 >> b) == 0)
        .then_some(g)
}

pub(super) fn alternative(r: &Repairer, original: &[u8], tries: &mut i64) -> Option<Verified> {
    let geo = r.geo();
    let hdr = r.d.hdr();
    if !byte_repair::complete(r)
        || r.data.len() != original.len()
        || r.data.len() > 1 << 20
        || !hdr.allow_ycbcr
        || hdr.ri != 0
        || r.ns != 3
        || geo.hv != [(1, 1); 3]
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        || original.get(6..11) != Some(b"JFIF\0")
        || !(8..=16).contains(&(geo.x / 8))
        || !(8..=16).contains(&(geo.y / 8))
        || r.d.n > 224
        || r.d.buf.len() > 2048
        || r.d.ac.len() > 14 * r.d.n
        || r.d.ac.iter().filter(|&&v| !low(v)).count() > r.d.n / 3
        || original[..r.d.start] != r.data[..r.d.start]
        || *tries >= r.max_tries
        || edit_vote::consistency(r) != Some(true)
    {
        return None;
    }
    if (1..=2).any(|c| model(r, &r.d.dc, &r.d.ac, c)) {
        return None;
    }
    let received = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    let d = &received.d;
    if d.valid
        || !d.bogus.is_empty()
        || d.eoi != Some(original.len() - 2)
        || d.intervals.len() != 1
        || d.buf.len() > 2048
    {
        return None;
    }
    let width = geo.mcux;
    let start = usize::try_from(d.blk_pos[3 * 3]).ok()?;
    let stop = usize::try_from(d.blk_pos[3 * width])
        .unwrap_or(d.buf.len() * 8)
        .min(d.buf.len() * 8)
        .min(2048);
    let mut words = d.w.clone();
    let mut rec = Rec::default();
    let mut checks = 12usize;
    let mut prefixes = 6usize;
    let mut work = 1usize << 20;
    let mut probes = 32768usize;
    let mut winner = None;
    for p in start..stop {
        let Some(first) = flip(&received, p) else {
            continue;
        };
        probes = probes.checked_sub(1)?;
        if *tries >= r.max_tries {
            return None;
        }
        *tries += 1;
        toggle(&mut words, p);
        let ok = parse(&received, &words, 3 * width, &mut rec);
        toggle(&mut words, p);
        work = work.checked_sub(rec.rd.len())?;
        if !ok || rec.rp[width * 3] <= p as i64 {
            continue;
        }
        let g = rec.rp.partition_point(|&v| v <= p as i64) - 1;
        let slot = g % 3;
        if slot == 0 || !model(r, &rec.rd, &rec.ra, slot) {
            continue;
        }
        prefixes = prefixes.checked_sub(1)?;
        let mut data = original.to_vec();
        data[first.0] ^= 128 >> first.1;
        let mut mid = Repairer::from_shared(data, r.sh.clone(), false);
        if mid.d.valid
            && (1..=2).any(|c| model(&mid, &mid.d.dc, &mid.d.ac, c))
            && edit_vote::consistency(&mid) != Some(false)
        {
            return None;
        }
        mid.blkpos_init();
        let mut trial = None;
        let mut next = mid.d.w.clone();
        let Ok(lower) = usize::try_from(mid.d.blk_pos[9 * width]) else {
            continue;
        };
        let high = mid
            .d
            .ac
            .iter()
            .find(|&&v| !low(v))
            .map(|v| (*v >> 17) as usize);
        let mut masks = None;
        for q in lower..mid.d.buf.len() * 8 {
            let Some(second) = flip(&mid, q) else {
                continue;
            };
            if mid.d.valid {
                if masks.is_none_or(|(at, _)| at != second.0) {
                    masks = Some((second.0, bit_consensus::amplitudes(&mid, second.0)?));
                }
                if masks?.1 & (128 >> second.1) != 0 {
                    continue;
                }
            }
            probes = probes.checked_sub(1)?;
            if *tries >= r.max_tries {
                return None;
            }
            *tries += 1;
            let c = mid.trial_flip(&mut trial, second.0, second.1, (0, mid.d.n as i64));
            work = work.checked_sub(c.nrec() + 1)?;
            if c.status == Status::Pending {
                return None;
            }
            if c.status != Status::Valid || !smooth(&c.rec.ra) {
                continue;
            }
            let base = c.g0() as usize;
            if high.is_some_and(|g| g < base || (c.shift == 0 && g >= base + c.nrec())) {
                continue;
            }
            toggle(&mut next, q);
            let ok = parse(&mid, &next, mid.d.n, &mut rec);
            toggle(&mut next, q);
            work = work.checked_sub(rec.rd.len())?;
            if !ok || !model(r, &rec.rd, &rec.ra, slot) {
                continue;
            }
            checks = checks.checked_sub(1)?;
            let mut bytes = mid.data.as_ref().clone();
            bytes[second.0] ^= 128 >> second.1;
            let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
            if !byte_repair::complete(&fixed)
                || code(&fixed, first) != Some(g)
                || code(&fixed, second).is_none()
                || super::harmonic::confirms(&fixed, slot) != Some(true)
                || edit_vote::consistency(&fixed) != Some(true)
                || fixed.first_conflict().is_some()
                || edit_vote::contradiction(&fixed)
                || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
            {
                continue;
            }
            let mut rival = original.to_vec();
            rival[second.0] ^= 128 >> second.1;
            let alone = Repairer::from_shared(rival, r.sh.clone(), false);
            if byte_repair::complete(&alone)
                && (1..=2).any(|c| model(&alone, &alone.d.dc, &alone.d.ac, c))
                && edit_vote::consistency(&alone) != Some(false)
            {
                return None;
            }
            if winner.is_some() || motifs::encode(&fixed, &fixed.d.coef_array())? != bytes {
                return None;
            }
            let moved = fixed
                .d
                .dc
                .iter()
                .zip(&r.d.dc)
                .filter(|(a, b)| a != b)
                .count();
            if moved < r.d.n {
                return None;
            }
            byte_evidence::score(&fixed)?;
            winner = Some(Verified {
                bytes,
                flips: vec![first, second],
                why: "independent color gradient and chroma profiles restore two distant AC codes",
            });
        }
    }
    winner
}
