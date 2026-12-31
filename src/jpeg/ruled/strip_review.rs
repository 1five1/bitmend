use super::*;
use crate::jpeg::scan::ext;

fn repeated(candidate: &Block, goal: &Block, peers: &[&Block]) -> bool {
    if peers.len() < 4 || candidate[1..8].iter().filter(|&&v| v != 0.).count() < 3 {
        return false;
    }
    let mut unanimous = false;
    for k in 1..8 {
        let count = peers.iter().filter(|p| p[k] == candidate[k]).count();
        if count < 2 || (candidate[k] - goal[k]).abs() > 0.8 {
            return false;
        }
        unanimous |= k >= 4 && candidate[k] != 0. && count == peers.len();
    }
    unanimous
}

pub(super) fn after_stuffing(
    r: &mut Repairer,
    main: usize,
    prior: Flip,
    tries: &mut i64,
) -> Option<Flip> {
    if prior.0 <= r.d.start || r.data.get(prior.0 - 1..=prior.0) != Some(&[255, 0]) {
        return None;
    }
    let skip = owner(r, prior)?;
    let base = r.d.coef_array();
    let initial = Hold {
        prior: Some(skip),
        ..Hold::default()
    };
    let field = Profile::new(r, &base, main, initial)?;
    if !means(r, &r.d.dc, main, initial) {
        return None;
    }
    let mut peaks: Vec<_> = field
        .goals
        .iter()
        .enumerate()
        .filter_map(|(g, b)| b.as_ref().map(|target| (g, loss(&base[g], target))))
        .collect();
    peaks.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));
    let &(g, energy) = peaks.first()?;
    if energy < 16. || energy < 4. * peaks.get(1)?.1 || r.geo().blk_comp[g] != 0 {
        return None;
    }
    let hold = Hold {
        prior: Some(skip),
        first: g / r.ns,
        end: g / r.ns + 1,
    };
    let fitted = Profile::new(r, &base, main, hold)?;
    let p = &fitted.luma;
    let x = r.geo().blk_bx[g];
    if p.lines != field.luma.lines || p.lines[x].is_none() || !means(r, &r.d.dc, main, hold) {
        return None;
    }
    let other: Vec<_> = (0..p.h)
        .map(|y| p.g(x, y))
        .filter(|&j| !hold.skips(j / r.ns))
        .map(|j| &base[j])
        .collect();
    let a = field.goals[g].as_ref()?;
    let b = fitted.goals[g].as_ref()?;
    let length = r.ac_block_stop(g) - r.d.blk_pos[g];
    if !(1..=512).contains(&length) || tries.checked_add(length)? > r.max_tries {
        return None;
    }
    r.blkpos_init();
    let (sites, blocks, cost) = r.aligned_ac_options(g, r.raw_index());
    *tries += cost;
    if *tries >= r.max_tries {
        return None;
    }
    let mut winner = None;
    for (site, block) in sites.into_iter().zip(blocks) {
        let (at, bit) = site;
        if block[0] != base[g][0]
            || bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0
            || block[1..]
                .iter()
                .zip(&base[g][1..])
                .filter(|(x, y)| x != y)
                .count()
                < 4
            || !repeated(&block, b, &other)
            || [a, b]
                .iter()
                .any(|t| loss(&block, t) > 3.5 || loss(&base[g], t) - loss(&block, t) < 8.)
        {
            continue;
        }
        if winner.replace(site).is_some() {
            return None;
        }
    }
    winner
}

fn aligned(rows: &[Vec<i64>], reference: usize, x: usize, delta: i64) -> bool {
    if rows.len() < 4 || !(1..rows.len()).contains(&reference) {
        return false;
    }
    let observed = &rows[0];
    if x == 0
        || x >= observed.len().saturating_sub(1)
        || delta.abs() < 2
        || rows.iter().any(|row| row.len() != observed.len())
    {
        return false;
    }
    for i in 0..observed.len() {
        let restored = observed[i] + if i >= x { delta } else { 0 };
        if restored != rows[reference][i] + delta {
            return false;
        }
        let diff = restored - observed[0];
        let mut lower = i64::MAX;
        let mut upper = i64::MIN;
        for row in &rows[1..] {
            let contrast = row[i] - row[0];
            if contrast.abs_diff(diff) > 1 {
                return false;
            }
            lower = lower.min(contrast);
            upper = upper.max(contrast);
        }
        if !(lower..=upper).contains(&diff) {
            return false;
        }
    }
    true
}

fn retained(hold: Hold, stride: usize, w: usize, h: usize) -> Vec<usize> {
    (0..w)
        .filter(|&x| (0..h).all(|y| !hold.skips(y * stride + x)))
        .collect()
}

fn peer(
    blocks: &[Block],
    xs: &[usize],
    h: usize,
    stride: usize,
    ns: usize,
    check_dc: Option<usize>,
) -> Option<usize> {
    let mut peer = None;
    for y in 1..h {
        if xs.iter().all(|&x| {
            (0..ns).all(|s| {
                let a = &blocks[x * ns + s];
                let z = &blocks[(y * stride + x) * ns + s];
                check_dc.is_none_or(|carrier| s == carrier || a[0] == z[0])
                    && (1..8).all(|k| (a[k] - z[k]).abs() <= 1.)
            })
        }) && peer.replace(y).is_some()
        {
            return None;
        }
    }
    peer
}

struct Strips {
    xs: Vec<usize>,
    rows: Vec<Vec<i64>>,
    reference: usize,
    prior_mcu: usize,
}

fn strips(r: &Repairer, input: &Repairer, main: usize, prior: Flip) -> Option<Strips> {
    let geo = r.geo();
    let slot = 3 + main;
    let start = containing_block(r, prior.0, prior.1)?;
    let m = start / r.ns;
    if m >= geo.x / 16
        || start % r.ns != slot
        || r.d.blk_pos == input.d.blk_pos
        || bit_consensus::amplitudes(input, prior.0)? & (128 >> prior.1) != 0
        || bit_consensus::amplitudes(r, prior.0)? & (128 >> prior.1) != 0
        || input.d.u_of(prior.0) * 8 + i64::from(prior.1) < r.dc_amplitude(start).0 as i64
    {
        return None;
    }
    let (b, raw) = (r.d.coef_array(), input.d.coef_array());
    if (0..r.d.n).any(|j| b[j * r.ns + slot][0] != raw[j * r.ns + slot][0]) {
        return None;
    }
    let hold = Hold {
        first: m,
        end: m + 2,
        prior: None,
    };
    if (0..b.len()).any(|g| {
        !hold.skips(g / r.ns) && (b[g][1..] != raw[g][1..] || r.d.blk_pos[g] != input.d.blk_pos[g])
    }) {
        return None;
    }
    let profile = Profile::new(input, &raw, main, hold)?;
    if !profile.support(&raw, &b, true) || !means(r, &r.d.dc, main, hold) {
        return None;
    }
    let h = geo.y / 16;
    let xs = retained(hold, geo.mcux, geo.x / 16, h);
    if xs.len() < 3 {
        return None;
    }
    let cell = |x: usize, y: usize| (y * geo.mcux + x) * r.ns;
    let reference = peer(&raw, &xs, h, geo.mcux, r.ns, None)?;
    if peer(&b, &xs, h, geo.mcux, r.ns, Some(slot)) != Some(reference) {
        return None;
    }
    let rows: Vec<Vec<_>> = (0..geo.y / 16)
        .map(|y| xs.iter().map(|&x| r.d.dc[cell(x, y) + slot]).collect())
        .collect();
    Some(Strips {
        xs,
        rows,
        reference,
        prior_mcu: m,
    })
}

fn predictor(
    r: &Repairer,
    input: &Repairer,
    main: usize,
    prior: Flip,
    tries: &mut i64,
) -> Result<Option<Flip>, SignVeto> {
    let Some(Strips {
        xs,
        rows,
        reference,
        prior_mcu: m,
    }) = strips(r, input, main, prior)
    else {
        return Ok(None);
    };
    let mut winner = None;
    for (i, &x) in xs.iter().enumerate() {
        if i == 0 || x >= m {
            continue;
        }
        let g = x * r.ns + 3 + main;
        let (end, len) = r.dc_amplitude(g);
        if len == 0 || len > 11 {
            continue;
        }
        let from = end.checked_sub(len).ok_or(SignVeto::Conflict)?;
        let bits = (from..end).fold(0i64, |v, p| {
            (v << 1) | i64::from(r.d.buf[p / 8] >> (7 - p % 8) & 1)
        });
        for p in from..end {
            charge(tries, r.max_tries)?;
            let value = bits ^ (1 << (end - p - 1));
            let delta = ext(value, len as u32) - ext(bits, len as u32);
            if !aligned(&rows, reference, i, delta) {
                continue;
            }
            let site = ordinary(r, p).ok_or(SignVeto::Conflict)?;
            if site.0 >= prior.0
                || containing_block(input, site.0, site.1) != Some(g)
                || winner.replace(site).is_some()
            {
                return Err(SignVeto::Conflict);
            }
        }
    }
    Ok(winner)
}

pub(super) fn second(
    r: &Repairer,
    input: &Repairer,
    main: usize,
    prior: Flip,
    tries: &mut i64,
) -> SignResult {
    let Some((offset, bit)) = predictor(r, input, main, prior, tries)? else {
        return Ok(None);
    };
    charge(tries, r.max_tries)?;
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !checked(&fixed, main, Hold::default())
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.ac != r.d.ac
    {
        return Ok(None);
    }
    if byte_evidence::score(&fixed).is_none() {
        return Ok(None);
    }
    Ok(Some(Verified {
        bytes,
        flips: vec![prior, (offset, bit)],
        why: "a matching strip and independent row differences verify the remaining color shift",
    }))
}
