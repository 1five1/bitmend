use super::{byte_evidence, byte_repair, byte_restarts, byte_scan, edit_vote, motifs, Repairer};

const MAX_GAP: usize = 16;
const FLANK: usize = 12;
const MAX_PAYLOAD: usize = 4096;
const CONFLICT: &str = "different restart copies predict different JPEG repairs";
const LIMIT: &str = "JPEG restart inversion search reached its work limit";

fn informative(bytes: &[u8]) -> bool {
    bytes.windows(2).filter(|w| w[0] != w[1]).take(5).count() == 5
        && bytes.iter().any(|&x| x != 0 && x != 255)
}

fn gap(a: &[u8], b: &[u8]) -> bool {
    let (short, long) = if a.len() < b.len() { (a, b) } else { (b, a) };
    let n = long.len() - short.len();
    if !(1..=MAX_GAP).contains(&n) || short.len() < 2 * FLANK {
        return false;
    }
    let left = short.iter().zip(long).take_while(|(x, y)| x == y).count();
    let right = short
        .iter()
        .rev()
        .zip(long.iter().rev())
        .take_while(|(x, y)| x == y)
        .count();
    let pos = left.min(short.len() - FLANK);
    pos >= FLANK
        && short.len() - pos <= right
        && informative(&short[pos - FLANK..pos])
        && informative(&short[pos..pos + FLANK])
}

fn rival(a: &[u8], b: &[u8]) -> bool {
    let short = a.len().min(b.len());
    if short < 2 * FLANK || a.len().abs_diff(b.len()) > MAX_GAP {
        return false;
    }
    let left = a.iter().zip(b).take_while(|(x, y)| x == y).count();
    let right = a
        .iter()
        .rev()
        .zip(b.iter().rev())
        .take_while(|(x, y)| x == y)
        .count();
    left.min(right) >= FLANK && left + right + MAX_GAP >= a.len().max(b.len())
}

fn predict<'a>(runs: &[&'a [u8]], failed: usize) -> Result<Option<&'a [u8]>, &'static str> {
    let raw = runs[failed];
    let mut winner = None;
    let mut votes = 0;
    for (i, &other) in runs.iter().enumerate() {
        if i == failed || !gap(raw, other) {
            continue;
        }
        if winner.replace(other).is_some_and(|old| old != other) {
            return Err(CONFLICT);
        }
        votes += 1;
    }
    if votes < 3 {
        return Ok(None);
    }
    for (i, &other) in runs.iter().enumerate() {
        if i != failed && Some(other) != winner && rival(raw, other) {
            return Err(CONFLICT);
        }
    }
    Ok(winner)
}

fn witnessed(r: &Repairer, k: usize, at: usize, n: usize) -> bool {
    let d = &r.d;
    let iv = &d.iv[k];
    let left = d.u_of(at);
    let right = d.u_of(at + n - 1);
    if left < 0 || right < left {
        return false;
    }
    let pos = left * 8;
    let len = (right - left + 1) * 8;
    let start = iv.m0 as usize * r.ns;
    let end = iv.m1 as usize * r.ns;
    let Some(slot) = d.blk_pos[start..end]
        .partition_point(|&p| p <= pos)
        .checked_sub(1)
    else {
        return false;
    };
    let g = start + slot;
    if r.ac_block_stop(g) < pos + len || pos < iv.ub * 8 + 64 || pos + len + 64 > iv.ue * 8 {
        return false;
    }
    let offset = pos - d.blk_pos[g];
    let geo = r.geo();
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let visible = |j: usize| {
        let (h, v) = geo.hv[geo.blk_comp[j]];
        (geo.blk_bx[j] + 1) * 8 * hm <= geo.x * h && (geo.blk_by[j] + 1) * 8 * vm <= geo.y * v
    };
    let original = d.coef_block(g);
    if !visible(g) || original[1..].iter().filter(|&&v| v != 0.).count() < 4 {
        return false;
    }
    let bit = |p: i64| d.buf[p as usize / 8] >> (7 - p as usize % 8) & 1;
    let mut votes = 0;
    for other in &d.iv {
        if other.k == k || other.m1 - other.m0 != iv.m1 - iv.m0 {
            continue;
        }
        let j = other.m0 as usize * r.ns + slot;
        let q = d.blk_pos[j] + offset;
        if q < other.ub * 8 + 64
            || q + len + 64 > other.ue * 8
            || q + len > r.ac_block_stop(j)
            || !visible(j)
        {
            continue;
        }
        let same = |delta: i64| bit(pos + delta) == bit(q + delta);
        if !(-64..0).all(same) || !(len..len + 64).all(same) {
            continue;
        }
        if !(0..len).all(same) || d.coef_block(j) != original {
            return false;
        }
        votes += 1;
    }
    votes >= 3
}

fn verified(fixed: &Repairer) -> bool {
    byte_repair::complete(fixed)
        && fixed.first_conflict().is_none()
        && !edit_vote::contradiction(fixed)
        && edit_vote::consistency(fixed) != Some(false)
        && motifs::encode(fixed, &fixed.d.coef_array()).as_deref() == Some(fixed.data.as_slice())
        && byte_evidence::score(fixed).is_some()
}

fn retain_supported(r: &Repairer, k: usize, attempts: &mut Vec<(usize, usize)>) {
    let d = &r.d;
    let key = |at: usize| -> Option<u128> {
        let u = usize::try_from(d.u_of(at)).ok()?;
        if u < d.iv[k].ub as usize + 8 {
            return None;
        }
        let prefix = u64::from_be_bytes(d.buf[u - 8..u].try_into().ok()?);
        Some((u128::from(prefix) << 8) | u128::from(!r.data[at]))
    };
    let mut hits = std::collections::BTreeMap::new();
    for &(at, _) in attempts.iter() {
        if let Some(word) = key(at) {
            hits.insert(word, (usize::MAX, 0u8));
        }
    }
    if hits.is_empty() {
        attempts.clear();
        return;
    }
    const MASK: u128 = (1 << 72) - 1;
    for other in &d.iv {
        if other.k == k || other.m1 - other.m0 != d.iv[k].m1 - d.iv[k].m0 {
            continue;
        }
        let mut window = 0u128;
        for (i, &byte) in d.buf[other.ub as usize..other.ue as usize]
            .iter()
            .enumerate()
        {
            window = (window << 8) | u128::from(byte);
            if i < 8 {
                continue;
            }
            for back in 0..=if i == 8 { 0 } else { 7 } {
                if let Some((last, votes)) = hits.get_mut(&((window >> back) & MASK)) {
                    if *last != other.k {
                        *votes += 1;
                        *last = other.k;
                    }
                }
            }
        }
    }
    attempts.retain(|&(at, _)| {
        key(at)
            .and_then(|word| hits.get(&word))
            .is_some_and(|&(_, votes)| votes >= 3)
    });
}

fn inversion(
    r: &Repairer,
    runs: &[&[u8]],
    k: usize,
    at: usize,
    max_replays: usize,
) -> Result<Option<Vec<u8>>, &'static str> {
    let raw = runs[k];
    let blocks = r.d.hdr().ri * r.ns;
    if raw.len() < 32 || raw.len() > 2048 || blocks > 128 {
        return Ok(None);
    }
    let mut counts = std::collections::BTreeMap::new();
    if !runs.iter().enumerate().any(|(i, &donor)| {
        if i == k || donor.len() < 32 || !informative(donor) {
            return false;
        }
        let count = counts.entry(donor).or_insert(0usize);
        *count += 1;
        *count >= 3
    }) {
        return Ok(None);
    }
    let mut attempts = Vec::new();
    let limit = (32usize << 20) / (r.data.len() + r.pix.len() * 64);
    let done = byte_scan::reversible_interval(raw, &r.sh, blocks, raw.len(), |i, n, seq| {
        if (2..=8).contains(&n) && raw[i..i + n].iter().zip(seq).all(|(&x, &y)| x == !y) {
            attempts.push((at + i, n));
        }
        attempts.len() <= 8 * raw.len()
    });
    let limit = limit.min(max_replays);
    if done && attempts.len() > limit {
        retain_supported(r, k, &mut attempts);
    }
    if !done || attempts.len() > limit {
        return Err(LIMIT);
    }
    let mut found = None;
    let mut trial: Option<Repairer> = None;
    for (p, n) in attempts {
        let mut bytes = r.data.as_ref().clone();
        for v in &mut bytes[p..p + n] {
            *v = !*v;
        }
        let fixed = if let Some(ref mut t) = trial {
            t.load(bytes);
            t
        } else {
            let Some(t) = byte_repair::decode(&bytes)
                .map_err(|_| "JPEG inverted scan exceeds decode limit")?
            else {
                continue;
            };
            trial.insert(t)
        };
        if !byte_repair::complete(fixed) || !witnessed(fixed, k, p, n) {
            continue;
        }
        if !verified(fixed) || found.is_some() {
            return Err(CONFLICT);
        }
        found = Some(fixed.data.as_ref().clone());
    }
    Ok(found)
}

pub(super) fn resolve(r: &Repairer) -> Result<Option<Vec<u8>>, &'static str> {
    let d = &r.d;
    let ri = d.hdr().ri;
    if d.valid
        || ri == 0
        || !(4..=128).contains(&d.iv.len())
        || d.iv.len() != d.intervals.len()
        || d.eoi != r.data.len().checked_sub(2)
        || !matches!(r.geo().ncomp, 1 | 3)
        || r.pix.len() > 4096
        || r.data.len() > 2 << 20
    {
        return Ok(None);
    }
    let mut bad = d.iv.iter().filter(|v| !v.valid);
    let Some(k) = bad.next().map(|v| v.k) else {
        return Ok(None);
    };
    let full = d.n / ri;
    if bad.next().is_some() || k >= full || full < 4 {
        return Ok(None);
    }
    let Some(runs) = motifs::restart_runs(r) else {
        return Ok(None);
    };
    if runs.len() != d.iv.len()
        || full > runs.len()
        || runs[..full].iter().any(|run| run.len() > MAX_PAYLOAD)
    {
        return Ok(None);
    }
    let raw = runs[k];
    let mut reader = byte_restarts::Interval::default();
    if let Some(end) = reader.boundary(raw, &r.sh, ri) {
        if raw[end..].iter().all(|&b| b == 255) {
            return Ok(None);
        }
    }
    let at = d.start + runs[..k].iter().map(|v| v.len() + 2).sum::<usize>();
    let gap = predict(&runs[..full], k)?;
    let inverse = inversion(r, &runs[..full], k, at, 48)?;
    let Some(expected) = gap else {
        return Ok(inverse);
    };
    let mut data = r.data.as_ref().clone();
    data.splice(at..at + raw.len(), expected.iter().copied());
    let Some(fixed) =
        byte_repair::decode(&data).map_err(|_| "JPEG restart copy exceeds decode limit")?
    else {
        return Ok(None);
    };
    if !verified(&fixed) {
        return Ok(inverse);
    }
    if inverse.is_some() {
        return Err(CONFLICT);
    }
    Ok(Some(data))
}
