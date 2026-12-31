use super::{
    byte_evidence, byte_repair, byte_restarts, edit_vote, motifs, repeated_scan, scan::dct_basis,
    Repairer,
};

const LIMIT: &str = "JPEG row group search exceeded its work limit";
const TIE: &str = "multiple valid JPEG row group repairs";
type Search = Result<Option<Vec<u8>>, &'static str>;

fn disagreements(a: &[u8], b: &[u8]) -> Option<[usize; 2]> {
    if a.len() != b.len() || a.len() < 48 {
        return None;
    }
    let mut positions = (0..a.len()).filter(|&i| a[i] != b[i]);
    let i = positions.next()?;
    let j = positions.next()?;
    if positions.next().is_some() || i < 4 || j - i < 8 || a.len() - j <= 4 {
        return None;
    }
    Some([i, j])
}

fn witnessed_prefix(
    runs: &[&[u8]],
    failed: [usize; 2],
    reference: &[u8],
    differences: [usize; 2],
) -> Option<usize> {
    let varied = |raw: &[u8]| {
        let mut present = [false; 256];
        raw.iter()
            .filter(|&&v| !std::mem::replace(&mut present[v as usize], true))
            .take(12)
            .count()
            == 12
    };
    if !varied(reference) {
        return None;
    }
    let mut exact = 0;
    let mut prefix = 0;
    for (k, &raw) in runs.iter().enumerate() {
        if failed.contains(&k) {
            continue;
        }
        if raw == reference {
            exact += 1;
            continue;
        }
        if raw.len() == reference.len()
            && raw
                .iter()
                .zip(reference)
                .filter(|(a, b)| a != b)
                .take(2)
                .count()
                == 1
        {
            return None;
        }
        let n = raw
            .iter()
            .zip(reference)
            .take_while(|(a, b)| a == b)
            .count();
        if n >= 128
            && n >= reference.len().div_ceil(2)
            && (n > differences[0] + 8 || 4 * n >= 3 * reference.len())
            && varied(&raw[..n])
        {
            prefix = prefix.max(n);
        }
    }
    if exact >= 2 || (exact == 1 && prefix > 0 && reference.len() >= 256) {
        Some(reference.len())
    } else {
        (prefix > 0 && reference.len() >= 256).then_some(prefix)
    }
}

fn witnessed_sites(
    r: &Repairer,
    base: usize,
    positions: [usize; 2],
    changes: [u8; 2],
    covered: usize,
    end: usize,
    mask: u8,
) -> bool {
    if positions[1] < covered {
        return true;
    }
    let geo = r.geo();
    let last = geo.mcuy - 1;
    let height = geo.hv[0].1;
    let visible = geo.y - last * 8 * height;
    let block = |at: usize, bit: usize| {
        let p = usize::try_from(*r.d.r2u.get(at.checked_sub(r.d.start)?)?).ok()? * 8 + bit;
        r.d.blk_pos[..r.pix.len()]
            .partition_point(|&v| v <= p as i64)
            .checked_sub(1)
    };
    let mut columns = [usize::MAX; 8];
    for bit in 0..8 {
        if mask & (128 >> bit) == 0 {
            continue;
        }
        let Some(g) = block(end, bit) else {
            return false;
        };
        columns[bit] = g / r.ns % geo.mcux;
    }
    for (pos, delta) in positions.into_iter().zip(changes) {
        if pos < covered {
            continue;
        }
        let mut prev = None;
        for bit in 0..8 {
            if delta & (128 >> bit) == 0 {
                continue;
            }
            let Some(g) = block(base + pos, bit) else {
                return false;
            };
            if prev.replace(g) == Some(g) {
                continue;
            }
            let col = g / r.ns % geo.mcux;
            if columns.contains(&col) {
                return false;
            }
            let (si, _, sy) = geo.slots[g % r.ns];
            if 8 * geo.blk_bx[g] * geo.hv[0].0 >= geo.x * geo.hv[si].0 {
                return false;
            }
            let common = if geo.hv[si].1 == height {
                visible.saturating_sub(8 * sy).min(8)
            } else {
                (visible / 2).saturating_sub(1)
            };
            let a = r.d.coef_block(g);
            let b = r.d.coef_block((last * geo.mcux + col) * r.ns + g % r.ns);
            if common == 8 {
                if a != b {
                    return false;
                }
            } else if !repeated_scan::shared_rows(&a, &b, &r.qt[si], common) {
                return false;
            }
        }
    }
    true
}

fn masks(observed: [u8; 2]) -> Vec<u8> {
    let mut present = [false; 256];
    for bit in 0..8 {
        present[1 << bit] = true;
    }
    for mask in observed {
        present[mask as usize] = true;
        if mask.count_ones() >= 3 {
            for bit in 0..8 {
                present[(mask ^ (1 << bit)) as usize] = true;
            }
        }
    }
    (1..=255u8).filter(|&m| present[m as usize]).collect()
}

fn one_row(r: &Repairer, donor: usize) -> bool {
    let geo = r.geo();
    let stride = geo.mcux * r.ns;
    let a = dct_basis();
    for slot in 0..stride {
        let src = r.d.coef_block(donor * stride + slot);
        let dst = r.d.coef_block((geo.mcuy - 1) * stride + slot);
        if dst[8..].iter().any(|&value| value != 0.) {
            return false;
        }
        let q = &r.qt[geo.slot_comp[slot % r.ns]];
        for x in 0..8 {
            let mut err = f64::from(dst[x] * q[x]);
            let mut limit = 0.5 * f64::from(q[x]) + 0.375;
            for y in 0..8 {
                let k = y * 8 + x;
                let factor = 8f64.sqrt() * f64::from(a[y]);
                err -= factor * f64::from(src[k] * q[k]);
                limit += factor.abs() * (0.5 * f64::from(q[k]) + 0.375);
            }
            if err.abs() > limit + 1e-4 {
                return false;
            }
        }
    }
    true
}

fn chroma_overlap(r: &Repairer, donor: usize, at: usize, mask: u8) -> bool {
    let geo = r.geo();
    if geo.hv.as_slice() != [(2, 2), (1, 1), (1, 1)] || mask.count_ones() < 3 {
        return false;
    }
    let last = geo.mcuy - 1;
    let common = ((geo.y - 16 * last) / 2).saturating_sub(1);
    if common < 4 {
        return false;
    }
    let Ok(u) = usize::try_from(r.d.u_of(at)) else {
        return false;
    };
    let mut touched = None;
    for bit in 0..8 {
        if mask & (128 >> bit) == 0 {
            continue;
        }
        let Some(g) = r.d.blk_pos[..r.pix.len()]
            .partition_point(|&p| p <= 8 * u as i64 + bit)
            .checked_sub(1)
        else {
            return false;
        };
        if geo.blk_comp[g] == 0
            || g / r.ns / geo.mcux != last
            || touched.replace(g).is_some_and(|old| old != g)
        {
            return false;
        }
    }
    let stride = geo.mcux * r.ns;
    for slot in 0..stride {
        let (si, _, sy) = geo.slots[slot % r.ns];
        if sy != 0 {
            continue;
        }
        let a = r.d.coef_block(donor * stride + slot);
        let b = r.d.coef_block(last * stride + slot);
        if si == 0 {
            if a != b {
                return false;
            }
        } else if !repeated_scan::shared_rows(&a, &b, &r.qt[si], common) {
            return false;
        }
    }
    true
}

pub(super) fn resolve(r: &Repairer) -> Search {
    let geo = r.geo();
    if r.d.valid
        || r.d.hdr().ri != geo.mcux
        || !(4..=128).contains(&geo.mcuy)
        || geo.mcux < 3
        || r.d.iv.len() != geo.mcuy
        || r.pix.len() > 2048
        || r.data.len() > 512 << 10
        || !matches!(geo.ncomp, 1 | 3)
        || !matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
        || (geo.ncomp == 3 && geo.hv[1..] != [(1, 1), (1, 1)])
        || geo.y % (8 * geo.hv[0].1) == 0
    {
        return Ok(None);
    }
    let Some(runs) = motifs::restart_runs(r) else {
        return Ok(None);
    };
    if runs.len() != geo.mcuy || runs.iter().any(|v| v.is_empty() || v.len() > 4096) {
        return Ok(None);
    }
    let last = runs.len() - 1;
    let mut bad = Vec::new();
    let mut offsets = Vec::new();
    let mut start = r.d.start;
    let mut reader = byte_restarts::Interval::default();
    for (k, &raw) in runs.iter().enumerate() {
        offsets.push(start);
        start += raw.len() + 2;
        match reader.boundary(raw, &r.sh, geo.mcux) {
            Some(n) if n == raw.len() => (),
            Some(n) if raw[n..].iter().all(|&x| x == 255) => return Ok(None),
            _ => bad.push(k),
        }
    }
    let &[a, b, c] = bad.as_slice() else {
        return Ok(None);
    };
    if c != last {
        return Ok(None);
    }
    let Some(pos) = disagreements(runs[a], runs[b]) else {
        return Ok(None);
    };
    let observed = pos.map(|i| runs[a][i] ^ runs[b][i]);
    let mut common = None;
    for i in pos {
        let mut row = runs[a].to_vec();
        row[i] = runs[b][i];
        if reader.boundary(&row, &r.sh, geo.mcux) != Some(row.len()) {
            continue;
        }
        let Some(covered) = witnessed_prefix(&runs[..last], [a, b], &row, pos) else {
            continue;
        };
        if common.replace((row, covered)).is_some() {
            return Err(TIE);
        }
    }
    let Some((row, covered)) = common else {
        return Ok(None);
    };
    let mut bytes = r.data.as_ref().clone();
    for k in [a, b] {
        bytes[offsets[k]..offsets[k] + row.len()].copy_from_slice(&row);
    }
    let changes = masks(observed);
    let raw = runs[last];
    let trials = raw.len() * changes.len();
    if trials
        .checked_mul(raw.len() + 64 * geo.mcux * r.ns)
        .ok_or(LIMIT)?
        > 32 << 20
    {
        return Err(LIMIT);
    }
    let mut replays = (65536 / r.pix.len()).min(96).min((32 << 20) / r.data.len());
    let range = offsets[last]..offsets[last] + raw.len();
    let mut result = None;
    for at in range.clone() {
        for &mask in &changes {
            bytes[at] ^= mask;
            if reader.boundary(&bytes[range.clone()], &r.sh, geo.mcux) == Some(raw.len()) {
                replays = replays.checked_sub(1).ok_or(LIMIT)?;
                let q = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
                if byte_repair::complete(&q)
                    && q.first_conflict().is_none()
                    && edit_vote::consistency(&q) != Some(false)
                    && !edit_vote::contradiction(&q)
                    && motifs::encode(&q, &q.d.coef_array()).as_deref() == Some(bytes.as_slice())
                    && byte_evidence::score(&q).is_some()
                {
                    let supported = if geo.hv[0].1 == 1 && geo.y % 8 == 1 {
                        one_row(&q, a)
                    } else if bytes[at] == 255
                        || r.data[at] == 255
                        || (at > range.start && bytes[at - 1] == 255)
                    {
                        return Err(TIE);
                    } else {
                        repeated_scan::tail_matches(&q, a, at, mask)
                            || chroma_overlap(&q, a, at, mask)
                    };
                    if supported
                        && witnessed_sites(&q, offsets[a], pos, observed, covered, at, mask)
                    {
                        if result.is_some() {
                            return Err(TIE);
                        }
                        result = Some(bytes.clone());
                    }
                }
            }
            bytes[at] ^= mask;
        }
    }
    Ok(result)
}
