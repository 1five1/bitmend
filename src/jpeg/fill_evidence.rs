use super::{byte_evidence, byte_repair, byte_restarts, edit_vote, islands, motifs, Repairer};
use std::collections::BTreeMap;
use std::ops::Range;

const FLANK: usize = 6;
const LIMIT: &str = "JPEG fill verification reached its work limit";
const SHORTER: &str = "a shorter JPEG overwrite is also plausible";
type Donor = (usize, usize);
type Search<T> = Result<T, &'static str>;

struct Mark {
    file: Range<usize>,
    raw: Range<usize>,
    interval: usize,
}

fn aligned(runs: &[&[u8]], broken: usize, gap: Range<usize>) -> bool {
    let base = runs[broken];
    let mut common = None;
    let mut count = 0;
    let mut before = false;
    let mut after = false;
    for (i, &run) in runs.iter().enumerate() {
        if i == broken
            || run.len() != base.len()
            || run[..gap.start] != base[..gap.start]
            || run[gap.end..] != base[gap.end..]
        {
            continue;
        }
        if common.replace(run).is_some_and(|old| old != run) {
            return false;
        }
        count += 1;
        before |= i < broken;
        after |= i > broken;
    }
    count >= 3 && before && after
}

fn locate(r: &Repairer) -> Option<Mark> {
    let d = &r.d;
    if r.data.len() > 512 << 10
        || d.buf.len() > 32 << 10
        || r.pix.len() > 2048
        || d.iv.len() > 256
        || !matches!(r.geo().ncomp, 1 | 3)
        || d.iv.len() != d.intervals.len()
        || d.eoi? + 2 != r.data.len()
        || d.iv.iter().filter(|iv| !iv.valid).count() > 1
    {
        return None;
    }
    let mut start = d.start;
    let mut mark = None;
    let runs = motifs::restart_runs(r)?;
    for (iv, &run) in d.iv.iter().zip(&runs) {
        if d.valid || !iv.valid {
            let mut i = 0;
            while i < run.len() {
                let p = i;
                i += 1;
                if !matches!(run[p], 0 | 255) {
                    continue;
                }
                while i < run.len() && run[i] == run[p] {
                    i += 1;
                }
                let first = p + usize::from(p > 0 && run[p - 1] == 255 && run[p] == 0);
                if i - first < 3 {
                    continue;
                }
                if mark.is_some() || i - first > 8 || first < FLANK || i + FLANK > run.len() {
                    return None;
                }
                mark = Some(Mark {
                    file: start + first..start + i,
                    raw: start..start + run.len(),
                    interval: iv.k,
                });
            }
        }
        start += run.len() + 2;
    }
    let mark = mark?;
    if !d.valid && d.hdr().ri > 0 {
        let full = d.n / d.hdr().ri;
        let gap = mark.file.start - mark.raw.start..mark.file.end - mark.raw.start;
        if mark.interval < full && aligned(runs.get(..full)?, mark.interval, gap) {
            return None;
        }
    }
    if byte_restarts::valid_with_fill(&r.data, &r.sh) {
        return None;
    }
    if d.valid && !edit_vote::contradiction(r) && edit_vote::consistency(r) != Some(false) {
        return None;
    }
    Some(mark)
}

fn body(src: &[u8], width: usize) -> Option<(Vec<u8>, usize)> {
    let mut result = Vec::with_capacity(width);
    for (i, &x) in src.iter().take(width).enumerate() {
        result.push(x);
        if x == 255 {
            result.push(0);
        }
        if result.len() >= width {
            return (result.len() == width).then_some((result, i + 1));
        }
    }
    None
}

fn proposals(
    r: &Repairer,
    mark: &Mark,
    mut budget: usize,
) -> Search<BTreeMap<Vec<u8>, Vec<Donor>>> {
    let mut result = BTreeMap::<Vec<u8>, Vec<Donor>>::new();
    let (Ok(a), Ok(b)) = (
        usize::try_from(r.d.u_of(mark.file.start)),
        usize::try_from(r.d.u_of(mark.file.end)),
    ) else {
        return Ok(result);
    };
    let iv = &r.d.iv[mark.interval];
    if a < iv.ub as usize + FLANK || b + FLANK > iv.ue as usize || a >= b {
        return Ok(result);
    }
    let data = &r.d.buf;
    let left = &data[a - FLANK..a];
    let right = &data[b..b + FLANK];
    if [left, right]
        .iter()
        .any(|s| s.windows(2).filter(|w| w[0] != w[1]).count() < 3)
    {
        return Ok(result);
    }
    let mut matched = 0;
    let mut view = Vec::new();
    for run in &r.d.iv {
        let start = run.ub as usize;
        let end = run.ue as usize;
        let bytes = &data[start..end];
        for phase in 0..8 {
            let shifted = if phase == 0 {
                bytes
            } else {
                view.clear();
                view.extend(
                    bytes
                        .windows(2)
                        .map(|x| x[0] << phase | x[1] >> (8 - phase)),
                );
                &view[..]
            };
            for (i, prefix) in shifted.windows(FLANK).enumerate() {
                if prefix != left {
                    continue;
                }
                budget = budget.checked_sub(1).ok_or(LIMIT)?;
                let j = i + FLANK;
                let Some((patch, n)) = body(&shifted[j..], mark.file.len()) else {
                    continue;
                };
                if shifted.get(j + n..j + n + FLANK) != Some(right) {
                    continue;
                }
                let stop = start + j + n + FLANK + usize::from(phase != 0);
                if start + i < b && stop > a {
                    continue;
                }
                matched += 1;
                if matched > 128 {
                    return Err(LIMIT);
                }
                let raw = r.d.start + *r.raw_index().get(start + j).ok_or(LIMIT)?;
                result.entry(patch).or_default().push((raw, phase));
                if result.len() > 8 {
                    return Err(LIMIT);
                }
            }
        }
    }
    Ok(result)
}

fn repeated(r: &Repairer, mark: &Mark, donors: &[Donor]) -> Option<()> {
    let d = &r.d;
    let first = d.u_of(mark.file.start) * 8;
    let end = d.u_of(mark.file.end) * 8;
    if first < 0 || end <= first {
        return None;
    }
    let starts = &d.blk_pos[..r.pix.len()];
    let locate = |pos| starts.partition_point(|&p| p <= pos).checked_sub(1);
    let lo = locate(first)?;
    let last = locate(end - 1)?;
    if last - lo >= r.ns || lo / r.ns != last / r.ns || end > r.ac_block_stop(last) {
        return None;
    }
    let m = lo / r.ns;
    let geo = r.geo();
    let width = geo.mcux;
    let (h, v) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let full = |j: usize| (j % width + 1) * 8 * h <= geo.x && (j / width + 1) * 8 * v <= geo.y;
    if !full(m) {
        return None;
    }
    let blocks = d.coef_array();
    let enough = blocks[lo..=last]
        .iter()
        .flat_map(|b| &b[1..])
        .filter(|&&v| v != 0.)
        .take(8)
        .count()
        == 8;
    if !enough {
        return None;
    }
    let group = |j: usize| &blocks[j * r.ns..(j + 1) * r.ns];
    let mut peers = Vec::new();
    for &(at, phase) in donors {
        let pos = d.u_of(at) * 8 + phase as i64;
        if pos < 0 {
            continue;
        }
        let Some(g) = locate(pos) else {
            continue;
        };
        let j = g / r.ns;
        if j == m || !full(j) || g % r.ns != lo % r.ns || group(m) != group(j) {
            continue;
        }
        if r.ac_block_stop(g) - pos != r.ac_block_stop(lo) - first {
            continue;
        }
        if j % width == m % width || j / width == m / width {
            peers.push(j);
        }
    }
    peers
        .iter()
        .any(|&j| j < m && peers.contains(&(2 * m - j)))
        .then_some(())
}

fn feasible(r: &Repairer) -> bool {
    byte_repair::complete(r)
        && r.first_conflict().is_none()
        && !edit_vote::contradiction(r)
        && byte_evidence::score(r).is_some()
}

fn necessary(r: &Repairer, mark: &Mark, patch: &[u8], budget: &mut usize) -> Search<()> {
    let iv = &r.d.iv[mark.interval];
    let count = (iv.m1 - iv.m0) as usize;
    let mut current = r.data[mark.raw.clone()].to_vec();
    let original = &r.data[mark.file.clone()];
    let start = mark.file.start - mark.raw.start;
    let active: Vec<_> = (0..patch.len())
        .filter(|&i| original[i] != patch[i])
        .collect();
    let all = (1usize << active.len()) - 1;
    if (current.len() + 64 * r.ns * count) * all > 8 << 20 {
        return Err(LIMIT);
    }
    let mut decoder = byte_restarts::Interval::default();
    for mask in 1..all {
        for (j, &i) in active.iter().enumerate() {
            current[start + i] = if mask & (1 << j) == 0 {
                original[i]
            } else {
                patch[i]
            };
        }
        let Some(n) = decoder.boundary(&current, &r.sh, count) else {
            continue;
        };
        if n != current.len() {
            if current[n..].iter().all(|&v| v == 255) {
                return Err(SHORTER);
            }
            continue;
        }
        *budget = budget.checked_sub(1).ok_or(LIMIT)?;
        let mut data = r.data.as_ref().clone();
        data[mark.raw.clone()].copy_from_slice(&current);
        let trial = Repairer::from_shared(data, r.sh.clone(), false);
        if feasible(&trial) && edit_vote::consistency(&trial) != Some(false) {
            return Err(SHORTER);
        }
    }
    Ok(())
}

pub(super) fn resolve(r: &Repairer) -> Search<Option<Vec<u8>>> {
    let Some(mark) = locate(r) else {
        return Ok(None);
    };
    let proposed = proposals(r, &mark, 4096)?;
    let mut winner = None;
    let mut plausible = 0;
    let mut budget = 32usize
        .min(65536 / r.pix.len().max(1))
        .min((16 << 20) / r.data.len().max(1));
    for (patch, donors) in proposed {
        if patch.as_slice() == &r.data[mark.file.clone()] {
            continue;
        }
        budget = budget.checked_sub(1).ok_or(LIMIT)?;
        let mut data = r.data.as_ref().clone();
        data[mark.file.clone()].copy_from_slice(&patch);
        let checked = Repairer::from_shared(data, r.sh.clone(), false);
        if !feasible(&checked)
            || edit_vote::consistency(&checked) == Some(false)
            || motifs::encode(&checked, &checked.d.coef_array()).as_deref()
                != Some(checked.data.as_slice())
        {
            continue;
        }
        plausible += 1;
        if donors.len() < 2
            || patch
                .iter()
                .filter(|&&v| v != r.data[mark.file.start])
                .count()
                < 3
            || repeated(&checked, &mark, &donors).is_none()
        {
            continue;
        }
        if r.d.valid {
            let iv = &r.d.iv[mark.interval];
            let bad =
                (iv.m0 as usize * r.ns..iv.m1 as usize * r.ns).any(|g| islands::impossible(r, g));
            if !bad && edit_vote::consistency(r) != Some(false) {
                continue;
            }
        }
        if winner.is_some() {
            return Err("multiple JPEG fill repairs validated");
        }
        necessary(r, &mark, &patch, &mut budget)?;
        winner = Some(checked.data.as_ref().clone());
    }
    if winner.is_some() && plausible > 1 {
        return Err("conflicting JPEG fill witnesses");
    }
    Ok(winner)
}
