use super::{
    byte_evidence,
    byte_repair::{self, Interval},
    byte_scan, edit_vote, Repairer,
};
use crate::byte_repair::Edit;

const MAX_REGIONS: usize = 16;
const MAX_RAW: usize = 8192;
const MAX_HYPOTHESES: usize = 16_384;

#[derive(Copy, Clone, Debug)]
struct Trial {
    mask: u8,
    offset: usize,
    score: f64,
}

struct Region {
    span: Interval,
    choices: Vec<Trial>,
}

pub(super) fn impossible(r: &Repairer, g: usize) -> bool {
    let geo = r.geo();
    let si = geo.blk_comp[g];
    let q = f64::from(r.qdc[si]);
    if (r.d.dc[g] as f64 * q + 0.5).abs() > 127.5 + q * 0.5 + 0.25 / 8. {
        return true;
    }
    if geo.ncomp > 1 {
        let (h, v) = geo.hv[si];
        if geo.blk_bx[g] * 8 * geo.hmax >= geo.x * h || geo.blk_by[g] * 8 * geo.vmax >= geo.y * v {
            return false;
        }
    }
    r.impossible_blocks(&[g], &r.pix[g..g + 1])
}

fn regions(r: &Repairer) -> Option<Vec<Region>> {
    let d = &r.d;
    let end = d.eoi?;
    if d.iv.len() < 2 || d.iv.len() != d.intervals.len() || end + 2 != r.data.len() {
        return None;
    }
    let mut left = d.start;
    let mut result = Vec::new();
    let mut seen = 0;
    let boundaries = r.data[d.start..end]
        .windows(2)
        .enumerate()
        .filter_map(|(i, w)| (w[0] == 255 && (208..216).contains(&w[1])).then_some(d.start + i))
        .chain(std::iter::once(end));
    for right in boundaries {
        let iv = d.iv.get(seen)?;
        if left > right || (right != end && r.data[right + 1] != 208 + (seen % 8) as u8) {
            return None;
        }
        let mcu = iv.m0 as usize;
        let stop = iv.m1 as usize;
        if !iv.valid || (mcu * r.ns..stop * r.ns).any(|g| impossible(r, g)) {
            let raw = &r.data[left..right];
            if raw.len() > MAX_RAW
                || raw.windows(4).any(|b| b == [0; 4] || b == [255; 4])
                || result.len() >= MAX_REGIONS
            {
                return None;
            }
            let span = Interval {
                offset: left,
                end: right,
                mcu,
                count: stop - mcu,
            };
            result.push(Region {
                span,
                choices: Vec::new(),
            });
        }
        seen += 1;
        left = right + 2;
    }
    (seen == d.iv.len() && result.len() >= 2).then_some(result)
}

fn gather(region: &mut Region, r: &Repairer, remaining: &mut usize) -> Option<()> {
    let iv = &region.span;
    let raw = &r.data[iv.offset..iv.end];
    let unit = raw.len() + 64 * iv.count * r.ns;
    let mut evaluator = byte_repair::Evaluator::new(iv, r);
    let complete = byte_scan::suspect_interval(raw, &r.sh, iv.count * r.ns, |pos, n, bytes| {
        if n != 1 || bytes.len() != 1 {
            return true;
        }
        if *remaining < unit || region.choices.len() >= MAX_HYPOTHESES {
            return false;
        }
        *remaining -= unit;
        let offset = iv.offset + pos;
        let edit = Edit {
            offset,
            remove: vec![raw[pos]],
            insert: bytes.to_vec(),
        };
        if let Some(score) = evaluator.cost(&edit) {
            region.choices.push(Trial {
                mask: raw[pos] ^ bytes[0],
                offset,
                score,
            });
        }
        true
    });
    if !complete || region.choices.is_empty() {
        return None;
    }
    region.choices.sort_by(|a, b| a.score.total_cmp(&b.score));
    Some(())
}

fn choose(regions: &[Region]) -> Option<Vec<Trial>> {
    let mut models = Vec::new();
    for mask in 0..=255u8 {
        let mut score = 0.;
        let mut gap = f64::INFINITY;
        let mut edits = Vec::new();
        for g in regions {
            let mut choices = g.choices.iter().filter(|x| {
                if mask == 0 {
                    x.mask.is_power_of_two()
                } else {
                    x.mask == mask
                }
            });
            let Some(best) = choices.next() else {
                break;
            };
            if let Some(second) = choices.next() {
                gap = gap.min(second.score - best.score);
            }
            edits.push(*best);
            score += best.score;
        }
        if edits.len() == regions.len() {
            models.push((score, gap, edits));
        }
    }
    models.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (score, gap, edits) = models.first()?;
    let runner = models.iter().skip(1).find(|x| {
        x.2.iter()
            .zip(edits)
            .any(|(a, b)| a.offset != b.offset || a.mask != b.mask)
    });
    let isolated = edits.iter().all(|e| e.mask.is_power_of_two());
    let forced = regions.iter().all(|g| g.choices.len() == 1);
    if isolated && regions.len() < 3 && !forced {
        return None;
    }
    let lead = if isolated { 8. } else { 6. };
    let tolerance = if isolated { 0. } else { 1. };
    if *gap < lead
        || runner.is_some_and(|x| x.0 - score < lead)
        || regions
            .iter()
            .zip(edits)
            .any(|(g, e)| e.score > g.choices[0].score + tolerance)
    {
        return None;
    }
    Some(edits.clone())
}

pub(super) fn repair_decoded(r: &Repairer) -> Option<Vec<u8>> {
    let mut groups = regions(r)?;
    let mut budget = 128 << 20;
    for g in &mut groups {
        gather(g, r, &mut budget)?;
    }
    let edits = choose(&groups)?;
    let mut output = r.data.as_ref().clone();
    for e in edits {
        output[e.offset] ^= e.mask;
    }
    let checked = byte_repair::decode(&output).ok()??;
    if !byte_repair::complete(&checked) || edit_vote::consistency(&checked) == Some(false) {
        return None;
    }
    byte_evidence::score(&checked)?;
    Some(output)
}

pub(super) fn companion(r: &Repairer, anchor: usize, mask: u8) -> Option<usize> {
    let d = &r.d;
    if !byte_repair::complete(r) || d.iv.len() < 4 || mask.count_ones() < 2 {
        return None;
    }
    let raw = |i: usize| {
        let (u, v, _) = d.intervals[i];
        &d.buf[u..v]
    };
    let first = raw(anchor);
    if (0..d.iv.len())
        .filter(|&i| i != anchor && raw(i) == first)
        .take(2)
        .count()
        < 2
    {
        return None;
    }
    let flat = |start: usize, stop: usize, dc: &[i64]| {
        let a = start * r.ns;
        let b = stop * r.ns;
        let index = d.ac.partition_point(|v| (*v >> 17) < a as i64);
        d.ac.get(index).is_none_or(|v| (*v >> 17) >= b as i64)
            && d.dc[a..b].chunks_exact(r.ns).all(|tile| tile == dc)
    };
    let mut found = None;
    for (k, iv) in d.iv.iter().enumerate() {
        let start = iv.m0 as usize;
        let stop = iv.m1 as usize;
        let count = stop - start;
        if k == anchor || count == 0 {
            continue;
        }
        let dc = &d.dc[start * r.ns..(start + 1) * r.ns];
        if !flat(start, stop, dc) {
            continue;
        }
        for pair in [k.checked_sub(2), (k + 2 < d.iv.len()).then_some(k + 1)]
            .into_iter()
            .flatten()
        {
            if (pair..pair + 2).contains(&anchor) || raw(pair) != raw(pair + 1) {
                continue;
            }
            let witness = &d.iv[pair];
            let a = witness.m0 as usize;
            let b = witness.m1 as usize;
            let expected = &d.dc[a * r.ns..(a + 1) * r.ns];
            if b - a < count || dc == expected || !flat(a, b, expected) {
                continue;
            }
            let bits = (iv.starts[count] - iv.ub * 8) as usize;
            if witness.starts[count] - witness.ub * 8 != bits as i64 {
                continue;
            }
            let mut changed = None;
            let agrees = raw(k)
                .iter()
                .zip(raw(pair))
                .enumerate()
                .all(|(i, (&x, &y))| {
                    let pad = if i + 1 == raw(k).len() {
                        (8 - bits % 8) % 8
                    } else {
                        0
                    };
                    let y = y | ((1u16 << pad) - 1) as u8;
                    x == y
                        || (x != 255 && y != 255 && x ^ y == mask && changed.replace(i).is_none())
                });
            let Some(index) = changed.filter(|_| agrees) else {
                continue;
            };
            let width = r.geo().mcux;
            let mut vertical = false;
            let mut supports = |m: usize, adjacent_row: bool| {
                if (start..stop).contains(&m) {
                    return true;
                }
                vertical |= adjacent_row;
                flat(m, m + 1, expected)
            };
            if !(start..stop).all(|m| {
                (m % width == 0 || supports(m - 1, false))
                    && (m % width + 1 == width || supports(m + 1, false))
                    && (m < width || supports(m - width, true))
                    && (m + width >= d.n || supports(m + width, true))
            }) || !vertical
            {
                continue;
            }
            if count == 1 {
                if width == 1 {
                    continue;
                }
                let x = start % width;
                let y = start / width;
                let neighborhood =
                    (y.saturating_sub(1)..=(y + 1).min((d.n - 1) / width)).flat_map(|row| {
                        (x.saturating_sub(1)..=(x + 1).min(width - 1))
                            .map(move |col| row * width + col)
                    });
                if !neighborhood
                    .into_iter()
                    .all(|m| m == start || flat(m, m + 1, expected))
                {
                    continue;
                }
            }
            let u = iv.ub + index as i64;
            if found.replace(u).is_some_and(|other| u != other) {
                return None;
            }
        }
    }
    let u = found?;
    Some(d.start + d.r2u.iter().position(|&x| x == u)?)
}
