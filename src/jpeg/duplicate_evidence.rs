use super::{
    byte_evidence, byte_repair, byte_restarts, byte_scan, edge_extension::Side, edit_vote, motifs,
    scan::Block, Repairer,
};
use crate::byte_repair::Edit;
type Search = Result<Option<Vec<u8>>, &'static str>;
const LIMIT: &str = "JPEG duplicate evidence search exceeded its limit";
const TIE: &str = "multiple JPEG duplicate repairs remain possible";

fn terminal(r: &Repairer, raw: &[u8], offset: usize) -> Search {
    let geo = r.geo();
    let Some(iv) = r.d.iv.last() else {
        return Ok(None);
    };
    if geo.ncomp != 1
        || geo.y % 8 != 1
        || geo.y < 9
        || geo.mcux < 4
        || iv.valid
        || (iv.m0 as usize) < (geo.mcuy - 1) * geo.mcux
        || r.d.iv.iter().filter(|v| !v.valid).count() != 1
        || raw.len() > 384
        || !raw
            .windows(2)
            .any(|v| v[0] == v[1] && !matches!(v[0], 0 | 255))
    {
        return Ok(None);
    }
    let span = byte_repair::Interval {
        offset,
        end: offset + raw.len(),
        mcu: iv.m0 as usize,
        count: (iv.m1 - iv.m0) as usize,
    };
    let mut decoder = byte_restarts::Interval::default();
    let mut answer = None;
    for i in 0..raw.len().saturating_sub(1) {
        if raw[i] != raw[i + 1]
            || matches!(raw[i], 0 | 255)
            || i > 0 && raw[i - 1] == raw[i]
            || raw.get(i + 2) == Some(&raw[i])
        {
            continue;
        }
        let mut line = raw.to_vec();
        line.remove(i);
        if decoder.boundary(&line, &r.sh, span.count) != Some(line.len()) {
            continue;
        }
        let mut data = r.data.as_ref().clone();
        data.remove(offset + i);
        let q = Repairer::from_shared(data, r.sh.clone(), false);
        if !byte_repair::complete(&q)
            || edit_vote::consistency(&q) != Some(true)
            || q.first_conflict().is_some()
        {
            continue;
        }
        let blocks = q.d.coef_array();
        let row = &blocks[(geo.mcuy - 1) * geo.mcux..];
        if row.iter().any(|b| b[8..].iter().any(|&x| x != 0.))
            || row
                .iter()
                .filter(|b| b[1..8].iter().filter(|&&x| x != 0.).count() >= 3)
                .count()
                < 4
            || motifs::encode(&q, &blocks).as_deref() != Some(q.data.as_slice())
            || byte_evidence::score(&q).is_none()
        {
            continue;
        }
        if answer.replace((i, q.data.as_ref().clone())).is_some() {
            return Err(TIE);
        }
    }
    let Some((index, bytes)) = answer else {
        return Ok(None);
    };
    let mut rivals = 0;
    let mut found = false;
    let mut conflict = false;
    let done = byte_scan::deep_interval(raw, &r.sh, span.count, |i, n, word| {
        if i == index && n == 1 && word.is_empty() {
            found = true;
            return true;
        }
        rivals += 1;
        if rivals * span.count > 16384 {
            return false;
        }
        let edit = Edit {
            offset: offset + i,
            remove: raw[i..i + n].to_vec(),
            insert: word.to_vec(),
        };
        let Some((_, px)) = span.decode_interval(r, &edit) else {
            return true;
        };
        if px
            .iter()
            .any(|b| b[8..].iter().zip(b.iter().cycle()).any(|(a, c)| a != c))
        {
            return true;
        }
        conflict = edit_vote::compatible(r, &span, &edit);
        !conflict
    });
    if conflict {
        return Err(TIE);
    }
    if !done || !found {
        return Err(LIMIT);
    }
    Ok(Some(bytes))
}

fn continuous(r: &Repairer, q: &Repairer, changed: &[usize], witness: usize) -> bool {
    if changed.len() == 1 {
        return true;
    }
    if edit_vote::consistency(q) != Some(true) || changed.windows(2).any(|t| t[0] + 1 != t[1]) {
        return false;
    }
    let shift = (r.d.buf.len() as i64 - q.d.buf.len() as i64) * 8;
    let mut joined = false;
    for &g in changed {
        let delta = r.d.blk_pos[g] - q.d.blk_pos[g];
        if g == changed[0] {
            if delta != 0 {
                return false;
            }
            continue;
        }
        if delta == shift {
            if g <= witness
                || r.d.coef_block(g)[1..] != q.d.coef_block(g)[1..]
                || r.d.dc[g] - q.d.dc[g] != r.d.dc[g - 1] - q.d.dc[g - 1]
            {
                return false;
            }
            joined = true;
        } else if joined {
            return false;
        }
    }
    true
}

fn edge(r: &Repairer, q: &Repairer, changed: &[usize]) -> bool {
    let geo = q.geo();
    let mut supported = false;
    for (length, vertical) in [(geo.x, false), (geo.y, true)] {
        let Some(side) = Side::new(length, 1, vertical, &q.qt[0]) else {
            continue;
        };
        let mut peers = 0;
        let mut witness = None;
        for g in 0..q.pix.len() {
            if geo.blk_comp[g] != 0
                || !side.covers(q, g)
                || geo.blk_bx[g] * 8 >= geo.x
                || geo.blk_by[g] * 8 >= geo.y
            {
                continue;
            }
            let b = q.d.coef_block(g);
            if side.excess(&b) > 1e-5 {
                return false;
            }
            if changed.contains(&g) {
                if side.excess(&r.d.coef_block(g)) > 4. {
                    witness = Some(g);
                }
            } else if b[1..].iter().any(|&x| x != 0.) {
                peers += 1;
            }
        }
        if let Some(g) = witness {
            supported |= peers >= 3 && continuous(r, q, changed, g);
        }
    }
    supported
}

fn graphic(r: &Repairer, q: &Repairer, g: usize) -> bool {
    let geo = q.geo();
    let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
    if (x + 1) * 8 > geo.x || (y + 1) * 8 > geo.y || q.qt[0].iter().any(|&v| v > 14.) {
        return false;
    }
    let slopes = |b: &Block, step: usize| {
        (1..8)
            .filter(|&i| {
                (0..8).any(|j| {
                    let k = i * step + j * (8 / step);
                    (b[k] - b[k - step]).abs() > 8.
                })
            })
            .count()
    };
    let b = &q.pix[g];
    let (h, v) = (slopes(b, 1), slopes(b, 8));
    if h == 0 || v == 0 || h + v > 3 || slopes(&r.pix[g], 1) + slopes(&r.pix[g], 8) < 7 {
        return false;
    }
    let mut vertical = false;
    let mut horizontal = false;
    for j in 0..q.pix.len() {
        if geo.blk_comp[j] != 0 {
            continue;
        }
        let (xx, yy) = (geo.blk_bx[j], geo.blk_by[j]);
        if xx * 8 >= geo.x || yy * 8 >= geo.y {
            continue;
        }
        if xx == x
            && yy.abs_diff(y) == 1
            && (0..8).all(|k| {
                (q.pix[j][k + if yy < y { 56 } else { 0 }] - b[k + if yy < y { 0 } else { 56 }])
                    .abs()
                    <= 6.
            })
        {
            vertical = true;
        }
        if yy == y
            && xx.abs_diff(x) == 1
            && (0..8).all(|k| {
                (q.pix[j][k * 8 + if xx < x { 7 } else { 0 }]
                    - b[k * 8 + if xx < x { 0 } else { 7 }])
                .abs()
                    <= 6.
            })
        {
            horizontal = true;
        }
    }
    vertical && horizontal
}

fn supports(r: &Repairer, q: &Repairer) -> bool {
    let before = r.d.coef_array();
    let after = q.d.coef_array();
    let changes: Vec<_> = (0..before.len())
        .filter(|&g| before[g] != after[g])
        .collect();
    if changes.is_empty()
        || changes.len() > 4
        || changes.iter().any(|&g| {
            q.geo().blk_comp[g] != 0
                || g / q.ns != changes[0] / q.ns
                || q.geo().blk_bx[g] * 8 >= q.geo().x
                || q.geo().blk_by[g] * 8 >= q.geo().y
        })
    {
        return false;
    }
    let g = changes[0];
    edge(r, q, &changes)
        || (changes.len() == 1
            && before[g][0] == after[g][0]
            && edit_vote::consistency(q) == Some(true)
            && graphic(r, q, g))
}

pub(super) fn resolve(r: &Repairer) -> Search {
    let geo = r.geo();
    if r.d.buf.len() > 8192
        || r.pix.len() > 1024
        || r.data.len() > 512 << 10
        || r.d.iv.len() != r.d.intervals.len()
        || r.d.eoi != r.data.len().checked_sub(2)
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !(geo.ncomp == 1
            || geo.ncomp == 3
                && geo.hv[1..] == [(1, 1), (1, 1)]
                && matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
                && r.d.hdr().scan.iter().map(|c| c.id).eq([1, 2, 3]))
    {
        return Ok(None);
    }
    let Some(runs) = motifs::restart_runs(r) else {
        return Ok(None);
    };
    if !r.d.valid {
        let Some(&last) = runs.last() else {
            return Ok(None);
        };
        return terminal(r, last, r.data.len() - 2 - last.len());
    }
    let mut start = r.d.start;
    let mut count = 0;
    let mut decoder = byte_restarts::Interval::default();
    let mut answer = None;
    let mut replay = 0;
    for (raw, iv) in runs.iter().zip(&r.d.iv) {
        for width in 3..=32.min(raw.len() / 2) {
            for (i, twin) in raw.windows(2 * width).enumerate() {
                if twin[0] != twin[width]
                    || twin[..width] != twin[width..]
                    || (i > 0 && raw[i - 1] == twin[width - 1])
                {
                    continue;
                }
                count += 1;
                if count > 64 {
                    return if answer.is_none() {
                        Ok(None)
                    } else {
                        Err(LIMIT)
                    };
                }
                let mut line = raw.to_vec();
                line.drain(i..i + width);
                if decoder.boundary(&line, &r.sh, (iv.m1 - iv.m0) as usize) != Some(line.len()) {
                    continue;
                }
                replay += 1;
                if replay > 12 {
                    return if answer.is_none() {
                        Ok(None)
                    } else {
                        Err(LIMIT)
                    };
                }
                let mut data = r.data.as_ref().clone();
                data.drain(start + i..start + i + width);
                let q = Repairer::from_shared(data, r.sh.clone(), false);
                if !byte_repair::complete(&q)
                    || q.first_conflict().is_some()
                    || edit_vote::consistency(&q) == Some(false)
                    || edit_vote::contradiction(&q)
                    || byte_evidence::score(&q).is_none()
                    || motifs::encode(&q, &q.d.coef_array()).as_deref() != Some(q.data.as_slice())
                {
                    continue;
                }
                if answer.is_some() {
                    return Err(TIE);
                }
                let unit = &twin[..width];
                if unit.windows(2).filter(|v| v[0] != v[1]).count() < 2
                    || raw.windows(width).filter(|&v| v == unit).take(3).count() != 2
                    || !supports(r, &q)
                {
                    return Ok(None);
                }
                answer = Some(q.data.as_ref().clone());
            }
        }
        start += raw.len() + 2;
    }
    Ok(answer)
}
