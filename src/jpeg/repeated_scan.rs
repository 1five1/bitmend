use super::{
    byte_evidence, byte_repair, byte_restarts, edit_vote, islands, motifs,
    scan::{dct_basis, Block},
    Repairer,
};
use std::collections::BTreeMap;
use std::ops::Range;

const MAX_ROWS: usize = 128;
const MAX_RUN: usize = 4096;
const MAX_REPLAYS: usize = 48;
const LIMIT: &str = "JPEG restart row search exceeded its work limit";
const AMBIGUOUS: &str = "competing JPEG restart row repairs";
type Search<T> = Result<T, &'static str>;

struct Budget {
    replays: usize,
    work: usize,
}

impl Budget {
    fn new(r: &Repairer) -> Self {
        Self {
            replays: MAX_REPLAYS
                .min((32 << 20) / (r.data.len() + MAX_RUN))
                .min(131_072 / r.pix.len().max(1)),
            work: 8 << 20,
        }
    }

    fn reserve(&mut self, units: usize) -> Search<()> {
        self.work = self.work.checked_sub(units).ok_or(LIMIT)?;
        Ok(())
    }

    fn decode(&mut self, bytes: &[u8]) -> Search<Option<Repairer>> {
        self.replays = self.replays.checked_sub(1).ok_or(LIMIT)?;
        byte_repair::decode(bytes).map_err(|_| LIMIT)
    }
}

struct Rows<'a> {
    r: &'a Repairer,
    raw: Vec<&'a [u8]>,
    start: Vec<usize>,
    valid: Vec<bool>,
    full: usize,
}

impl<'a> Rows<'a> {
    fn new(r: &'a Repairer) -> Option<Self> {
        let geo = r.geo();
        let ri = r.d.hdr().ri;
        if ri != geo.mcux
            || !(4..=MAX_ROWS).contains(&geo.mcuy)
            || r.data.len() > 2 << 20
            || r.pix.len() > 4096
            || !matches!(geo.ncomp, 1 | 3)
            || r.d.iv.len() != geo.mcuy
            || !matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
            || (geo.ncomp == 3 && geo.hv[1..] != [(1, 1), (1, 1)])
        {
            return None;
        }
        let height = if geo.ncomp == 1 { 8 } else { 8 * geo.vmax };
        let full = geo.y / height;
        let raw = motifs::restart_runs(r)?;
        if raw.len() != geo.mcuy || full > raw.len() {
            return None;
        }
        let mut valid = Vec::new();
        let mut start = Vec::new();
        let mut pos = r.d.start;
        let mut reader = byte_restarts::Interval::default();
        for &run in &raw {
            if run.len() > MAX_RUN {
                return None;
            }
            let boundary = if r.d.valid {
                Some(run.len())
            } else {
                reader.boundary(run, &r.sh, ri)
            };
            if boundary.is_some_and(|n| n < run.len() && run[n..].iter().all(|&b| b == 255)) {
                return None;
            }
            valid.push(boundary == Some(run.len()));
            start.push(pos);
            pos += run.len() + 2;
        }
        Some(Self {
            r,
            raw,
            start,
            valid,
            full,
        })
    }

    fn patch(&self, k: usize, expected: &[u8]) -> Vec<u8> {
        let mut bytes = self.r.data.as_ref().clone();
        bytes.splice(
            self.start[k]..self.start[k] + self.raw[k].len(),
            expected.iter().copied(),
        );
        bytes
    }

    fn corroborated(&self, k: usize, fixed: &Repairer, budget: &mut Budget) -> Search<bool> {
        if !self.valid[k] {
            return Ok(true);
        }
        let mut bytes = fixed.data.as_ref().clone();
        let i = self.start[k];
        bytes[i..i + self.raw[k].len()].copy_from_slice(self.raw[k]);
        let Some(other) = budget.decode(&bytes)? else {
            return Ok(false);
        };
        let iv = &other.d.iv[k];
        if edit_vote::contradiction(&other)
            || (iv.m0 as usize * other.ns..iv.m1 as usize * other.ns)
                .any(|g| islands::impossible(&other, g))
        {
            return Ok(true);
        }
        Ok(byte_repair::complete(&other)
            && edit_vote::consistency(&other) == Some(false)
            && edit_vote::consistency(fixed) == Some(true)
            && motifs::encode(&other, &other.d.coef_array()).as_deref()
                == Some(other.data.as_slice()))
    }
}

fn verified(bytes: &[u8], budget: &mut Budget) -> Search<Option<Repairer>> {
    let Some(fixed) = budget.decode(bytes)? else {
        return Ok(None);
    };
    if !byte_repair::complete(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || motifs::encode(&fixed, &fixed.d.coef_array()).as_deref() != Some(bytes)
        || byte_evidence::score(&fixed).is_none()
    {
        return Ok(None);
    }
    Ok(Some(fixed))
}

fn difference(a: &[u8], b: &[u8]) -> Option<Range<usize>> {
    if a.len() != b.len() {
        return None;
    }
    let first = a.iter().zip(b).position(|(x, y)| x != y)?;
    let end = a.iter().zip(b).rposition(|(x, y)| x != y)? + 1;
    Some(first..end)
}

fn unresolved(a: &[u8], b: &[u8]) -> bool {
    let n = a.len().min(b.len());
    let Some(i) = a.iter().zip(b).position(|(x, y)| x != y) else {
        return false;
    };
    i >= 8 && i + 17 <= n && a[i + 1..i + 17] == b[i + 1..i + 17]
}

fn projection(visible: usize) -> [[f64; 8]; 8] {
    let a = dct_basis();
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (0..8)
                .map(|p| f64::from(a[p * 8 + i]) * f64::from(a[p.min(visible - 1) * 8 + j]))
                .sum()
        })
    })
}

fn compatible(source: &Block, edge: &Block, q: &Block, weights: &[[f64; 8]; 8]) -> bool {
    for (v, row) in weights.iter().enumerate() {
        for u in 0..8 {
            let k = v * 8 + u;
            let mut error = f64::from(edge[k] * q[k]);
            let mut bound = 0.5 * f64::from(q[k]) + 0.375;
            for (j, &scale) in row.iter().enumerate() {
                let i = j * 8 + u;
                error -= scale * f64::from(source[i] * q[i]);
                bound += scale.abs() * (0.5 * f64::from(q[i]) + 0.375);
            }
            if error.abs() > bound + 1e-4 {
                return false;
            }
        }
    }
    true
}

pub(super) fn shared_rows(source: &Block, edge: &Block, q: &Block, rows: usize) -> bool {
    if rows < 4 {
        return false;
    }
    let a = dct_basis();
    for y in 0..rows {
        for u in 0..8 {
            let mut difference = 0.;
            let mut radius = 0.;
            for v in 0..8 {
                let k = v * 8 + u;
                let factor = f64::from(a[8 * y + v]);
                difference += factor * f64::from((edge[k] - source[k]) * q[k]);
                radius += factor.abs() * (f64::from(q[k]) + 0.75);
            }
            if difference.abs() > radius + 1e-4 {
                return false;
            }
        }
    }
    true
}

pub(super) fn tail_matches(r: &Repairer, donor: usize, at: usize, mask: u8) -> bool {
    let geo = r.geo();
    let bottom = geo.mcuy - 1;
    let height = if geo.ncomp == 1 { 1 } else { geo.vmax };
    let width = if geo.ncomp == 1 { 1 } else { geo.hmax };
    let rows = geo.y - bottom * 8 * height;
    let edge = projection((rows - 1) % 8 + 1);
    let Some(u) = usize::try_from(r.d.u_of(at)).ok() else {
        return false;
    };
    let mut touched = None;
    for bit in 0..8 {
        if mask & (128 >> bit) == 0 {
            continue;
        }
        let Some(g) = r.d.blk_pos[..r.pix.len()]
            .partition_point(|&v| v <= 8 * u as i64 + bit)
            .checked_sub(1)
        else {
            return false;
        };
        let (si, _, sy) = geo.slots[g % r.ns];
        if touched.replace(g / r.ns).is_some_and(|m| m != g / r.ns)
            || g / r.ns / geo.mcux != bottom
            || sy * 8 >= rows
            || geo.blk_bx[g] * 8 * width >= geo.x * geo.hv[si].0
        {
            return false;
        }
        if geo.hv[si].1 != height {
            if height != 2 || geo.hv[si].1 != 1 || mask.count_ones() < 3 {
                return false;
            }
            let src =
                r.d.coef_block((donor * geo.mcux + g / r.ns % geo.mcux) * r.ns + g % r.ns);
            if !shared_rows(
                &src,
                &r.d.coef_block(g),
                &r.qt[si],
                (rows / 2).saturating_sub(1),
            ) {
                return false;
            }
        }
    }
    let mut matches = 0;
    for x in 0..geo.mcux {
        let m = bottom * geo.mcux + x;
        let agrees = (0..r.ns).all(|slot| {
            let (si, _, sy) = geo.slots[slot];
            if geo.hv[si].1 != height || sy * 8 >= rows {
                return true;
            }
            let src = r.d.coef_block((donor * geo.mcux + x) * r.ns + slot);
            let dst = r.d.coef_block(m * r.ns + slot);
            if sy * 8 + 8 <= rows {
                src == dst
            } else {
                compatible(&src, &dst, &r.qt[si], &edge)
            }
        });
        if !agrees && Some(m) == touched {
            return false;
        }
        matches += usize::from(agrees);
    }
    matches >= 3 && matches + 1 >= geo.mcux
}

fn terminal(
    rows: &Rows,
    donor: usize,
    k: usize,
    mask: u8,
    budget: &mut Budget,
) -> Search<Option<Vec<u8>>> {
    let last = rows.full;
    let raw = rows.raw[last];
    let copies = rows.raw[donor];
    if raw.is_empty() || copies.len() < 16 || mask.count_ones() == 2 {
        return Ok(None);
    }
    let trials = raw.len() * if mask.is_power_of_two() { 8 } else { 1 };
    budget.reserve(
        trials
            .checked_mul(raw.len() + 64 * rows.r.ns * rows.r.geo().mcux)
            .ok_or(LIMIT)?,
    )?;
    let mut bytes = rows.patch(k, copies);
    let mut reader = byte_restarts::Interval::default();
    let mut winner = None;
    let range = rows.start[last]..rows.start[last] + raw.len();
    for at in range.clone() {
        for bit in 0..if mask.is_power_of_two() { 8 } else { 1 } {
            let m = if mask.is_power_of_two() {
                1 << bit
            } else {
                mask
            };
            let stuffing = bytes[at] == 255
                || bytes[at] ^ m == 255
                || (at > range.start && bytes[at - 1] == 255);
            bytes[at] ^= m;
            if reader.boundary(&bytes[range.clone()], &rows.r.sh, rows.r.geo().mcux)
                == Some(raw.len())
            {
                if let Some(fixed) = verified(&bytes, budget)? {
                    if stuffing {
                        return Err(AMBIGUOUS);
                    }
                    if tail_matches(&fixed, donor, at, m) {
                        if winner.is_some() || !rows.corroborated(k, &fixed, budget)? {
                            return Err(AMBIGUOUS);
                        }
                        winner = Some(bytes.clone());
                    }
                }
            }
            bytes[at] ^= m;
        }
    }
    Ok(winner)
}

fn restore(
    rows: &Rows,
    donor: usize,
    votes: usize,
    budget: &mut Budget,
) -> Search<Option<Vec<u8>>> {
    let expected = rows.raw[donor];
    let mut failure = None;
    let mut anomaly = None;
    let mut close = 0;
    for k in 0..rows.full {
        let raw = rows.raw[k];
        if raw == expected {
            continue;
        }
        if !rows.valid[k] && failure.replace(k).is_some() {
            return Ok(None);
        }
        if let Some(span) = difference(raw, expected) {
            if span.len() == 1 {
                if anomaly
                    .replace((k, raw[span.start] ^ expected[span.start]))
                    .is_some()
                {
                    return Ok(None);
                }
            } else if rows.r.d.valid
                && span.len() == 2
                && raw[span.start] == expected[span.start + 1]
                && raw[span.start + 1] == expected[span.start]
            {
                if failure.replace(k).is_some() {
                    return Ok(None);
                }
            }
        } else if unresolved(raw, expected) {
            return Ok(None);
        }
        close += usize::from(raw.len() == expected.len());
    }
    if rows.full < rows.raw.len() && !rows.valid[rows.full] {
        let Some((k, mask)) = anomaly else {
            return Ok(None);
        };
        if failure.is_some_and(|j| j != k) || close != 1 {
            return Ok(None);
        }
        if votes < 2 {
            if rows.valid[k]
                || mask.count_ones() < 3
                || expected.len() < 128
                || !(0..rows.full).any(|j| {
                    j != k
                        && j != donor
                        && rows.valid[j]
                        && rows.raw[j].starts_with(&expected[..expected.len() / 2])
                })
            {
                return Ok(None);
            }
        }
        return terminal(rows, donor, k, mask, budget);
    }
    if anomaly.is_some() {
        return Ok(None);
    }
    let Some(k) = failure else {
        return Ok(None);
    };
    let raw = rows.raw[k];
    let at = rows.start[k];
    if raw.is_empty() {
        if votes < 3
            || k == 0
            || k + 1 >= rows.full
            || rows.raw[k - 1] != expected
            || rows.raw[k + 1] != expected
            || !rows.r.d.hdr().scan.iter().any(|s| {
                rows.r.d.hdr().ac[s.ta as usize]
                    .as_ref()
                    .is_some_and(|t| t.vals.len() >= 4)
            })
        {
            return Ok(None);
        }
        let bytes = rows.patch(k, expected);
        let Some(fixed) = verified(&bytes, budget)? else {
            return Ok(None);
        };
        return Ok((edit_vote::consistency(&fixed) == Some(true)).then_some(bytes));
    }
    let Some(span) = difference(raw, expected) else {
        return Ok(None);
    };
    let old = &raw[span.clone()];
    let new = &expected[span.clone()];
    if votes < 2
        || span.start == 0
        || span.end == raw.len()
        || raw.len() - span.len() < 8
        || span.len() > 16
    {
        return Ok(None);
    }
    let fill = matches!(old[0], 0 | 255) && old.len() >= 3 && old.iter().all(|&v| v == old[0]);
    let swap = old.len() == 2 && old[0] == new[1] && old[1] == new[0];
    let overwrite = (3..=6).contains(&span.len())
        && old.iter().zip(new).all(|(a, b)| a != b)
        && span.start.min(raw.len() - span.end) >= 4;
    if !fill && !overwrite && !swap {
        return Ok(None);
    }
    let bytes = rows.patch(k, expected);
    let Some(fixed) = verified(&bytes, budget)? else {
        return Ok(None);
    };
    if swap {
        if raw.len() < 64
            || span.start.min(raw.len() - span.end) < 8
            || !rows.corroborated(k, &fixed, budget)?
        {
            return Ok(None);
        }
    } else if fill {
        if votes < 3 || new.windows(2).filter(|p| p[0] != p[1]).count() < 2 {
            return Ok(None);
        }
    } else {
        if votes < 3 || edit_vote::consistency(&fixed) != Some(true) {
            return Ok(None);
        }
        let mut trial = rows.r.data.as_ref().clone();
        let mut reader = byte_restarts::Interval::default();
        let all = (1usize << span.len()) - 1;
        budget.reserve((all - 1) * (raw.len() + 64 * rows.r.ns * rows.r.geo().mcux))?;
        for subset in 1..all {
            for j in 0..span.len() {
                trial[at + span.start + j] = if subset & (1 << j) == 0 {
                    old[j]
                } else {
                    new[j]
                };
            }
            if reader.boundary(&trial[at..at + raw.len()], &rows.r.sh, rows.r.geo().mcux)
                != Some(raw.len())
            {
                continue;
            }
            if verified(&trial, budget)?.is_some() {
                return Err(AMBIGUOUS);
            }
        }
    }
    Ok(Some(bytes))
}

pub(super) fn resolve(r: &Repairer) -> Search<Option<Vec<u8>>> {
    let Some(rows) = Rows::new(r) else {
        return Ok(None);
    };
    if r.d.valid && r.first_conflict().is_none() {
        return Ok(None);
    }
    let mut groups = BTreeMap::new();
    for (i, &raw) in rows.raw[..rows.full].iter().enumerate() {
        if rows.valid[i] && raw.len() >= 16 {
            groups.entry(raw).or_insert((i, 0usize)).1 += 1;
        }
    }
    let mut result: Option<Vec<u8>> = None;
    let mut checks = 4usize;
    let mut budget = Budget::new(r);
    for (&raw, &(i, n)) in &groups {
        if (n < 2
            && (rows.full == rows.raw.len()
                || rows.valid[rows.full]
                || raw.len() < 128
                || !(0..rows.full).any(|j| !rows.valid[j] && rows.raw[j].len() == raw.len())))
            || raw.windows(2).filter(|w| w[0] != w[1]).take(8).count() < 8
        {
            continue;
        }
        checks = checks.checked_sub(1).ok_or(LIMIT)?;
        budget.reserve(rows.full * raw.len())?;
        if let Some(bytes) = restore(&rows, i, n, &mut budget)? {
            if result.as_ref().is_some_and(|prior| *prior != bytes) {
                return Err(AMBIGUOUS);
            }
            result = Some(bytes);
        }
    }
    Ok(result)
}
