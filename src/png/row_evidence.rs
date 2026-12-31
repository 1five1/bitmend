use super::{be32, byte_repair, crc_ok, header_loose, inflate, parse_ihdr, Chunk, SIGNATURE};
use std::collections::BTreeSet;
use std::ops::Range;

const MAX_FILE: usize = 1 << 20;
const MAX_RAW: usize = u16::MAX as usize;
const MAX_WIDTH: usize = 256;
const MAX_CHECKS: usize = 64;
const MODULUS: u64 = 65521;

#[derive(Debug, PartialEq, Eq)]
pub(super) enum Rejection {
    Ambiguous,
    Limit,
}

#[derive(Clone, Copy)]
struct Difference {
    sum: u64,
    weighted: u64,
}

impl Difference {
    fn new(expected: u32, observed: u32, fill: u8) -> Self {
        let (a, b) = if fill == 0 {
            (expected, observed)
        } else {
            (observed, expected)
        };
        let diff = |x: u32, y: u32| (MODULUS + u64::from(x) - u64::from(y)) % MODULUS;
        Self {
            sum: diff(a & 65535, b & 65535),
            weighted: diff(a >> 16, b >> 16),
        }
    }
}

struct Search<'a> {
    raw: &'a [u8],
    file_base: usize,
    chunk: Chunk,
    probe: Vec<u8>,
    checked: BTreeSet<(usize, Vec<u8>)>,
    winner: Option<Vec<u8>>,
    remaining: usize,
}

impl Search<'_> {
    fn consider(&mut self, at: usize, patch: &[u8]) -> Result<(), Rejection> {
        if !self.checked.insert((at, patch.to_vec())) {
            return Ok(());
        }
        if self.checked.len() > MAX_CHECKS {
            return Err(Rejection::Limit);
        }
        let range = self.file_base + at..self.file_base + at + patch.len();
        self.probe[range.clone()].copy_from_slice(patch);
        if crc_ok(&self.probe, &self.chunk) {
            self.remaining = self
                .remaining
                .checked_sub(self.probe.len() + self.raw.len())
                .ok_or(Rejection::Limit)?;
            if self.winner.as_ref() != Some(&self.probe)
                && byte_repair::valid(&self.probe)
                && self.winner.replace(self.probe.clone()).is_some()
            {
                return Err(Rejection::Ambiguous);
            }
        }
        self.probe[range].copy_from_slice(&self.raw[at..at + patch.len()]);
        Ok(())
    }

    fn donor(
        &mut self,
        first: usize,
        from: usize,
        len: usize,
        target: Difference,
    ) -> Result<(), Rejection> {
        self.match_sum(
            first,
            &self.raw[from..from + len],
            first.abs_diff(from),
            target,
        )
    }

    fn match_sum(
        &mut self,
        first: usize,
        donor: &[u8],
        distance: usize,
        target: Difference,
    ) -> Result<(), Rejection> {
        let fill = self.raw[first];
        let mut left = 0;
        let (mut sum, mut weighted) = (0u64, 0u64);
        for (right, &v) in donor.iter().enumerate() {
            if v == fill {
                continue;
            }
            let delta = u64::from(v.abs_diff(fill));
            sum += delta;
            weighted += delta * (self.raw.len() - first - right) as u64;
            while left <= right && (sum > target.sum || donor[left] == fill) {
                let old = u64::from(donor[left].abs_diff(fill));
                sum -= old;
                weighted -= old * (self.raw.len() - first - left) as u64;
                left += 1;
            }
            if sum == target.sum
                && right + 1 - left <= distance.min(MAX_WIDTH)
                && weighted % MODULUS == target.weighted
            {
                self.consider(first + left, &donor[left..=right])?;
            }
        }
        Ok(())
    }

    fn with_left(
        &mut self,
        first: usize,
        pixel: usize,
        head: &[u8],
        rest: &[u8],
        target: Difference,
    ) -> Result<(), Rejection> {
        let fill = self.raw[first];
        let n = head.len();
        self.remaining = self
            .remaining
            .checked_sub(n * (pixel + 10))
            .ok_or(Rejection::Limit)?;
        let mut totals = [(0u64, 0u64); MAX_WIDTH + 1];
        for (j, &b) in rest.iter().enumerate() {
            let d = u64::from(b.abs_diff(fill));
            totals[j + 1] = (
                totals[j].0 + d,
                totals[j].1 + d * (self.raw.len() - first - j) as u64,
            );
        }
        for left in 0..n {
            if head[left] == fill {
                continue;
            }
            let mid = (left + pixel).min(n);
            let (mut sum, mut weighted) = (0u64, 0u64);
            for j in left..mid {
                let d = u64::from(head[j].abs_diff(fill));
                sum += d;
                weighted += d * (self.raw.len() - first - j) as u64;
                if sum >= target.sum {
                    if sum == target.sum && weighted % MODULUS == target.weighted {
                        self.consider(first + left, &head[left..=j])?;
                    }
                    break;
                }
            }
            if sum >= target.sum {
                continue;
            }
            let goal = target.sum - sum + totals[mid].0;
            let right = totals[..=n].partition_point(|x| x.0 < goal);
            if right <= n
                && totals[right].0 == goal
                && (weighted + totals[right].1 - totals[mid].1) % MODULUS == target.weighted
            {
                let mut patch = head[left..mid].to_vec();
                patch.extend_from_slice(&rest[mid..right]);
                self.consider(first + left, &patch)?;
            }
        }
        Ok(())
    }

    fn filtered(
        &mut self,
        decoded: &[u8],
        pass: usize,
        row: usize,
        pixel: usize,
        run: Range<usize>,
        target: Difference,
    ) -> Result<(), Rejection> {
        let first = run.start - pass;
        let column = first % row;
        let line = first - column;
        if line == 0
            || column == 0
            || run.len() > MAX_WIDTH
            || column + run.len() > row
            || first + run.len() > decoded.len()
        {
            return Ok(());
        }
        let filter = decoded[line];
        let mut predicted = [0u8; MAX_WIDTH];
        let mut leading = [0u8; MAX_WIDTH];
        for step in 1..=(line / row).min(64) {
            let source = first - step * row;
            let donor = &decoded[source..source + run.len()];
            for j in 0..run.len() {
                let left = if column + j <= pixel {
                    0
                } else if j < pixel {
                    decoded[first + j - pixel]
                } else {
                    donor[j - pixel]
                };
                let above = decoded[first + j - row];
                let corner = if column + j <= pixel {
                    0
                } else {
                    decoded[first + j - row - pixel]
                };
                let expected = super::salvage::predictor(filter, left, above, corner);
                predicted[j] = donor[j].wrapping_sub(expected);
                let actual_left = if column + j <= pixel {
                    0
                } else {
                    decoded[first + j - pixel]
                };
                leading[j] = donor[j].wrapping_sub(super::salvage::predictor(
                    filter,
                    actual_left,
                    above,
                    corner,
                ));
            }
            if matches!(filter, 1 | 3 | 4) {
                self.with_left(
                    run.start,
                    pixel,
                    &leading[..run.len()],
                    &predicted[..run.len()],
                    target,
                )?;
            } else {
                self.match_sum(run.start, &predicted[..run.len()], step * row, target)?;
            }
        }
        Ok(())
    }

    fn aligned(
        &mut self,
        run: Range<usize>,
        area: Range<usize>,
        stride: usize,
        radius: usize,
        target: Difference,
    ) -> Result<(), Rejection> {
        for step in 1..=radius.min((area.len() - 1) / stride) {
            let offset = step * stride;
            let first = run.start.max(area.start + offset);
            if first < run.end {
                self.donor(first, first - offset, run.end - first, target)?;
            }
            let end = run.end.min(area.end - offset);
            if end > run.start {
                self.donor(run.start, run.start + offset, end - run.start, target)?;
            }
        }
        Ok(())
    }
}

pub(super) fn layout(data: &[u8]) -> Option<(super::Ihdr, Vec<u8>, Chunk, usize)> {
    if !data.starts_with(&SIGNATURE) || data.get(12..16) != Some(b"IHDR") || be32(data, 8) != 13 {
        return None;
    }
    let h = parse_ihdr(data.get(16..29)?)?;
    if u64::from(h.width) * u64::from(h.height) > (MAX_RAW * 8) as u64
        || h.raw_size() > MAX_RAW as u64
    {
        return None;
    }
    let n = h.raw_size() as usize;
    let mut z = Vec::new();
    let mut pos = 8;
    let mut complete = false;
    let mut bad = None;
    for _ in 0..super::deep::MAX_RECORDS {
        if !header_loose(data, pos) {
            return None;
        }
        let c = Chunk {
            offset: pos,
            length: be32(data, pos) as usize,
            ctype: data[pos + 4..pos + 8].try_into().ok()?,
        };
        if !crc_ok(data, &c) {
            if bad.is_some() || &c.ctype != b"IDAT" {
                return None;
            }
            bad = Some((c.clone(), z.len()));
        }
        if &c.ctype == b"IDAT" {
            if z.len() + c.length > n + 11 {
                return None;
            }
            z.extend_from_slice(&data[c.data_range()]);
            if z.len() >= 3 && z[2] & 7 != 1 {
                return None;
            }
        }
        pos = c.end();
        if &c.ctype == b"IEND" {
            complete = c.length == 0;
            break;
        }
    }
    let (chunk, base) = bad?;
    if !complete
        || pos != data.len()
        || z.len() != n + 11
        || z[0] & 15 != 8
        || z[0] >> 4 > 7
        || z[1] & 32 != 0
        || u16::from_be_bytes([z[0], z[1]]) % 31 != 0
        || z[3..5] != (n as u16).to_le_bytes()
        || z[5..7] != (!(n as u16)).to_le_bytes()
    {
        return None;
    }
    Some((h, z, chunk, base))
}

pub(super) fn rows(
    data: &[u8],
    h: super::Ihdr,
    z: &[u8],
    chunk: Chunk,
    base: usize,
) -> Result<Option<Vec<u8>>, Rejection> {
    let n = h.raw_size() as usize;
    let raw = &z[7..7 + n];
    let expected = be32(z, 7 + n);
    let observed = inflate::adler32(raw);
    if expected == observed || expected & 65535 >= 65521 || expected >> 16 >= 65521 {
        return Ok(None);
    }
    let start = base.saturating_sub(7);
    let stop = (base + chunk.length).saturating_sub(7).min(n);
    if stop < start + 5 {
        return Ok(None);
    }
    let mut search = Search {
        raw,
        file_base: chunk.data_range().start + 7 - base,
        chunk,
        probe: data.to_vec(),
        checked: BTreeSet::new(),
        winner: None,
        remaining: 16 << 20,
    };
    let pixel = h.bits_pp().div_ceil(8) as usize;
    let mut pass = 0;
    for (width, height) in h.passes() {
        let row = 1 + (width * h.bits_pp()).div_ceil(8) as usize;
        let next = pass + row * height as usize;
        let mut decoded = Vec::new();
        let mut dead = false;
        let mut i = start.max(pass);
        while i < stop.min(next) {
            let from = i;
            let fill = raw[i];
            i += 1;
            if !matches!(fill, 0 | 255) {
                continue;
            }
            while i < stop.min(next) && raw[i] == fill {
                i += 1;
            }
            if i - from < 5 {
                continue;
            }
            let target = Difference::new(expected, observed, fill);
            if target.sum == 0 || target.sum > 255 * (i - from).min(MAX_WIDTH) as u64 {
                continue;
            }
            search.aligned(from..i, pass..next, row, 64, target)?;
            if i - from <= MAX_WIDTH
                && (from - pass) / row > 0
                && (from - pass) % row != 0
                && i - from <= row - (from - pass) % row
            {
                if decoded.is_empty() && !dead {
                    decoded.extend_from_slice(&raw[pass..next]);
                    for base in (0..decoded.len()).step_by(row) {
                        let (before, after) = decoded.split_at_mut(base);
                        let prev = if base == 0 {
                            &[][..]
                        } else {
                            &before[base - row + 1..]
                        };
                        let code = after[0];
                        if !super::salvage::unfilter(&mut after[1..row], prev, pixel, code) {
                            decoded.truncate(base);
                            dead = true;
                            break;
                        }
                    }
                }
                if from - pass <= decoded.len() {
                    search.filtered(&decoded, pass, row, pixel, from..i, target)?;
                }
            }
            let mut line = pass + ((from - pass) / row) * row;
            while line < i {
                let a = from.max(line + 1);
                let b = i.min(line + row);
                if a < b {
                    search.aligned(a..b, line + 1..line + row, pixel, 16, target)?;
                }
                line += row;
            }
        }
        pass = next;
    }
    Ok(search.winner)
}

fn agree(
    rows: Option<Vec<u8>>,
    colors: Option<Vec<u8>>,
) -> Result<Option<crate::deep::Candidate>, Rejection> {
    match (rows, colors) {
        (Some(a), Some(b)) if a != b => Err(Rejection::Ambiguous),
        (Some(bytes), _) => Ok(Some((
            bytes,
            "PNG stored samples restored from aligned rows and original checksums",
        ))),
        (None, Some(bytes)) => Ok(Some((
            bytes,
            "PNG stored colors recovered from intact samples and checksums",
        ))),
        (None, None) => Ok(None),
    }
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<crate::deep::Candidate>, Rejection> {
    let Some((h, z, chunk, base)) = layout(data) else {
        return Ok(None);
    };
    if data.len() > MAX_FILE {
        return Err(Rejection::Limit);
    }
    let aligned = rows(data, h, &z, chunk.clone(), base)?;
    let colors = super::associated::colors(data, h, &z, chunk, base)?;
    agree(aligned, colors)
}
