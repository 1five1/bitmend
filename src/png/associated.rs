use super::{
    be32, byte_repair, crc_ok, crc_update, erasures::Checksum, inflate, row_evidence::Rejection,
    Chunk, Ihdr,
};
use std::ops::Range;

const MAX_BYTES: usize = 16;
const MAX_LOCATIONS: usize = 4;
const MAX_SIDE: usize = 1 << 16;
const MAX_WORK: usize = 1 << 20;
const MODULUS: i64 = 65521;

struct Mark {
    gap: Range<usize>,
    sum: i64,
    weighted: i64,
}

fn locate(
    raw: &[u8],
    area: Range<usize>,
    stride: usize,
    expected: u32,
) -> Result<Vec<Mark>, Rejection> {
    let mut marks = Vec::new();
    let observed = inflate::adler32(raw);
    if expected == observed || expected & 65535 >= 65521 || expected >> 16 >= 65521 {
        return Ok(marks);
    }
    let a = i64::from(expected & 65535) - i64::from(observed & 65535);
    let b = i64::from(expected >> 16) - i64::from(observed >> 16);
    let mut i = area.start;
    while i < area.end {
        let start = i;
        i += 1;
        if start % stride == 0 || !matches!(raw[start], 0 | 255) {
            continue;
        }
        let end = area.end.min(start - start % stride + stride);
        while i < end && raw[i] == raw[start] {
            i += 1;
        }
        if !(6..=MAX_BYTES).contains(&(i - start)) {
            continue;
        }
        let n = (i - start) as i64;
        let old = i64::from(raw[start]) * n;
        let sum = (a + old).rem_euclid(MODULUS);
        let weighted = (b - (raw.len() - i) as i64 * a + old * (n + 1) / 2).rem_euclid(MODULUS);
        if sum > 255 * n {
            continue;
        }
        let full = sum / 255;
        let low = 255 * full * (full + 1) / 2 + (sum % 255) * (full + 1);
        if weighted < low || weighted > (n + 1) * sum - low {
            continue;
        }
        if marks.len() == MAX_LOCATIONS {
            return Err(Rejection::Limit);
        }
        marks.push(Mark {
            gap: start..i,
            sum,
            weighted,
        });
    }
    Ok(marks)
}

struct Image<'a> {
    raw: &'a [u8],
    gap: Range<usize>,
    channels: usize,
    stride: usize,
    row: usize,
    columns: Range<usize>,
}

impl<'a> Image<'a> {
    fn new(h: Ihdr, raw: &'a [u8], gap: Range<usize>) -> Option<Self> {
        let channels = h.channels() as usize;
        let stride = 1 + h.width as usize * channels;
        let row = gap.start / stride;
        let base = row * stride + 1;
        if gap.start < base || gap.end > (row + 1) * stride {
            return None;
        }
        let columns = (gap.start - base) / channels..(gap.end - base).div_ceil(channels);
        Some(Self {
            raw,
            gap,
            channels,
            stride,
            row,
            columns,
        })
    }

    fn options(&self, channel: usize, axis: Axis) -> Option<Vec<Vec<Part>>> {
        let width = (self.stride - 1) / self.channels;
        let height = self.raw.len() / self.stride;
        let positions = match axis {
            Axis::None => 1,
            Axis::Row => height,
            Axis::Column => width,
        };
        let samples = width * height - self.columns.len();
        if samples < 128 || samples < 3 * positions {
            return None;
        }
        let mut edges = vec![Vec::new(); 256 + positions];
        for (y, row) in self.raw.chunks_exact(self.stride).enumerate() {
            for (x, pixel) in row[1..].chunks_exact(self.channels).enumerate() {
                if y == self.row && self.columns.contains(&x) {
                    continue;
                }
                let mut color = [0; 4];
                color[..self.channels].copy_from_slice(pixel);
                let k = pixel[channel] as usize;
                let p = axis.index(x, y);
                edges[k].push((p, color));
                edges[p].push((k, color));
            }
        }
        let keys = edges[..256].iter().filter(|v| !v.is_empty()).count();
        if keys < 8 || samples < 3 * (keys + positions) {
            return None;
        }
        let mut values = vec![None; edges.len()];
        values[256] = Some([0u8; 4]);
        let mut pending = vec![256];
        while let Some(i) = pending.pop() {
            let known = values[i]?;
            for &(j, color) in &edges[i] {
                let value = std::array::from_fn(|c| color[c].wrapping_sub(known[c]));
                if let Some(previous) = values[j] {
                    if previous != value {
                        return None;
                    }
                } else {
                    values[j] = Some(value);
                    pending.push(j);
                }
            }
        }
        if edges
            .iter()
            .zip(&values)
            .any(|(e, v)| !e.is_empty() && v.is_none())
        {
            return None;
        }

        let mut groups = Vec::new();
        for x in self.columns.clone() {
            let offset = self.row * self.stride + 1 + x * self.channels;
            let shift = values[axis.index(x, self.row)]?;
            let mut choices = Vec::new();
            'color: for key in values[..256].iter().flatten() {
                let mut bytes = [0; MAX_BYTES];
                for c in 0..self.channels {
                    let i = offset + c;
                    let value = key[c].wrapping_add(shift[c]);
                    if self.gap.contains(&i) {
                        bytes[i - self.gap.start] = value;
                    } else if value != self.raw[i] {
                        continue 'color;
                    }
                }
                choices.push(Part::new(bytes, self.gap.len()));
            }
            if choices.is_empty() {
                return None;
            }
            choices.sort_unstable_by_key(|p| p.bits);
            choices.dedup();
            groups.push(choices);
        }
        Some(groups)
    }
}

#[derive(Clone, Copy)]
enum Axis {
    None,
    Row,
    Column,
}

impl Axis {
    fn index(self, x: usize, y: usize) -> usize {
        256 + match self {
            Self::None => 0,
            Self::Row => y,
            Self::Column => x,
        }
    }
}

type Key = (i64, i64, u32);

#[derive(Clone, Copy, Default, PartialEq, Eq)]
struct Part {
    bits: u128,
    key: Key,
}

impl Part {
    fn new(bytes: [u8; MAX_BYTES], width: usize) -> Self {
        let (mut a, mut b) = (0, 0);
        for &v in &bytes[..width] {
            a += i64::from(v);
            b += a;
        }
        Self {
            bits: u128::from_le_bytes(bytes),
            key: (a, b, crc_update(0, &bytes[..width])),
        }
    }

    fn combine(self, other: Self) -> Self {
        let (a, b, c) = self.key;
        let (x, y, z) = other.key;
        Self {
            bits: self.bits | other.bits,
            key: (a + x, b + y, c ^ z),
        }
    }
}

struct Search<'a> {
    data: &'a [u8],
    chunk: Chunk,
    gap: Range<usize>,
    target: Key,
    work: usize,
    winner: Option<Vec<u8>>,
}

impl Search<'_> {
    fn join(&mut self, groups: &[Vec<Part>]) -> Result<(), Rejection> {
        let mut sides = [vec![Part::default()], vec![Part::default()]];
        for group in groups {
            let i = usize::from(sides[0].len() > sides[1].len());
            let size = sides[i]
                .len()
                .checked_mul(group.len())
                .ok_or(Rejection::Limit)?;
            if size > MAX_SIDE {
                return Err(Rejection::Limit);
            }
            self.work = self.work.checked_sub(size).ok_or(Rejection::Limit)?;
            let mut next = Vec::with_capacity(size);
            for &old in &sides[i] {
                next.extend(group.iter().map(|&choice| old.combine(choice)));
            }
            sides[i] = next;
        }
        let [mut left, right] = sides;
        left.sort_unstable_by_key(|p| p.key);
        let (a, b, c) = self.target;
        for r in right {
            let want = (a - r.key.0, b - r.key.1, c ^ r.key.2);
            let first = left.partition_point(|p| p.key < want);
            for l in left[first..].iter().take_while(|p| p.key == want) {
                let bytes = (l.bits | r.bits).to_le_bytes();
                let patch = &bytes[..self.gap.len()];
                if self
                    .winner
                    .as_ref()
                    .is_some_and(|old| &old[self.gap.clone()] == patch)
                {
                    continue;
                }
                self.work = self.work.checked_sub(1 << 16).ok_or(Rejection::Limit)?;
                let mut file = self.data.to_vec();
                file[self.gap.clone()].copy_from_slice(patch);
                if crc_ok(&file, &self.chunk)
                    && byte_repair::valid(&file)
                    && self.winner.replace(file).is_some()
                {
                    return Err(Rejection::Ambiguous);
                }
            }
        }
        Ok(())
    }
}

pub(super) fn colors(
    data: &[u8],
    h: Ihdr,
    z: &[u8],
    chunk: Chunk,
    base: usize,
) -> Result<Option<Vec<u8>>, Rejection> {
    if h.depth != 8 || !matches!(h.color, 2 | 6) || h.interlace != 0 {
        return Ok(None);
    }
    let raw = &z[7..z.len() - 4];
    let channels = h.channels() as usize;
    let stride = 1 + h.width as usize * channels;
    if h.width as usize * (h.height as usize) < 130 {
        return Ok(None);
    }
    let mut keys = [[false; 256]; 4];
    for row in raw.chunks_exact(stride) {
        if row[0] != 0 {
            return Ok(None);
        }
        for pixel in row[1..].chunks_exact(channels) {
            for (seen, &value) in keys.iter_mut().zip(pixel) {
                seen[value as usize] = true;
            }
        }
    }
    if keys
        .iter()
        .all(|seen| seen.iter().filter(|&&v| v).count() < 8)
    {
        return Ok(None);
    }
    let start = base.saturating_sub(7);
    let stop = (base + chunk.length).saturating_sub(7).min(raw.len());
    let file_base = chunk.data_range().start + 7 - base;
    let mut work = MAX_WORK;
    let mut winner = None;
    let expected = be32(z, z.len() - 4);
    for Mark { gap, sum, weighted } in locate(raw, start..stop, stride, expected)? {
        let file = file_base + gap.start..file_base + gap.end;
        let Some(image) = Image::new(h, raw, gap) else {
            continue;
        };
        let mut bytes = [0; MAX_BYTES];
        let patch = &mut bytes[..file.len()];
        Checksum::new(data, &chunk, &file).fill(patch, 0);
        let mut search = Search {
            data,
            chunk: chunk.clone(),
            gap: file,
            target: (sum, weighted, crc_update(0, patch)),
            work,
            winner: None,
        };
        let mut tried = Vec::new();
        for channel in 0..image.channels {
            for axis in [Axis::None, Axis::Row, Axis::Column] {
                let Some(mut groups) = image.options(channel, axis) else {
                    continue;
                };
                groups.sort_unstable_by_key(|g| std::cmp::Reverse(g.len()));
                if !tried.contains(&groups) {
                    search.join(&groups)?;
                    tried.push(groups);
                }
            }
        }
        work = search.work;
        if let Some(file) = search.winner {
            if winner.replace(file).is_some() {
                return Err(Rejection::Ambiguous);
            }
        }
    }
    Ok(winner)
}
