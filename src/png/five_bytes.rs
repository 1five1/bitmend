use super::token_index::Window;
use super::{
    be32, byte_repair, crc32, crc_ok, crc_tables, header_loose, inflate, parse_ihdr, Chunk, Ihdr,
    SIGNATURE,
};
use std::ops::Range;

const MAX_FILE: usize = 64 << 10;
const MAX_RAW: usize = 128 << 10;
const MAX_RECORD: usize = 256;
const MAX_STORED_SPAN: usize = 16 << 10;
const MAX_WORK: usize = 64 << 20;

fn token_cap(width: usize) -> usize {
    if width == 5 {
        3072
    } else {
        16384
    }
}

struct Layout {
    span: Range<usize>,
    stream: Vec<u8>,
    base: usize,
    raw: usize,
    image: Ihdr,
}

fn layout(data: &[u8], record: &Range<usize>, width: usize, max_record: usize) -> Option<Layout> {
    if data.len() > MAX_FILE
        || !(8 + width..=max_record).contains(&record.len())
        || !data.starts_with(&SIGNATURE)
        || data.get(12..16) != Some(b"IHDR")
        || be32(data, 8) != 13
        || !data.get(record.clone())?.starts_with(b"IDAT")
    {
        return None;
    }
    let h = parse_ihdr(data.get(16..29)?)?;
    if u64::from(h.width) * u64::from(h.height) > (MAX_RAW * 8) as u64
        || h.raw_size() > MAX_RAW as u64
    {
        return None;
    }
    let mut z = Vec::new();
    let mut span = None;
    let mut pos = SIGNATURE.len();
    for _ in 0..256 {
        if !header_loose(data, pos) {
            return None;
        }
        let c = Chunk {
            offset: pos,
            length: be32(data, pos) as usize,
            ctype: data[pos + 4..pos + 8].try_into().ok()?,
        };
        let target = pos + 4 == record.start;
        if target {
            if c.end() != record.end || crc_ok(data, &c) {
                return None;
            }
            span = Some(z.len()..z.len() + c.length);
        } else if !crc_ok(data, &c) {
            return None;
        }
        pos = c.end();
        if &c.ctype == b"IDAT" {
            z.extend_from_slice(&data[c.data_range()]);
        }
        if &c.ctype != b"IEND" {
            continue;
        }
        if pos != data.len() || c.length != 0 || z.len() < 11 {
            return None;
        }
        let body = span?;
        if record.len() > 16384 && z[2] & 7 != 1 {
            return None;
        }
        let start = record.start + 4 + 2usize.saturating_sub(body.start);
        let stop = record.end - 4 - 4usize.saturating_sub(z.len() - body.end);
        if stop < start + width {
            return None;
        }
        let raw = h.raw_size() as usize;
        if inflate::zlib_decompress(&z, raw)
            .is_ok_and(|r| r.consumed == z.len() && h.check_raw(&r.data))
        {
            return None;
        }
        return Some(Layout {
            span: start..stop,
            stream: z,
            base: body.start,
            raw,
            image: h,
        });
    }
    None
}

pub(super) fn word_filter(
    data: &[u8],
    record: &Range<usize>,
) -> Option<impl FnMut(usize, &[u8]) -> bool> {
    let Layout {
        mut stream,
        base,
        image,
        ..
    } = layout(data, record, 4, super::bursts::MAX_FOUR_GAP)?;
    let index = super::token_index::Index::new(&stream, image)?;
    Some(move |offset, word: &[u8]| {
        let at = base + offset - 4;
        let stop = at + 4;
        if !index.placement(at, stop) {
            return false;
        }
        let saved: [u8; 4] = stream[at..stop].try_into().unwrap();
        stream[at..stop].copy_from_slice(word);
        let possible = index.possible(&stream, at, stop, Window::Full);
        stream[at..stop].copy_from_slice(&saved);
        possible
    })
}

fn eligible(data: &[u8], record: &Range<usize>) -> Option<Range<usize>> {
    let file = layout(data, record, 5, MAX_RECORD)?;
    let placements = file.span.len() - 4;
    (placements * 256 <= MAX_WORK / (data.len() + file.raw + 512)).then_some(file.span)
}

fn search(
    data: &[u8],
    record: Range<usize>,
    span: Range<usize>,
    mut valid: impl FnMut(&[u8]) -> bool,
) -> Option<Vec<u8>> {
    let end = record.end - 4;
    let mut delta = crc32(&data[record.start..end]) ^ be32(data, end);
    let table = &crc_tables()[0];
    let mut undo = [0u32; 256];
    for (byte, &v) in table.iter().enumerate() {
        undo[(v >> 24) as usize] = (v << 8) | byte as u32;
    }
    let mut probe = data.to_vec();
    let mut found = None;
    for i in (span.start + 1..end).rev() {
        delta = (delta << 8) ^ undo[(delta >> 24) as usize];
        if i + 4 > span.end {
            continue;
        }
        let at = i - 1;
        let old = u32::from_le_bytes(data[i..i + 4].try_into().unwrap());
        for (first, &contribution) in table.iter().enumerate() {
            if first == 0 && i + 4 < span.end {
                continue;
            }
            probe[at] = data[at] ^ first as u8;
            probe[i..i + 4].copy_from_slice(&(old ^ delta ^ contribution).to_le_bytes());
            if valid(&probe) {
                if found.is_some() {
                    return None;
                }
                found = Some(probe.clone());
            }
        }
        probe[at..i + 4].copy_from_slice(&data[at..i + 4]);
    }
    found
}

struct Stored {
    end: usize,
    delta_a: i32,
    delta_b: i32,
}
impl Stored {
    fn new(z: &[u8], raw: usize) -> Option<Self> {
        if raw > 65535
            || z.len() != raw + 11
            || z[2] & 7 != 1
            || z[3..5] != (raw as u16).to_le_bytes()
            || z[5..7] != (!(raw as u16)).to_le_bytes()
            || z[0] & 15 != 8
            || z[0] >> 4 > 7
            || z[1] & 32 != 0
            || u16::from_be_bytes([z[0], z[1]]) % 31 != 0
        {
            return None;
        }
        let end = 7 + raw;
        let observed = inflate::adler32(&z[7..end]);
        let expected = be32(z, end);
        let difference = |a: u32, b: u32| ((a as i32 - b as i32 + 32760).rem_euclid(65521)) - 32760;
        Some(Self {
            end,
            delta_a: difference(expected & 65535, observed & 65535),
            delta_b: difference(expected >> 16, observed >> 16),
        })
    }

    fn target(&self, stop: usize, old: &[u8]) -> Option<(i32, i32)> {
        let width = old.len() as i32;
        if self.delta_a.abs() > 255 * width {
            return None;
        }
        let (mut sum, mut weighted) = (0, 0);
        for &v in old {
            sum += i32::from(v);
            weighted += sum;
        }
        sum += self.delta_a;
        weighted =
            (weighted + self.delta_b - (self.end - stop) as i32 * self.delta_a).rem_euclid(65521);
        ((0..=width * 255).contains(&sum)
            && (sum..=sum * width).contains(&weighted)
            && weighted <= 255 * width * (width + 1) / 2)
            .then_some((sum, weighted))
    }

    #[inline]
    fn matches((sum, weighted): (i32, i32), first: u8, tail: [u8; 4]) -> bool {
        let f = i32::from(first);
        let [a, b, c, d] = tail.map(i32::from);
        f + a + b + c + d == sum && 5 * f + 4 * a + 3 * b + 2 * c + d == weighted
    }
}

fn can_shift(plan: Option<&[Window]>, offset: usize) -> bool {
    match plan {
        None => true,
        Some(windows) => matches!(windows.get(offset + 1), Some(Window::Full)),
    }
}

fn screened(data: &[u8], record: Range<usize>, width: usize) -> Result<Option<Vec<u8>>, ()> {
    let cap = MAX_STORED_SPAN + 19;
    let Some(Layout {
        mut span,
        mut stream,
        base,
        raw,
        image,
    }) = layout(data, &record, width, cap)
    else {
        return Ok(None);
    };
    let mut remaining = 256usize << 20;
    let count = if width == 5 { 256 } else { 1 };
    let mut local = None;
    let (stored, index) = if stream[2] & 7 == 1 {
        let Some(s) = Stored::new(&stream, raw) else {
            return Ok(None);
        };
        span.start = span
            .start
            .max(record.start + 4 + 7usize.saturating_sub(base));
        if span.len() < width || span.len() > MAX_STORED_SPAN {
            return Ok(None);
        }
        remaining = remaining
            .checked_sub((span.len() + 1 - width) * count * (width + 8))
            .ok_or(())?;
        (Some(s), None)
    } else {
        let Some(index) = super::token_index::Index::new(&stream, image) else {
            return Ok(None);
        };
        let first = base + (span.start - record.start - 4);
        let positions = span.len() + 1 - width;
        remaining = remaining
            .checked_sub(index.table_work(first, positions, count))
            .ok_or(())?;
        if positions > token_cap(width)
            && (first..first + positions)
                .filter(|&i| index.placement(i, i + width))
                .nth(token_cap(width))
                .is_some()
        {
            local = index.local_plan(first, positions, width, token_cap(width));
            if image.channels() > 1 {
                remaining = remaining
                    .checked_sub(12 * raw + 8 * stream.len() + 6144)
                    .ok_or(())?;
                if let Some(offsets) =
                    index.channel_windows(&stream, &image, first, positions, width)
                {
                    remaining = remaining
                        .checked_sub(offsets.len() * count * 160)
                        .ok_or(())?;
                    let plan = local.get_or_insert_with(|| vec![Window::Skip; positions]);
                    for i in offsets {
                        plan[i] = Window::Full;
                    }
                }
            }
            if local.is_none() {
                return Ok(None);
            }
        }
        (None, Some(index))
    };
    let table = &crc_tables()[0];
    let mut undo = [0; 256];
    for (byte, &v) in table.iter().enumerate() {
        undo[(v >> 24) as usize] = (v << 8) | byte as u32;
    }
    let end = record.end - 4;
    let mut delta = crc32(&data[record.start..end]) ^ be32(data, end);
    let mut scratch = inflate::Scratch::default();
    let mut found = None;
    for i in (span.start + width - 4..end).rev() {
        delta = (delta << 8) ^ undo[(delta >> 24) as usize];
        if i + 4 > span.end {
            continue;
        }
        let at = i + 4 - width;
        let begin = base + (at - record.start - 4);
        let stop = begin + width;
        let window = local
            .as_ref()
            .map_or(Window::Full, |plan| plan[at - span.start]);
        if matches!(window, Window::Skip)
            || index
                .as_ref()
                .is_some_and(|idx| !idx.placement(begin, stop))
        {
            continue;
        }
        let sums = if let Some(s) = &stored {
            let Some(target) = s.target(stop, &stream[begin..stop]) else {
                continue;
            };
            Some(target)
        } else {
            None
        };
        let old = u32::from_le_bytes(data[i..i + 4].try_into().unwrap());
        for (first, &effect) in table[..count].iter().enumerate() {
            if width == 5
                && first == 0
                && i + 4 < span.end
                && can_shift(local.as_deref(), at - span.start)
            {
                continue;
            }
            let head = if width == 5 {
                data[at] ^ first as u8
            } else {
                0
            };
            let tail = (old ^ delta ^ effect).to_le_bytes();
            if sums.is_some_and(|target| !Stored::matches(target, head, tail)) {
                continue;
            }
            if width == 5 {
                stream[begin] = head;
            }
            stream[stop - 4..stop].copy_from_slice(&tail);
            if index
                .as_ref()
                .is_some_and(|idx| !idx.possible(&stream, begin, stop, window))
            {
                continue;
            }
            remaining = remaining.checked_sub(stream.len() + raw + 512).ok_or(())?;
            if scratch.exact(&stream, raw).is_none() {
                remaining += raw - scratch.produced();
                continue;
            }
            remaining = remaining.checked_sub(data.len() + raw).ok_or(())?;
            let mut candidate = data.to_vec();
            candidate[at..i + 4].copy_from_slice(&stream[begin..stop]);
            if byte_repair::valid(&candidate) {
                if found.as_ref().is_some_and(|prev| prev != &candidate) {
                    return Err(());
                }
                found = Some(candidate);
            }
        }
        stream[begin..stop].copy_from_slice(&data[at..i + 4]);
    }
    Ok(found)
}

pub(super) fn large_word(data: &[u8], record: Range<usize>) -> Result<Option<Vec<u8>>, ()> {
    screened(data, record, 4)
}

pub(super) fn repair(data: &[u8], record: Range<usize>) -> Option<Vec<u8>> {
    let Some(span) = eligible(data, &record) else {
        return screened(data, record, 5).ok().flatten();
    };
    let mut validator = byte_repair::Validator::default();
    search(data, record, span, |candidate| validator.valid(candidate))
}
