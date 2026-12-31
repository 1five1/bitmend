use super::{
    be32, byte_repair, crc_ok,
    erasures::Checksum,
    header_loose, inflate, parse_ihdr,
    token_index::{Index, Window},
    Chunk, SIGNATURE,
};
use std::ops::Range;

const WIDTH: usize = 6;
const TRIALS: usize = 1 << 16;
const MAX_RAW: usize = 128 << 10;
const MAX_STREAM: usize = 32 << 10;
const MAX_FILE: usize = 1 << 20;
const MAX_VALIDATION: usize = 64 << 20;

fn alphabet(z: &[u8]) -> bool {
    let mut b = inflate::Bits::new(&z[..z.len() - 4], 2);
    if b.bits(3) != 5 || b.bits(5) > 29 || b.bits(5) > 29 {
        return false;
    }
    let count = 4 + b.bits(4);
    let mut space = 0u32;
    for _ in 0..count {
        let len = b.bits(3);
        if len != 0 {
            space += 1 << (7 - len);
        }
    }
    !b.overrun() && space == 128
}

fn locate(data: &[u8], chunk: &Chunk, base: usize, end: usize) -> Option<(Range<usize>, usize)> {
    let body = chunk.data_range();
    let mut mark = None;
    let mut at = body.start;
    while at < body.end {
        let from = at;
        at += 1;
        if !matches!(data[from], 0 | 255) {
            continue;
        }
        while at < body.end && data[at] == data[from] {
            at += 1;
        }
        let begin = base + from - body.start;
        if at - from == WIDTH && begin >= 3 && begin + WIDTH <= end {
            if mark.is_some() {
                return None;
            }
            mark = Some((from..at, begin));
        }
    }
    mark
}

pub(super) fn layout(data: &[u8]) -> Option<(super::Ihdr, Vec<u8>, Chunk, usize)> {
    if data.len() > MAX_FILE
        || !data.starts_with(&SIGNATURE)
        || data.get(12..16) != Some(b"IHDR")
        || be32(data, 8) != 13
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
    let mut bad = None;
    let mut pos = 8;
    let mut complete = false;
    for _ in 0..4096 {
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
            if z.len() + c.length > MAX_STREAM {
                return None;
            }
            z.extend_from_slice(&data[c.data_range()]);
            if z.len() >= 3 && z[2] & 7 != 5 {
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
    if !complete || pos != data.len() || z.len() < 3 + WIDTH + 4 {
        return None;
    }
    let check = be32(&z, z.len() - 4);
    if check & 65535 >= 65521 || check >> 16 >= 65521 {
        return None;
    }
    Some((h, z, chunk, base))
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    let mut winner = None;
    if scan(data, &mut winner).is_none() && winner.is_some() {
        return Err("PNG six-byte search could not verify a unique repair");
    }
    Ok(winner)
}

fn scan(data: &[u8], winner: &mut Option<Vec<u8>>) -> Option<()> {
    let (h, mut z, chunk, base) = layout(data)?;
    let raw = h.raw_size() as usize;
    let (file, begin) = locate(data, &chunk, base, z.len() - 4)?;
    if inflate::zlib_decompress(&z, raw)
        .is_ok_and(|v| v.consumed == z.len() && h.check_raw(&v.data))
    {
        return None;
    }
    let index = Index::new(&z, h)?;
    let stop = begin + WIDTH;
    if !index.placement(begin, stop) {
        return None;
    }
    let crc = Checksum::new(data, &chunk, &file);
    let mut work = (448usize << 20).checked_sub(index.table_work(begin, 1, TRIALS))?;
    work = work.checked_sub(160 * TRIALS)?;
    let mut remaining = work.min(MAX_VALIDATION);
    let mut scratch = inflate::Scratch::default();
    let mut patch = [0u8; WIDTH];
    if begin >= 12 && !alphabet(&z) {
        return None;
    }
    for prefix in 0..=u16::MAX {
        patch[..2].copy_from_slice(&prefix.to_le_bytes());
        crc.fill(&mut patch, 2);
        z[begin..stop].copy_from_slice(&patch);
        if (begin < 12 && !alphabet(&z)) || !index.possible(&z, begin, stop, Window::Full) {
            continue;
        }
        remaining = remaining.checked_sub(z.len() + raw + 512 + 6144)?;
        if scratch.exact(&z, raw).is_none() {
            continue;
        }
        remaining = remaining.checked_sub(data.len() + raw + 6144)?;
        let mut candidate = data.to_vec();
        candidate[file.clone()].copy_from_slice(&patch);
        if byte_repair::valid(&candidate) && winner.replace(candidate).is_some() {
            return None;
        }
    }
    Some(())
}
