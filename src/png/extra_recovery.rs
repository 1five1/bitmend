use super::{
    be32, byte_repair, crc_ok, erasures::Checksum, header_loose, inflate, parse_ihdr, Chunk,
    SIGNATURE,
};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

const MAX_FILE: usize = 1 << 20;
const MAX_STREAM: usize = 32 << 10;
const MAX_RAW: usize = 256 << 10;
const MAX_WORK: usize = 32 << 20;
const MAX_GAPS: usize = 3;
const MAX_WIDTH: usize = 16;
const MAX_DONORS: usize = 512;

fn octet(z: &[u8], pos: usize, phase: usize) -> u8 {
    (u16::from_le_bytes([z[pos], z[pos + 1]]) >> phase) as u8
}

fn pair(z: &[u8], pos: usize, phase: usize) -> u16 {
    u16::from_le_bytes([octet(z, pos, phase), octet(z, pos + 1, phase)])
}

type Donors = BTreeMap<[u8; MAX_WIDTH - 4], u32>;

fn donors(z: &[u8], gap: &Range<usize>, min_bits: u32) -> Option<(Donors, Donors)> {
    let mut left = Donors::new();
    let mut right = Donors::new();
    let k = gap.len() - 4;
    let before = pair(z, gap.start - 2, 0);
    let after = pair(z, gap.end, 0);
    let stored = z[2] & 7 == 1;
    let first = if stored { 7 } else { 2 };
    let end = z.len() - 4;
    for at in first..=end - k - 2 {
        for phase in 0..if stored { 1 } else { 8 } {
            let stop = at + k + 2 + usize::from(phase != 0);
            if stop > end || (at < gap.end && stop > gap.start) {
                continue;
            }
            let l = (pair(z, at, phase) ^ before).leading_zeros();
            let r = (pair(z, at + k, phase) ^ after).trailing_zeros();
            for (dest, start, strength) in [(&mut left, at + 2, l), (&mut right, at, r)] {
                if strength < min_bits {
                    continue;
                }
                let mut fragment = [0; MAX_WIDTH - 4];
                for (i, b) in fragment[..k].iter_mut().enumerate() {
                    *b = octet(z, start + i, phase);
                }
                let best = dest.entry(fragment).or_default();
                *best = (*best).max(strength);
                if dest.len() > MAX_DONORS {
                    return None;
                }
            }
        }
    }
    Some((left, right))
}

fn proposals(
    z: &[u8],
    gap: &Range<usize>,
    crc: &Checksum,
    limit: usize,
) -> Option<BTreeSet<Vec<u8>>> {
    let k = gap.len() - 4;
    let bits = if z[2] & 7 == 1 {
        16
    } else {
        z.len().next_power_of_two().trailing_zeros().max(10)
    };
    let edge_bits = if z[2] & 7 == 1 { 16 } else { (bits - 3).max(8) };
    let (left, right) = donors(z, gap, edge_bits)?;
    let mut result = BTreeSet::new();
    let mut candidate = vec![0; gap.len()];
    for i in 0..=k {
        let min = if i == 0 || i == k { edge_bits } else { bits };
        let mut a = BTreeSet::new();
        let mut b = BTreeSet::new();
        if i == 0 {
            a.insert(&[][..]);
        } else {
            for (v, &n) in &left {
                if n >= min {
                    a.insert(&v[..i]);
                }
            }
        }
        if i == k {
            b.insert(&[][..]);
        } else {
            for (v, &n) in &right {
                if n >= min {
                    b.insert(&v[i..k]);
                }
            }
        }
        if a.len() * b.len() > limit {
            return None;
        }
        for prefix in a {
            candidate[..i].copy_from_slice(prefix);
            for suffix in &b {
                candidate[i + 4..].copy_from_slice(suffix);
                crc.fill(&mut candidate, i);
                result.insert(candidate.clone());
                if result.len() > limit {
                    return None;
                }
            }
        }
    }
    Some(result)
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    let mut winner = None;
    if search(data, &mut winner).is_none() && winner.is_some() {
        return Err("inconclusive PNG partial copy repair");
    }
    Ok(winner)
}

fn search(data: &[u8], winner: &mut Option<Vec<u8>>) -> Option<()> {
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
    let raw = h.raw_size() as usize;
    let mut z = Vec::new();
    let mut bad = None;
    let mut pos = 8;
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
        }
        pos = c.end();
        if &c.ctype == b"IEND" {
            break;
        }
    }
    let (chunk, offset) = bad?;
    if pos != data.len() || z.len() < 17 {
        return None;
    }
    let body = chunk.data_range();
    let first = if z[2] & 7 == 1 { 7 } else { 4 };
    let mut gaps = Vec::new();
    let mut i = body.start;
    while i < body.end {
        let from = i;
        i += 1;
        if !matches!(data[from], 0 | 255) {
            continue;
        }
        while i < body.end && data[i] == data[from] {
            i += 1;
        }
        let start = offset + from - body.start;
        let end = start + i - from;
        if !(7..=MAX_WIDTH).contains(&(i - from)) || start < first || end > z.len() - 6 {
            continue;
        }
        if gaps.len() == MAX_GAPS {
            return None;
        }
        gaps.push((from..i, start..end));
    }
    if gaps.is_empty()
        || inflate::zlib_decompress(&z, raw)
            .is_ok_and(|v| v.consumed == z.len() && h.check_raw(&v.data))
    {
        return None;
    }
    let mut remaining = 2048.min(MAX_WORK / (data.len() + raw + 1024));
    let mut validator = byte_repair::Validator::default();
    let mut probe = data.to_vec();
    for (file, gap) in gaps {
        let crc = Checksum::new(data, &chunk, &file);
        let patches = proposals(&z, &gap, &crc, remaining)?;
        remaining -= patches.len();
        for patch in patches {
            probe[file.clone()].copy_from_slice(&patch);
            if validator.valid(&probe) {
                if winner.as_ref().is_some_and(|prior| prior != &probe) {
                    return None;
                }
                winner.get_or_insert_with(|| probe.clone());
            }
        }
        probe[file.clone()].copy_from_slice(&data[file]);
    }
    Some(())
}
