use super::nbt::{self, Info};
use crate::{
    png::{crc32, inflate::adler32},
    sums::{deflate, gzip, Budget},
};

const CAP: usize = 32 << 20;
pub(super) fn unpack(src: &[u8], kind: u8, work: &mut Budget) -> Option<Info> {
    let plain = match kind {
        1 => {
            if !src.starts_with(b"\x1f\x8b\x08") {
                return None;
            }
            let start = gzip::header(src)?;
            let end = src.len().checked_sub(8)?;
            let data = deflate::plain(src.get(start..end)?, CAP, work)?;
            if crc32(&data) != u32::from_le_bytes(src[end..end + 4].try_into().ok()?)
                || data.len() != u32::from_le_bytes(src[end + 4..].try_into().ok()?) as usize
            {
                return None;
            }
            data
        }
        2 => {
            let head = u16::from_be_bytes(src.get(..2)?.try_into().ok()?);
            if head % 31 != 0 || src[0] & 15 != 8 || src[0] > 120 || src[1] & 32 != 0 {
                return None;
            }
            let end = src.len().checked_sub(4)?;
            let data = deflate::plain(src.get(2..end)?, CAP, work)?;
            if adler32(&data) != u32::from_be_bytes(src[end..].try_into().ok()?) {
                return None;
            }
            data
        }
        3 => return nbt::check(src, work),
        _ => return None,
    };
    nbt::check(&plain, work)
}

pub(super) fn repair(
    src: &mut [u8],
    kind: u8,
    slot: Option<usize>,
    work: &mut Budget,
) -> Option<()> {
    let accepts = |info: Info| slot.is_none() || info.slot() == slot;
    if kind == 1 {
        if !src.starts_with(b"\x1f\x8b\x08") {
            return None;
        }
        let start = gzip::header(src)?;
        let end = src.len().checked_sub(8)?;
        if src[3] & 2 == 0 && u32::from_le_bytes(src[4..8].try_into().ok()?).count_ones() == 1 {
            return None;
        }
        let size = u32::from_le_bytes(src[end + 4..].try_into().ok()?) as usize;
        let crc = u32::from_le_bytes(src[end..end + 4].try_into().ok()?);
        if let Some(plain) = deflate::plain(src.get(start..end)?, CAP, work) {
            if crc32(&plain) == crc
                && (plain.len() ^ size).is_power_of_two()
                && nbt::check(&plain, work).is_some_and(accepts)
            {
                src[end + 4..].copy_from_slice(&(plain.len() as u32).to_le_bytes());
                return Some(());
            }
        }
        if size > CAP {
            return None;
        }
        let got = deflate::fix(src.get_mut(start..end)?, size, crc, true, work)?;
        src[end..end + 4].copy_from_slice(&got.to_le_bytes());
        return unpack(src, kind, work).filter(|&x| accepts(x)).map(|_| ());
    }
    if kind != 2 || src.len() < 8 || src.len() > 1 << 20 {
        return None;
    }
    let mut answer = None;
    let mut attempt = |i: usize, mask: u8, src: &mut [u8], work: &mut Budget| -> Option<()> {
        work.spend(256)?;
        src[i] ^= mask;
        let ok = unpack(src, 2, work).is_some_and(accepts);
        src[i] ^= mask;
        if work.limited || ok && answer.replace((i, mask)).is_some() {
            return None;
        }
        Some(())
    };
    if let Some(edits) = stored(src, work) {
        for (i, mask) in edits {
            attempt(i, mask, src, work)?
        }
    } else {
        let end = src.len() - 4;
        let failure = deflate::reach(&src[2..end], CAP, work) / 8;
        let stop = src.len().min(failure + 8);
        for i in (stop.saturating_sub(32768)..stop).rev() {
            for bit in 0..8 {
                attempt(i, 1 << bit, src, work)?
            }
        }
    }
    let (i, mask) = answer?;
    src[i] ^= mask;
    Some(())
}

fn stored(src: &[u8], work: &mut Budget) -> Option<Vec<(usize, u8)>> {
    let end = src.len().checked_sub(4)?;
    let mut p = 2;
    let mut plain = Vec::new();
    let mut ranges = Vec::new();
    loop {
        let h = src.get(p..p + 5)?;
        if h[0] & 6 != 0 || ranges.len() >= 16384 {
            return None;
        }
        let n = u16::from_le_bytes([h[1], h[2]]);
        if n != !u16::from_le_bytes([h[3], h[4]]) {
            return None;
        }
        p += 5;
        ranges.push((plain.len(), p, n as usize));
        plain.extend_from_slice(src.get(p..p + n as usize)?);
        p += n as usize;
        if h[0] & 1 != 0 {
            break;
        }
    }
    if p != end {
        return None;
    }
    work.spend(plain.len())?;
    let got = adler32(&plain);
    let want = u32::from_be_bytes(src[end..].try_into().ok()?);
    let mut edits = Vec::new();
    let diff = got ^ want;
    if diff.is_power_of_two() {
        let bit = diff.trailing_zeros() as usize;
        edits.push((end + 3 - bit / 8, 1 << (bit % 8)))
    }
    if diff == 0 {
        for pos in 0..2 {
            for bit in 0..8 {
                edits.push((pos, 1 << bit))
            }
        }
        return Some(edits);
    }
    let delta = ((want & 65535) + 65521 - (got & 65535)) % 65521;
    let signed = if delta > 32760 {
        delta as i32 - 65521
    } else {
        delta as i32
    };
    if signed.unsigned_abs() > 128 || !signed.unsigned_abs().is_power_of_two() {
        return Some(edits);
    }
    let mask = signed.unsigned_abs() as u8;
    let high = ((want >> 16) + 65521 - (got >> 16)) % 65521;
    for (start, at, len) in ranges {
        for i in 0..len {
            let v = src[at + i];
            if (v ^ mask) as i32 - v as i32 == signed
                && ((plain.len() - start - i) as u64 * delta as u64) % 65521 == high as u64
            {
                edits.push((at + i, mask))
            }
        }
    }
    Some(edits)
}
