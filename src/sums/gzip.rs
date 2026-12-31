use super::{deflate, le16, le32, Budget};
use crate::png::crc32;

pub(crate) fn header(d: &[u8]) -> Option<usize> {
    let flags = *d.get(3)?;
    if flags & 224 != 0 {
        return None;
    }
    let mut off = 10;
    if flags & 4 != 0 {
        off += 2 + le16(d.get(off..off + 2)?, 0)
    }
    for flag in [8, 16] {
        if flags & flag != 0 {
            off += 1 + d.get(off..)?.iter().position(|&v| v == 0)?;
        }
    }
    if flags & 2 != 0 {
        if crc32(d.get(..off)?) as u16 as usize != le16(d.get(off..off + 2)?, 0) {
            return None;
        }
        off += 2;
    }
    Some(off)
}

pub(super) fn repair(mut d: &mut [u8], budget: &mut Budget) -> Option<()> {
    let mut count = 0;
    while !d.is_empty() {
        if !super::close(d, b"\x1f\x8b\x08") || d.len() < 20 {
            return None;
        }
        count += 1;
        if count > 65536 {
            return budget.stop();
        }
        d[..3].copy_from_slice(b"\x1f\x8b\x08");
        let start = header(d)?;
        let got = deflate::probe(d.get(start..)?, budget);
        let mut end = d.len() - 8;
        if let Some(g) = got {
            let pos = start + g.used;
            if pos + 8 <= d.len() && (pos == end || d[pos + 8..].starts_with(b"\x1f\x8b\x08")) {
                end = pos;
                let dc = le32(d, end) ^ g.crc;
                let ds = le32(d, end + 4) ^ g.size as u32;
                if dc == 0 && ds.count_ones() <= 1 {
                    d[end + 4..end + 8].copy_from_slice(&(g.size as u32).to_le_bytes());
                    d = &mut d[end + 8..];
                    continue;
                }
            }
        }
        let crc = le32(d, end);
        let size = le32(d, end + 4) as usize;
        if d[3] & 2 == 0 && le32(d, 4).count_ones() == 1 {
            return None;
        }
        if super::erased(d.get(start..end)?) {
            return None;
        }
        let verified = deflate::fix(d.get_mut(start..end)?, size, crc, true, budget)?;
        d[end..end + 4].copy_from_slice(&verified.to_le_bytes());
        d = &mut d[end + 8..];
    }
    (count > 0).then_some(())
}
