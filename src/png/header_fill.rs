use super::{be32, byte_repair, crc32, inflate, parse_ihdr, type_ok, SIGNATURE};

const LIMIT: usize = 64 << 20;
const MAX_RAW: usize = 256 << 20;
const MAX_WIDTH: usize = 1 << 24;

fn image_data(d: &[u8]) -> Option<Vec<u8>> {
    let mut out = Vec::new();
    let mut off = 33;
    loop {
        if off + 12 > d.len() || !type_ok(&d[off + 4..off + 8]) {
            return None;
        }
        let len = be32(d, off) as usize;
        let end = off.checked_add(12 + len)?;
        if end > d.len() {
            return None;
        }
        match &d[off + 4..off + 8] {
            b"IDAT" => out.extend_from_slice(&d[off + 8..off + 8 + len]),
            b"IEND" => return (!out.is_empty()).then_some(out),
            _ => (),
        }
        off = end;
    }
}

fn dimensions(d: &mut [u8]) -> Option<()> {
    let mut probe = [0u8; 13];
    probe[3] = 1;
    probe[7] = 1;
    probe[8..].copy_from_slice(&d[24..29]);
    let header = parse_ihdr(&probe)?;
    if header.interlace != 0 {
        return None;
    }
    let raw = inflate::zlib_decompress(&image_data(d)?, MAX_RAW).ok()?.data;
    let total = raw.len();
    let bits = header.bits_pp() as usize;
    let stored = be32(d, 29);
    let mut body = d[12..29].to_vec();
    let mut found = None;
    for width in 1..=MAX_WIDTH.min(total) {
        let row = 1 + (width * bits).div_ceil(8);
        if row > total {
            break;
        }
        if total % row != 0 {
            continue;
        }
        let height = total / row;
        if height > 0x7fff_ffff {
            continue;
        }
        body[4..8].copy_from_slice(&(width as u32).to_be_bytes());
        body[8..12].copy_from_slice(&(height as u32).to_be_bytes());
        if crc32(&body) != stored || (0..height).any(|y| raw[y * row] > 4) {
            continue;
        }
        if found.replace((width, height)).is_some() {
            return None;
        }
    }
    let (w, h) = found?;
    d[16..20].copy_from_slice(&(w as u32).to_be_bytes());
    d[20..24].copy_from_slice(&(h as u32).to_be_bytes());
    Some(())
}

pub(crate) fn repair(data: &[u8]) -> Option<Vec<u8>> {
    if data.len() < 57 || data.len() > LIMIT {
        return None;
    }
    let mut d = data.to_vec();
    d[..8].copy_from_slice(&SIGNATURE);
    d[8..12].copy_from_slice(&[0, 0, 0, 13]);
    d[12..16].copy_from_slice(b"IHDR");
    if crc32(&d[12..29]) != be32(&d, 29) || parse_ihdr(&d[16..29]).is_none() {
        dimensions(&mut d)?;
    }
    (d != data && byte_repair::valid(&d)).then_some(d)
}
