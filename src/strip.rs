fn exif_turn(d: &[u8]) -> Option<u8> {
    let t = d.strip_prefix(b"Exif\0\0")?;
    let big = t.starts_with(b"MM");
    let two = |p: usize| t.get(p..p + 2).map(|b| if big { u16::from_be_bytes([b[0], b[1]]) } else { u16::from_le_bytes([b[0], b[1]]) } as usize);
    let four = |p: usize| if big { Some(two(p)? << 16 | two(p + 2)?) } else { Some(two(p + 2)? << 16 | two(p)?) };
    let at = four(4)?;
    (0..two(at)?.min(200)).map(|i| at + 2 + 12 * i).find(|&p| two(p) == Some(0x112)).and_then(|p| two(p + 8)).filter(|v| (2..=8).contains(v)).map(|v| v as u8)
}

fn turned(v: u8) -> Vec<u8> {
    let mut out = vec![0xff, 0xe1, 0, 34];
    out.extend_from_slice(b"Exif\0\0MM\0*\0\0\0\x08\0\x01\x01\x12\0\x03\0\0\0\x01\0");
    out.extend_from_slice(&[v, 0, 0, 0, 0, 0, 0]);
    out
}

fn jpeg(d: &[u8]) -> Option<Vec<u8>> {
    let mut out = d[..2].to_vec();
    let mut p = 2;
    loop {
        let h = d.get(p..p + 4)?;
        if h[0] != 0xff {
            return None;
        }
        if h[1] == 0xda {
            let end = d.windows(2).rposition(|w| w == [0xff, 0xd9]).filter(|&e| e > p)? + 2;
            out.extend_from_slice(&d[p..end]);
            return Some(out);
        }
        let end = p + 2 + u16::from_be_bytes([h[2], h[3]]) as usize;
        let body = d.get(p + 4..end)?;
        let colour = h[1] == 0xe2 && body.starts_with(b"ICC_PROFILE");
        if !matches!(h[1], 0xe1..=0xef | 0xfe) || colour || h[1] == 0xee {
            out.extend_from_slice(&d[p..end]);
        } else if let Some(v) = exif_turn(body) {
            out.extend_from_slice(&turned(v));
        }
        p = end;
    }
}

fn png(d: &[u8]) -> Option<Vec<u8>> {
    let mut out = d[..8].to_vec();
    let mut p = 8;
    loop {
        let len = u32::from_be_bytes(d.get(p..p + 4)?.try_into().ok()?) as usize;
        let kind = d.get(p + 4..p + 8)?;
        let end = p.checked_add(12 + len)?;
        let part = d.get(p..end)?;
        if !matches!(kind, b"tEXt" | b"zTXt" | b"iTXt" | b"eXIf" | b"tIME") {
            out.extend_from_slice(part);
        }
        if kind == b"IEND" {
            return Some(out);
        }
        p = end;
    }
}

pub(crate) fn strip(d: &[u8]) -> Option<Vec<u8>> {
    if d.starts_with(&[0xff, 0xd8, 0xff]) {
        jpeg(d)
    } else if d.starts_with(b"\x89PNG\r\n\x1a\n") {
        png(d)
    } else {
        None
    }
}
