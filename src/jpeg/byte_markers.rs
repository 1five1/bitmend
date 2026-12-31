const SOI: &[u8] = &[0xff, 0xd8];
const EOI: &[u8] = &[0xff, 0xd9];

fn one_edit(
    at: usize,
    received: &[u8],
    expected: &[u8],
    emit: &mut impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    if received == expected {
        return true;
    }
    if received.len() == expected.len() {
        let i = received
            .iter()
            .zip(expected)
            .position(|(a, b)| a != b)
            .unwrap();
        if received[i + 1..] == expected[i + 1..] {
            return emit(at + i, 1, &expected[i..i + 1]);
        }
        if i + 1 < received.len()
            && received[i] == expected[i + 1]
            && received[i + 1] == expected[i]
            && received[i + 2..] == expected[i + 2..]
        {
            return emit(at + i, 2, &expected[i..i + 2]);
        }
    } else if received.len() == expected.len() + 1 {
        for i in 0..received.len() {
            if received[..i] == expected[..i] && received[i + 1..] == expected[i..] {
                return emit(at + i, 1, &[]);
            }
        }
    } else if expected.len() == received.len() + 1 {
        for i in 0..expected.len() {
            if received[..i] == expected[..i] && received[i..] == expected[i + 1..] {
                return emit(at + i, 0, &expected[i..i + 1]);
            }
        }
    }
    true
}

fn known(tag: u8) -> bool {
    matches!(
        tag,
        0xc0 | 0xc1 | 0xc4 | 0xda | 0xdb | 0xdd | 0xe0..=0xef | 0xfe
    )
}

fn opaque(tag: u8, body: &[u8]) -> bool {
    match tag {
        0xe0 => !body.starts_with(b"JFIF\0"),
        0xee => !body.starts_with(b"Adobe"),
        0xe1..=0xef | 0xfe => true,
        _ => false,
    }
}

pub(super) fn payload_len(tag: u8, body: &[u8]) -> Option<usize> {
    let n = match tag {
        0xc0 | 0xc1 => {
            let components = *body.get(5)? as usize;
            if body[0] != 8 || !(1..=4).contains(&components) {
                return None;
            }
            6 + 3 * components
        }
        0xda => {
            let components = *body.first()? as usize;
            if !(1..=4).contains(&components) {
                return None;
            }
            let n = 4 + 2 * components;
            if body.get(n - 3..n)? != [0, 63, 0] {
                return None;
            }
            n
        }
        0xdd => 2,
        0xe0 if body.starts_with(b"JFIF\0") => {
            14 + 3 * usize::from(*body.get(12)?) * usize::from(*body.get(13)?)
        }
        0xee if body.starts_with(b"Adobe") => 12,
        0xdb | 0xc4 => {
            let mut pos = 0;
            while pos < body.len() && body[pos] != 0xff {
                let table = body[pos];
                if table & 0xf > 3 || table >> 4 > 1 {
                    return None;
                }
                if tag == 0xdb {
                    pos += 1 + (64 << (table >> 4));
                } else {
                    let counts = body.get(pos + 1..pos + 17)?;
                    let symbols = counts.iter().map(|&v| usize::from(v)).sum::<usize>();
                    if symbols == 0 || symbols > 256 {
                        return None;
                    }
                    pos += 17 + symbols;
                }
                if pos > 65533 {
                    return None;
                }
            }
            if pos == 0 {
                return None;
            }
            pos
        }
        _ => return None,
    };
    (n <= 65533 && n <= body.len()).then_some(n)
}

pub(super) fn walk(mut data: &[u8]) -> Result<usize, usize> {
    let mut pos = 0;
    loop {
        while data.starts_with(&[0xff, 0xff]) {
            data = &data[1..];
            pos += 1;
        }
        if data.len() < 4 || data[0] != 0xff || !known(data[1]) {
            return Err(pos);
        }
        let tag = data[1];
        let len = u16::from_be_bytes([data[2], data[3]]) as usize;
        if len < 2 || len + 2 > data.len() {
            return Err(pos);
        }
        let body = &data[4..2 + len];
        if opaque(tag, body) {
            if data.get(len + 2) != Some(&0xff)
                && [3, 5]
                    .into_iter()
                    .any(|i| data.get(i..).is_some_and(|b| !opaque(tag, b)))
            {
                return Err(pos);
            }
        } else if payload_len(tag, body) != Some(body.len()) {
            return Err(pos);
        }
        pos += 2 + len;
        if tag == 0xda {
            return Ok(pos);
        }
        data = &data[len + 2..];
    }
}

fn marker(data: &[u8], pos: usize, emit: &mut impl FnMut(usize, usize, &[u8]) -> bool) -> bool {
    let field = &data[pos..];
    for width in 3..=5 {
        let Some(body) = field.get(width..) else {
            continue;
        };
        for tag in [0xc0, 0xc1, 0xc4, 0xda, 0xdb, 0xdd, 0xe0, 0xee] {
            let Some(n) = payload_len(tag, body) else {
                continue;
            };
            let [hi, lo] = ((n + 2) as u16).to_be_bytes();
            let prefix = [0xff, tag, hi, lo];
            if tag != 0xda && !body[n..].starts_with(&[0xff]) {
                continue;
            }
            if !one_edit(pos, &field[..width], &prefix, &mut |at, removed, insert| {
                if tag != 0xda && walk(&body[n..]).is_err() {
                    return true;
                }
                emit(at, removed, insert)
            }) {
                return false;
            }
        }
    }
    true
}

pub(super) fn scan(data: &[u8], mut emit: impl FnMut(usize, usize, &[u8]) -> bool) -> bool {
    if !data.starts_with(SOI) {
        for width in 1..=3 {
            let Some(rest) = data.get(width..) else {
                continue;
            };
            if rest.starts_with(&[0xff])
                && !one_edit(0, &data[..width], SOI, &mut |at, n, insert| {
                    walk(rest).is_err() || emit(at, n, insert)
                })
            {
                return false;
            }
        }
        return true;
    }
    let start = match walk(&data[2..]) {
        Ok(rel) => 2 + rel,
        Err(rel) => return marker(data, 2 + rel, &mut emit),
    };
    if data.ends_with(EOI) && !data.ends_with(&[0xff, 0xff, 0xd9]) {
        return true;
    }
    for width in 1..=3 {
        if data.len() > start + width {
            let at = data.len() - width;
            if !one_edit(at, &data[at..], EOI, &mut emit) {
                return false;
            }
        }
    }
    true
}
