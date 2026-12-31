use crate::png::inflate::adler32;
use crate::sums;

pub(super) const FLATE: [usize; 2] = [8, 32946];
const LZW: usize = 5;
const PACKED: usize = 32773;
const MOST: usize = 24 << 10;
const MANY: usize = 48;

pub(super) fn known(pack: usize) -> bool {
    FLATE.contains(&pack) || matches!(pack, LZW | PACKED)
}

fn lzw(d: &[u8], most: usize, out: &mut Vec<u8>) -> bool {
    out.clear();
    if d.first() != Some(&0x80) {
        return false;
    }
    let mut starts = [(0u32, 0u32); 4097];
    let (mut bits, mut have, mut wide, mut next, mut last) = (0u32, 0, 9, 258usize, usize::MAX);
    let mut left = d.iter();
    loop {
        while have < wide {
            let Some(&b) = left.next() else { return false };
            bits = bits << 8 | b as u32;
            have += 8;
        }
        have -= wide;
        let code = (bits >> have) as usize & ((1 << wide) - 1);
        match code {
            256 => {
                (wide, next, last) = (9, 258, usize::MAX);
                continue;
            }
            257 => return left.len() <= 1,
            _ => (),
        }
        let at = out.len();
        if code < 256 {
            out.push(code as u8);
        } else {
            if last == usize::MAX || code > next || code == next && next > 4095 {
                return false;
            }
            let (from, n) = if code < next { starts[code] } else { starts[4096] };
            let n = n as usize;
            for k in 0..n {
                let b = out[from as usize + k];
                out.push(b);
            }
        }
        if last != usize::MAX && next < 4096 {
            starts[next] = (starts[4096].0, starts[4096].1);
            next += 1;
        }
        starts[4096] = (at as u32, (out.len() - at) as u32 + 1);
        last = code;
        wide = match next { 0..=510 => 9, 511..=1022 => 10, 1023..=2046 => 11, _ => 12 };
        if out.len() > most {
            return false;
        }
    }
}

fn unpack(d: &[u8], most: usize, out: &mut Vec<u8>) -> bool {
    out.clear();
    let mut at = 0;
    while at < d.len() && out.len() < most {
        let n = d[at] as i8;
        at += 1;
        if n >= 0 {
            let Some(run) = d.get(at..at + n as usize + 1) else {
                out.extend_from_slice(&d[at..]);
                return false;
            };
            out.extend_from_slice(run);
            at += run.len();
        } else if n != -128 {
            let Some(&b) = d.get(at) else { return false };
            out.resize(out.len() + 1 - n as isize as usize, b);
            at += 1;
        }
    }
    d.len() - at <= 1 && out.len() == most
}

pub(super) fn open(pack: usize, d: &[u8], size: usize) -> (Vec<u8>, bool) {
    let mut out = Vec::new();
    let good = match pack {
        LZW => lzw(d, size, &mut out) && out.len() == size,
        PACKED => unpack(d, size, &mut out),
        _ => {
            let (plain, good) = sums::opened(d, size);
            out = plain;
            good && out.len() == size
        }
    };
    (out, good)
}

fn rough(d: &[u8], row: usize, step: usize, smooth: bool) -> f64 {
    let mut sum = 0u64;
    let mut rows = d.to_vec();
    if smooth {
        for r in rows.chunks_mut(row) {
            for k in step..r.len() {
                r[k] = r[k].wrapping_add(r[k - step]);
            }
        }
    }
    for k in row..rows.len() {
        sum += rows[k].abs_diff(rows[k - row]) as u64;
    }
    sum as f64 / rows.len().max(1) as f64
}

pub(super) fn fix(pack: usize, d: &[u8], size: usize, row: usize, step: usize, smooth: bool) -> Option<(usize, u8)> {
    if FLATE.contains(&pack) {
        return sums::unseal(d);
    }
    if d.len() > MOST || size > MOST * 64 {
        return None;
    }
    let look = |range: std::ops::Range<usize>| {
        let mut trial = d.to_vec();
        let mut found: Vec<(f64, usize, u8)> = Vec::new();
        let mut out = Vec::with_capacity(size + 4096);
        for at in range {
            if found.len() > MANY {
                break;
            }
            for bit in 0..8 {
                trial[at] ^= 1 << bit;
                let good = if pack == LZW { lzw(&trial, size, &mut out) && out.len() == size } else { unpack(&trial, size, &mut out) };
                if good {
                    found.push((rough(&out, row, step, smooth), at, 1 << bit));
                }
                trial[at] ^= 1 << bit;
            }
        }
        found
    };
    let mut found = sums::shared(d.len(), look);
    if found.len() > MANY {
        return None;
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    match found[..] {
        [] => None,
        [one] => Some((one.1, one.2)),
        [a, b, ..] => (a.0 * 1.02 + 0.01 < b.0).then_some((a.1, a.2)),
    }
}

pub(super) fn close(pack: usize, d: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(d.len() + d.len() / 7 + 16);
    match pack {
        LZW => {
            let (mut bits, mut have) = (0u32, 0);
            let mut put = |code: u32, out: &mut Vec<u8>| {
                bits = bits << 9 | code;
                have += 9;
                while have >= 8 {
                    have -= 8;
                    out.push((bits >> have) as u8);
                }
                bits &= 0xff;
                have
            };
            for part in d.chunks(250) {
                put(256, &mut out);
                part.iter().for_each(|&b| { put(b as u32, &mut out); });
            }
            let left = put(257, &mut out);
            if left > 0 {
                put(0, &mut out);
                if left == 7 {
                    out.pop();
                }
            }
        }
        PACKED => {
            for part in d.chunks(128) {
                out.push(part.len() as u8 - 1);
                out.extend_from_slice(part);
            }
        }
        _ => {
            out.extend_from_slice(&[0x78, 0x01]);
            let count = d.len().div_ceil(65535).max(1);
            for (k, part) in d.chunks(65535).enumerate() {
                out.push(u8::from(k + 1 == count));
                out.extend_from_slice(&(part.len() as u16).to_le_bytes());
                out.extend_from_slice(&(!(part.len() as u16)).to_le_bytes());
                out.extend_from_slice(part);
            }
            out.extend_from_slice(&adler32(d).to_be_bytes());
        }
    }
    out
}
