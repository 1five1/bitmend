use crate::detail::Detail;
use crate::fit::{broken, near};
use crate::mend::{Mended, Verdict};
use crate::sums::{adler_ties, piece, whole_zlib};

const WHY: &str = "the damage is too big to work out; a fresh copy from where you keep your project can replace it";

fn sha1(d: &[u8]) -> [u8; 20] {
    let mut h = [0x67452301u32, 0xefcdab89, 0x98badcfe, 0x10325476, 0xc3d2e1f0];
    let mut block = |b: &[u8]| {
        let mut w = [0u32; 80];
        for (k, c) in b.chunks_exact(4).enumerate() {
            w[k] = u32::from_be_bytes([c[0], c[1], c[2], c[3]]);
        }
        for k in 16..80 {
            w[k] = (w[k - 3] ^ w[k - 8] ^ w[k - 14] ^ w[k - 16]).rotate_left(1);
        }
        let mut s = h;
        for (k, v) in w.iter().enumerate() {
            let [a, b, c, d, e] = s;
            let (f, add) = match k / 20 {
                0 => (b & c | !b & d, 0x5a827999),
                1 => (b ^ c ^ d, 0x6ed9eba1),
                2 => (b & c | b & d | c & d, 0x8f1bbcdc),
                _ => (b ^ c ^ d, 0xca62c1d6u32),
            };
            s = [a.rotate_left(5).wrapping_add(f).wrapping_add(e).wrapping_add(add).wrapping_add(*v), a, b.rotate_left(30), c, d];
        }
        h.iter_mut().zip(s).for_each(|(h, s)| *h = h.wrapping_add(s));
    };
    let whole = d.len() / 64 * 64;
    d[..whole].chunks_exact(64).for_each(&mut block);
    let mut rest = d[whole..].to_vec();
    rest.push(0x80);
    while rest.len() % 64 != 56 {
        rest.push(0);
    }
    rest.extend_from_slice(&(d.len() as u64 * 8).to_be_bytes());
    rest.chunks_exact(64).for_each(&mut block);
    let mut out = [0; 20];
    out.chunks_exact_mut(4).zip(h).for_each(|(o, h)| o.copy_from_slice(&h.to_be_bytes()));
    out
}

pub(crate) fn named(path: &std::path::Path) -> Option<[u8; 20]> {
    let name = |p: &std::path::Path| p.file_name().map(|n| n.to_string_lossy().into_owned());
    let all = name(path.parent()?)? + &name(path)?;
    if all.len() != 40 || !all.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f')) || name(path)?.len() != 38 {
        return None;
    }
    let mut out = [0; 20];
    for (k, o) in out.iter_mut().enumerate() {
        *o = u8::from_str_radix(&all[2 * k..2 * k + 2], 16).ok()?;
    }
    Some(out)
}

fn sized(plain: &[u8]) -> bool {
    let Some(end) = plain.iter().take(40).position(|&b| b == 0) else { return false };
    let Some(space) = plain[..end].iter().position(|&b| b == b' ') else { return false };
    let long = std::str::from_utf8(&plain[space + 1..end]).ok().and_then(|n| n.parse::<usize>().ok());
    matches!(&plain[..space], b"blob" | b"tree" | b"commit" | b"tag") && long == Some(plain.len() - end - 1)
}

pub(crate) fn object(d: &[u8], name: Option<[u8; 20]>) -> Mended {
    let kind = "git object";
    let right = |t: &[u8]| whole_zlib(t).is_some_and(|p| sized(&p) && name.is_none_or(|n| sha1(&p) == n));
    let fine = if name.is_some() { "its name matches what is inside" } else { "its checksum is right" };
    if right(d) {
        return Mended::plain(kind, Verdict::Healthy, fine);
    }
    let mut out = d.to_vec();
    let mut done = |t: &mut Vec<u8>, at: usize, mask: u8| {
        t[at] ^= mask;
        let good = right(t);
        if !good {
            t[at] ^= mask;
        }
        good
    };
    let ends = d.len().saturating_sub(4);
    let mut hit = (0..2.min(d.len())).chain(ends..d.len()).flat_map(|at| (0..8).map(move |b| (at, 1u8 << b))).any(|(at, m)| done(&mut out, at, m));
    if !hit {
        hit = match adler_ties(d) {
            Ok((at, mask)) => done(&mut out, at, mask),
            Err(list) => list.into_iter().any(|(at, mask)| done(&mut out, at, mask)),
        };
    }
    if hit {
        return Mended { output: Some(out), ..Mended::plain(kind, Verdict::Proven, "its checksum is right again") };
    }
    broken(kind, WHY)
}

pub(crate) fn looks(d: &[u8]) -> bool {
    d.len() > 32 && near(d, 0, b"PACK") && matches!(d[4..8], [0, 0, 0, 2 | 3])
}

struct Entry {
    size: usize,
    body: usize,
}

fn entry(d: &[u8], mut at: usize) -> Option<Entry> {
    let mut b = *d.get(at)?;
    let sort = b >> 4 & 7;
    let (mut size, mut shift) = ((b & 15) as u64, 4);
    at += 1;
    while b & 128 != 0 {
        b = *d.get(at)?;
        size |= ((b & 127) as u64) << shift;
        shift += 7;
        at += 1;
        if shift > 46 {
            return None;
        }
    }
    match sort {
        1..=4 => (),
        6 => while d.get(at)? & 128 != 0 {
            at += 1;
        },
        7 => at += 19,
        _ => return None,
    }
    Some(Entry { size: usize::try_from(size).ok()?, body: if sort > 4 { at + 1 } else { at } })
}

fn step(d: &[u8], at: usize) -> Option<usize> {
    let e = entry(d, at)?;
    let (size, used) = piece(d.get(e.body..)?)?;
    (size == e.size).then_some(e.body + used)
}

pub(crate) fn pack(d: &[u8]) -> Mended {
    let kind = "git pack";
    let end = d.len() - 20;
    let sealed = |t: &[u8]| sha1(&t[..end]) == t[end..];
    if d.starts_with(b"PACK") && sealed(d) {
        return Mended::plain(kind, Verdict::Healthy, "its checksum is right");
    }
    let mut out = d.to_vec();
    out[..4].copy_from_slice(b"PACK");
    let count = u32::from_be_bytes([d[8], d[9], d[10], d[11]]) as usize;
    let (mut at, mut seen, mut fixed) = (12, 0, 0);
    while at < end && fixed < 8 {
        if let Some(next) = step(&out[..end], at) {
            at = next;
            seen += 1;
            continue;
        }
        let list = place(&out[..end], at, seen + 1 >= count);
        let pick = if list.len() > 1 {
            list.iter().copied().find(|&(spot, mask)| {
                out[spot] ^= mask;
                let good = sealed(&out);
                out[spot] ^= mask;
                good
            })
        } else {
            None
        };
        let Some((spot, mask)) = pick.or(list.first().copied()) else { return broken(kind, WHY) };
        out[spot] ^= mask;
        fixed += 1;
    }
    if at != end {
        return broken(kind, WHY);
    }
    if seen != count {
        out[8..12].copy_from_slice(&(seen as u32).to_be_bytes());
    }
    let now = sha1(&out[..end]);
    let odd: u32 = now.iter().zip(&out[end..]).map(|(a, b)| (a ^ b).count_ones()).sum();
    if odd == 1 {
        out[end..].copy_from_slice(&now);
    }
    if !sealed(&out) {
        return broken(kind, WHY);
    }
    let detail = Detail { fixed: vec!["every file and every version inside".into()], ..Detail::default() };
    Mended { output: Some(out), detail, ..Mended::plain(kind, Verdict::Proven, "its checksum is right again") }
}

fn place(d: &[u8], at: usize, last: bool) -> Vec<(usize, u8)> {
    let mut t = d[at..(at + 40).min(d.len())].to_vec();
    t.extend_from_slice(d.get(at + 40..).unwrap_or(&[]));
    let head = entry(d, at).map_or(24, |e| e.body - at + 2).min(48);
    for k in 0..head.min(t.len()) {
        for bit in 0..8 {
            t[k] ^= 1 << bit;
            let good = step(&t, 0).is_some_and(|n| at + n == d.len() || step(&t, n).is_some());
            t[k] ^= 1 << bit;
            if good {
                return vec![(at + k, 1 << bit)];
            }
        }
    }
    let Some(e) = entry(d, at) else { return Vec::new() };
    let most = (e.size + e.size / 100 + 128).min(1 << 20);
    let mut next = e.body + 8;
    let stop = (e.body + most).min(d.len());
    while next <= stop {
        let fits = last && next == d.len() || step(d, next).is_some_and(|n| n == d.len() || step(d, n).is_some());
        if fits {
            let slice = &d[e.body..next];
            let right = |&(k, mask): &(usize, u8)| {
                let mut t = slice.to_vec();
                t[k] ^= mask;
                whole_zlib(&t).is_some_and(|p| p.len() == e.size)
            };
            let tail = slice.len() - 4;
            let mut found: Vec<(usize, u8)> = (tail..slice.len()).flat_map(|k| (0..8).map(move |b| (k, 1u8 << b))).filter(right).collect();
            match adler_ties(slice) {
                Ok(hit) => found.extend(Some(hit).filter(right)),
                Err(list) => found.extend(list.into_iter().filter(right)),
            }
            if !found.is_empty() {
                return found.into_iter().map(|(k, mask)| (e.body + k, mask)).collect();
            }
        }
        next += 1;
    }
    Vec::new()
}
