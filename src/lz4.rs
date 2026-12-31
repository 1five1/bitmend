use crate::detail::{percent, Detail};
use crate::fit::{inside, broken, near, share};
use crate::mend::{Mended, Verdict};
use crate::sums::shared;

const MAGIC: [u8; 4] = [4, 0x22, 0x4d, 0x18];
const P: [u32; 5] = [2654435761, 2246822519, 3266489917, 668265263, 374761393];
const START: [u32; 4] = [P[0].wrapping_add(P[1]), P[1], 0, 0u32.wrapping_sub(P[0])];
const TURN: [u32; 4] = [1, 7, 12, 18];
const LARGE: usize = 256 << 20;
const WORK: usize = (120_000_000_000u64 / if cfg!(target_arch = "wasm32") { 40 } else { 1 }) as usize;

const fn inverse(p: u32) -> u32 {
    let mut x = p;
    let mut k = 0;
    while k < 5 {
        x = x.wrapping_mul(2u32.wrapping_sub(p.wrapping_mul(x)));
        k += 1;
    }
    x
}

fn word(d: &[u8]) -> u32 {
    u32::from_le_bytes([d[0], d[1], d[2], d[3]])
}

fn step(v: u32, x: u32) -> u32 {
    v.wrapping_add(x.wrapping_mul(P[1])).rotate_left(13).wrapping_mul(P[0])
}

fn lanes(d: &[u8]) -> [u32; 4] {
    let mut l = START;
    for s in d.chunks_exact(16) {
        for (k, v) in l.iter_mut().enumerate() {
            *v = step(*v, word(&s[4 * k..]));
        }
    }
    l
}

fn tail(mut h: u32, d: &[u8]) -> u32 {
    let mut r = &d[d.len() / 16 * 16..];
    while r.len() >= 4 {
        h = h.wrapping_add(word(r).wrapping_mul(P[2])).rotate_left(17).wrapping_mul(P[3]);
        r = &r[4..];
    }
    for &b in r {
        h = h.wrapping_add((b as u32).wrapping_mul(P[4])).rotate_left(11).wrapping_mul(P[0]);
    }
    h = (h ^ h >> 15).wrapping_mul(P[1]);
    h = (h ^ h >> 13).wrapping_mul(P[2]);
    h ^ h >> 16
}

fn join(l: [u32; 4], n: usize) -> u32 {
    (if n >= 16 { (0..4).fold(0u32, |h, k| h.wrapping_add(l[k].rotate_left(TURN[k]))) } else { P[4] }).wrapping_add(n as u32)
}

pub(crate) fn hash(d: &[u8]) -> u32 {
    tail(join(lanes(d), d.len()), d)
}

fn back(mut h: u32, d: &[u8]) -> u32 {
    h ^= h >> 16;
    h = h.wrapping_mul(inverse(P[2]));
    h ^= h >> 13 ^ h >> 26;
    h = h.wrapping_mul(inverse(P[1]));
    h ^= h >> 15 ^ h >> 30;
    let r = &d[d.len() / 16 * 16..];
    let words = r.len() / 4 * 4;
    for &b in r[words..].iter().rev() {
        h = h.wrapping_mul(inverse(P[0])).rotate_right(11).wrapping_sub((b as u32).wrapping_mul(P[4]));
    }
    for w in r[..words].chunks(4).rev() {
        h = h.wrapping_mul(inverse(P[3])).rotate_right(17).wrapping_sub(word(w).wrapping_mul(P[2]));
    }
    h
}

pub(crate) fn flip(d: &[u8], want: u32) -> Vec<(usize, u8)> {
    let mut found = Vec::new();
    let now = lanes(d);
    let edge = d.len() / 16 * 16;
    let mut end = d[edge..].to_vec();
    for at in 0..end.len() {
        for bit in 0..8 {
            end[at] ^= 1 << bit;
            if tail(join(now, d.len()), &end) == want {
                found.push((edge + at, 1 << bit));
            }
            end[at] ^= 1 << bit;
        }
    }
    if edge == 0 {
        return found;
    }
    let sum = back(want, d).wrapping_sub(d.len() as u32);
    let (one, two) = (inverse(P[0]), inverse(P[1]));
    for k in 0..4 {
        let others = (0..4).filter(|&j| j != k).fold(0u32, |h, j| h.wrapping_add(now[j].rotate_left(TURN[j])));
        let mut need = sum.wrapping_sub(others).rotate_right(TURN[k]);
        let mut fore = Vec::with_capacity(edge / 16);
        let mut v = START[k];
        for s in d.chunks_exact(16) {
            fore.push(v);
            v = step(v, word(&s[4 * k..]));
        }
        for i in (0..edge / 16).rev() {
            let x = word(&d[16 * i + 4 * k..]);
            let open = need.wrapping_mul(one).rotate_right(13);
            let other = open.wrapping_sub(fore[i]).wrapping_mul(two) ^ x;
            if other.is_power_of_two() {
                let bit = other.trailing_zeros() as usize;
                found.push((16 * i + 4 * k + bit / 8, 1 << (bit % 8)));
            }
            need = open.wrapping_sub(x.wrapping_mul(P[1]));
        }
    }
    found
}

pub(crate) fn looks(d: &[u8]) -> bool {
    d.len() > 11 && near(d, 0, &MAGIC)
}

struct Head {
    end: usize,
    linked: bool,
    each: bool,
    sealed: bool,
    size: Option<usize>,
    most: usize,
}

fn head(d: &[u8]) -> Option<Head> {
    if d.get(..4)? != MAGIC {
        return None;
    }
    let (f, b) = (*d.get(4)?, *d.get(5)?);
    let end = 6 + if f & 8 != 0 { 8 } else { 0 } + if f & 1 != 0 { 4 } else { 0 };
    if f >> 6 != 1 || f & 2 != 0 || b & 0x8f != 0 || b >> 4 < 4 || *d.get(end)? != (hash(&d[4..end]) >> 8) as u8 || f & 1 != 0 {
        return None;
    }
    let size = (f & 8 != 0).then(|| d[6..14].iter().rev().fold(0usize, |v, &b| v << 8 | b as usize));
    Some(Head { end: end + 1, linked: f & 32 == 0, each: f & 16 != 0, sealed: f & 4 != 0, size, most: 1 << (8 + 2 * (b >> 4)) })
}

fn unpack(d: &[u8], out: &mut Vec<u8>, floor: usize, most: usize, mut turn: impl FnMut(usize, usize, usize, usize)) -> Option<()> {
    let begin = out.len();
    let mut at = 0;
    loop {
        let t = *d.get(at)?;
        at += 1;
        let long = |mut n: usize, at: &mut usize| {
            if n == 15 {
                loop {
                    let b = *d.get(*at)?;
                    *at += 1;
                    n += b as usize;
                    if b < 255 {
                        break;
                    }
                }
            }
            Some(n)
        };
        let lit = long((t >> 4) as usize, &mut at)?;
        turn(at, out.len(), lit, 0);
        out.extend_from_slice(d.get(at..at.checked_add(lit)?)?);
        at += lit;
        if out.len() - begin > most {
            return None;
        }
        if at == d.len() {
            return (t & 15 == 0).then_some(());
        }
        let far = u16::from_le_bytes([*d.get(at)?, *d.get(at + 1)?]) as usize;
        at += 2;
        let n = long((t & 15) as usize, &mut at)? + 4;
        if far == 0 || far > out.len() - floor || out.len() - begin + n > most {
            return None;
        }
        let from = out.len() - far;
        turn(at, from, n.min(far), 1);
        if far >= n {
            out.extend_from_within(from..from + n);
        } else {
            for i in 0..n {
                let b = out[from + i];
                out.push(b);
            }
        }
    }
}

#[derive(PartialEq, Clone, Copy)]
enum End {
    Good(usize),
    Sum(usize),
    Bad,
}

#[derive(Clone, Copy)]
struct Spot {
    at: usize,
    out: usize,
}

fn run(d: &[u8], h: &Head, from: Spot, out: &mut Vec<u8>, full: bool, mut each: impl FnMut(Spot)) -> End {
    out.truncate(from.out);
    let mut at = from.at;
    loop {
        let Some(n) = d.get(at..at + 4).map(word) else { return End::Bad };
        if n == 0 {
            if h.size.is_some_and(|s| s != out.len()) {
                return End::Bad;
            }
            if !h.sealed {
                return End::Good(at + 4);
            }
            let Some(s) = d.get(at + 4..at + 8) else { return End::Bad };
            return if hash(out) == word(s) { End::Good(at + 8) } else { End::Sum(at + 8) };
        }
        let (raw, n) = (n >> 31 == 1, (n & 0x7fff_ffff) as usize);
        let Some(body) = d.get(at + 4..at + 4 + n).filter(|_| n <= h.most) else { return End::Bad };
        let next = at + 4 + n + if h.each { 4 } else { 0 };
        if h.each && d.get(next - 4..next).map(word) != Some(hash(body)) || out.len() > LARGE {
            return End::Bad;
        }
        let before = out.len();
        if raw {
            out.extend_from_slice(body);
        } else if unpack(body, out, if h.linked { before.saturating_sub(65536) } else { before }, h.most, |_, _, _, _| ()).is_none() {
            return End::Bad;
        }
        if full && out.len() - before != h.most && d.get(next..next + 4).map(word) != Some(0) {
            return End::Bad;
        }
        at = next;
        each(Spot { at, out: out.len() });
    }
}

fn whole(d: &[u8], end: usize) -> bool {
    head(d).is_some_and(|h| matches!(run(d, &h, Spot { at: h.end, out: 0 }, &mut Vec::new(), false, |_| ()), End::Good(e) if e == end || d[e..].starts_with(&MAGIC)))
}

fn literals(d: &[u8], h: &Head, spots: &[Spot], out: &[u8], places: &[usize]) -> Vec<Option<usize>> {
    let mut found = vec![None; places.len()];
    let mut mine = Vec::new();
    for w in spots.windows(2) {
        let n = word(&d[w[0].at..]);
        let body = &d[w[0].at + 4..w[0].at + 4 + (n & 0x7fff_ffff) as usize];
        if !places.iter().any(|p| (w[0].out..w[1].out).contains(p)) {
            continue;
        }
        let mut note = |at: usize, to: usize, n: usize| {
            for (p, f) in places.iter().zip(&mut found) {
                if (to..to + n).contains(p) {
                    *f = Some(w[0].at + 4 + at + p - to);
                }
            }
        };
        if n >> 31 == 1 {
            note(0, w[0].out, body.len());
        } else {
            mine.clear();
            mine.extend_from_slice(&out[w[0].out.saturating_sub(65536)..w[0].out]);
            let shift = w[0].out - mine.len();
            let floor = if h.linked { 0 } else { mine.len() };
            unpack(body, &mut mine, floor, h.most, |at, to, n, sort| if sort == 0 { note(at, to + shift, n) });
        }
    }
    found
}

fn doubtful(d: &[u8], h: &Head, spots: &[Spot]) -> Vec<usize> {
    let mut copied = vec![false; spots.last().map_or(0, |s| s.out)];
    let mut plain = Vec::new();
    let mut list = Vec::new();
    let mut mine = Vec::new();
    for w in spots.windows(2) {
        let n = word(&d[w[0].at..]);
        let begin = w[0].at + 4;
        let body = &d[begin..begin + (n & 0x7fff_ffff) as usize];
        if n >> 31 == 1 {
            mine.extend_from_slice(body);
            plain.push((begin, w[0].out, body.len()));
            continue;
        }
        let floor = if h.linked { w[0].out.saturating_sub(65536) } else { w[0].out };
        let mut from = begin;
        unpack(body, &mut mine, floor, h.most, |at, to, n, sort| {
            if sort == 0 {
                list.extend(from..begin + at);
                plain.push((begin + at, to, n));
                from = begin + at + n;
            } else {
                copied[to..to + n].fill(true);
            }
        });
        list.extend(from..begin + body.len());
    }
    for (at, to, n) in plain {
        list.extend((0..n).filter(|k| copied[to + k]).map(|k| at + k));
    }
    list
}

fn search(d: &[u8], h: &Head) -> Option<(usize, u8)> {
    let first = Spot { at: h.end, out: 0 };
    let (mut spots, mut out) = (vec![first], Vec::new());
    let end = run(d, h, first, &mut out, false, |s| spots.push(s));
    let check = |at: usize, mask: u8| {
        let mut t = d.to_vec();
        t[at] ^= mask;
        whole(&t, d.len()).then_some((at, mask))
    };
    if let End::Sum(e) = end {
        let hits = flip(&out, word(&d[e - 4..]));
        let places: Vec<usize> = hits.iter().map(|h| h.0).collect();
        for (at, (_, mask)) in literals(d, h, &spots, &out, &places).into_iter().zip(&hits) {
            if let Some(hit) = at.and_then(|at| check(at, *mask)) {
                return Some(hit);
            }
        }
        let odd = hash(&out) ^ word(&d[e - 4..]);
        if odd.count_ones() == 1 {
            let bit = odd.trailing_zeros() as usize;
            return Some((e - 4 + bit / 8, 1 << (bit % 8)));
        }
    }
    let last = *spots.last()?;
    if h.each && end == End::Bad {
        let n = (word(d.get(last.at..last.at + 4)?) & 0x7fff_ffff) as usize;
        if let (Some(body), Some(sum)) = (d.get(last.at + 4..last.at + 4 + n), d.get(last.at + 4 + n..last.at + 8 + n)) {
            for (at, mask) in flip(body, word(sum)) {
                if let Some(hit) = check(last.at + 4 + at, mask) {
                    return Some(hit);
                }
            }
            let odd = hash(body) ^ word(sum);
            if odd.count_ones() == 1 {
                let bit = odd.trailing_zeros() as usize;
                return Some((last.at + 4 + n + bit / 8, 1 << (bit % 8)));
            }
        }
    }
    for s in spots.iter().rev().take(64) {
        for at in s.at..(s.at + 4).min(d.len()) {
            for bit in 0..8 {
                if let Some(hit) = check(at, 1 << bit) {
                    return Some(hit);
                }
            }
        }
    }
    let bad = end == End::Bad;
    let from = if bad { spots.len() - 1 } else { 0 };
    let start = spots[from].at + 4;
    let stop = if bad { (start + h.most).min(d.len()) } else { last.at };
    let each = (h.size.unwrap_or(out.len()).max(out.len()) - spots[from].out).max(4096);
    let budget = WORK;
    let hole = |s: &Spot| {
        let n = d.get(s.at..s.at + 4).map_or(0, word);
        let end = (s.at + 4 + (n & 0x7fff_ffff) as usize).min(d.len());
        n >> 31 == 0 && d.get(s.at + 4..end).is_some_and(|b| b.windows(24).any(|w| w == [0; 24]))
    };
    if spots[from..].iter().any(hole) {
        return None;
    }
    let full = spots.len() > 3;
    let places: Vec<usize> = if bad { (start..stop).collect() } else { doubtful(d, h, &spots) };
    if places.len().saturating_mul(4 * each) > budget {
        return None;
    }
    let mix = places.len() / 97 * 61 | 1;
    let turns = places.len();
    let mix = (mix..).find(|m| (2..200).all(|k| m % k != 0 || turns % k != 0)).unwrap_or(1);
    let hits = shared(turns, |range| {
        let mut trial = d.to_vec();
        let mut mine = out.clone();
        let mut found = Vec::new();
        for at in range.map(|k| places[k * mix % turns]) {
            let k = spots.partition_point(|s| s.at <= at).saturating_sub(1);
            let next = spots.get(k + 1).map_or(spots[k].out, |s| s.out);
            for bit in 0..8 {
                trial[at] ^= 1 << bit;
                if matches!(run(&trial, h, spots[k], &mut mine, full, |_| ()), End::Good(e) if h.sealed || h.size.is_some() && e == d.len()) {
                    found.push((at, 1u8 << bit));
                }
                trial[at] ^= 1 << bit;
            }
            mine.clear();
            mine.extend_from_slice(&out[..if bad { next } else { out.len() }]);
        }
        found
    });
    match hits[..] {
        [one] => Some(one),
        _ => None,
    }
}

fn begun(d: &[u8], h: &Head, s: Spot, out: &mut Vec<u8>) -> usize {
    let Some(n) = d.get(s.at..s.at + 4).map(word) else { return 0 };
    let size = (n & 0x7fff_ffff) as usize;
    if n == 0 || size > h.most {
        return 0;
    }
    let mut body = &d[s.at + 4..(s.at + 4 + size).min(d.len())];
    let hole = body.windows(24).position(|w| w == [0; 24]);
    if body.len() == size && hole.is_none() {
        return 0;
    }
    body = &body[..hole.unwrap_or(body.len())];
    if n >> 31 == 1 {
        out.extend_from_slice(body);
    } else {
        let mut last = None;
        let floor = if h.linked { s.out.saturating_sub(65536) } else { s.out };
        unpack(body, out, floor, h.most, |at, to, n, sort| if sort == 0 { last = Some((at, to, n)) });
        if let Some((at, to, n)) = last.filter(|l| l.0 + l.2 > body.len()) {
            out.truncate(to);
            out.extend_from_slice(&body[at.min(body.len())..(at + n).min(body.len())]);
        }
    }
    out.truncate(s.out + h.most);
    out.len() - s.out
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    let mut out = d.to_vec();
    out[..4].copy_from_slice(&MAGIC);
    let (mut at, mut sealed) = (0, true);
    while at < out.len() && out[at..].starts_with(&MAGIC) {
        let rest = out[at..].to_vec();
        if head(&rest).is_none() {
            let hit = (4..rest.len().min(20)).flat_map(|p| (0..8).map(move |b| (p, 1u8 << b))).find(|&(p, m)| {
                let mut t = rest.clone();
                t[p] ^= m;
                whole(&t, rest.len())
            });
            let Some((p, m)) = hit else { return broken("lz4", "its start is damaged, or it needs a dictionary") };
            out[at + p] ^= m;
            continue;
        }
        let Some(h) = head(&rest) else { break };
        let mut spots = vec![Spot { at: h.end, out: 0 }];
        let mut open = Vec::new();
        let end = run(&rest, &h, spots[0], &mut open, false, |s| spots.push(s));
        sealed &= h.sealed || h.each;
        if let End::Good(e) = end {
            at += e;
            continue;
        }
        if let Some((p, m)) = search(&rest, &h).filter(|_| h.sealed || h.each) {
            out[at + p] ^= m;
            continue;
        }
        let mut whole = d[..at].to_vec();
        let begin = whole.len();
        whole.extend_from_slice(&MAGIC);
        whole.extend_from_slice(&[rest[4] & !(8 | 4), rest[5]]);
        let sum = (hash(&whole[begin + 4..]) >> 8) as u8;
        whole.push(sum);
        if let End::Sum(e) = end {
            whole.extend_from_slice(&rest[h.end..e - 4]);
            whole.extend_from_slice(&rest[e..]);
            let detail = Detail { fixed: vec!["it opens again".into()], lost: vec![("a small part inside".into(), "its checksum says something in it is still wrong, but not where".into())], sort: "patched", ..Detail::default() };
            return Mended { output: Some(whole), detail, ..Mended::plain("lz4", Verdict::Rebuilt, "it can be unpacked again, but something inside is still wrong") };
        }
        let mut kept = spots[spots.len() - 1];
        whole.extend_from_slice(&rest[h.end..kept.at]);
        open.truncate(kept.out);
        let more = begun(&rest, &h, kept, &mut open);
        if more > 0 {
            let part = &open[kept.out..];
            whole.extend_from_slice(&(more as u32 | 1 << 31).to_le_bytes());
            whole.extend_from_slice(part);
            if h.each {
                whole.extend_from_slice(&hash(part).to_le_bytes());
            }
            kept.out += more;
        }
        if kept.out == 0 {
            return broken("lz4", "the first part of it is too damaged to unpack");
        }
        whole.extend_from_slice(&[0; 4]);
        let p = h.size.filter(|&s| s > 0).map(|s| share(kept.out, s));
        let amount = p.map_or_else(|| inside(kept.out), |p| format!("the first {} of what is inside", percent(p)));
        let why = if end == End::Bad && rest.len() - kept.at < h.most / 2 { "the file stops too early, or is damaged there" } else { "it is damaged there" };
        let detail = Detail { percent: p, fixed: vec![amount], lost: vec![("everything after that".into(), why.into())], sort: "partly", ..Detail::default() };
        return Mended { output: Some(whole), detail, ..Mended::plain("lz4", Verdict::Rebuilt, "the good part of it can be unpacked again") };
    }
    let words = |proven, plain| if sealed { proven } else { plain };
    if out == d {
        return Mended::plain("lz4", Verdict::Healthy, words("its checksums are right", "it unpacks without a mistake; it has no checksum, so a wrong bit inside cannot always be seen"));
    }
    Mended { output: Some(out), ..Mended::plain("lz4", if sealed { Verdict::Proven } else { Verdict::Likely }, words("its checksums are right again", "it unpacks again")) }
}
