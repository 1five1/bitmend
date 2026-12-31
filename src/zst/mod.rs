mod block;
mod hash;

use crate::detail::{percent, Detail};
use crate::fit::{inside, broken, near, share};
use crate::mend::{Mended, Verdict};
use crate::sums::shared;
use block::{Spare, State, Try, MOST};
use hash::Hash;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

const MAGIC: [u8; 4] = [0x28, 0xb5, 0x2f, 0xfd];
const WORK: usize = (24_000_000_000u64 / if cfg!(target_arch = "wasm32") { 8 } else { 1 }) as usize;

pub(crate) fn looks(d: &[u8]) -> bool {
    d.len() > 8 && near(d, 0, &MAGIC)
}

struct Head {
    end: usize,
    window: usize,
    size: Option<usize>,
    sealed: bool,
}

fn head(d: &[u8]) -> Option<Head> {
    if d.get(..4)? != MAGIC {
        return None;
    }
    let f = *d.get(4)?;
    if f & 8 != 0 {
        return None;
    }
    let single = f & 32 != 0;
    let mut at = 5;
    let mut window = 0;
    if !single {
        let w = *d.get(at)? as u32;
        at += 1;
        let base = 1usize << (10 + (w >> 3)).min(usize::BITS - 3);
        window = base + base / 8 * (w & 7) as usize;
    }
    at += [0, 1, 2, 4][(f & 3) as usize];
    let long = match f >> 6 { 0 => usize::from(single), 1 => 2, 2 => 4, _ => 8 };
    let size = d.get(at..at + long)?.iter().rev().fold(0u64, |v, &b| v << 8 | b as u64) + if long == 2 { 256 } else { 0 };
    let size = usize::try_from(size).ok()?;
    at += long;
    if f & 3 != 0 || size > usize::MAX >> 8 {
        return None;
    }
    Some(Head { end: at, window: if single { size } else { window }, size: (long > 0).then_some(size), sealed: f & 4 != 0 })
}

#[derive(Clone)]
struct Spot {
    at: usize,
    state: State,
    out: usize,
    hash: Hash,
}

#[derive(PartialEq, Clone, Copy, Debug)]
enum End {
    Good(usize),
    Unsealed(usize),
    Sum(usize),
    Bad,
}

struct Pass<'a> {
    from: &'a Spot,
    strict: Option<usize>,
    keep: bool,
}

fn run(d: &[u8], h: &Head, pass: Pass, out: &mut Vec<u8>, spare: &mut Spare, mut each: impl FnMut(&Spot)) -> End {
    let mut s = pass.from.clone();
    out.truncate(s.out - s.hash.skip);
    loop {
        let Some(b) = d.get(s.at..s.at + 3) else { return End::Bad };
        let v = b[0] as usize | (b[1] as usize) << 8 | (b[2] as usize) << 16;
        let (last, sort, size) = (v & 1 == 1, v >> 1 & 3, v >> 3);
        let body = s.at + 3;
        let next = body + if sort == 1 { 1 } else { size };
        if size > MOST || next > d.len() {
            return End::Bad;
        }
        let before = out.len();
        let good = match sort {
            0 => { out.extend_from_slice(&d[body..next]); true }
            1 => { out.resize(before + size, d[body]); true }
            2 => s.state.block(&d[body..next], out, s.out, h.window, spare).is_some(),
            _ => false,
        };
        let made = out.len() - before;
        if !good || !(last || pass.strict.is_none_or(|w| made == w)) || h.size.is_some_and(|n| s.out + made > n) {
            out.truncate(before);
            return End::Bad;
        }
        s.hash.eat(out);
        s.at = next;
        s.out += made;
        if !pass.keep && out.len() > 2 * h.window + (4 << 20) {
            let cut = (out.len() - h.window) / 32 * 32 - 32;
            out.drain(..cut);
            s.hash.done -= cut;
            s.hash.skip += cut;
        }
        each(&s);
        if last {
            return close(d, h, &s, out);
        }
    }
}

fn close(d: &[u8], h: &Head, s: &Spot, out: &[u8]) -> End {
    if h.size.is_some_and(|n| n != s.out) {
        return End::Bad;
    }
    if !h.sealed {
        return End::Unsealed(s.at);
    }
    let Some(t) = d.get(s.at..s.at + 4) else { return End::Bad };
    if s.hash.end(out) as u32 == u32::from_le_bytes([t[0], t[1], t[2], t[3]]) { End::Good(s.at + 4) } else { End::Sum(s.at + 4) }
}

fn first(h: &Head) -> Spot {
    Spot { at: h.end, state: State::new(), out: 0, hash: Hash::new() }
}

fn whole(d: &[u8]) -> bool {
    head(d).is_some_and(|h| match run(d, &h, Pass { from: &first(&h), strict: None, keep: false }, &mut Vec::new(), &mut Spare::default(), |_| ()) {
        End::Good(end) => end == d.len() || follows(&d[end..]),
        End::Unsealed(end) => h.size.is_some() && (end == d.len() || follows(&d[end..])),
        _ => false,
    })
}

fn follows(d: &[u8]) -> bool {
    d.starts_with(&MAGIC) || d.len() >= 8 && d[0] & 0xf0 == 0x50 && d[1..4] == [0x2a, 0x4d, 0x18]
}

fn header(d: &[u8], at: usize) -> Option<(bool, usize, usize)> {
    let b = d.get(at..at + 3)?;
    let v = b[0] as usize | (b[1] as usize) << 8 | (b[2] as usize) << 16;
    Some((v & 1 == 1, v >> 1 & 3, v >> 3))
}

fn search(d: &[u8], h: &Head, spots: &[Spot], end: End, tail: Vec<u8>, usual: Option<usize>) -> Option<(usize, u8)> {
    let bad = end == End::Bad;
    let total = spots.last()?.out;
    let far = |s: &Spot| h.size.unwrap_or(total).max(total) - s.out;
    let fine = |e: End| match e {
        End::Good(_) => true,
        End::Unsealed(e) => h.size.is_some() && (e == d.len() || follows(&d[e..])),
        _ => false,
    };
    let mut trial = d.to_vec();
    let mut left = WORK;
    let first = if bad { spots.len() - 1 } else { 0 };
    let mut out = if bad { tail } else { Vec::new() };
    let mut spare = Spare::default();
    let mut hits = Vec::new();
    for k in first..spots.len() {
        let s = &spots[k];
        let Some((last, sort, size)) = header(d, s.at) else { break };
        let body = d.get(s.at + 3..(s.at + 3 + size).min(d.len())).unwrap_or(&[]);
        if far(s) > 64 << 20 || sort == 2 && body.windows(24).any(|w| w == [0; 24]) {
            return None;
        }
        for at in s.at..s.at + 3 {
            for bit in 0..8 {
                trial[at] ^= 1 << bit;
                let e = run(&trial, h, Pass { from: s, strict: usual, keep: true }, &mut out, &mut spare, |_| ());
                trial[at] ^= 1 << bit;
                if fine(e) {
                    hits.push((at, 1u8 << bit));
                }
            }
        }
        out.truncate(s.out - s.hash.skip);
        let next = s.at + 3 + if sort == 1 { 1 } else { size };
        let most = AtomicUsize::new(left);
        if size <= MOST && next <= d.len() && sort < 3 {
            let exact = match spots.get(k + 1) {
                Some(n) if !last || h.size.is_some() => Some(n.out - s.out),
                Some(_) => None,
                None if last => h.size.map(|n| n - s.out),
                None => usual,
            };
            let test = |out: &mut Vec<u8>, state: &State| {
                let mut now = Spot { at: next, state: state.clone(), out: s.hash.skip + out.len(), hash: s.hash };
                now.hash.eat(out);
                let e = if last { close(d, h, &now, out) } else { run(d, h, Pass { from: &now, strict: usual, keep: true }, out, &mut Spare::default(), |_| ()) };
                if fine(e) { 0 } else { out.len().max(1) }
            };
            if sort == 2 {
                let t = Try { body: &d[s.at + 3..next], state: &s.state, out: &out, before: s.out, window: h.window, exact };
                hits.extend(t.find(&most, test, h.sealed).into_iter().map(|(at, m)| (s.at + 3 + at, m)));
            } else {
                let list: Vec<usize> = (s.at + 3..next).collect();
                let cost = 8 * far(s).max(1);
                let list = &list[..list.len().min(left / cost + 1)];
                most.store(left.saturating_sub(list.len() * cost), Relaxed);
                let found = shared(list.len(), |range| {
                    let (mut out, mut found) = (out.clone(), Vec::new());
                    let len = out.len();
                    for &at in &list[range] {
                        for bit in 0..8 {
                            out.truncate(len);
                            let b = d[at] ^ 1 << bit;
                            if sort == 1 {
                                out.resize(len + size, b);
                            } else {
                                out.extend_from_slice(&d[s.at + 3..next]);
                                out[len + at - s.at - 3] = b;
                            }
                            if test(&mut out, &s.state) == 0 {
                                found.push((at, 1u8 << bit));
                            }
                        }
                    }
                    found
                });
                hits.extend(found);
            }
        }
        left = most.load(Relaxed);
        if left == 0 || h.sealed && !hits.is_empty() {
            break;
        }
        let Some(n) = spots.get(k + 1) else { break };
        match sort {
            0 => out.extend_from_slice(&d[s.at + 3..next]),
            1 => out.resize(out.len() + size, d[s.at + 3]),
            _ => s.state.clone().block(&d[s.at + 3..next], &mut out, s.out, h.window, &mut spare)?,
        }
        if n.hash.skip > s.hash.skip {
            out.drain(..n.hash.skip - s.hash.skip);
        }
    }
    match hits[..] {
        [one] if left > 0 || h.sealed => Some(one),
        _ => None,
    }
}

type Found = (Option<usize>, Option<(usize, u8)>, Option<(Head, Vec<Spot>, usize)>, Option<usize>);

fn frame(d: &[u8]) -> Found {
    let Some(h) = head(d) else { return (None, None, None, None) };
    let mut spots = vec![first(&h)];
    let mut out = Vec::new();
    let end = run(d, &h, Pass { from: &first(&h), strict: None, keep: false }, &mut out, &mut Spare::default(), |s| spots.push(s.clone()));
    match end {
        End::Good(e) | End::Unsealed(e) => return (Some(e), None, None, None),
        End::Sum(e) => {
            let now = spots.last().map_or(0, |s| s.hash.end(&out) as u32);
            let diff = now ^ u32::from_le_bytes([d[e - 4], d[e - 3], d[e - 2], d[e - 1]]);
            if diff.count_ones() == 1 {
                let bit = diff.trailing_zeros() as usize;
                return (None, Some((e - 4 + bit / 8, 1 << (bit % 8))), None, None);
            }
            spots.pop();
        }
        End::Bad => (),
    }
    let sizes: Vec<usize> = spots.windows(2).map(|w| w[1].out - w[0].out).collect();
    let usual = (sizes.len() > 2 && sizes[..sizes.len() - 1].iter().all(|&s| s == sizes[0])).then(|| sizes[0]);
    let hit = search(d, &h, &spots, end, out, usual);
    let whole = h.size.unwrap_or(0);
    (None, hit, Some((h, spots, whole)), if let End::Sum(e) = end { Some(e) } else { None })
}

fn cut(d: &[u8], h: &Head, spots: &[Spot]) -> Option<Vec<u8>> {
    let last = spots.len().checked_sub(2)?;
    let end = spots.last()?.at;
    let mut out = MAGIC.to_vec();
    let window = h.window.max(1 << 10);
    let log = (usize::BITS - (window - 1).leading_zeros()).max(10);
    out.extend_from_slice(&[0, ((log - 10) << 3) as u8]);
    let shift = out.len();
    out.extend_from_slice(d.get(h.end..end)?);
    out[shift + spots[last].at - h.end] |= 1;
    Some(out)
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    let mut out = d.to_vec();
    if !out.starts_with(&MAGIC) {
        out[..4].copy_from_slice(&MAGIC);
    }
    let (mut at, mut sealed) = (0, true);
    while at < out.len() {
        let rest = &out[at..];
        if rest.len() >= 8 && rest[0] & 0xf0 == 0x50 && rest[1..4] == [0x2a, 0x4d, 0x18] {
            at += 8 + u32::from_le_bytes([rest[4], rest[5], rest[6], rest[7]]) as usize;
            continue;
        }
        if at > 0 && !rest.starts_with(&MAGIC) {
            break;
        }
        let (end, hit, left, off) = frame(rest);
        let headless = head(rest).is_none();
        let short = left.as_ref().is_some_and(|l| header(rest, l.1[0].at).is_some_and(|b| l.1.len() == 1 && b.1 != 1 && l.1[0].at + 3 + b.2 > rest.len()));
        if let Some(e) = end {
            sealed &= head(rest).is_some_and(|h| h.sealed);
            at += e;
            continue;
        }
        let hit = hit.or_else(|| {
            let mut trial = rest.to_vec();
            (4..rest.len().min(18)).flat_map(|p| (0..8).map(move |b| (p, 1u8 << b))).find(|&(p, m)| {
                trial[p] ^= m;
                let good = whole(&trial);
                trial[p] ^= m;
                good
            })
        });
        if let Some((p, mask)) = hit {
            sealed &= head(rest).is_none_or(|h| h.sealed);
            out[at + p] ^= mask;
            if whole(&out[at..]) {
                continue;
            }
        }
        if let Some(e) = off {
            out[at + 4] &= !4;
            out.drain(at + e - 4..at + e);
            let detail = Detail { fixed: vec!["it opens again".into()], lost: vec![("a small part inside".into(), "its checksum says something in it is still wrong, but not where".into())], sort: "patched", ..Detail::default() };
            return Mended { output: Some(out), detail, ..Mended::plain("zst", Verdict::Rebuilt, "it can be unpacked again, but something inside is still wrong") };
        }
        let Some((h, spots, size)) = left.filter(|l| l.1.len() > 1) else {
            return broken("zst", if headless { "its start is damaged, or it needs a dictionary" } else { if short { "it stops inside its first piece, and a piece only opens when all of it is there" } else { "the first part of it is too damaged to unpack" } });
        };
        let Some(piece) = cut(&out[at..], &h, &spots) else { return broken("zst", "too much of it is damaged") };
        let kept = spots.last().map_or(0, |s| s.out);
        let mut whole = d[..at].to_vec();
        whole.extend_from_slice(&piece);
        let p = (size > 0).then(|| share(kept, size));
        let short = spots.last().is_some_and(|s| s.at + 3 + MOST > d.len() - at) && d.len() - at < 64 + spots.last().map_or(0, |s| s.at) + MOST;
        let amount = p.map_or_else(|| inside(kept), |p| format!("the first {} of what is inside", percent(p)));
        let detail = Detail { percent: p, fixed: vec![amount], lost: vec![("everything after that".into(), if short { "the file stops too early, or is damaged there" } else { "it is damaged there, and the rest needs that part" }.into())], sort: "partly", ..Detail::default() };
        return Mended { output: Some(whole), detail, ..Mended::plain("zst", Verdict::Rebuilt, "the good part of it can be unpacked again") };
    }
    if out == d {
        return Mended::plain("zst", Verdict::Healthy, if sealed { "its checksums are right" } else { "it unpacks without a mistake; it has no checksum, so a wrong bit inside cannot always be seen" });
    }
    Mended { output: Some(out), ..Mended::plain("zst", if sealed { Verdict::Proven } else { Verdict::Likely }, if sealed { "its checksums are right again" } else { "it unpacks again" }) }
}
