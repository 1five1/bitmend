mod json;
mod xml;

use crate::detail::Detail;
use crate::fit::{broken, near, saved};
use crate::mend::{Mended, Verdict};

const AHEAD: usize = 3000;
const BEHIND: usize = 300;
const HOLE: [u8; 8] = [0; 8];

pub trait Reader: Clone {
    fn new() -> Self;
    fn at(&self) -> usize;
    fn step(&mut self, d: &[u8]) -> Result<bool, usize>;
    fn pair(&self, _d: &[u8], _at: usize) -> Vec<(usize, u8)> {
        Vec::new()
    }
    fn salvage(d: &[u8]) -> (Vec<u8>, usize);
}

fn start(d: &[u8]) -> usize {
    let skip = if d.starts_with(&[0xef, 0xbb, 0xbf]) { 3 } else { 0 };
    skip + d[skip..].iter().take(200).take_while(|b| b.is_ascii_whitespace()).count()
}

fn is_xml(d: &[u8]) -> bool {
    let at = start(d);
    let names: [&[u8]; 3] = [b"<?xml ", b"<svg ", b"<!DOCTYPE svg"];
    names.iter().any(|n| near(d, at, n))
}

fn is_json(d: &[u8]) -> bool {
    let at = start(d);
    let next = d.get(at + 1..).and_then(|r| r.iter().find(|b| !b.is_ascii_whitespace()));
    match (d.get(at), next) {
        (Some(b'{'), Some(b)) => (b ^ b'"').count_ones() < 2 || *b == b'}',
        (Some(b'['), Some(b)) => matches!(b, b'{' | b'[' | b']' | b'"' | b'-' | b'0'..=b'9'),
        _ => false,
    }
}

pub(crate) fn looks(d: &[u8]) -> bool {
    d.len() > 20 && (is_xml(d) || is_json(d))
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    if is_xml(d) {
        let svg = d.windows(5).take(4000).any(|w| w == b"<svg ");
        run::<xml::Xml>(d, if svg { "svg" } else { "xml" })
    } else {
        run::<json::Json>(d, "json")
    }
}

fn ahead<R: Reader>(d: &[u8], mut r: R, stop: usize) -> Result<(), usize> {
    while r.at() < stop {
        if !r.step(d)? {
            break;
        }
    }
    Ok(())
}

fn likeness(d: &[u8], at: usize, b: u8) -> usize {
    let get = |k: isize| at.checked_add_signed(k).and_then(|p| d.get(p)).copied();
    let sets = [[get(-2), get(-1), Some(b)], [get(-1), Some(b), get(1)], [Some(b), get(1), get(2)]];
    sets.iter().filter_map(|s| Some([s[0]?, s[1]?, s[2]?])).map(|s| d.windows(3).filter(|w| *w == s).count()).sum()
}

fn run<R: Reader>(d: &[u8], kind: &'static str) -> Mended {
    let mut now = d.to_vec();
    let mut r = R::new();
    let mut mark = r.clone();
    let (mut fixes, mut guess) = (0, false);
    let failed = loop {
        if r.at() >= mark.at() + BEHIND {
            mark = r.clone();
        }
        let before = r.clone();
        match r.step(&now) {
            Ok(true) => continue,
            Ok(false) => break None,
            Err(p) => {
                r = before;
                if fixes > 24 || now[p.saturating_sub(40)..(p + 40).min(now.len())].windows(8).any(|w| w == HOLE) {
                    break Some(p);
                }
                let mut list = r.pair(&now, p);
                if list.is_empty() {
                    let from = if r.at() + 4 * BEHIND < p { p - BEHIND } else { mark.at().max(p.saturating_sub(4 * BEHIND)) };
                    for at in (from..(p + 2).min(now.len())).rev() {
                        for bit in 0..8 {
                            now[at] ^= 1 << bit;
                            if ahead(&now, mark.clone(), (p + AHEAD).min(now.len() + 1)).is_ok() {
                                list.push((at, now[at]));
                            }
                            now[at] ^= 1 << bit;
                        }
                    }
                }
                let mut ranked: Vec<(usize, usize, u8)> = list.iter().map(|&(at, b)| (likeness(&now, at, b), at, b)).collect();
                ranked.sort_by_key(|x| std::cmp::Reverse(x.0));
                let Some(&(score, at, b)) = ranked.first() else { break Some(p) };
                if ranked.len() > 1 {
                    if ranked[1].0 * 3 >= score * 2 && ranked.len() > 8 {
                        break Some(p);
                    }
                    guess |= ranked[1].0 * 3 >= score;
                }
                now[at] = b;
                fixes += 1;
                r = R::new();
                if at >= mark.at() {
                    r = mark.clone();
                } else {
                    mark = R::new();
                }
            }
        }
    };
    if failed.is_none() {
        if fixes == 0 {
            return Mended::plain(kind, Verdict::Healthy, "every bracket, quote and tag matches; a wrong letter inside a word cannot always be seen");
        }
        let verdict = if guess { Verdict::Unsure } else { Verdict::Likely };
        let note = if fixes == 1 { "one flipped bit was put back, and it opens again; a wrong letter or number inside cannot always be seen" } else { "the flipped bits were put back, and it opens again; a wrong letter or number inside cannot always be seen" };
        return Mended { output: Some(now), ..Mended::plain(kind, verdict, note) };
    }
    let (out, kept) = R::salvage(&now);
    if kept < 20 || ahead(&out, R::new(), out.len() + 1).is_err() {
        return broken(kind, "its brackets and quotes no longer match, and no single place explains it");
    }
    let cut = failed.is_some_and(|p| p + 1 >= now.len());
    let why = if cut { "the file stops too early" } else { "it is damaged there" };
    let detail = Detail { fixed: vec!["everything that could still be read".into()], lost: vec![(if cut { "everything after that" } else { "the damaged spot" }.into(), why.into())], sort: "partly", ..Detail::default() };
    saved(kind, out, "it opens again with what was left", detail)
}

pub fn letter(d: &[u8], at: usize) -> Option<usize> {
    let b = *d.get(at)?;
    let n = match b {
        9 | 10 | 13 | 32..=126 => return Some(1),
        0xc2..=0xdf => 2,
        0xe0..=0xef => 3,
        0xf0..=0xf4 => 4,
        _ => return None,
    };
    std::str::from_utf8(d.get(at..at + n)?).ok().map(|_| n)
}
