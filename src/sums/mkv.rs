use super::crc::{flip, Crc};
use super::{le32, Budget};
use crate::png::crc32;
use std::ops::Range;

const EBML: u32 = 0x1a45dfa3;
const SEGMENT: u32 = 0x18538067;
const SEEK: u32 = 0x114d9b74;
const INFO: u32 = 0x1549a966;
const TRACKS: u32 = 0x1654ae6b;
const CLUSTER: u32 = 0x1f43b675;
const CUES: u32 = 0x1c53bb6b;
const KEPT: [u32; 5] = [INFO, TRACKS, 0x1254c367, 0x1043a770, 0x1941a469];
const VOID: u32 = 0xec;
const CHECK: u32 = 0xbf;
const INSIDE: [u32; 10] = [0xe7, 0xa3, 0xa0, 0xa7, 0xab, CHECK, VOID, 0x5854, 0xaf, 0xa1];

#[derive(Clone)]
struct Part {
    id: u32,
    at: usize,
    body: Range<usize>,
    open: bool,
}

fn vint(d: &[u8], at: usize, most: u32) -> Option<(u64, usize)> {
    let first = *d.get(at)?;
    let n = first.leading_zeros() + 1;
    if n > most {
        return None;
    }
    let mut v = first as u64;
    for &b in d.get(at + 1..at + n as usize)? {
        v = v << 8 | b as u64;
    }
    Some((v, n as usize))
}

fn part(d: &[u8], at: usize, end: usize) -> Option<Part> {
    let (id, a) = vint(d, at, 4)?;
    let (raw, b) = vint(d, at + a, 8)?;
    let mask = (1u64 << (7 * b)) - 1;
    let from = at + a + b;
    let open = raw & mask == mask;
    let to = if open { end } else { from.checked_add(usize::try_from(raw & mask).ok()?)? };
    (to <= end).then_some(Part { id: id as u32, at, body: from..to, open })
}

fn known(id: u32) -> bool {
    matches!(id, SEEK | CLUSTER | CUES | VOID | CHECK) || KEPT.contains(&id)
}

fn blocks(d: &[u8], c: &Part, tracks: &[u64]) -> (Vec<Part>, usize) {
    let mut out = Vec::new();
    let mut p = c.body.start;
    while p < c.body.end {
        let Some(e) = part(d, p, c.body.end).filter(|e| INSIDE.contains(&e.id) && !e.open) else { break };
        let block = match e.id {
            0xa3 => Some(e.body.clone()),
            0xa0 => part(d, e.body.start, e.body.end).filter(|b| b.id == 0xa1).map(|b| b.body),
            _ => None,
        };
        if matches!(e.id, 0xa3 | 0xa0) && !block.is_some_and(|b| vint(d, b.start, 8).is_some_and(|(v, n)| tracks.is_empty() || tracks.contains(&(v & ((1 << (7 * n)) - 1))))) {
            break;
        }
        p = e.body.end;
        out.push(e);
    }
    (out, p)
}

fn number(d: &[u8], p: &Part) -> u64 {
    d[p.body.clone()].iter().fold(0, |v, &b| v << 8 | b as u64)
}

fn key(d: &[u8], e: &Part, track: u64) -> Option<i64> {
    let (block, whole) = match e.id {
        0xa3 => (e.body.clone(), None),
        0xa0 => {
            let mut p = e.body.start;
            let (mut block, mut whole) = (None, true);
            while let Some(f) = part(d, p, e.body.end) {
                match f.id {
                    0xa1 => block = Some(f.body.clone()),
                    0xfb => whole = false,
                    _ => {}
                }
                p = f.body.end;
            }
            (block?, Some(whole))
        }
        _ => return None,
    };
    let (raw, n) = vint(d, block.start, 8)?;
    let head = d[block].get(n..n + 3)?;
    (raw & ((1 << (7 * n)) - 1) == track && whole.unwrap_or(head[2] & 0x80 != 0)).then(|| i16::from_be_bytes([head[0], head[1]]) as i64)
}

fn numbers(d: &[u8], tracks: &Part) -> Vec<(u64, bool)> {
    let mut out = Vec::new();
    let mut p = tracks.body.start;
    while let Some(e) = part(d, p, tracks.body.end) {
        let mut q = e.body.start;
        let (mut track, mut film) = (None, false);
        while e.id == 0xae {
            let Some(f) = part(d, q, e.body.end) else { break };
            match f.id {
                0xd7 => track = Some(number(d, &f)),
                0x83 => film = number(d, &f) == 1,
                _ => {}
            }
            q = f.body.end;
        }
        out.extend(track.map(|t| (t, film)));
        p = e.body.end;
    }
    out
}

fn sum_of(d: &[u8], p: &Part) -> Option<bool> {
    let b = p.body.clone();
    (b.len() > 6 && d[b.start] == 0xbf && d[b.start + 1] == 0x84).then(|| crc32(&d[b.start + 6..b.end]) as usize == le32(d, b.start + 2) as usize)
}

struct Walk {
    head: Option<Part>,
    segment: Option<Part>,
    parts: Vec<Part>,
    skipped: usize,
    stop: bool,
}

fn fits(d: &[u8], e: &Part) -> bool {
    let mut p = e.body.start;
    while p < e.body.end {
        let Some(inner) = part(d, p, e.body.end).filter(|i| !i.open) else { return false };
        p = inner.body.end;
    }
    p > e.body.start
}

fn next_part(d: &[u8], from: usize, end: usize) -> Option<usize> {
    let marks = [CLUSTER, CUES, TRACKS, INFO, KEPT[2]].map(u32::to_be_bytes);
    (from..end.saturating_sub(4)).find(|&p| {
        marks.iter().any(|m| d[p..].starts_with(m))
            && part(d, p, end).is_some_and(|e| if e.id == CLUSTER { matches!(d.get(e.body.start), Some(0xe7 | 0xbf | 0xa7 | 0xab | 0xec)) } else { !e.open && fits(d, &e) })
    })
}

fn walk(d: &[u8]) -> Walk {
    let mut w = Walk { head: None, segment: None, parts: Vec::new(), skipped: 0, stop: false };
    let mut p = 0;
    if let Some(e) = part(d, 0, d.len()).filter(|e| e.id == EBML && e.body.len() < 4096) {
        p = e.body.end;
        w.head = Some(e);
    }
    let segment = d.get(p..).and_then(|r| r.first_chunk::<4>()).filter(|h| **h == SEGMENT.to_be_bytes()).and_then(|_| vint(d, p + 4, 8));
    let mut end = d.len();
    if let Some((raw, n)) = segment {
        let mask = (1u64 << (7 * n)) - 1;
        let from = p + 4 + n;
        let open = raw & mask == mask;
        let to = if open { d.len() } else { from.saturating_add(usize::try_from(raw & mask).unwrap_or(usize::MAX)) };
        w.stop = to > d.len();
        end = to.min(d.len());
        w.segment = Some(Part { id: SEGMENT, at: p, body: from..end, open });
        p = from;
    }
    while p < end {
        match part(d, p, end).filter(|e| known(e.id)) {
            Some(mut e) => {
                if e.open && e.id == CLUSTER {
                    let (_, stop) = blocks(d, &e, &[]);
                    e.body.end = stop;
                }
                p = e.body.end;
                w.parts.push(e);
            }
            None => {
                let cut = part(d, p, usize::MAX >> 1).filter(|e| e.id == CLUSTER && e.body.end > end);
                let next = next_part(d, p + 1, end);
                if let Some(mut e) = cut {
                    e.body.end = next.unwrap_or(end);
                    p = e.body.end;
                    w.stop |= next.is_none();
                    w.skipped += 1;
                    w.parts.push(Part { open: true, ..e });
                    continue;
                }
                let Some(q) = next else {
                    w.skipped += end - p;
                    break;
                };
                w.skipped += q - p;
                p = q;
            }
        }
    }
    w
}

fn element(id: u32, body: &[u8]) -> Vec<u8> {
    let mut out: Vec<u8> = id.to_be_bytes().into_iter().skip_while(|&b| b == 0).collect();
    out.extend(((body.len() as u64) | 1 << 56).to_be_bytes());
    out.extend_from_slice(body);
    out
}

pub(crate) enum Found {
    Healthy(bool),
    Exact(Vec<u8>, bool),
    Rebuilt { out: Vec<u8>, kept: usize, lost: usize, share: f64, cut: bool },
    Broken(&'static str),
}

pub(crate) fn looks(d: &[u8]) -> bool {
    d.starts_with(&EBML.to_be_bytes()) || d.len() > 64 && super::close(d, &EBML.to_be_bytes()) && d[..64].windows(4).any(|w| w == SEGMENT.to_be_bytes() || w == b"webm" || w == b"matr")
}

pub(crate) fn inside(d: &[u8]) -> bool {
    d.windows(4).any(|w| w == CLUSTER.to_be_bytes()) && d.windows(4).any(|w| w == TRACKS.to_be_bytes())
}

fn blank(d: &[u8], w: &Walk) -> bool {
    w.parts.iter().filter(|p| p.id == CLUSTER).any(|p| d[p.body.clone()].windows(512).step_by(128).any(|x| x.iter().all(|&b| b == 0)))
}

fn sound(w: &Walk) -> bool {
    w.head.is_some() && w.segment.is_some() && w.skipped == 0 && !w.stop && w.parts.iter().any(|p| p.id == TRACKS)
}

pub(crate) fn mend(src: &[u8]) -> Found {
    let mut d = src.to_vec();
    if !d.starts_with(&EBML.to_be_bytes()) && super::close(&d, &EBML.to_be_bytes()) {
        d[..4].copy_from_slice(&EBML.to_be_bytes());
    }
    let mut budget = Budget::world();
    let mut w = walk(&d);
    if !sound(&w) {
        let spots: Vec<usize> = {
            let mut all = Vec::new();
            let mut at = w.head.as_ref().map_or(0, |h| h.body.end);
            for p in w.parts.iter().chain(w.segment.iter()) {
                all.extend(p.at..p.body.start);
                at = at.max(p.body.end);
            }
            let good = w.parts.iter().take_while(|p| !p.open || p.id != CLUSTER).last().map_or(at, |p| p.body.end);
            all.extend(good..(good + 12).min(d.len()));
            all.extend(0..w.head.as_ref().map_or(48, |h| h.body.start + 1).min(d.len()));
            all.sort_unstable();
            all.dedup();
            all
        };
        let mut fits = Vec::new();
        for i in spots.into_iter().take(4096) {
            for bit in 0..8 {
                d[i] ^= 1 << bit;
                let v = walk(&d);
                if sound(&v) && v.parts.iter().all(|p| sum_of(&d, p) != Some(false)) {
                    fits.push((i, 1u8 << bit));
                }
                d[i] ^= 1 << bit;
            }
        }
        if let [(i, mask)] = fits[..] {
            d[i] ^= mask;
            let v = walk(&d);
            let checked = v.parts.iter().any(|p| p.id == CLUSTER && sum_of(&d, p) == Some(true));
            return Found::Exact(d, checked);
        }
    }
    let mut sure = true;
    let mut bad = Vec::new();
    for (k, p) in w.parts.iter().enumerate() {
        if sum_of(&d, p) != Some(false) {
            continue;
        }
        let range = p.body.start + 6..p.body.end;
        let delta = crc32(&d[range.clone()]) ^ le32(&d, p.body.start + 2) as u32;
        budget.doubt = false;
        let edits = if p.open { None } else { Crc::Zip.solve(range, Some(p.body.start + 2), delta, &mut budget) };
        let near = |e: &Vec<(usize, u8)>| e.len() == 1;
        match edits.map(|e| e.into_iter().filter(near).collect::<Vec<_>>()) {
            Some(e) if e.len() == 1 => {
                flip(&mut d, &e[0]);
                sure &= !budget.doubt;
            }
            _ => bad.push(k),
        }
    }
    if sound(&w) && bad.is_empty() {
        if d == src && blank(&d, &w) && !w.parts.iter().any(|p| p.id == CLUSTER && sum_of(&d, p) == Some(true)) {
            return Found::Broken("a piece in the middle is blank, and nothing in the file says what was there");
        }
        if d == src {
            return Found::Healthy(w.parts.iter().any(|p| p.id == CLUSTER && sum_of(&d, p).is_some()));
        }
        return Found::Exact(d, sure);
    }
    let again = walk(&d);
    w = again;
    let Some(tracks) = w.parts.iter().find(|p| p.id == TRACKS && sum_of(&d, p) != Some(false)).cloned() else {
        return Found::Broken("the part that describes the video is lost");
    };
    let listed = numbers(&d, &tracks);
    let ids: Vec<u64> = listed.iter().map(|t| t.0).collect();
    let (track, film) = listed.iter().find(|t| t.1).or(listed.first()).copied().unwrap_or((1, false));
    let (mut kept, mut lost, mut bytes) = (0, 0, 0);
    let mut clusters = Vec::new();
    for c in w.parts.iter().filter(|p| p.id == CLUSTER) {
        let (list, stop) = blocks(&d, c, &ids);
        let whole = stop == c.body.end && sum_of(&d, c) != Some(false);
        let time = list.iter().find(|e| e.id == 0xe7);
        let pictures = list.iter().filter(|e| matches!(e.id, 0xa3 | 0xa0)).count();
        let Some(time) = time.filter(|_| pictures > 0) else {
            lost += 1;
            continue;
        };
        let at = number(&d, time);
        let mut keys: Vec<u64> = list.iter().filter_map(|e| key(&d, e, track)).filter_map(|k| at.checked_add_signed(k)).collect();
        if !film {
            keys.truncate(1);
        }
        let mut body = Vec::new();
        for e in list.iter().filter(|e| !matches!(e.id, CHECK | VOID | 0xa7 | 0xab)) {
            body.extend_from_slice(&d[e.at..e.body.end]);
        }
        bytes += body.len();
        if whole {
            kept += 1;
        } else {
            lost += 1;
        }
        clusters.push((keys, element(CLUSTER, &body)));
    }
    if clusters.is_empty() {
        return Found::Broken("no picture or sound could be found in it");
    }
    let mut front = Vec::new();
    for id in KEPT {
        if let Some(p) = w.parts.iter().find(|p| p.id == id && sum_of(&d, p) != Some(false) && !p.open) {
            front.extend_from_slice(&d[p.at..p.body.end]);
        }
    }
    let cues = |base: usize| {
        let mut at = base;
        let mut body = Vec::new();
        for (keys, c) in &clusters {
            for time in keys {
                let mut spot = element(0xf7, &track.to_be_bytes());
                spot.extend(element(0xf1, &(at as u64).to_be_bytes()));
                let mut point = element(0xb3, &time.to_be_bytes());
                point.extend(element(0xb7, &spot));
                body.extend(element(0xbb, &point));
            }
            at += c.len();
        }
        if body.is_empty() { body } else { element(CUES, &body) }
    };
    let size = cues(0).len();
    let mut body = front;
    let base = body.len() + size;
    body.extend(cues(base));
    clusters.iter().for_each(|(_, c)| body.extend_from_slice(c));
    let mut out = match &w.head {
        Some(h) => d[h.at..h.body.end].to_vec(),
        None => {
            let kind: &[u8] = if d.windows(4).take(64).any(|x| x == b"webm") { b"webm" } else { b"matroska" };
            let mut e = element(0x4286, &[1]);
            for (id, v) in [(0x42f7, &[1u8][..]), (0x42f2, &[4]), (0x42f3, &[8]), (0x4282, kind), (0x4287, &[4]), (0x4285, &[2])] {
                e.extend(element(id, v));
            }
            element(EBML, &e)
        }
    };
    out.extend(element(SEGMENT, &body));
    Found::Rebuilt { out, kept, lost, share: (bytes as f64 / d.len().max(1) as f64).min(1.), cut: w.stop }
}
