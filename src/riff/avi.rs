use super::{broken, flipped, healthy, near, only, saved, share};
use crate::detail::{percent, Detail};
use crate::mend::Mended;
use std::collections::HashMap;

const KEY: u32 = 16;
const OPEN: usize = u32::MAX as usize;

fn number(d: &[u8], at: usize) -> usize {
    d.get(at..at + 4).map_or(0, |b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize)
}

fn write(d: &mut [u8], at: usize, v: usize) {
    d[at..at + 4].copy_from_slice(&(v as u32).to_le_bytes())
}

fn is(d: &[u8], at: usize, id: &[u8; 4]) -> bool {
    d.get(at..at + 4) == Some(id)
}

pub(crate) fn looks(d: &[u8]) -> bool {
    d.len() > 200 && near(d, 0, b"RIFF") && near(d, 8, b"AVI ")
}

struct Stream {
    video: bool,
    codec: [u8; 4],
    grain: usize,
    head: usize,
}

struct Head {
    streams: Vec<Stream>,
    main: usize,
    movi: usize,
    extra: Vec<usize>,
}

fn head(d: &[u8]) -> Option<Head> {
    if !is(d, 0, b"RIFF") || !is(d, 8, b"AVI ") || !is(d, 12, b"LIST") || !is(d, 20, b"hdrl") || !is(d, 24, b"avih") {
        return None;
    }
    let (size, long) = (number(d, 16), number(d, 28));
    let end = 20 + size;
    if !(40..=256).contains(&long) || end > d.len() || size > 1 << 20 {
        return None;
    }
    let mut at = 32 + long;
    let (mut streams, mut extra) = (Vec::new(), Vec::new());
    while at + 8 <= end {
        let n = number(d, at + 4);
        if !is(d, at, b"LIST") {
            if !d[at..at + 4].iter().all(|b| (32..127).contains(b)) {
                return None;
            }
            at += 8 + n + n % 2;
            continue;
        }
        if at + 8 + n > end {
            return None;
        }
        if is(d, at + 8, b"strl") {
            if !is(d, at + 12, b"strh") {
                return None;
            }
            let (h, long) = (at + 20, number(d, at + 16));
            let sort = d.get(h..h + 4)?;
            if !matches!(sort, b"vids" | b"auds" | b"txts" | b"mids") || !(48..=256).contains(&long) {
                return None;
            }
            let f = h + long + long % 2;
            if !is(d, f, b"strf") || f + 8 + number(d, f + 4) > at + 8 + n {
                return None;
            }
            streams.push(Stream { video: sort == b"vids", codec: d.get(f + 24..f + 28).filter(|_| sort == b"vids").and_then(|c| c.try_into().ok()).unwrap_or_default(), grain: number(d, h + 44), head: h });
            let mut inner = f;
            while inner + 8 <= at + 8 + n {
                if is(d, inner, b"indx") {
                    extra.push(inner);
                }
                let m = number(d, inner + 4);
                inner += 8 + m + m % 2;
            }
            if inner.abs_diff(at + 8 + n) > 1 {
                return None;
            }
        }
        at += 8 + n + n % 2;
    }
    if streams.is_empty() || at.abs_diff(end) > 1 || !matches!(number(d, 32 + 24), n if n == streams.len()) {
        return None;
    }
    let mut at = end + end % 2;
    for _ in 0..64 {
        if is(d, at, b"LIST") && is(d, at + 8, b"movi") {
            return Some(Head { streams, main: 32, movi: at, extra });
        }
        if !d.get(at..at + 4)?.iter().all(|b| (32..127).contains(b)) {
            return None;
        }
        let n = number(d, at + 4);
        at = at.checked_add(8 + n + n % 2)?;
    }
    None
}

#[derive(Clone, Copy)]
struct Piece {
    at: usize,
    id: [u8; 4],
    size: usize,
}

fn stream(id: &[u8], n: usize) -> Option<usize> {
    let digit = |b: u8| b.is_ascii_digit().then(|| (b - b'0') as usize);
    let k = digit(id[0])? * 10 + digit(id[1])?;
    (k < n && matches!(&id[2..], b"dc" | b"db" | b"wb" | b"pc" | b"tx" | b"sb" | b"iv")).then_some(k)
}

fn known(id: &[u8], n: usize) -> bool {
    stream(id, n).is_some() || matches!(id, b"JUNK" | b"LIST") || id.starts_with(b"ix") && stream(&[id[2], id[3], b'd', b'c'], n).is_some()
}

fn step(d: &[u8], at: usize, end: usize, n: usize) -> Option<usize> {
    let id = d.get(at..at + 4)?;
    if !known(id, n) {
        return None;
    }
    if id == b"LIST" {
        return is(d, at + 8, b"rec ").then_some(at + 12);
    }
    let size = number(d, at + 4);
    let next = at.checked_add(8 + size + size % 2)?;
    (next <= end + 1).then_some(next.min(end))
}

struct Walk {
    pieces: Vec<Piece>,
    stuck: Option<(usize, usize)>,
}

fn walk(d: &[u8], from: usize, end: usize, n: usize) -> Walk {
    let (mut at, mut last, mut pieces) = (from, from, Vec::new());
    while at + 8 <= end {
        let Some(next) = step(d, at, end, n) else { return Walk { pieces, stuck: Some((last, at)) } };
        if stream(&d[at..at + 4], n).is_some() {
            pieces.push(Piece { at, id: d[at..at + 4].try_into().unwrap_or_default(), size: number(d, at + 4) });
        }
        last = at;
        at = next;
    }
    Walk { pieces, stuck: (at != end).then_some((last, at)) }
}

struct List {
    at: usize,
    base: usize,
    rows: Vec<(Piece, u32)>,
}

fn list(d: &[u8], at: usize, movi: usize, n: usize) -> Option<List> {
    if !is(d, at, b"idx1") {
        return None;
    }
    let size = number(d, at + 4).min(d.len().saturating_sub(at + 8));
    let raw = d.get(at + 8..at + 8 + size / 16 * 16)?;
    let row = |r: &[u8]| (Piece { id: r[..4].try_into().unwrap_or_default(), at: number(r, 8), size: number(r, 12) }, number(r, 4) as u32);
    let first = raw.chunks_exact(16).map(row).find(|r| stream(&r.0.id, n).is_some())?.0;
    let base = [movi + 8, 0].into_iter().find(|b| d.get(b + first.at..b + first.at + 4).is_some_and(|id| id == first.id)).unwrap_or(if first.at < movi { movi + 8 } else { 0 });
    let rows = raw.chunks_exact(16).map(row).map(|(p, f)| (Piece { at: p.at + base, ..p }, f)).collect();
    Some(List { at, base, rows })
}

fn end_of(d: &[u8], h: &Head) -> usize {
    (h.movi + 8 + number(d, h.movi + 4)).min(d.len())
}

fn agrees(l: &List, pieces: &[Piece], n: usize) -> bool {
    let rows: Vec<&Piece> = l.rows.iter().map(|r| &r.0).filter(|p| stream(&p.id, n).is_some()).collect();
    let same = |a: &Piece, b: &Piece| a.at == b.at && a.size == b.size && a.id[..2] == b.id[..2];
    rows.len() == pieces.len() && rows.iter().zip(pieces).all(|(a, b)| same(a, b)) && rows.len() + 64 >= l.rows.len()
}

fn exact(d: &[u8]) -> bool {
    let Some(h) = head(d) else { return false };
    let (n, end) = (h.streams.len(), h.movi + 8 + number(d, h.movi + 4));
    if end > d.len() || number(d, 4) + 8 > d.len() || end > number(d, 4) + 8 {
        return false;
    }
    let w = walk(d, h.movi + 12, end, n);
    let after = end + end % 2;
    if w.stuck.is_some() || w.pieces.is_empty() {
        return false;
    }
    match list(d, after, h.movi, n) {
        Some(l) => agrees(&l, &w.pieces, n) && after + 8 + number(d, after + 4) <= number(d, 4) + 8 + 1,
        None => !d.get(after..after + 4).is_some_and(|id| near(id, 0, b"idx1")) && (after + 8 > d.len() || d[after..after + 4].iter().all(|b| (32..127).contains(b))),
    }
}

fn plays(d: &[u8]) -> bool {
    let Some(h) = head(d) else { return false };
    let open = number(d, 4) == OPEN && number(d, h.movi + 4) == OPEN;
    let end = if open { d.len() } else { h.movi + 8 + number(d, h.movi + 4) };
    end <= d.len() && (open || number(d, 4) <= d.len()) && {
        let w = walk(d, h.movi + 12, end, h.streams.len());
        w.stuck.is_none() && !w.pieces.is_empty() && list(d, end + end % 2, h.movi, h.streams.len()).is_none_or(|l| {
            let at: HashMap<usize, usize> = w.pieces.iter().map(|p| (p.at, p.size)).collect();
            l.rows.iter().all(|(p, _)| stream(&p.id, h.streams.len()).is_none() || at.get(&p.at) == Some(&p.size))
        })
    }
}

fn places(d: &[u8]) -> Vec<usize> {
    let Some(h) = head(d) else {
        let end = d.windows(4).take(1 << 17).position(|w| w == b"movi").map_or(8192, |p| p + 4);
        return (0..end.min(d.len())).collect();
    };
    let n = h.streams.len();
    let end = end_of(d, &h);
    let mut found: Vec<usize> = (0..12).chain(h.movi..h.movi + 12).collect();
    let mut note = |w: &Walk| {
        if let Some((a, b)) = w.stuck {
            found.extend((a..a + 8).chain(b..b + 12));
        }
        found.extend(w.pieces.iter().rev().take(2).flat_map(|p| p.at..p.at + 8));
    };
    note(&walk(d, h.movi + 12, end, n));
    note(&walk(d, h.movi + 12, d.len(), n));
    let after = end + end % 2;
    found.extend(after..after + 8);
    if let Some(l) = list(d, after, h.movi, n) {
        let w = walk(d, h.movi + 12, end, n);
        let rows = l.rows.iter().enumerate().filter(|(_, r)| stream(&r.0.id, n).is_some() || r.0.size < 1 << 24);
        for ((k, (row, _)), p) in rows.zip(&w.pieces) {
            if row.at != p.at || row.size != p.size || row.id != p.id {
                found.extend((l.at + 8 + 16 * k..l.at + 24 + 16 * k).chain(p.at..p.at + 8));
                break;
            }
        }
    }
    found.sort_unstable();
    found.dedup();
    found
}

fn start_picture(s: &Stream, data: &[u8]) -> Option<bool> {
    let code = |k: u8| data.windows(5).take(4096).find(|w| w[..3] == [0, 0, 1] && w[3] == k).map(|w| w[4]);
    match &s.codec.map(|b| b.to_ascii_uppercase()) {
        b"MJPG" | b"DIB " | [0, 0, 0, 0] | b"DVSD" | b"HFYU" | b"FFV1" => Some(true),
        b"XVID" | b"DIVX" | b"DX50" | b"FMP4" | b"MP4V" => code(0xb6).map(|b| b >> 6 == 0),
        b"H264" | b"AVC1" | b"X264" => Some(data.windows(4).take(4096).any(|w| w[..3] == [0, 0, 1] && w[3] & 31 == 5)),
        _ => None,
    }
}

fn collect(d: &[u8], h: &Head) -> (Vec<(Piece, Option<u32>)>, usize) {
    let n = h.streams.len();
    let from = h.movi + 12;
    let tail = d.windows(4).rposition(|w| w == b"idx1").filter(|&p| p > from && p + 8 <= d.len());
    let end = tail.unwrap_or(d.len());
    let rows: Vec<(Piece, u32)> = tail.and_then(|t| list(d, t, h.movi, n)).map_or(Vec::new(), |l| l.rows.into_iter().filter(|r| stream(&r.0.id, n).is_some() && r.0.at >= from && r.0.at + 8 + r.0.size <= end + 1).collect());
    let flags: HashMap<usize, u32> = rows.iter().map(|r| (r.0.at, r.1)).collect();
    let there: Vec<bool> = rows.iter().map(|(p, _)| d[p.at..p.at + 4] == p.id && number(d, p.at + 4) == p.size).collect();
    let mut trusted = there.clone();
    let mut k = 0;
    while k < rows.len() {
        let stop = (k..rows.len()).find(|&j| there[j]).unwrap_or(rows.len());
        let after = rows.last().map_or(0, |(p, _)| p.at + 8 + p.size + p.size % 2);
        if stop > k && (stop < rows.len() || after.abs_diff(end) <= 1) {
            trusted[k..stop].fill(true);
        }
        k = stop + 1;
    }
    let listed: HashMap<usize, Piece> = rows.iter().zip(&trusted).filter(|t| *t.1).map(|((p, _), _)| (p.at, *p)).collect();
    let (mut at, mut kept, mut lost) = (from, Vec::new(), 0);
    let blank = |p: &Piece| p.size >= 64 && d.get(p.at + 8..p.at + 8 + p.size).is_some_and(|b| b.iter().all(|&x| x == 0));
    let good = |at: usize| step(d, at, end, n).filter(|&next| next + 8 > end || step(d, next, end, n).is_some() || listed.contains_key(&next));
    while at + 8 <= end {
        if let Some(p) = listed.get(&at) {
            let silent = blank(p) && h.streams[stream(&p.id, n).unwrap_or(0)].video;
            if silent {
                lost += p.size;
                kept.push((Piece { size: 0, ..*p }, Some(0)));
            } else {
                kept.push((*p, flags.get(&at).copied()));
            }
            at += 8 + p.size + p.size % 2;
            continue;
        }
        if let Some(next) = good(at) {
            if stream(&d[at..at + 4], n).is_some() {
                kept.push((Piece { at, id: d[at..at + 4].try_into().unwrap_or_default(), size: number(d, at + 4) }, flags.get(&at).copied()));
            }
            at = next.max(at + 1);
            continue;
        }
        let next = (at + 1..end.saturating_sub(7)).find(|&p| listed.contains_key(&p) || good(p).is_some() && number(d, p + 4) > 0).unwrap_or(end);
        lost += next - at;
        at = next;
    }
    (kept, lost)
}

fn rebuild(d: &[u8], h: &Head) -> Option<(Vec<u8>, usize, usize, usize)> {
    let (kept, lost) = collect(d, h);
    let n = h.streams.len();
    if kept.iter().filter(|p| p.0.size > 0).count() < 2 {
        return None;
    }
    let mut out = d[..h.movi + 12].to_vec();
    for &e in &h.extra {
        out[e..e + 4].copy_from_slice(b"JUNK");
    }
    let (mut index, mut counts, mut sizes, mut most) = (Vec::with_capacity(16 * kept.len()), vec![0usize; n], vec![0usize; n], vec![0usize; n]);
    for (p, flag) in &kept {
        let k = stream(&p.id, n)?;
        let s = &h.streams[k];
        let data = d.get(p.at + 8..p.at + 8 + p.size)?;
        let key = flag.unwrap_or_else(|| if !s.video || start_picture(s, data).unwrap_or(counts[k] == 0) { KEY } else { 0 });
        index.extend_from_slice(&p.id);
        for v in [key, (out.len() - h.movi - 8) as u32, p.size as u32] {
            index.extend_from_slice(&v.to_le_bytes());
        }
        out.extend_from_slice(&p.id);
        out.extend_from_slice(&(p.size as u32).to_le_bytes());
        out.extend_from_slice(data);
        if p.size % 2 == 1 {
            out.push(0);
        }
        counts[k] += 1;
        sizes[k] += p.size;
        most[k] = most[k].max(p.size);
    }
    let end = out.len();
    write(&mut out, h.movi + 4, end - h.movi - 8);
    out.extend_from_slice(b"idx1");
    out.extend_from_slice(&(index.len() as u32).to_le_bytes());
    out.extend_from_slice(&index);
    let whole = out.len() - 8;
    write(&mut out, 4, whole);
    let mut frames = 0;
    for (k, s) in h.streams.iter().enumerate() {
        let count = if s.grain > 0 { sizes[k] / s.grain } else { counts[k] };
        write(&mut out, s.head + 32, count);
        if s.video {
            frames = frames.max(counts[k]);
        }
    }
    write(&mut out, h.main + 16, frames);
    let flags = number(&out, h.main + 12) | 16;
    write(&mut out, h.main + 12, flags);
    let body: usize = kept.iter().map(|p| 8 + p.0.size).sum();
    Some((out, frames, lost, body))
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    if exact(d) || plays(d) {
        return healthy("avi");
    }
    if let Some(out) = only(d, places(d).into_iter(), exact) {
        return flipped("avi", out);
    }
    let Some(h) = head(d) else {
        return broken("avi", "the start, which says what kind of video this is, is damaged");
    };
    let said = number(d, h.main + 16);
    let Some((out, frames, lost, body)) = rebuild(d, &h).filter(|r| exact(&r.0)) else {
        return broken("avi", "no whole pictures or sound could be found in it");
    };
    let end = h.movi + 8 + number(d, h.movi + 4);
    let cut = end > d.len();
    let unsaid = number(d, 4) == 0 || number(d, h.movi + 4) == 0 || said == 0;
    let missing = if cut && !unsaid { end - d.len() } else { 0 };
    let p = share(body, body + lost + missing);
    let pictures = format!("{frames} pictures and the sound with them");
    if lost < 8 && missing == 0 {
        let detail = Detail { fixed: vec![pictures], why: "the list that says where every picture is was missing or wrong, so a new one was made".into(), sort: "full", ..Detail::default() };
        return saved("avi", out, "every picture is still there, and a new list of them was made", detail);
    }
    let why = if missing > 0 { "the file stops too early" } else { "that piece is damaged" };
    let detail = Detail { percent: Some(p), fixed: vec![pictures], lost: vec![(format!("{} of the video", percent(1. - p)), why.into())], sort: "partly", ..Detail::default() };
    saved("avi", out, "the good parts of the video were kept, and it plays again", detail)
}
