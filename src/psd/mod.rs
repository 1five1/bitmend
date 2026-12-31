mod draw;
mod rows;

use crate::detail::{percent, Detail};
use crate::fit::{broken, flipped, healthy, near, only, saved, share};
use crate::mend::Mended;
use rows::{pack, rows, Rows};

const KIND: &str = "psd";
const MARKS: [&[u8]; 6] = [b"8BIM", b"8B64", b"MeSa", b"PHUT", b"AgHg", b"DCSR"];
const WORK: usize = 400_000_000;

pub(crate) fn looks(d: &[u8]) -> bool {
    d.len() > 40 && near(d, 0, b"8BPS") && matches!(d[4..6], [0, _]) && d[5].count_ones() < 3 && d[6..12].iter().map(|b| b.count_ones()).sum::<u32>() < 3
}

#[derive(Clone, Default)]
struct Chan {
    id: i16,
    field: usize,
    at: usize,
    len: usize,
}

#[derive(Clone, Default)]
struct Layer {
    rect: [i32; 4],
    mask: [i32; 4],
    real: [i32; 4],
    chans: Vec<Chan>,
    opacity: u8,
    hidden: bool,
}

impl Layer {
    fn size(&self, id: i16) -> (usize, usize) {
        let r = match id { -2 => self.mask, -3 => self.real, _ => self.rect };
        ((r[2] - r[0]).max(0) as usize, (r[3] - r[1]).max(0) as usize)
    }
}

#[derive(Clone, Default)]
struct Psd {
    big: bool,
    ch: usize,
    h: usize,
    w: usize,
    depth: usize,
    mode: usize,
    section: usize,
    info: usize,
    data: usize,
    end: usize,
    image: usize,
    layers: Vec<Layer>,
}

impl Psd {
    fn wide(&self, w: usize) -> usize {
        (w * self.depth).div_ceil(8)
    }
}

struct Read<'a> {
    d: &'a [u8],
    at: usize,
    note: bool,
    fields: Vec<(usize, usize)>,
    cut: bool,
}

impl Read<'_> {
    fn num(&mut self, n: usize) -> Option<usize> {
        let Some(s) = self.d.get(self.at..self.at + n) else {
            self.cut = true;
            return None;
        };
        if self.note {
            self.fields.push((self.at, self.at + n));
        }
        self.at += n;
        Some(s.iter().fold(0, |v, &b| v << 8 | b as usize))
    }

    fn jump(&mut self, n: usize) -> Option<()> {
        let to = self.at.checked_add(n)?;
        if to > self.d.len() {
            self.cut = true;
            return None;
        }
        self.at = to;
        Some(())
    }

    fn mark(&mut self) -> Option<bool> {
        let s = self.d.get(self.at..self.at + 4);
        self.num(4)?;
        Some(MARKS.contains(&s?))
    }

    fn head(&mut self) -> Option<Psd> {
        let good = self.num(4)? == 0x38425053;
        let ver = self.num(2)?;
        let zero = self.num(6)?;
        let p = Psd { big: ver == 2, ch: self.num(2)?, h: self.num(4)?, w: self.num(4)?, depth: self.num(2)?, mode: self.num(2)?, ..Psd::default() };
        let most = if p.big { 300_000 } else { 30_000 };
        let sane = (1..=56).contains(&p.ch) && (1..=most).contains(&p.h) && (1..=most).contains(&p.w) && matches!(p.depth, 1 | 8 | 16 | 32) && matches!(p.mode, 0..=4 | 7..=9);
        (good && matches!(ver, 1 | 2) && zero == 0 && sane && p.ch >= [1, 1, 1, 3, 4, 1, 1, 1, 1, 3][p.mode]).then_some(p)
    }

    fn resources(&mut self, p: &Psd) -> Option<()> {
        let n = self.num(4)?;
        if p.mode == 2 && n != 768 || n > 1 << 20 {
            return None;
        }
        self.jump(n)?;
        let n = self.num(4)?;
        let end = self.at + n;
        while self.at < end {
            if !self.mark()? {
                return None;
            }
            self.num(2)?;
            let name = self.num(1)?;
            self.jump(name | 1)?;
            let n = self.num(4)?;
            self.jump(n + n % 2)?;
        }
        (self.at == end).then_some(())
    }

    fn rect(&mut self) -> Option<[i32; 4]> {
        let mut r = [0; 4];
        for v in &mut r {
            *v = self.num(4)? as u32 as i32;
        }
        let far = |v: i32| v.unsigned_abs() > 1 << 20;
        (r[2] >= r[0] && r[3] >= r[1] && !r.iter().any(|&v| far(v))).then_some(r)
    }

    fn layer(&mut self, big: bool) -> Option<Layer> {
        let mut l = Layer { rect: self.rect()?, ..Layer::default() };
        let n = self.num(2)?;
        if n > 56 {
            return None;
        }
        for _ in 0..n {
            let id = self.num(2)? as u16 as i16;
            let field = self.at;
            let len = self.num(if big { 8 } else { 4 })?;
            if !(-3..56).contains(&id) || len < 2 || l.chans.iter().any(|c| c.id == id) {
                return None;
            }
            l.chans.push(Chan { id, field, at: 0, len });
        }
        if !self.mark()? {
            return None;
        }
        let blend = self.num(4)?.to_be_bytes();
        if !blend[4..].iter().all(|b| b.is_ascii_graphic() || *b == b' ') {
            return None;
        }
        l.opacity = self.num(1)? as u8;
        let clip = self.num(1)?;
        l.hidden = self.num(1)? & 2 != 0;
        let filler = self.num(1)?;
        let extra = self.num(4)?;
        let end = self.at + extra;
        if clip > 1 || filler != 0 {
            return None;
        }
        let n = self.num(4)?;
        let to = self.at + n;
        if n > 0 {
            l.mask = self.rect()?;
            if n >= 36 {
                self.jump(4)?;
                l.real = self.rect()?;
            }
            self.at = to;
        }
        let n = self.num(4)?;
        self.jump(n)?;
        let n = self.num(1)?;
        self.jump((n + 4) / 4 * 4 - 1)?;
        while self.at + 12 <= end {
            if !self.mark()? {
                return None;
            }
            self.num(4)?;
            let n = self.num(4)?;
            self.jump(n + n % 2)?;
        }
        if self.at > end + 1 || end > self.d.len() {
            return None;
        }
        self.at = end;
        Some(l)
    }

    fn walk(&mut self) -> Option<Psd> {
        let mut p = self.head()?;
        self.resources(&p)?;
        let wide = if p.big { 8 } else { 4 };
        p.section = self.at;
        let n = self.num(wide)?;
        p.image = self.at.checked_add(n)?;
        if n == 0 {
            return self.finish(p);
        }
        p.info = self.at;
        let n = self.num(wide)?;
        p.end = self.at.checked_add(n)?;
        if p.end > p.image {
            return None;
        }
        if n > 0 {
            let many = (self.num(2)? as u16 as i16).unsigned_abs() as usize;
            for _ in 0..many {
                let l = self.layer(p.big)?;
                p.layers.push(l);
            }
            p.data = self.at;
            for l in &mut p.layers {
                for c in &mut l.chans {
                    c.at = self.at;
                    self.at = self.at.checked_add(c.len)?;
                }
            }
            if self.at > p.end || p.end - self.at > 3 {
                return None;
            }
        }
        self.at = p.end;
        self.finish(p)
    }

    fn finish(&mut self, p: Psd) -> Option<Psd> {
        if p.image + 2 > self.d.len() {
            self.cut = true;
            self.at = self.at.min(self.d.len());
            return None;
        }
        self.at = p.image;
        Some(p)
    }
}

fn walk(d: &[u8], note: bool) -> (Option<Psd>, Read<'_>) {
    let mut r = Read { d, at: 0, note, fields: Vec::new(), cut: false };
    (r.walk(), r)
}

fn merged(d: &[u8], p: &Psd) -> Option<Rows> {
    let sort = u16::from_be_bytes([d[p.image], d[p.image + 1]]);
    let body = p.image + 2;
    match sort {
        0 => {
            let row = p.wide(p.w);
            let n = p.ch * p.h;
            let size = n.checked_mul(row)?;
            (d.len() - body >= size && d.len() - body <= size + 3).then(|| Rows::plain(body, n, row))
        }
        1 => rows(d, body, d.len(), p.ch * p.h, p.wide(p.w), p.big),
        _ => None,
    }
}

fn fits(d: &[u8], p: &Psd) -> bool {
    let sort = u16::from_be_bytes([d[p.image], d[p.image + 1]]);
    if sort == 2 || sort == 3 {
        return d.len() > p.image + 4 && d[p.image + 2] & 15 == 8 && u16::from_be_bytes([d[p.image + 2], d[p.image + 3]]).is_multiple_of(31);
    }
    if sort == 1 && !rows::sound(d, p.image + 2, p.ch * p.h, p.wide(p.w), p.big) {
        return false;
    }
    merged(d, p).is_some_and(|r| r.bad.len() * 4 <= r.spots.len())
}

fn settle(d: &[u8]) -> Option<(Vec<u8>, Psd)> {
    let mut now = d.to_vec();
    for _ in 0..4 {
        let (p, r) = walk(&now, true);
        if let Some(p) = p {
            if fits(&now, &p) {
                return Some((now, p));
            }
            let places = (4..26).chain(p.section..p.section + if p.big { 8 } else { 4 }).chain(p.image..p.image + 2);
            let fixed = only(&now, places, |t| walk(t, false).0.is_some_and(|p| fits(t, &p)))?;
            let p = walk(&fixed, false).0?;
            return Some((fixed, p));
        }
        let reach = r.at;
        let list: Vec<usize> = r.fields.iter().flat_map(|&(a, b)| a..b).collect();
        let many = (WORK / (8 * list.len() * 12).max(1)).clamp(64, 4000);
        let first = list.len().min(60);
        let places: Vec<usize> = list[..first].iter().chain(list[first..].iter().rev().take(many)).copied().collect();
        let mut best: Vec<(usize, usize, u8)> = Vec::new();
        for at in places {
            for bit in 0..8 {
                now[at] ^= 1 << bit;
                let (p, r) = walk(&now, false);
                let score = if p.as_ref().is_some_and(|p| fits(&now, p)) { usize::MAX } else if p.is_some() { usize::MAX - 1 } else { r.at };
                now[at] ^= 1 << bit;
                if score < reach + 48 || best.first().is_some_and(|b| b.0 > score) {
                    continue;
                }
                if best.first().is_some_and(|b| b.0 < score) {
                    best.clear();
                }
                best.push((score, at, 1 << bit));
            }
        }
        let [(_, at, mask)] = best[..] else { return None };
        now[at] ^= mask;
    }
    None
}

struct Chunk {
    sort: u16,
    rows: Option<Rows>,
}

fn chunk(d: &[u8], p: &Psd, l: &Layer, c: &Chan) -> Chunk {
    let end = (c.at + c.len).min(d.len());
    let Some(s) = d.get(c.at..c.at + 2).filter(|_| c.at < end) else { return Chunk { sort: 9, rows: None } };
    let sort = u16::from_be_bytes([s[0], s[1]]);
    let (h, w) = l.size(c.id);
    let row = p.wide(w);
    let body = c.at + 2;
    let rows = match sort {
        0 if h.checked_mul(row).is_some_and(|n| end - body.min(end) >= n) => Some(Rows::plain(body, h, row)),
        1 => rows(d, body, end, h, row, p.big),
        _ => None,
    };
    Chunk { sort, rows }
}

fn put(out: &mut [u8], at: usize, big: bool, v: usize) {
    if big {
        out[at..at + 8].copy_from_slice(&(v as u64).to_be_bytes());
    } else {
        out[at..at + 4].copy_from_slice(&(v as u32).to_be_bytes());
    }
}

fn table(lines: &[Vec<u8>], big: bool) -> Vec<u8> {
    let mut out = vec![0, 1];
    for l in lines {
        let n = (l.len() as u32).to_be_bytes();
        out.extend_from_slice(&n[if big { 0 } else { 2 }..]);
    }
    out.extend(lines.iter().flatten());
    out
}

fn again(d: &[u8], r: &Rows, h: usize, row: usize, fill: u8) -> Vec<Vec<u8>> {
    let mut lines: Vec<Vec<u8>> = Vec::with_capacity(h);
    let empty = pack(&vec![fill; row]);
    for k in 0..h {
        let mut line = match r.spots.get(k) {
            Some(&(a, n)) if r.bad.binary_search(&k).is_err() => if r.plain { pack(&d[a..a + n]) } else { d[a..a + n].to_vec() },
            Some(_) if k > 0 => lines[k - 1].clone(),
            _ => empty.clone(),
        };
        if let Some(&(_, n)) = r.spots.get(k).filter(|_| !r.plain) {
            let long = line.len().max(n);
            line.resize(long + (long - n) % 2, 128);
        }
        lines.push(line);
    }
    lines
}

struct Tally {
    good: usize,
    all: usize,
    whole: usize,
    names: usize,
}

fn rebuild(d: &[u8], p: &Psd, picture: Option<Rows>) -> (Vec<u8>, Tally) {
    let mut tally = Tally { good: 0, all: 0, whole: 0, names: p.layers.len() };
    let mut out = d[..p.image.min(d.len())].to_vec();
    let mut layers: Vec<Vec<Option<Vec<u8>>>> = Vec::new();
    if !p.layers.is_empty() {
        out.truncate(p.data);
        for l in &p.layers {
            let mut whole = true;
            let mut drawn = Vec::new();
            for c in &l.chans {
                let k = chunk(d, p, l, c);
                let (h, w) = l.size(c.id);
                let row = p.wide(w);
                tally.all += h * row;
                let begin = out.len();
                let bad = k.rows.as_ref().map_or(h, |r| r.bad.len() + h.saturating_sub(r.spots.len()));
                if bad == 0 && c.at + c.len <= d.len() {
                    tally.good += h * row;
                    out.extend_from_slice(&d[c.at..c.at + c.len]);
                } else if matches!(k.sort, 2 | 3) && c.at + c.len <= d.len() {
                    tally.good += h * row;
                    out.extend_from_slice(&d[c.at..c.at + c.len]);
                } else {
                    whole = false;
                    tally.good += (h - bad.min(h)) * row;
                    let lines = again(d, &k.rows.unwrap_or_default(), h, row, 0);
                    out.extend(table(&lines, p.big));
                }
                let n = out.len() - begin;
                put(&mut out, c.field, p.big, n);
                drawn.push(draw::plane(&out[begin..], h, w, p));
            }
            tally.whole += usize::from(whole);
            layers.push(drawn);
        }
        let wide = if p.big { 8 } else { 4 };
        if (out.len() - p.info - wide) % 2 == 1 {
            out.push(0);
        }
        let n = out.len() - p.info - wide;
        put(&mut out, p.info, p.big, n);
        match d.get(p.end..p.image) {
            Some(rest) => out.extend_from_slice(rest),
            None => out.extend_from_slice(&[0; 4]),
        }
        let n = out.len() - p.section - wide;
        put(&mut out, p.section, p.big, n);
    }
    let row = p.wide(p.w);
    let kept = picture.as_ref().map_or(0, |r| r.spots.len() - r.bad.len());
    let n = p.ch * p.h;
    let lines = if kept < n && p.depth == 8 && p.h.checked_mul(p.w).is_some_and(|n| n <= 1 << 27) && !p.layers.is_empty() && tally.good > 0 {
        draw::flat(p, &layers)
    } else {
        tally.good += kept * row;
        tally.all += n * row;
        let r = picture.unwrap_or_default();
        let mut lines = again(d, &r, n, row, 255);
        for k in 0..n {
            let lost = |k: usize| k >= r.spots.len() || r.bad.binary_search(&k).is_ok();
            if lost(k) && k >= p.h && k / p.h < 3 && p.mode == 3 {
                if let Some(from) = (0..k / p.h).map(|c| c * p.h + k % p.h).rev().find(|&f| !lost(f)) {
                    lines[k] = lines[from].clone();
                }
            }
        }
        lines
    };
    out.extend(table(&lines, p.big));
    (out, tally)
}

fn torn(d: &[u8]) -> Option<Psd> {
    let mut r = Read { d, at: 0, note: false, fields: Vec::new(), cut: false };
    let mut p = r.head()?;
    r.resources(&p)?;
    let wide = if p.big { 8 } else { 4 };
    p.section = r.at;
    let n = r.num(wide)?;
    p.image = r.at.checked_add(n)?;
    if n == 0 || p.image + 2 <= d.len() {
        return (n == 0 && p.image + 2 <= d.len()).then_some(p);
    }
    p.info = r.at;
    let n = r.num(wide)?;
    p.end = r.at.checked_add(n)?;
    let many = (r.num(2)? as u16 as i16).unsigned_abs() as usize;
    for _ in 0..many {
        p.layers.push(r.layer(p.big)?);
    }
    p.data = r.at;
    let mut at = r.at;
    for c in p.layers.iter_mut().flat_map(|l| &mut l.chans) {
        c.at = at;
        at = at.checked_add(c.len)?;
    }
    (!p.layers.is_empty() && at <= p.end && p.end - at < 4).then_some(p)
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    let start = walk(d, false).0.filter(|p| fits(d, p)).map(|p| (d.to_vec(), p)).or_else(|| settle(d));
    let Some((mut now, p)) = start else {
        let Some(p) = walk(d, false).0.or_else(|| torn(d)) else {
            return broken(KIND, "the list of its layers is too damaged or cut off to find them");
        };
        let picture = if p.image + 2 <= d.len() { rows::begun(d, p.image, p.ch * p.h, p.wide(p.w), p.big) } else { None };
        return done(d, &p, picture, true);
    };
    let mut lost = 0;
    let mut all: Vec<Rows> = Vec::new();
    for l in &p.layers {
        all.extend(l.chans.iter().filter_map(|c| chunk(&now, &p, l, c).rows));
    }
    let picture = merged(&now, &p);
    all.extend(picture.iter().cloned());
    for r in &all {
        for &(at, b) in &r.fixes {
            now[at] = b;
        }
        lost += r.bad.len();
    }
    if lost > 0 {
        let sort = u16::from_be_bytes([now[p.image], now[p.image + 1]]);
        if sort > 1 {
            return broken(KIND, "a few rows inside its layers are damaged");
        }
        return done(&now, &p, merged(&now, &p), false);
    }
    if now == d { healthy(KIND) } else { flipped(KIND, now) }
}

fn done(d: &[u8], p: &Psd, picture: Option<Rows>, short: bool) -> Mended {
    let (out, t) = rebuild(d, p, picture);
    if t.good == 0 || walk(&out, false).0.is_none_or(|p| !fits(&out, &p)) {
        return broken(KIND, "too little of its picture is left");
    }
    let s = share(t.good, t.all);
    let what = if t.names > 0 { format!("{} of {} layers whole, {} of the picture data", t.whole, t.names, percent(s)) } else { format!("{} of the picture", percent(s)) };
    let why = if short { "the file stops too early" } else { "those rows are damaged" };
    let detail = if t.names > 0 && t.whole == t.names {
        Detail { percent: Some(1.), fixed: vec![format!("all {} layers", t.names)], why: format!("only the flat preview was damaged, because {why}, so it was drawn again from the layers"), sort: "full", ..Detail::default() }
    } else {
        Detail { percent: Some(s), fixed: vec![what], lost: vec![("the rest of the picture".into(), why.into())], sort: "partly", ..Detail::default() }
    };
    saved(KIND, out, if t.names > 0 && t.whole == t.names { "every layer is back; the flat preview was drawn again from them" } else if t.names > 0 { "it opens again with the layers that were left" } else { "it opens again with the part that was left" }, detail)
}
