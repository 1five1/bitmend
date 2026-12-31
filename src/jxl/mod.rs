mod code;

use crate::detail::{percent, Detail};
use crate::fit::{broken, near, only, share};
use crate::mend::{Mended, Verdict};

const KIND: &str = "jxl";
const BOX: [u8; 12] = [0, 0, 0, 12, b'J', b'X', b'L', b' ', 13, 10, 0x87, 10];
const SHUT: &str = "its parts are stored in a scrambled order that this cannot check yet";
const BRAND: &[u8] = b"jxl \0\0\0\0jxl ";
const TAGS: [&[u8; 4]; 12] = [b"JXL ", b"ftyp", b"jxll", b"jxlc", b"jxlp", b"jxli", b"jbrd", b"Exif", b"xml ", b"jumb", b"brob", b"jhgm"];
const FINE: &str = "every part of it is where it should be; it has no checksum for the colours, so a wrong dot cannot always be seen";

pub(crate) fn looks(d: &[u8]) -> bool {
    d.len() > 24 && (near(d, 0, &BOX) || d.starts_with(&[0xff, 10]) && !matches!(picture(d), Got::Bad))
}

struct Bits<'a> {
    d: &'a [u8],
    at: usize,
}

impl Bits<'_> {
    fn get(&mut self, n: usize) -> Option<u64> {
        let mut v = 0;
        for k in 0..n {
            v |= ((*self.d.get(self.at / 8)? >> (self.at % 8) & 1) as u64) << k;
            self.at += 1;
        }
        Some(v)
    }

    fn yes(&mut self) -> Option<bool> {
        Some(self.get(1)? == 1)
    }

    fn pick(&mut self, list: [(u64, usize); 4]) -> Option<u64> {
        let (base, bits) = list[self.get(2)? as usize];
        Some(base + self.get(bits)?)
    }

    fn kind(&mut self) -> Option<u64> {
        self.pick([(0, 0), (1, 0), (2, 4), (18, 6)])
    }

    fn long(&mut self) -> Option<u64> {
        match self.get(2)? {
            0 => Some(0),
            1 => Some(1 + self.get(4)?),
            2 => Some(17 + self.get(8)?),
            _ => {
                let mut v = self.get(12)?;
                let mut shift = 12;
                while self.yes()? {
                    if shift == 60 {
                        return Some(v | self.get(4)? << 60);
                    }
                    v |= self.get(8)? << shift;
                    shift += 8;
                }
                Some(v)
            }
        }
    }

    fn half(&mut self, n: usize) -> Option<()> {
        for _ in 0..n {
            if self.get(16)? >> 10 & 31 == 31 {
                return None;
            }
        }
        Some(())
    }

    fn name(&mut self) -> Option<()> {
        let n = self.pick([(0, 0), (0, 4), (16, 5), (48, 10)])?;
        for _ in 0..n {
            self.get(8)?;
        }
        Some(())
    }

    fn extra(&mut self) -> Option<()> {
        let mask = self.long()?;
        let mut sum = 0u64;
        for _ in 0..mask.count_ones() {
            sum = sum.checked_add(self.long()?)?;
        }
        if sum > 1 << 20 {
            return None;
        }
        self.at += sum as usize;
        Some(())
    }

    fn whole(&mut self) -> Option<()> {
        while self.at % 8 > 0 {
            if self.yes()? {
                return None;
            }
        }
        Some(())
    }

    fn size(&mut self) -> Option<(u64, u64)> {
        let small = self.yes()?;
        let side = |b: &mut Self| if small { Some((b.get(5)? + 1) * 8) } else { b.pick([(1, 9), (1, 13), (1, 18), (1, 30)]) };
        let h = side(self)?;
        let w = match self.get(3)? {
            0 => side(self)?,
            r => { let (a, b) = [(1, 1), (12, 10), (4, 3), (3, 2), (16, 9), (5, 4), (2, 1)][r as usize - 1]; h * a / b }
        };
        Some((w, h))
    }

    fn depth(&mut self) -> Option<()> {
        if self.yes()? {
            self.pick([(32, 0), (16, 0), (24, 0), (1, 6)])?;
            self.get(4)?;
        } else if self.pick([(8, 0), (10, 0), (12, 0), (1, 6)])? > 31 {
            return None;
        }
        Some(())
    }
}

struct Head {
    w: u64,
    h: u64,
    xyb: bool,
    extra: u64,
    moving: bool,
    stamps: bool,
}

fn head(b: &mut Bits) -> Result<Head, bool> {
    let (w, h) = b.size().ok_or(false)?;
    let mut o = Head { w, h, xyb: true, extra: 0, moving: false, stamps: false };
    if w == 0 || w.saturating_mul(h) > 1 << 32 {
        return Err(false);
    }
    let mut profile = false;
    (|| {
        if !b.yes()? {
            let more = b.yes()?;
            if more {
                b.get(3)?;
                if b.yes()? {
                    b.size()?;
                }
                if b.yes()? {
                    return None;
                }
                o.moving = b.yes()?;
                if o.moving {
                    b.pick([(100, 0), (1000, 0), (1, 10), (1, 30)])?;
                    b.pick([(1, 0), (1001, 0), (1, 8), (1, 10)])?;
                    b.pick([(0, 0), (0, 3), (0, 16), (0, 32)])?;
                    o.stamps = b.yes()?;
                }
            }
            b.depth()?;
            b.yes()?;
            o.extra = b.pick([(0, 0), (1, 0), (2, 4), (1, 12)])?;
            if o.extra > 64 {
                return None;
            }
            for _ in 0..o.extra {
                if b.yes()? {
                    continue;
                }
                let kind = b.kind()?;
                b.depth()?;
                b.pick([(0, 0), (3, 0), (4, 0), (1, 3)])?;
                b.name()?;
                match kind {
                    0 => { b.yes()?; }
                    2 => b.half(4)?,
                    5 => { b.pick([(1, 0), (0, 2), (3, 4), (19, 8)])?; }
                    k if k > 18 => return None,
                    _ => (),
                }
            }
            o.xyb = b.yes()?;
            if !b.yes()? {
                profile = b.yes()?;
                let space = b.kind()?;
                if space > 3 {
                    return None;
                }
                if !profile {
                    let place = |b: &mut Bits| b.pick([(0, 19), (524_288, 19), (1_048_576, 20), (2_097_152, 21)]);
                    if space != 2 {
                        let white = b.kind()?;
                        if white == 2 {
                            place(b)?;
                            place(b)?;
                        } else if !matches!(white, 1 | 10 | 11) {
                            return None;
                        }
                        if space != 1 {
                            let first = b.kind()?;
                            if first == 2 {
                                for _ in 0..6 {
                                    place(b)?;
                                }
                            } else if !matches!(first, 1 | 9 | 11) {
                                return None;
                            }
                        }
                        if b.yes()? {
                            b.get(24)?;
                        } else if !matches!(b.kind()?, 1 | 2 | 8 | 13 | 16 | 17 | 18) {
                            return None;
                        }
                    }
                    if b.kind()? > 3 {
                        return None;
                    }
                }
            }
            if more && !b.yes()? {
                b.half(2)?;
                b.yes()?;
                b.half(1)?;
            }
            b.extra()?;
        }
        if !b.yes()? {
            if o.xyb && !b.yes()? {
                b.half(16)?;
            }
            let mask = b.get(3)?;
            for (k, n) in [15, 55, 210].into_iter().enumerate() {
                if mask >> k & 1 == 1 {
                    b.half(n)?;
                }
            }
        }
        Some(())
    })()
    .ok_or(false)?;
    if profile { Err(true) } else { Ok(o) }
}

enum Step {
    Next { end: usize, last: bool, list: usize },
    Closed,
}

fn frame(b: &mut Bits, o: &Head) -> Option<Step> {
    b.whole()?;
    let (mut kind, mut modular, mut up, mut shift, mut passes, mut level, mut last) = (0, false, 1, 1, 1, 0, true);
    let (mut w, mut h) = (o.w, o.h);
    if !b.yes()? {
        kind = b.get(2)?;
        modular = b.yes()?;
        let flags = b.long()?;
        if flags & !0xb3 != 0 {
            return None;
        }
        let mixed = !o.xyb && b.yes()?;
        let low = flags & 32 != 0;
        if mixed && !low {
            b.get(6)?;
        }
        if !low {
            up = b.pick([(1, 0), (2, 0), (4, 0), (8, 0)])?;
            for _ in 0..o.extra {
                b.get(2)?;
            }
        }
        if modular {
            shift = b.get(2)?;
        } else if o.xyb {
            b.get(6)?;
        }
        if kind != 2 {
            passes = b.pick([(1, 0), (2, 0), (3, 0), (4, 3)])?;
            if passes > 1 {
                let steps = b.pick([(0, 0), (1, 0), (2, 0), (3, 1)])?;
                if steps >= passes {
                    return None;
                }
                b.get(2 * (passes as usize - 1))?;
                b.get(2 * steps as usize)?;
                for _ in 0..steps {
                    b.pick([(0, 0), (1, 0), (2, 0), (0, 3)])?;
                }
            }
        }
        if kind == 1 {
            level = 1 + b.get(2)?;
        }
        let mut part = false;
        if kind != 1 && b.yes()? {
            let side = |b: &mut Bits| b.pick([(0, 8), (256, 11), (2304, 14), (18688, 30)]);
            let (mut x, mut y) = (0, 0);
            if kind != 2 {
                (x, y) = (side(b)?, side(b)?);
            }
            (w, h) = (side(b)?, side(b)?);
            if w == 0 || h == 0 {
                return None;
            }
            let back = |v: u64| if v & 1 == 1 { -((v >> 1) as i64) - 1 } else { (v >> 1) as i64 };
            part = back(x) > 0 || back(y) > 0 || back(x) + (w as i64) < o.w as i64 || back(y) + (h as i64) < o.h as i64;
        }
        let mut whole = false;
        let mut time = 0;
        if kind == 0 || kind == 3 {
            for k in 0..=o.extra {
                let mode = b.pick([(0, 0), (1, 0), (2, 0), (3, 2)])?;
                if mode > 4 {
                    return None;
                }
                if o.extra > 0 && matches!(mode, 2 | 3) {
                    b.pick([(0, 0), (1, 0), (2, 0), (3, 3)])?;
                }
                if o.extra > 0 && matches!(mode, 2..=4) || mode == 4 {
                    b.yes()?;
                }
                if mode != 0 || part {
                    b.get(2)?;
                }
                whole |= k == 0 && mode == 0 && !part;
            }
            if o.moving {
                time = b.pick([(0, 0), (1, 0), (0, 8), (0, 32)])?;
                if o.stamps {
                    b.get(32)?;
                }
            }
            last = b.yes()?;
        } else {
            last = false;
        }
        let mut kept = 0;
        if kind != 1 && !last {
            kept = b.get(2)?;
        }
        if kind == 2 || whole && !last && (time == 0 || kept != 0) && kind != 1 {
            b.yes()?;
        }
        b.name()?;
        if !b.yes()? {
            if b.yes()? && b.yes()? {
                b.half(6)?;
            }
            let rounds = b.get(2)?;
            if rounds > 0 {
                if !modular && b.yes()? {
                    b.half(8)?;
                }
                if b.yes()? {
                    b.half(5)?;
                }
                if b.yes()? {
                    b.half(if modular { 3 } else { 4 })?;
                }
                if modular {
                    b.half(1)?;
                }
            }
            b.extra()?;
        }
        b.extra()?;
    }
    let cut = |v: u64, by: u64| v.div_ceil(by);
    (w, h) = (cut(w, up), cut(h, up));
    if level > 0 {
        (w, h) = (cut(w, 1 << (3 * level)), cut(h, 1 << (3 * level)));
    }
    let dim = 128u64 << shift;
    let groups = cut(w, dim) * cut(h, dim);
    let wide = cut(w, dim * 8) * cut(h, dim * 8);
    let count = if groups == 1 && passes == 1 { 1 } else { 2 + wide + groups * passes };
    if count > 1 << 18 {
        return None;
    }
    if b.yes()? {
        let was = b.at;
        if code::order(b, count as usize).is_none() {
            b.at = was;
            return Some(Step::Closed);
        }
    }
    b.whole()?;
    let mut sum = 0;
    for _ in 0..count {
        sum += b.pick([(0, 10), (1024, 14), (17408, 22), (4_211_712, 30)])? as usize;
    }
    b.whole()?;
    let list = b.at / 8;
    let end = list.checked_add(sum)?;
    Some(Step::Next { end, last, list })
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Got {
    Ends { end: usize, front: usize },
    Closed,
    Bad,
}

fn picture(d: &[u8]) -> Got {
    if !d.starts_with(&[0xff, 10]) {
        return Got::Bad;
    }
    let mut b = Bits { d, at: 16 };
    let o = match head(&mut b) {
        Ok(o) => o,
        Err(true) => return Got::Closed,
        Err(false) => return Got::Bad,
    };
    let mut front = 0;
    for _ in 0..100_000 {
        match frame(&mut b, &o) {
            Some(Step::Next { end, last, list }) => {
                if front == 0 {
                    front = list;
                }
                if last || end >= d.len() {
                    return Got::Ends { end, front };
                }
                b.at = end * 8;
            }
            Some(Step::Closed) => return Got::Closed,
            None => return Got::Bad,
        }
    }
    Got::Bad
}

struct Part {
    at: usize,
    head: usize,
    end: usize,
    tag: [u8; 4],
}

fn boxes(d: &[u8]) -> Option<Vec<Part>> {
    let mut list = Vec::new();
    let mut at = 0;
    while at < d.len() {
        let s = d.get(at..at + 8)?;
        let tag = [s[4], s[5], s[6], s[7]];
        let small = u32::from_be_bytes([s[0], s[1], s[2], s[3]]) as usize;
        let (head, end) = match small {
            0 => (8, d.len()),
            1 => (16, at.checked_add(d.get(at + 8..at + 16)?.iter().fold(0usize, |v, &b| v << 8 | b as usize))?),
            n => (8, at + n),
        };
        let slip = TAGS.iter().any(|t| t.iter().zip(&tag).map(|(a, b)| (a ^ b).count_ones()).sum::<u32>() == 1);
        let known = !slip && tag.iter().all(|b| b.is_ascii_graphic() || *b == b' ');
        if !known || end < at + head {
            return None;
        }
        list.push(Part { at, head, end, tag });
        at = end;
    }
    (at == d.len() || list.last().is_some_and(|l| l.end > d.len())).then_some(list)
}

fn stream(d: &[u8], list: &[Part]) -> Option<(Vec<u8>, bool)> {
    let mut out = Vec::new();
    let (mut next, mut done) = (0u32, false);
    for p in list {
        let body = d.get(p.at + p.head..p.end.min(d.len()))?;
        match &p.tag {
            b"jxlc" if out.is_empty() => {
                out.extend_from_slice(body);
                done = true;
            }
            b"jxlp" if !done => {
                let n = u32::from_be_bytes([*body.first()?, *body.get(1)?, *body.get(2)?, *body.get(3)?]);
                if n & 0x7fff_ffff != next {
                    return None;
                }
                next += 1;
                done = n >> 31 == 1;
                out.extend_from_slice(&body[4..]);
            }
            b"jxlc" | b"jxlp" => return None,
            b"ftyp" if body != BRAND => return None,
            b"jxll" if body.len() != 1 => return None,
            _ => (),
        }
    }
    Some((out, done))
}

fn state(d: &[u8]) -> (Got, usize) {
    if !d.starts_with(&BOX) {
        return (picture(d), d.len());
    }
    let list = boxes(d).filter(|l| l.last().is_some_and(|p| p.end <= d.len()));
    match list.and_then(|l| stream(d, &l)) {
        Some((s, true)) => (picture(&s), s.len()),
        _ => (Got::Bad, 0),
    }
}

fn good(d: &[u8]) -> bool {
    match state(d) {
        (Got::Ends { end, .. }, long) => end == long,
        _ => false,
    }
}

fn shut(d: &[u8]) -> bool {
    matches!(state(d), (Got::Closed, 1..))
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    if good(d) {
        return Mended::plain(KIND, Verdict::Healthy, FINE);
    }
    if shut(d) {
        return Mended::plain(KIND, Verdict::CannotRead, SHUT);
    }
    let boxed = near(d, 0, &BOX);
    let early = !boxed && matches!(picture(d), Got::Ends { end, .. } if end > d.len());
    let sure = |t: &[u8]| good(t) || boxed && shut(t);
    let mut places: Vec<usize> = (0..d.len().min(600)).collect();
    if boxed {
        let mut at = 12;
        while let Some(p) = d.windows(4).skip(at).position(|w| [b"jxlc", b"jxlp", b"jbrd", b"Exif", b"xml ", b"brob", b"jxli", b"ftyp", b"jxll"].iter().any(|t| *t == w)) {
            let p = p + at;
            places.extend(p.saturating_sub(12)..p + 12);
            at = p + 4;
            if places.len() > 4000 {
                break;
            }
        }
    } else if let Got::Ends { front, .. } = picture(d) {
        places.extend(600..front.min(8000));
    }
    if let Some(out) = only(d, places.into_iter(), sure) {
        let (verdict, note) = if early { (Verdict::Unsure, "either one bit was flipped or the file stops too early; this is how it looks with the bit put back") } else { (Verdict::Likely, "one flipped bit was put back, and every part is where it should be again") };
        return Mended { output: Some(out), ..Mended::plain(KIND, verdict, note) };
    }
    let body = if boxed { boxes(d).and_then(|l| stream(d, &l)).map(|s| s.0) } else { Some(d.to_vec()) };
    if let Some(s) = body {
        if let Got::Ends { end, front } = picture(&s) {
            if end > s.len() && s.len() > front {
                let p = share(s.len() - front, end - front);
                let mut m = broken(KIND, "");
                m.detail = Detail { percent: Some(p), why: format!("the file stops after about {} of the picture, and this kind only opens when all of it is there; some viewers can still show the part that is left", percent(p)), ..Detail::default() };
                return m;
            }
            if end < s.len() && !boxed {
                return Mended::plain(KIND, Verdict::Healthy, "the picture is complete; there is something else behind it");
            }
        }
    }
    broken(KIND, "its start is too damaged to find the picture")
}
