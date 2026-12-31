use crate::detail::{percent, Detail};
use crate::mend::{Mended, Verdict};
use std::ops::Range;

pub(crate) const ENDINGS: [&str; 6] = ["cr2", "cr3", "nef", "arw", "dng", "raf"];
const FUJI: &[u8] = b"FUJIFILMCCD-RAW ";

#[derive(Default, Clone)]
struct Layout {
    main: Option<Range<usize>>,
    pictures: Vec<Range<usize>>,
    spots: Vec<usize>,
    turn: u16,
    end: usize,
    reach: usize,
    whole: bool,
}

impl Layout {
    fn covers(&self, len: usize) -> bool {
        self.main.as_ref().map_or(0, |m| m.len()) + self.pictures.iter().map(|p| p.len()).sum::<usize>() >= len / 2
    }

    fn sound(&self, len: usize) -> bool {
        self.whole && self.reach <= len && self.main.as_ref().is_some_and(|m| m.end <= len)
    }

    fn tight(&self, len: usize) -> bool {
        self.reach.max(self.end) + 4096 > len
    }
}

struct Tiff<'a> {
    d: &'a [u8],
    big: bool,
}

impl Tiff<'_> {
    fn u16(&self, p: usize) -> Option<u16> {
        let b = self.d.get(p..p + 2)?.try_into().ok()?;
        Some(if self.big { u16::from_be_bytes(b) } else { u16::from_le_bytes(b) })
    }

    fn u32(&self, p: usize) -> Option<usize> {
        let b = self.d.get(p..p.checked_add(4)?)?.try_into().ok()?;
        Some(if self.big { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) } as usize)
    }
}

fn tiff(d: &[u8]) -> Option<Layout> {
    let big = match d.get(..4)? {
        b"II*\0" => false,
        b"MM\0*" => true,
        _ => return None,
    };
    let t = Tiff { d, big };
    let mut l = Layout { spots: (0..8).collect(), turn: 1, whole: true, ..Layout::default() };
    let mut left = vec![(t.u32(4)?, true)];
    let mut seen = Vec::new();
    while let Some((at, first)) = left.pop() {
        if seen.contains(&at) || seen.len() > 32 {
            continue;
        }
        seen.push(at);
        l.reach = l.reach.max(at.saturating_add(6));
        if at.saturating_add(6) > d.len() && !first {
            continue;
        }
        let Some(n) = t.u16(at).map(usize::from).filter(|n| (1..=512).contains(n) && at + 6 + n * 12 <= d.len()) else {
            l.whole = false;
            continue;
        };
        l.spots.extend(at..at + 6 + n * 12);
        let (mut from, mut sizes, mut kind, mut jpg, mut long) = (Vec::new(), Vec::new(), 1, None, None);
        for e in (0..n).map(|k| at + 2 + k * 12) {
            let (tag, form, count) = (t.u16(e)?, t.u16(e + 2)?, t.u32(e + 4)?);
            let unit = match form {
                1 | 2 | 6 | 7 => 1,
                3 | 8 => 2,
                4 | 9 | 11 | 13 => 4,
                5 | 10 | 12 => 8,
                _ => {
                    l.whole = false;
                    continue;
                }
            };
            let bytes = count.saturating_mul(unit);
            let place = if bytes <= 4 { e + 8 } else { t.u32(e + 8)? };
            if place.saturating_add(bytes) > d.len() {
                if matches!(tag, 0x111 | 0x117 | 0x144 | 0x145 | 0x14a | 0x8769) {
                    l.whole &= place > 8 && !first;
                    l.reach = l.reach.max(place.saturating_add(bytes));
                }
                continue;
            }
            let list = || (0..count.min(65536)).filter_map(|k| if unit == 2 { t.u16(place + k * 2).map(usize::from) } else { t.u32(place + k * 4) }).collect::<Vec<_>>();
            if !matches!(tag, 0x103 | 0x111 | 0x112 | 0x117 | 0x144 | 0x145 | 0x14a | 0x201 | 0x202 | 0x8769) || !matches!(unit, 2 | 4) {
                continue;
            }
            let v = list();
            if bytes > 4 {
                l.spots.extend(place..place + bytes);
            }
            match tag {
                0x103 => kind = v.first().copied().unwrap_or(1),
                0x112 if first => l.turn = v.first().map_or(1, |&v| v as u16),
                0x111 | 0x144 => from = v,
                0x117 | 0x145 => sizes = v,
                0x201 => jpg = v.first().copied(),
                0x202 => long = v.first().copied(),
                0x14a | 0x8769 => left.extend(v.into_iter().map(|p| (p, false))),
                _ => {}
            }
        }
        if let (Some(p), Some(n)) = (jpg, long) {
            l.pictures.push(p..p.saturating_add(n));
        }
        if !from.is_empty() && from.len() == sizes.len() {
            let start = from.iter().copied().min().unwrap_or(0);
            let end = from.iter().zip(&sizes).map(|(a, b)| a.saturating_add(*b)).max().unwrap_or(0);
            let shown = matches!(kind, 6 | 7) && baseline(d.get(start..).unwrap_or(&[])).is_some();
            if shown {
                l.pictures.push(start..end);
            } else if end > start && l.main.as_ref().is_none_or(|m| m.len() < end - start) {
                l.main = Some(start..end);
            }
        } else if from.len() != sizes.len() {
            l.whole = false;
        }
        match t.u32(at + 2 + n * 12) {
            Some(0) | None => {}
            Some(next) => left.push((next, false)),
        }
    }
    Some(l)
}

fn fuji(d: &[u8]) -> Option<Layout> {
    if !d.starts_with(FUJI) {
        return None;
    }
    let v = |p: usize| d.get(p..p + 4).map(|b| u32::from_be_bytes(b.try_into().unwrap()) as usize);
    let (jpg, long, main, size) = (v(84)?, v(88)?, v(100)?, v(104)?);
    let picture = jpg..jpg.saturating_add(long);
    let whole = d.get(jpg..).is_some_and(|p| baseline(p).is_some()) && picture.end <= main;
    Some(Layout { main: Some(main..main.saturating_add(size)), pictures: vec![picture], spots: (0..16).chain(84..108).collect(), turn: 1, whole, ..Layout::default() })
}

fn boxes(d: &[u8]) -> Option<Layout> {
    let mut l = Layout { turn: 1, whole: true, ..Layout::default() };
    let mut p = 0;
    let mut names = Vec::new();
    while p < d.len() {
        let (Some(size), Some(name)) = (d.get(p..p + 4), d.get(p + 4..p + 8)) else {
            l.whole = false;
            break;
        };
        l.spots.extend(p..p + 8);
        let mut n = u32::from_be_bytes(size.try_into().unwrap()) as usize;
        if n == 1 {
            l.spots.extend(p + 8..(p + 16).min(d.len()));
            n = usize::try_from(u64::from_be_bytes(d.get(p + 8..p + 16)?.try_into().unwrap())).ok()?;
        }
        if n < 8 || !name.iter().all(|c| c.is_ascii_alphanumeric()) {
            l.whole = false;
            break;
        }
        if name == b"mdat" {
            l.main = Some(p..p.saturating_add(n));
        }
        if name == b"moov" {
            let inside = d.get(p..p.saturating_add(n)).unwrap_or(&[]);
            if let Some(t) = inside.windows(4).position(|w| w == b"CMT1").and_then(|k| tiff(&inside[k + 4..])) {
                l.turn = t.turn;
            }
        }
        names.push(name.to_vec());
        p = p.saturating_add(n);
    }
    l.whole &= d.get(8..12) == Some(b"crx ") && [b"ftyp", b"moov", b"mdat"].iter().all(|w| names.iter().any(|n| n == *w));
    Some(l)
}

fn layout(d: &[u8], ending: &str) -> Layout {
    let mut l = match ending {
        "raf" => fuji(d),
        "cr3" => boxes(d),
        _ => tiff(d),
    }
    .unwrap_or(Layout { turn: 1, spots: (0..108).collect(), ..Layout::default() });
    l.end = l.main.as_ref().map_or(0, |m| m.end);
    l.reach = l.pictures.iter().map(|p| p.end).fold(l.reach, usize::max);
    l.spots.retain(|&p| p < d.len());
    l
}

fn baseline(d: &[u8]) -> Option<(usize, usize, usize)> {
    if !d.starts_with(&[255, 216, 255]) {
        return None;
    }
    let (mut p, mut size) = (2, None);
    loop {
        let (&mark, &kind) = (d.get(p)?, d.get(p + 1)?);
        if mark != 255 {
            return None;
        }
        if kind == 255 {
            p += 1;
            continue;
        }
        let n = u16::from_be_bytes([*d.get(p + 2)?, *d.get(p + 3)?]) as usize;
        match kind {
            0xc0..=0xc2 => size = Some((u16::from_be_bytes([*d.get(p + 7)?, *d.get(p + 8)?]) as usize, u16::from_be_bytes([*d.get(p + 5)?, *d.get(p + 6)?]) as usize)),
            0xda => return size.filter(|s| s.0 > 0 && s.1 > 0).map(|(w, h)| (w, h, p + 2 + n)),
            0xc3 | 0xc5..=0xc7 | 0xc9..=0xcb | 0xcd..=0xcf | 0xd8 | 0xd9 => return None,
            _ => {}
        }
        p += 2 + n;
    }
}

fn found(d: &[u8], l: &Layout) -> Vec<(usize, usize, Range<usize>)> {
    let mut out = Vec::new();
    let mut p = 0;
    while let Some(k) = d[p..].windows(3).position(|w| w == [255, 216, 255]) {
        let at = p + k;
        let Some((w, h, scan)) = baseline(&d[at..]) else {
            p = at + 3;
            continue;
        };
        let known = l.pictures.iter().find(|r| r.start == at && r.end <= d.len() && r.end > at + scan).map(|r| r.end);
        let end = known.unwrap_or_else(|| {
            let mut q = at + scan;
            loop {
                match d[q..].iter().position(|&b| b == 255) {
                    Some(k) => q += k,
                    None => break d.len(),
                }
                match d.get(q + 1) {
                    Some(0xd9) => break q + 2,
                    None => break d.len(),
                    _ => q += 1,
                }
            }
        });
        out.push((w, h, at..end));
        p = end;
    }
    out.sort_by_key(|(w, h, _)| std::cmp::Reverse(w * h));
    out
}

fn opens(jpg: &[u8]) -> bool {
    crate::jpeg::Repairer::new(jpg.to_vec(), false).is_ok_and(|s| s.d.valid)
}

fn upright(jpg: Vec<u8>, turn: u16) -> Vec<u8> {
    if !(2..=8).contains(&turn) || jpg.windows(6).take(4096).any(|w| w == b"Exif\0\0") {
        return jpg;
    }
    let mut out = vec![255, 216, 255, 0xe1, 0, 34];
    out.extend(b"Exif\0\0MM\0*\0\0\0\x08\0\x01\x01\x12\0\x03\0\0\0\x01");
    out.extend(turn.to_be_bytes());
    out.extend([0; 6]);
    out.extend(&jpg[2..]);
    out
}

fn make(verdict: Verdict, output: Option<Vec<u8>>, note: impl Into<String>, detail: Detail) -> Mended {
    Mended { kind: "raw", verdict, output, note: note.into(), detail }
}

const STARTS: [&[u8]; 4] = [FUJI, b"II*\0\x08\0\0\0", b"MM\0*\0\0\0\x08", b"II*\0\x10\0\0\0CR\x02\0"];

fn flipped(src: &[u8], ending: &str, l: &Layout, cut: bool) -> Option<Vec<u8>> {
    let mut d = src.to_vec();
    for start in STARTS.iter().filter(|s| s.len() < src.len() && !src.starts_with(s)) {
        d[..start.len()].copy_from_slice(start);
        let v = layout(&d, ending);
        if v.sound(d.len()) && v.covers(d.len()) && v.tight(d.len()) {
            return Some(d);
        }
        d[..start.len()].copy_from_slice(&src[..start.len()]);
    }
    let (mut close, mut loose) = (Vec::new(), Vec::new());
    let mut spots = l.spots.clone();
    spots.sort_unstable();
    spots.dedup();
    for i in spots.into_iter().take(16384) {
        for bit in 0..8 {
            d[i] ^= 1 << bit;
            let v = layout(&d, ending);
            if v.sound(d.len()) && v.covers(d.len()) {
                if v.tight(d.len()) { &mut close } else { &mut loose }.push((i, 1u8 << bit));
            }
            d[i] ^= 1 << bit;
        }
    }
    let &(i, mask) = match (&close[..], &loose[..]) {
        ([one], _) => one,
        ([], [one]) if !cut => one,
        _ => return None,
    };
    d[i] ^= mask;
    Some(d)
}

fn headless(d: &[u8]) -> Option<(usize, usize, Vec<u8>)> {
    let mut p = 0;
    while let Some(k) = d.get(p..)?.windows(3).position(|w| w == [255, 0xdb, 0]) {
        let at = p + k;
        let mut jpg = vec![255, 216];
        jpg.extend(d[at..].iter().take(1 << 16));
        if let Some((w, h, scan)) = baseline(&jpg).filter(|s| s.0 * s.1 >= 100_000) {
            let from = at + scan - 2;
            let end = d[from..].windows(2).position(|w| w == [255, 0xd9]).map_or(d.len(), |k| from + k + 2);
            jpg.truncate(2);
            jpg.extend(&d[at..end]);
            if opens(&jpg) {
                return Some((w, h, jpg));
            }
        }
        p = at + 3;
    }
    None
}

fn blank(d: &[u8], l: &Layout) -> Option<usize> {
    let m = l.main.clone()?;
    let edge = m.len() / 20;
    let inner = d.get(m.start + edge..m.end - edge)?;
    let (mut most, mut run) = (0, 0);
    for &b in inner {
        run = if b == 0 { run + 1 } else { 0 };
        most = most.max(run);
    }
    (4000..inner.len() / 4).contains(&most).then_some(most)
}

fn rescue(d: &[u8], l: &Layout, lost: (String, String), left: f64) -> Mended {
    let pictures = found(d, l);
    let best = pictures.iter().filter(|p| opens(&d[p.2.clone()])).map(|p| p.0 * p.1).max().unwrap_or(0);
    let full = l.end.max(l.reach).saturating_add(4096);
    if left > 0.2 && best < 1_000_000 && l.end.max(l.reach) > d.len() && full < d.len().saturating_mul(6) {
        let mut out = d.to_vec();
        out.resize(full, 0);
        let detail = Detail { percent: Some(left), fixed: vec![format!("the first {} of the RAW photo, which can be opened again", percent(left))], lost: vec![lost], ..Detail::default() };
        return make(Verdict::Rebuilt, Some(out), "the part of the RAW photo that is left can be opened again", detail);
    }
    let mut part = None;
    for (w, h, r) in pictures.iter().take(3).filter(|p| p.0 * p.1 >= 100_000) {
        let jpg = &d[r.clone()];
        let name = format!("the JPG your camera keeps inside the RAW photo, {w} x {h}");
        if opens(jpg) {
            let detail = Detail { fixed: vec![name], lost: vec![lost], ..Detail::default() };
            return make(Verdict::Rebuilt, Some(upright(jpg.to_vec(), l.turn)), "the JPG inside the RAW photo was saved", detail);
        }
        if part.is_none() {
            let m = crate::mend::mend_named(jpg, "jpg");
            if let (Some(out), true) = (m.output, matches!(m.verdict, Verdict::Likely | Verdict::Rebuilt)) {
                let mut detail = m.detail;
                detail.fixed.insert(0, name);
                detail.lost.insert(0, lost.clone());
                part = Some(make(Verdict::Rebuilt, Some(upright(out, l.turn)), "the JPG inside the RAW photo was repaired and saved", detail));
            }
        }
    }
    if let (None, Some((w, h, jpg))) = (&part, headless(d)) {
        let detail = Detail { fixed: vec![format!("the JPG your camera keeps inside the RAW photo, {w} x {h}")], lost: vec![lost], ..Detail::default() };
        return make(Verdict::Rebuilt, Some(upright(jpg, l.turn)), "the JPG inside the RAW photo was saved", detail);
    }
    part.unwrap_or_else(|| {
        let why = format!("{}, and no JPG inside it could be saved", lost.1);
        make(Verdict::Broken, None, why.clone(), Detail { why, ..Detail::default() })
    })
}

pub(crate) fn mend(data: &[u8], ending: &str) -> Mended {
    let l = layout(data, ending);
    let len = data.len();
    let sound = l.sound(len);
    let cut = l.whole && l.end.max(l.reach) > len || ending == "cr3" && l.end > len;
    let mut out = data.to_vec();
    let mut fixed = Vec::new();
    if !sound || !l.covers(len) {
        match flipped(data, ending, &l, cut) {
            Some(d) => {
                let one = d.iter().zip(data).filter(|(a, b)| a != b).count() == 1;
                out = d;
                fixed.push(if one { "one flipped bit in the part that says where everything is" } else { "the start of the file" }.to_string());
            }
            None if cut => {
                let m = l.main.clone().unwrap_or(0..1);
                let left = (len.saturating_sub(m.start) as f64 / m.len().max(1) as f64).min(1.);
                let what = if left < 1. { format!("{} of the RAW data", percent(1. - left)) } else { "the very end of the file".into() };
                return rescue(data, &l, (what, "the file stops too early".into()), left);
            }
            None if !sound => return rescue(data, &l, ("the RAW data".into(), "the part that says where everything is in the file is too damaged".into()), 0.),
            None => {}
        }
    }
    let l = layout(&out, ending);
    let mut spoiled = false;
    for (w, h, r) in found(&out, &l).into_iter().take(3) {
        if opens(&out[r.clone()]) {
            continue;
        }
        let m = crate::mend::mend_named(&out[r.clone()], "jpg");
        match m.output {
            Some(o) if o.len() == r.len() && m.verdict == Verdict::Likely && opens(&o) => {
                out[r].copy_from_slice(&o);
                fixed.push(format!("the {w} x {h} JPG inside it"));
            }
            _ => spoiled = true,
        }
    }
    let seen = "the RAW data itself has no checksum, so a wrong bit in there cannot be seen";
    if !fixed.is_empty() {
        let why = if spoiled { "one of the JPGs inside it is still damaged" } else { seen };
        return make(Verdict::Likely, Some(out), "it opens again", Detail { fixed, why: why.into(), ..Detail::default() });
    }
    if let Some(n) = blank(&out, &l).filter(|_| ending != "cr3") {
        let m = rescue(&out, &l, ("a piece of the RAW data".into(), format!("{} KB in the middle of it is blank", n / 1000)), 0.);
        return make(Verdict::Unsure, m.output, "a piece in the middle of the RAW data is blank, so part of the photo may be missing", m.detail);
    }
    if spoiled {
        return make(Verdict::Unsure, None, "the RAW data is all there, but a JPG inside it is damaged", Detail::default());
    }
    make(Verdict::Healthy, None, format!("nothing wrong was found; {seen}"), Detail::default())
}
