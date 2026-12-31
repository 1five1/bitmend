use crate::detail::{percent, Detail};
use crate::fit::{broken, flipped, healthy, only, part, saved};
use crate::mend::{Mended, Verdict};

mod strip;

struct File<'a> {
    d: &'a [u8],
    big: bool,
}

impl File<'_> {
    fn half(&self, p: usize) -> Option<usize> {
        let b = self.d.get(p..p.checked_add(2)?)?.try_into().ok()?;
        Some(if self.big { u16::from_be_bytes(b) } else { u16::from_le_bytes(b) } as usize)
    }
    fn long(&self, p: usize) -> Option<usize> {
        let b = self.d.get(p..p.checked_add(4)?)?.try_into().ok()?;
        Some(if self.big { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) } as usize)
    }
}

pub(crate) fn looks(d: &[u8]) -> bool {
    let far = |m: &[u8; 4]| d.iter().zip(m).map(|(a, b)| (a ^ b).count_ones()).sum::<u32>();
    if d.len() < 64 || far(b"II*\0").min(far(b"MM\0*")) > 1 {
        return false;
    }
    let f = File { d, big: far(b"MM\0*") <= 1 };
    far(b"II*\0").min(far(b"MM\0*")) == 0 || f.long(4).and_then(|p| f.half(p)).is_some_and(|n| (4..200).contains(&n))
}

#[derive(Default)]
struct Page {
    pieces: Vec<(usize, usize)>,
    from: usize,
    sizes: usize,
    wide: [usize; 2],
    exact: bool,
    pack: usize,
    whole: Vec<usize>,
    row: usize,
    step: usize,
    smooth: bool,
}

#[derive(Default)]
struct Book {
    pages: Vec<Page>,
    spots: Vec<usize>,
    core: Vec<usize>,
    exact: bool,
    whole: bool,
}

fn one(v: &[usize], or: usize) -> usize {
    v.first().copied().unwrap_or(or)
}

fn page(f: &File, at: usize, n: usize, spots: &mut Vec<usize>) -> Option<Page> {
    let mut tags: Vec<(usize, Vec<usize>, usize, usize)> = Vec::with_capacity(n);
    let (mut exact, mut before) = (true, 0);
    for e in (0..n).map(|k| at + 2 + 12 * k) {
        let (tag, form, count) = (f.half(e)?, f.half(e + 2)?, f.long(e + 4)?);
        exact &= tag > before && (1..=13).contains(&form) && count > 0;
        before = tag;
        let unit = [0, 1, 1, 2, 4, 8, 1, 1, 2, 4, 8, 4, 8, 4].get(form).copied().unwrap_or(0);
        if unit == 0 {
            continue;
        }
        let bytes = count.checked_mul(unit)?;
        let place = if bytes <= 4 { e + 8 } else { f.long(e + 8)? };
        if place.checked_add(bytes)? > f.d.len() {
            exact = false;
            if matches!(tag, 273 | 279 | 324 | 325) {
                return None;
            }
            continue;
        }
        if !(254..=339).contains(&tag) || !matches!(form, 3 | 4) || count > 1 << 22 {
            exact &= !matches!(tag, 256..=259 | 262 | 273 | 277 | 278 | 279 | 322..=325);
            continue;
        }
        let list: Vec<usize> = (0..count).map_while(|k| if unit == 2 { f.half(place + 2 * k) } else { f.long(place + 4 * k) }).collect();
        if bytes > 4 && matches!(tag, 258 | 273 | 279 | 324 | 325) && spots.len() < 1 << 16 {
            spots.extend(place..place + bytes.min(1 << 15));
        }
        tags.push((tag, list, place, unit));
    }
    let find = |tag: usize| tags.iter().find(|t| t.0 == tag);
    let get = |tag: usize| find(tag).map_or(&[][..], |t| &t.1);
    let (wide, high) = (one(get(256), 0), one(get(257), 0));
    let (pack, parts, planes) = (one(get(259), 1), one(get(277), 1), one(get(284), 1));
    let bits = get(258);
    let depth = one(bits, 1);
    if wide == 0 || high == 0 || wide > 1 << 20 || high > 1 << 20 || !matches!(planes, 1 | 2) || !(1..=64).contains(&parts) {
        return None;
    }
    exact &= matches!(depth, 1 | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 24 | 32 | 64) && (bits.is_empty() || bits.len() == parts || bits.len() == 1) && bits.iter().all(|&b| b == depth || bits.len() == 3)
        && matches!(pack, 1..=8 | 32766 | 32773 | 32809 | 32946 | 34661 | 34712 | 34925 | 34887 | 50000 | 50001 | 50002)
        && get(262).first().is_some_and(|p| matches!(p, 0..=6 | 8..=10 | 32803 | 32844 | 32845 | 34892))
        && matches!(one(get(296), 2), 1..=3) && (1..=8).contains(&one(get(274), 1)) && matches!(one(get(317), 1), 1..=3) && matches!(one(get(266), 1), 1 | 2);
    let tiled = find(324).is_some();
    let (from, sizes) = if tiled { (find(324)?, find(325)?) } else { (find(273)?, find(279)?) };
    if from.1.len() != sizes.1.len() || from.1.is_empty() {
        return None;
    }
    let each = if planes == 1 { parts } else { 1 };
    let row = |w: usize| (w * each * depth).div_ceil(8);
    let rows = one(get(278), high).clamp(1, high);
    let (tw, th) = (one(get(322), 0), one(get(323), 0));
    let count = if tiled { wide.div_ceil(tw.max(1)) * high.div_ceil(th.max(1)) } else { high.div_ceil(rows) } * if planes == 2 { parts } else { 1 };
    exact &= count == from.1.len() && (!tiled || tw % 16 == 0 && th % 16 == 0 && tw * th > 0) && (get(278).is_empty() || one(get(278), 0) > 0);
    let whole = |k: usize| if tiled { row(tw) * th } else { row(wide) * rows.min(high - (k % high.div_ceil(rows)) * rows) };
    let pieces: Vec<(usize, usize)> = from.1.iter().copied().zip(sizes.1.iter().copied()).collect();
    if pack == 1 && one(get(262), 0) != 6 {
        exact &= pieces.iter().enumerate().all(|(k, p)| p.1 == whole(k));
    } else {
        exact &= pieces.iter().enumerate().all(|(k, p)| p.1 > 0 && p.1 <= 2 * whole(k) + 1024);
    }
    exact &= pieces.iter().all(|p| p.0 >= 8 && p.0 + p.1 <= f.d.len());
    let mut order = pieces.clone();
    order.sort_unstable();
    exact &= order.windows(2).all(|w| w[0].0 + w[0].1 <= w[1].0);
    let plain = one(get(266), 1) == 1 && matches!(one(get(317), 1), 1 | 2);
    Some(Page {
        whole: (0..pieces.len()).map(whole).collect(),
        row: if tiled { row(tw) } else { row(wide) }.max(1),
        step: (each * depth).div_ceil(8),
        smooth: one(get(317), 1) == 2 && depth == 8,
        pack: if plain { pack } else { 0 },
        pieces,
        from: from.2,
        sizes: sizes.2,
        wide: [from.3, sizes.3],
        exact,
    })
}

fn book(d: &[u8]) -> Option<Book> {
    let big = match d.get(..4)? {
        b"II*\0" => false,
        b"MM\0*" => true,
        _ => return None,
    };
    let f = File { d, big };
    let mut b = Book { spots: (0..8).collect(), core: (0..8).collect(), exact: true, whole: true, ..Book::default() };
    let (mut at, mut seen) = (f.long(4)?, Vec::new());
    while at != 0 {
        if seen.contains(&at) || seen.len() > 4096 {
            b.exact = false;
            break;
        }
        seen.push(at);
        let Some(n) = f.half(at).filter(|&n| (4..=256).contains(&n) && at >= 8 && at + 6 + 12 * n <= d.len()) else {
            (b.exact, b.whole) = (false, false);
            break;
        };
        if b.spots.len() < 1 << 16 {
            b.spots.extend(at..at + 6 + 12 * n);
        }
        if b.core.len() < 1 << 13 {
            b.core.extend(at..at + 6 + 12 * n);
        }
        match page(&f, at, n, &mut b.spots) {
            Some(p) => {
                b.exact &= p.exact;
                b.pages.push(p);
            }
            None => (b.exact, b.whole) = (false, false),
        }
        at = f.long(at + 2 + 12 * n)?;
    }
    (!seen.is_empty()).then_some(b)
}

fn odd(p: &Page) -> Vec<usize> {
    let next = |k: usize| p.pieces[k].0 + p.pieces[k].1 + p.pieces[k].1 % 2;
    let mut list: Vec<usize> = (0..p.pieces.len().saturating_sub(1)).filter(|&k| next(k).abs_diff(p.pieces[k + 1].0) > 1).flat_map(|k| [k, k + 1]).take(32).collect();
    list.extend([0, p.pieces.len() - 1]);
    list.iter().flat_map(|k| (p.from + p.wide[0] * k..p.from + p.wide[0] * (k + 1)).chain(p.sizes + p.wide[1] * k..p.sizes + p.wide[1] * (k + 1))).collect()
}

fn ends(b: &Book) -> usize {
    b.pages.iter().flat_map(|p| &p.pieces).map(|p| p.0.saturating_add(p.1)).max().unwrap_or(0)
}

fn write(out: &mut [u8], at: usize, unit: usize, v: usize) {
    let big = out[0] == b'M';
    if unit == 2 {
        out[at..at + 2].copy_from_slice(&if big { (v as u16).to_be_bytes() } else { (v as u16).to_le_bytes() });
    } else {
        out[at..at + 4].copy_from_slice(&if big { (v as u32).to_be_bytes() } else { (v as u32).to_le_bytes() });
    }
}

fn strips(d: &[u8], b: &Book) -> Mended {
    let pages: Vec<&Page> = b.pages.iter().filter(|p| strip::known(p.pack)).collect();
    if pages.is_empty() {
        return healthy("tiff");
    }
    let sealed = pages.len() == b.pages.len() && pages.iter().all(|p| strip::FLATE.contains(&p.pack));
    let mut out = d.to_vec();
    let (mut fixed, mut lost, mut all, mut torn) = (0, 0, 0, false);
    for p in pages {
        for (k, &(at, n)) in p.pieces.iter().enumerate() {
            let size = p.whole[k];
            all += size;
            let (mut plain, good) = strip::open(p.pack, &d[at..at + n], size);
            if good {
                continue;
            }
            if let Some((i, mask)) = strip::fix(p.pack, &d[at..at + n], size, p.row, p.step, p.smooth) {
                out[at + i] ^= mask;
                fixed += 1;
                continue;
            }
            if p.wide != [4, 4] || fixed + 1 > p.pieces.len() {
                torn = true;
                continue;
            }
            plain.truncate(size);
            lost += size - plain.len() / 2;
            plain.resize(size, 0);
            let new = strip::close(p.pack, &plain);
            if out.len() % 2 == 1 {
                out.push(0);
            }
            let to = out.len();
            write(&mut out, p.from + 4 * k, 4, to);
            write(&mut out, p.sizes + 4 * k, 4, new.len());
            out.extend_from_slice(&new);
        }
    }
    if torn && fixed == 0 && lost == 0 {
        return broken("tiff", "part of the picture is damaged");
    }
    if lost > 0 {
        let p = 1. - lost as f64 / all as f64;
        let detail = Detail { percent: Some(p), fixed: vec![format!("{} of the picture", percent(p))], lost: vec![(format!("{} of the picture", percent(1. - p)), "that piece is too damaged to read".into())], sort: "partly", ..Detail::default() };
        return saved("tiff", out, "the good parts of the picture were kept, and it opens again", detail);
    }
    if fixed > 0 {
        let note = if sealed { "its checksums are right again" } else { "the damaged pieces can be read again" };
        return Mended { output: Some(out), ..Mended::plain("tiff", if sealed { Verdict::Proven } else { Verdict::Likely }, note) };
    }
    if sealed { Mended::plain("tiff", Verdict::Healthy, "its checksums are right") } else { healthy("tiff") }
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    let now = book(d);
    if let Some(b) = now.as_ref().filter(|b| b.exact) {
        return strips(d, b);
    }
    let mut places = now.as_ref().map_or_else(|| (0..8).collect(), |b| b.spots.clone());
    let heavy = now.as_ref().map_or(0, |b| b.pages.iter().map(|p| p.pieces.len()).sum::<usize>());
    if places.len() * (heavy + 64) > 1 << 20 {
        places = now.as_ref().map_or_else(Vec::new, |b| b.core.iter().copied().chain(b.pages.iter().flat_map(odd)).collect());
    }
    if places.len() * (heavy + 64) < 1 << 24 {
        if let Some(out) = only(d, places.into_iter(), |t| book(t).is_some_and(|b| b.exact)) {
            let next = book(&out).map(|b| strips(&out, &b));
            return next.filter(|m| m.output.is_some()).unwrap_or_else(|| flipped("tiff", out));
        }
    }
    let Some(b) = now.filter(|b| !b.pages.is_empty()) else {
        let late = d.get(4..8).is_some_and(|_| File { d, big: d[0] == b'M' }.long(4).is_some_and(|p| p >= d.len()));
        return broken("tiff", if late { "the part that says how the picture is stored was at the end, and the file stops before it" } else { "the part that says how the picture is stored is damaged" });
    };
    let end = ends(&b);
    if b.whole && end <= d.len() {
        return healthy("tiff");
    }
    if b.whole && end > d.len() && end < d.len().saturating_mul(20) {
        let all: usize = b.pages.iter().flat_map(|p| &p.pieces).map(|p| p.1).sum();
        let kept: usize = b.pages.iter().flat_map(|p| &p.pieces).map(|p| d.len().saturating_sub(p.0).min(p.1)).sum();
        let mut out = d.to_vec();
        out.resize(end, 0);
        return saved("tiff", out, "the part of the picture that is left opens again", part(kept, all, "picture"));
    }
    let mut out = d.to_vec();
    let mut fixed = 0;
    for p in b.pages.iter().filter(|p| !p.exact && p.pieces.len() > 2) {
        let good = |k: usize| p.pieces[k].0 >= 8 && p.pieces[k].0 + p.pieces[k].1 <= d.len() && p.pieces[k].1 > 0;
        for k in 0..p.pieces.len() {
            let left = (k > 0).then(|| p.pieces[k - 1]).filter(|q| good(k - 1) && q.1 > 0);
            if good(k) {
                continue;
            }
            let Some(from) = left.map(|q| q.0 + q.1) else { continue };
            let size = p.pieces.get(k + 1).filter(|_| good(k + 1)).map(|n| n.0.saturating_sub(from));
            for (place, unit, v) in [(p.from, p.wide[0], Some(from)), (p.sizes, p.wide[1], size)] {
                let Some(v) = v else { continue };
                write(&mut out, place + unit * k, unit, v);
            }
            fixed += 1;
        }
    }
    if fixed > 0 && book(&out).is_some_and(|b| b.exact) {
        let detail = Detail { percent: Some(1.), fixed: vec![format!("{} of the picture", percent(1.))], why: "the list that says where each strip is was damaged, so it was worked out again".into(), sort: "full", ..Detail::default() };
        return saved("tiff", out, "the list of strips was damaged, and it was worked out again", detail);
    }
    broken("tiff", "the part that says how the picture is stored is damaged")
}
