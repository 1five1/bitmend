mod boxes;
mod preview;
use crate::detail::{percent, Detail};
use crate::hevc;
use crate::mend::{Mended, Verdict};
use boxes::{Atom, Scan, Tag};
use std::collections::BTreeMap;
use std::ops::Range;

type Patch = (usize, u8);
fn be(d: &[u8], p: usize, n: usize) -> Option<usize> {
    let mut v = 0usize;
    for &b in d.get(p..p.checked_add(n)?)? {
        v = v.checked_mul(256)?.checked_add(b as usize)?
    }
    Some(v)
}

pub(crate) fn recognize(d: &[u8]) -> Option<&'static str> {
    if d.len() < 16 || d[4..8].iter().zip(b"ftyp").filter(|(a, b)| a != b).count() > 1 {
        return None;
    }
    let end = be(d, 0, 4)?.min(128).min(d.len());
    let brands = std::iter::once(&d[8..12]).chain(d[16..end.max(16)].chunks_exact(4));
    let mut generic = false;
    for name in brands {
        match name {
            b"avif" | b"avis" => return Some("avif"),
            b"heic" | b"heix" | b"hevc" | b"hevx" | b"heim" | b"heis" => return Some("heic"),
            b"mif1" | b"msf1" => generic = true,
            _ => {}
        }
    }
    if generic {
        for name in d.windows(4).take(65536) {
            if name == b"hvcC" {
                return Some("heic");
            }
            if name == b"av1C" {
                return Some("avif");
            }
        }
    }
    None
}

struct Reader<'a> {
    d: &'a [u8],
    p: usize,
    end: usize,
}

#[derive(Clone, Copy)]
struct Field {
    at: usize,
    n: usize,
    v: usize,
}

impl Field {
    fn suggest(self, s: &mut Scan, d: &[u8], v: usize) {
        if self.n > 0 && (self.n >= 8 || (v as u64) < 1u64 << (8 * self.n)) {
            s.suggest(d, self.at, &(v as u64).to_be_bytes()[8 - self.n..])
        }
    }
}
impl<'a> Reader<'a> {
    fn new(d: &'a [u8], a: &Atom) -> Self {
        Self {
            d,
            p: a.body,
            end: a.end,
        }
    }
    fn field(&mut self, n: usize) -> Option<Field> {
        if n > 8 || self.p + n > self.end {
            return None;
        }
        let f = Field {
            at: self.p,
            n,
            v: be(self.d, self.p, n)?,
        };
        self.p += n;
        Some(f)
    }
    fn read(&mut self, n: usize) -> Option<usize> {
        Some(self.field(n)?.v)
    }
    fn version(&mut self) -> Option<usize> {
        Some(self.read(4)? >> 24)
    }
    fn finish(self) -> Option<()> {
        (self.p == self.end).then_some(())
    }
}

struct Extent {
    origin: usize,
    base: Field,
    off: Field,
    len: Field,
    region: Range<usize>,
}

struct Item<'a> {
    id: usize,
    ty: Tag,
    extents: Vec<Extent>,
    properties: Vec<(&'a Atom, bool)>,
    refs: Vec<(Tag, usize)>,
    good: bool,
}
type Items<'a> = BTreeMap<usize, Item<'a>>;

impl Item<'_> {
    fn prop(&self, t: &Tag) -> Option<&Atom> {
        self.properties
            .iter()
            .find(|(a, _)| a.tag == *t)
            .map(|p| p.0)
    }
    fn shape(&self, d: &[u8]) -> Option<(usize, usize)> {
        let b = self.prop(b"ispe")?.contents(d);
        let mut size = (be(b, 4, 4)?, be(b, 8, 4)?);
        if size.0 == 0 || size.1 == 0 || b.len() != 12 {
            return None;
        }
        if let Some(c) = self.prop(b"clap") {
            let b = c.contents(d);
            size = (
                be(b, 0, 4)?.checked_div(be(b, 4, 4)?)?,
                be(b, 8, 4)?.checked_div(be(b, 12, 4)?)?,
            )
        }
        Some(size)
    }
    fn data<'a>(&self, d: &'a [u8]) -> Option<std::borrow::Cow<'a, [u8]>> {
        if self.extents.len() == 1 {
            return Some(std::borrow::Cow::Borrowed(
                d.get(self.extents[0].region.clone())?,
            ));
        }
        let mut bytes = vec![];
        for e in &self.extents {
            let part = d.get(e.region.clone())?;
            if bytes.len() + part.len() > d.len() {
                return None;
            }
            bytes.extend_from_slice(part)
        }
        Some(std::borrow::Cow::Owned(bytes))
    }
}

fn inventory<'a>(d: &[u8], m: &'a Atom) -> Option<(usize, Items<'a>)> {
    let mut r = Reader::new(d, m.child(b"pitm")?);
    let width = if r.version()? == 0 { 2 } else { 4 };
    let primary = r.read(width)?;
    r.finish()?;
    let info = m.child(b"iinf")?;
    let mut r = Reader::new(d, info);
    let width = if r.version()? == 0 { 2 } else { 4 };
    let mut items = BTreeMap::new();
    if r.read(width)? != info.children.len() {
        return None;
    }
    for entry in &info.children {
        if entry.tag != *b"infe" {
            return None;
        }
        let mut r = Reader::new(d, entry);
        let v = r.version()?;
        let id = r.read(if v == 3 { 4 } else { 2 })?;
        r.read(2)?;
        let ty = if v >= 2 {
            (r.read(4)? as u32).to_be_bytes()
        } else {
            *b"mime"
        };
        if items
            .insert(
                id,
                Item {
                    id,
                    ty,
                    extents: vec![],
                    properties: vec![],
                    refs: vec![],
                    good: false,
                },
            )
            .is_some()
        {
            return None;
        }
    }
    let props = m.child(b"iprp")?;
    let pool = &props.child(b"ipco")?.children;
    for a in props.children.iter().filter(|a| a.tag == *b"ipma") {
        let mut r = Reader::new(d, a);
        let flags = r.read(4)?;
        let id_width = if flags >> 24 == 0 { 2 } else { 4 };
        let n = 1 + (flags & 1);
        let mask = 1 << (8 * n - 1);
        for _ in 0..r.read(4)? {
            let item = items.get_mut(&r.read(id_width)?)?;
            for _ in 0..r.read(1)? {
                let raw = r.read(n)?;
                let index = raw & (mask - 1);
                if index > 0 {
                    item.properties
                        .push((pool.get(index - 1)?, raw & mask != 0))
                }
            }
        }
        r.finish()?;
    }
    if let Some(refs) = m.child(b"iref") {
        let n = if *d.get(refs.body)? == 0 { 2 } else { 4 };
        for a in &refs.children {
            let mut r = Reader::new(d, a);
            let id = r.read(n)?;
            for _ in 0..r.read(2)? {
                let target = r.read(n)?;
                if !items.contains_key(&target) || target == id {
                    return None;
                }
                items.get_mut(&id)?.refs.push((a.tag, target))
            }
            r.finish()?;
        }
    }
    let mut r = Reader::new(d, m.child(b"iloc")?);
    let version = r.version()?;
    if version > 2 {
        return None;
    }
    let widths = r.read(2)?;
    let (off, len, base, index) = (
        widths >> 12,
        widths >> 8 & 15,
        widths >> 4 & 15,
        widths & 15,
    );
    let n = if version == 2 { 4 } else { 2 };
    for _ in 0..r.read(n)? {
        let item = items.get_mut(&r.read(n)?)?;
        let method = if version > 0 { r.read(2)? & 15 } else { 0 };
        let origin = match method {
            0 => 0,
            1 => m.child(b"idat")?.body,
            _ => return None,
        };
        if r.read(2)? != 0 {
            return None;
        }
        let base = r.field(base)?;
        let count = r.read(2)?;
        if count > 16384 {
            return None;
        }
        for _ in 0..count {
            if version > 0 {
                r.read(index)?;
            }
            let off = r.field(off)?;
            let len = r.field(len)?;
            let start = origin.saturating_add(base.v).saturating_add(off.v);
            let end = if len.v == 0 {
                d.len()
            } else {
                start.saturating_add(len.v)
            };
            item.extents.push(Extent {
                origin,
                base,
                off,
                len,
                region: start..end,
            })
        }
    }
    r.finish()?;
    items.get(&primary)?;
    Some((primary, items))
}

fn nal(mut b: &[u8], width: usize) -> bool {
    let mut picture = false;
    while !b.is_empty() {
        let Some(n) = be(b, 0, width) else {
            return false;
        };
        if n < 2 || n > b.len() - width {
            return false;
        }
        let unit = &b[width..width + n];
        if unit[0] & 128 != 0 || unit[1] & 7 == 0 {
            return false;
        }
        picture |= unit[0] >> 1 <= 31;
        b = &b[width + n..];
    }
    picture
}

fn obu(b: &[u8]) -> Option<()> {
    let mut p = 0;
    let mut picture = false;
    while p < b.len() {
        let tag = b[p];
        let unit = tag >> 3 & 15;
        if tag & 129 != 0 || !matches!(unit, 1..=8 | 15) {
            return None;
        }
        p += 1;
        if tag & 4 != 0 {
            if b.get(p)? & 7 != 0 {
                return None;
            }
            p += 1
        }
        let mut n = b.len() - p;
        if tag & 2 != 0 {
            let mut len = 0u64;
            for i in 0..8 {
                let x = *b.get(p)?;
                p += 1;
                len |= u64::from(x & 127) << (i * 7);
                if x & 128 == 0 {
                    break;
                }
                if i == 7 {
                    return None;
                }
            }
            n = usize::try_from(len).ok()?;
        }
        if n > b.len() - p || (n == 0 && !matches!(unit, 2 | 15)) || (unit == 2 && n != 0) {
            return None;
        }
        picture |= matches!(unit, 3 | 6);
        p += n
    }
    picture.then_some(())
}

fn check_item(d: &[u8], item: &Item, items: &Items) -> Option<()> {
    let data = item.data(d)?;
    match &item.ty {
        b"hvc1" | b"hev1" => {
            item.shape(d)?;
            let config = item.prop(b"hvcC")?.contents(d);
            let width = 1 + (*config.get(21)? as usize & 3);
            nal(&data, width).then_some(())
        }
        b"av01" => {
            item.shape(d)?;
            if item.prop(b"av1C")?.contents(d).len() < 4 {
                return None;
            }
            obu(&data)
        }
        b"grid" => {
            let n = if data.get(1)? & 1 != 0 { 4 } else { 2 };
            let rows = *data.get(2)? as usize + 1;
            let cols = *data.get(3)? as usize + 1;
            let tiles = item
                .refs
                .iter()
                .filter(|x| x.0 == *b"dimg")
                .collect::<Vec<_>>();
            if tiles.len() != rows * cols || data.len() != 4 + 2 * n || data[0] != 0 {
                return None;
            }
            let dimensions = (be(&data, 4, n)?, be(&data, 4 + n, n)?);
            let prop = item.prop(b"ispe")?.contents(d);
            if dimensions != (be(prop, 4, 4)?, be(prop, 8, 4)?) {
                return None;
            }
            for (_, id) in tiles {
                if !matches!(&items.get(id)?.ty, b"hvc1" | b"hev1" | b"av01") {
                    return None;
                }
            }
            Some(())
        }
        b"iden" if item.refs.iter().any(|x| x.0 == *b"dimg") => Some(()),
        _ => Some(()),
    }
}

fn evaluate<'a>(d: &[u8], root: &'a Atom, s: &mut Scan) -> Option<(usize, Items<'a>)> {
    let meta = root.child(b"meta")?;
    let (primary, mut items) = inventory(d, meta)?;
    let mut media: Vec<_> = root
        .children
        .iter()
        .filter(|a| a.tag == *b"mdat")
        .map(|a| a.body..a.end)
        .collect();
    if let Some(idat) = meta.child(b"idat") {
        media.push(idat.body..idat.end)
    }
    media.sort_by_key(|r| r.start);
    let mut total = 0usize;
    let mut starts = std::collections::BTreeSet::new();
    let mut ends = std::collections::BTreeSet::new();
    for r in &media {
        starts.insert(r.start);
        ends.insert(r.end);
    }
    for item in items.values() {
        for e in &item.extents {
            starts.insert(e.region.end);
            ends.insert(e.region.start);
        }
    }
    let mut good = vec![];
    for item in items.values() {
        let mut inside = true;
        for e in &item.extents {
            let j = media.partition_point(|r| r.start <= e.region.start);
            let fits = j != 0
                && media[j - 1].end >= e.region.end
                && e.region.start < e.region.end
                && (e.origin == 0 || e.origin == media[j - 1].start);
            inside &= fits;
            if fits {
                total = total.checked_add(e.region.len())?
            }
        }
        if total > d.len().saturating_mul(2) {
            return None;
        }
        if inside
            && check_item(d, item, &items).is_some()
            && (!item.extents.is_empty() || item.ty == *b"iden")
        {
            good.push(item.id);
            continue;
        }
        if s.trial {
            continue;
        }
        for e in &item.extents {
            let x = e.region.start;
            let y = e.region.end;
            for p in [
                starts.range(..=x).next_back(),
                starts.range(x..).next(),
                ends.range(..=y).next_back(),
                ends.range(y..).next(),
            ]
            .into_iter()
            .flatten()
            {
                if let Some(v) = p.checked_sub(x) {
                    e.len.suggest(s, d, v)
                }
                if let Some(v) = p.checked_sub(e.origin) {
                    if let Some(a) = v.checked_sub(e.off.v) {
                        e.base.suggest(s, d, a)
                    }
                    if let Some(a) = v.checked_sub(e.base.v) {
                        e.off.suggest(s, d, a)
                    }
                }
            }
            if let Some(&p) = ends
                .range((std::ops::Bound::Excluded(x), std::ops::Bound::Unbounded))
                .next()
            {
                e.len.suggest(s, d, p - x)
            }
        }
    }
    for id in good {
        items.get_mut(&id)?.good = true
    }
    Some((primary, items))
}

fn consistent(d: &[u8], root: &Atom, s: &Scan, primary: usize, items: &Items) -> bool {
    if s.damaged || !items.values().all(|i| i.good) {
        return false;
    }
    let Some(ftyp) = root.child(b"ftyp") else {
        return false;
    };
    let Some(meta) = root.child(b"meta") else {
        return false;
    };
    let Some(handler) = meta.child(b"hdlr") else {
        return false;
    };
    ftyp.start == 0
        && ftyp.contents(d).len() >= 8
        && handler.contents(d).get(8..12) == Some(b"pict")
        && matches!(
            &items[&primary].ty,
            b"hvc1" | b"hev1" | b"av01" | b"grid" | b"iden" | b"iovl" | b"jpeg"
        )
}

fn valid(d: &[u8]) -> bool {
    let mut scan = Scan::default();
    scan.trial = true;
    let root = scan.parse(d);
    evaluate(d, &root, &mut scan).is_some_and(|(p, items)| consistent(d, &root, &scan, p, &items))
}

struct Tile {
    id: usize,
    region: Range<usize>,
    width: usize,
    heads: hevc::Heads,
    config: usize,
}

fn heads(d: &[u8], a: &Atom) -> Option<(hevc::Heads, usize)> {
    let c = a.contents(d);
    let mut h = hevc::Heads::default();
    let mut at = 23;
    for _ in 0..*c.get(22)? {
        let n = be(c, at + 1, 2)?;
        at += 3;
        for _ in 0..n {
            let long = be(c, at, 2)?;
            h.add(c.get(at + 2..at + 2 + long)?);
            at += 2 + long;
        }
    }
    Some((h, 1 + (*c.get(21)? as usize & 3)))
}

fn grid(d: &[u8], items: &Items, main: &Item) -> Option<Vec<u8>> {
    let first = main.refs.iter().find(|r| r.0 == *b"dimg")?.1;
    let size = |i: &Item| { let b = i.prop(b"ispe")?.contents(d); Some((be(b, 4, 4)?, be(b, 8, 4)?)) };
    let ((w, h), (tw, th)) = (size(main)?, size(items.get(&first)?)?);
    let (cols, rows) = (w.div_ceil(tw.max(1)), h.div_ceil(th.max(1)));
    let count = main.refs.iter().filter(|r| r.0 == *b"dimg").count();
    let long = main.extents.first()?.region.len();
    if cols * rows != count || !(1..=256).contains(&cols) || !(1..=256).contains(&rows) || !matches!(long, 8 | 12) {
        return None;
    }
    let n = if long == 12 { 4 } else { 2 };
    let mut out = vec![0, (long == 12) as u8, rows as u8 - 1, cols as u8 - 1];
    for v in [w, h] {
        out.extend_from_slice(&(v as u64).to_be_bytes()[8 - n..]);
    }
    Some(out)
}

fn tiles<'a>(d: &[u8], items: &Items<'a>, primary: usize) -> Vec<Tile> {
    let main = &items[&primary];
    let list: Vec<usize> = if main.ty == *b"grid" { main.refs.iter().filter(|r| r.0 == *b"dimg").map(|r| r.1).collect() } else { vec![primary] };
    let mut known: BTreeMap<usize, Option<(hevc::Heads, usize)>> = BTreeMap::new();
    list.iter()
        .filter_map(|id| {
            let item = items.get(id).filter(|i| matches!(&i.ty, b"hvc1" | b"hev1") && i.extents.len() == 1)?;
            let config = item.prop(b"hvcC")?;
            let (heads, width) = known.entry(config.body).or_insert_with(|| heads(d, config)).clone()?;
            Some(Tile { id: *id, region: item.extents[0].region.clone(), width, heads, config: config.body })
        })
        .collect()
}

fn state(d: &[u8], t: &Tile) -> hevc::Read {
    d.get(t.region.clone()).map_or(hevc::Read::Torn(0), |b| hevc::picture(&t.heads, b, t.width))
}

fn single(d: &[u8], t: &Tile) -> Option<(usize, u8)> {
    let b = d.get(t.region.clone())?;
    let (at, mask) = hevc::single(&t.heads, b, t.width)?;
    Some((t.region.start + at, mask))
}

fn rebuild(d: &[u8], root: &Atom, primary: usize, items: &Items, kind: &'static str) -> Option<Mended> {
    let list = tiles(d, items, primary);
    let good = crate::sums::shared_over(&list, |t| state(d, t));
    let torn: Vec<usize> = (0..list.len()).filter(|&k| matches!(good[k], hevc::Read::Torn(_))).collect();
    let main = &items[&primary];
    let plan = if main.ty == *b"grid" && main.extents.len() == 1 && !main.good { Some(grid(d, items, main)?) } else { None };
    if torn.is_empty() && plan.is_none() {
        return None;
    }
    let mut out = d.to_vec();
    let (mut fixed, mut lost, mut patched, mut made, mut why) = (0, 0., 0, Vec::new(), "");
    let across = if main.ty == *b"grid" { plan.as_ref().map_or_else(|| main.data(d).and_then(|g| g.get(3).copied()), |g| Some(g[3]))? as usize + 1 } else { 1 };
    let mut extra: Vec<u8> = Vec::new();
    let mut moves: Vec<(&Extent, usize, usize)> = Vec::new();
    let base = d.len() + 8;
    for &k in &torn {
        let t = &list[k];
        let blank = d.get(t.region.start.min(d.len())..t.region.end.min(d.len()))?;
        let spot = hevc::spoiled(blank.get(t.width..).unwrap_or(&[])).map(|p| p + t.width);
        if spot.is_none() && t.region.end <= d.len() {
            if let Some((at, mask)) = single(d, t) {
                out[at] ^= mask;
                fixed += 1;
                continue;
            }
        }
        let limit = match spot {
            Some(p) => p,
            None if t.region.end > d.len() => blank.len(),
            None => return Some(torn_apart(kind, torn.len(), list.len())),
        };
        let sample = || (0..list.len()).filter(|k| list[*k].config == t.config && list[*k].region.start < d.len()).find_map(|k| hevc::patch(&t.heads, &d[list[k].region.start..list[k].region.end.min(d.len())], t.width, usize::MAX, 0));
        let patch = hevc::patch(&t.heads, blank, t.width, limit, usize::MAX).or_else(sample)?;
        if let Some((_, bit)) = patch.switch {
            let at = pps(d, t.config)? + 2 + bit / 8;
            out[at] |= 128 >> (bit % 8);
        }
        let units = patch.units.0 * patch.units.1;
        lost += 1. - patch.kept as f64 / units as f64;
        patched += 1;
        why = if spot.is_some() { "those bytes are blank in the file, so nothing can bring them back" } else { "the file stops before the picture is finished" };
        let (wide, high) = (patch.units.0 * patch.side, patch.units.1 * patch.side);
        let (x, y) = (k % across * wide, k / across * high);
        let row = patch.kept / patch.units.0 * patch.side;
        made.push([x, y + row, wide, high - row]);
        moves.push((&items.get(&t.id)?.extents[0], base + extra.len(), patch.data.len()));
        extra.extend_from_slice(&patch.data);
    }
    if let Some(g) = plan {
        let e = &main.extents[0];
        if e.region.end <= d.len() {
            out[e.region.clone()].copy_from_slice(&g);
        } else {
            moves.push((e, base + extra.len(), g.len()));
            extra.extend_from_slice(&g);
        }
        if patched == 0 {
            patched = usize::from(e.region.end > d.len());
            fixed = 1;
        }
    }
    if patched == 0 {
        return whole(&out).then(|| Mended { output: Some(out), ..Mended::plain(kind, Verdict::Likely, format!("{fixed} flipped bit{} put back, and the whole picture can be read again", if fixed == 1 { " was" } else { "s were" })) });
    }
    for item in items.values().filter(|i| i.id != primary && !list.iter().any(|t| t.id == i.id)) {
        if item.extents.iter().any(|e| e.region.end > d.len()) {
            retire(&mut out, d, root, item.id);
        }
        for e in item.extents.iter().filter(|e| e.region.end > d.len()) {
            moves.push((e, base + extra.len(), 16));
            extra.extend_from_slice(&[0; 16]);
        }
    }
    for (e, at, long) in moves {
        if e.origin != 0 || e.off.n + e.base.n == 0 || e.len.n == 0 {
            return None;
        }
        let (base, off) = if e.off.n > 0 && at >= e.base.v && (e.off.n >= 4 || at - e.base.v < 1 << (8 * e.off.n)) { (e.base.v, at - e.base.v) } else { (at, 0) };
        for (f, v) in [(&e.base, base), (&e.off, off), (&e.len, long)] {
            if f.n == 0 {
                if v == 0 {
                    continue;
                }
                return None;
            }
            if f.n < 8 && (v as u64) >> (8 * f.n) > 0 {
                return None;
            }
            out[f.at..f.at + f.n].copy_from_slice(&(v as u64).to_be_bytes()[8 - f.n..]);
        }
    }
    if let Some(last) = root.children.last().filter(|a| a.tag == *b"mdat") {
        let long = d.len() - last.start;
        if be(d, last.start, 4)? == 1 {
            out[last.start + 8..last.start + 16].copy_from_slice(&(long as u64).to_be_bytes());
        } else {
            out[last.start..last.start + 4].copy_from_slice(&(long as u32).to_be_bytes());
        }
    }
    out.extend_from_slice(&(extra.len() as u32 + 8).to_be_bytes());
    out.extend_from_slice(b"mdat");
    out.extend_from_slice(&extra);
    if !whole(&out) {
        return None;
    }
    let p = 1. - lost / list.len() as f64;
    let sort = if why.starts_with("the file") && p < 0.9 { "partly" } else { "patched" };
    Some(Mended {
        output: Some(out),
        detail: Detail { percent: Some(p), fixed: vec![format!("{} of the picture", percent(p))], lost: vec![(format!("{} of the picture", percent(1. - p)), why.into())], sort, made, ..Detail::default() },
        ..if why.starts_with("the file") {
            Mended::plain(kind, Verdict::Rebuilt, "the good parts of the picture were kept, and it opens again")
        } else {
            Mended::plain(kind, Verdict::Unsure, "a piece of it is blank; the damaged one may still open and even show more, so compare both")
        }
    })
}

fn stretched(d: &[u8], root: &Atom, primary: usize, items: &Items, kind: &'static str) -> Option<Mended> {
    let main = &items[&primary];
    let list: Vec<usize> = if main.ty == *b"grid" { main.refs.iter().filter(|r| r.0 == *b"dimg").map(|r| r.1).collect() } else { vec![primary] };
    if !list.iter().all(|k| items.get(k).is_some_and(|i| i.ty == *b"av01")) {
        return None;
    }
    let parts = || list.iter().filter_map(|k| items.get(k)).flat_map(|i| &i.extents).map(|e| &e.region);
    let (all, kept) = (parts().map(|r| r.len()).sum::<usize>(), parts().map(|r| r.end.min(d.len()).saturating_sub(r.start)).sum::<usize>());
    let end = items.values().flat_map(|i| &i.extents).map(|e| e.region.end).max()?;
    if kept * 20 < all || end <= d.len() || end > d.len().saturating_mul(20) {
        return None;
    }
    let mut out = d.to_vec();
    for i in items.values().filter(|i| i.id != primary && !list.contains(&i.id) && i.extents.iter().any(|e| e.region.end > d.len())) {
        retire(&mut out, d, root, i.id);
    }
    if main.ty == *b"grid" && !main.good {
        let e = &main.extents.first()?.region;
        let g = grid(d, items, main)?;
        out.resize(end, 0);
        out.get_mut(e.clone())?.copy_from_slice(&g);
    }
    let last = root.children.last().filter(|a| a.tag == *b"mdat")?;
    let said = be(d, last.start, 4)?;
    let whole = if said > 1 { last.start + said } else { end };
    out.resize(end.max(whole.min(end + 4096)), 0);
    if !valid(&out) {
        return None;
    }
    let p = kept as f64 / all.max(1) as f64;
    Some(Mended {
        output: Some(out),
        detail: Detail {
            percent: Some(p),
            fixed: vec![format!("about the first {} of the picture", percent(p))],
            lost: vec![(format!("about {} of the picture", percent(1. - p)), "the file stops before the picture is finished".into())],
            why: "most viewers can show the good part again, and what is below it is not real".into(),
            sort: "partly",
            ..Detail::default()
        },
        ..Mended::plain(kind, Verdict::Rebuilt, "the part of the picture that is left can be opened again")
    })
}

fn blank(d: &[u8], items: &Items) -> bool {
    items.values().filter(|i| i.ty == *b"av01").flat_map(|i| &i.extents).any(|e| d.get(e.region.clone()).is_some_and(|b| b.split(|&x| x != 0).any(|run| run.len() >= 256)))
}

fn retire(out: &mut [u8], d: &[u8], root: &Atom, id: usize) -> Option<()> {
    let meta = root.child(b"meta")?;
    for a in &meta.child(b"iinf")?.children {
        let v = *d.get(a.body)?;
        let n = if v == 3 { 4 } else { 2 };
        if v >= 2 && be(d, a.body + 4, n)? == id {
            out[a.body + 6 + n..a.body + 10 + n].copy_from_slice(b"skip");
        }
    }
    let refs = meta.child(b"iref")?;
    let n = if *d.get(refs.body)? == 0 { 2 } else { 4 };
    for a in refs.children.iter().filter(|a| matches!(&a.tag, b"thmb" | b"auxl" | b"cdsc")) {
        if be(d, a.body, n)? == id {
            out[a.start + 4..a.start + 8].copy_from_slice(b"skip");
        }
    }
    Some(())
}

fn torn_apart(kind: &'static str, bad: usize, all: usize) -> Mended {
    let mut m = Mended::plain(kind, Verdict::Broken, "no safe repair was found");
    m.detail.why = if all > 1 { format!("{bad} of the {all} tiles the picture is made of {} damaged", if bad == 1 { "is" } else { "are" }) } else { "the picture inside is damaged".into() };
    m
}

fn pps(d: &[u8], config: usize) -> Option<usize> {
    let mut at = config + 23;
    for _ in 0..*d.get(config + 22)? {
        let sort = d.get(at)? & 63;
        let n = be(d, at + 1, 2)?;
        at += 3;
        for _ in 0..n {
            if sort == 34 {
                return Some(at + 2);
            }
            at += 2 + be(d, at, 2)?;
        }
    }
    None
}

fn whole(d: &[u8]) -> bool {
    let mut scan = Scan::default();
    scan.trial = true;
    let root = scan.parse(d);
    evaluate(d, &root, &mut scan).is_some_and(|(p, items)| consistent(d, &root, &scan, p, &items) && crate::sums::shared_over(&tiles(d, &items, p), |t| state(d, t)).iter().all(|r| !matches!(r, hevc::Read::Torn(_))))
}

pub(crate) fn mend(d: &[u8], kind: &'static str) -> Mended {
    let plain = |verdict, note: &str| Mended { detail: Default::default(),
        kind,
        verdict,
        output: None,
        note: note.into(),
    };
    let mut s = Scan::default();
    let root = s.parse(d);
    let parsed = evaluate(d, &root, &mut s);
    if let Some((primary, items)) = &parsed {
        let fits = consistent(d, &root, &s, *primary, items);
        let part = |i: &Item| i.extents.iter().any(|e| e.region.end > d.len()) || i.id == *primary || items[primary].refs.iter().any(|r| r.0 == *b"dimg" && r.1 == i.id);
        if fits || items.values().all(|i| i.good || part(i)) {
            if let Some(m) = rebuild(d, &root, *primary, items, kind).or_else(|| stretched(d, &root, *primary, items, kind)) {
                return m;
            }
        }
        if fits && blank(d, items) {
            let mut m = plain(Verdict::Broken, "no safe repair was found");
            m.detail.why = "part of the picture is blank in the file, and in this kind everything after it needs it".into();
            return m;
        }
        if fits {
            let list = tiles(d, items, *primary);
            let seen = !list.is_empty() && list.iter().all(|t| state(d, t) == hevc::Read::Whole);
            return plain(
                Verdict::Healthy,
                if seen { "the whole picture was read without a mistake" } else { "its parts fit together; damage inside the picture itself cannot be seen in this kind" },
            );
        }
    }
    if s.edits.len() < 256
        && d.len() <= 64 << 20
        && d.len().saturating_mul(s.edits.len()) <= 256 << 20
    {
        let mut trial = d.to_vec();
        let mut pick = None;
        for (p, b) in s.edits {
            trial[p] = b;
            if valid(&trial) {
                if pick.is_some() {
                    return plain(Verdict::Broken, "more than one image layout fits");
                }
                pick = Some((p, b));
            }
            trial[p] = d[p];
        }
        if let Some((p, b)) = pick {
            trial[p] = b;
            return Mended { detail: Default::default(),
                kind,
                verdict: Verdict::Likely,
                output: Some(trial),
                note: "one correction reconciles the image boxes and item data".into(),
            };
        }
    }
    if let Some((primary, items)) = parsed {
        if let Some((out, w, h)) = preview::extract(d, &root, primary, &items) {
            return Mended { detail: Default::default(),
                kind,
                verdict: Verdict::Rebuilt,
                output: Some(out),
                note: format!("only the small {w} × {h} preview was saved, the main image is lost"),
            };
        }
        if items[&primary].ty == *b"grid" {
            return plain(
                Verdict::Broken,
                "the grid is incomplete and missing tiles cannot be supplied safely",
            );
        }
    }
    plain(
        Verdict::Broken,
        "its parts do not fit together, and no safe repair was found",
    )
}
