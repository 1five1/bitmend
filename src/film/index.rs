use super::aac::Asc;
use super::bits::{be, be16, be32, be64};
use super::boxes::{find, kids, Atom};
use super::nal::{Codec, Params};

#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub(super) struct Sample {
    pub at: u64,
    pub size: u32,
    pub dur: u32,
    pub cto: i32,
    pub key: bool,
    pub desc: u32,
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub(super) enum Media {
    Video(Codec),
    Aac,
    Other,
}

#[derive(Clone, Debug)]
pub(super) struct Entry {
    pub media: Media,
    pub nal_len: usize,
    pub params: Option<Params>,
    pub asc: Option<Asc>,
    pub channels: u32,
    pub width: u32,
    pub height: u32,
    pub encrypted: bool,
}

#[derive(Clone, Debug)]
pub(super) struct Track {
    pub id: u32,
    pub handler: [u8; 4],
    pub timescale: u32,
    pub tkhd: Vec<u8>,
    pub hdlr: Vec<u8>,
    pub mhd: Vec<u8>,
    pub mdhd: Vec<u8>,
    pub stsd: Vec<u8>,
    pub entries: Vec<Entry>,
    pub elst: Vec<(u64, i64)>,
    pub samples: Vec<Sample>,
    pub tables: Result<(), String>,
    pub external: bool,
    pub stbl: Option<Atom>,
    pub chunks: Vec<(u64, u32, u32)>,
    pub sizes_fixed: bool,
}
impl Track {
    pub fn video(&self) -> Option<(Codec, usize)> {
        let e = self.entries.first()?;
        match e.media {
            Media::Video(c) if !e.encrypted && self.entries.iter().all(|x| x.media == e.media && x.nal_len == e.nal_len) => {
                Some((c, e.nal_len))
            }
            _ => None,
        }
    }
    pub fn aac(&self) -> Option<&Asc> {
        let e = self.entries.first()?;
        if e.media != Media::Aac || e.encrypted || self.entries.len() != 1 {
            return None;
        }
        e.asc.as_ref().filter(|a| a.plain())
    }
}

#[derive(Debug)]
pub(super) enum Broken {
    At(#[allow(dead_code)] usize),
    Missing(Atom, [u8; 4]),
}

pub(super) struct Movie {
    pub timescale: u32,
    pub tracks: Vec<Track>,
    pub fragmented: bool,
    pub trex: Vec<[u32; 5]>,
}

fn full_version(d: &[u8], a: &Atom) -> Option<u8> {
    d.get(a.body).copied()
}

fn need<'a>(list: &'a [Atom], parent: &Atom, kind: &[u8; 4]) -> Result<&'a Atom, Broken> {
    find(list, kind).ok_or(Broken::Missing(*parent, *kind))
}

fn inside(d: &[u8], a: &Atom) -> Result<Vec<Atom>, Broken> {
    super::boxes::children(d, a.body, a.end).map_err(Broken::At)
}

pub(super) fn parse_movie(d: &[u8], moov: &Atom) -> Result<Movie, Broken> {
    let list = inside(d, moov)?;
    let mvhd = need(&list, moov, b"mvhd")?;
    let v = full_version(d, mvhd).unwrap_or(0);
    let timescale = be32(d, mvhd.body + if v == 1 { 20 } else { 12 }).unwrap_or(0);
    let mut tracks = Vec::new();
    for t in list.iter().filter(|a| &a.kind == b"trak") {
        tracks.push(parse_track(d, t)?);
    }
    let mut trex = Vec::new();
    let fragmented = find(&list, b"mvex").is_some();
    if let Some(mvex) = find(&list, b"mvex") {
        for t in inside(d, mvex)?.iter().filter(|a| &a.kind == b"trex") {
            let p = t.body + 4;
            let f = |i: usize| be32(d, p + 4 * i).unwrap_or(0);
            trex.push([f(0), f(1), f(2), f(3), f(4)]);
        }
    }
    Ok(Movie {
        timescale,
        tracks,
        fragmented,
        trex,
    })
}

fn bytes(d: &[u8], a: &Atom) -> Vec<u8> {
    d.get(a.start..a.end).map(|s| s.to_vec()).unwrap_or_default()
}

fn esds(d: &[u8], a: &Atom) -> Option<Asc> {
    let mut p = a.body + 4;
    let end = a.end;
    let desc = |p: &mut usize| -> Option<(u8, usize)> {
        let tag = *d.get(*p)?;
        *p += 1;
        let mut len = 0usize;
        for _ in 0..4 {
            let b = *d.get(*p)?;
            *p += 1;
            len = (len << 7) | (b & 0x7f) as usize;
            if b & 0x80 == 0 {
                break;
            }
        }
        Some((tag, len))
    };
    let (tag, _) = desc(&mut p)?;
    if tag != 3 {
        return None;
    }
    p += 2;
    let flags = *d.get(p)?;
    p += 1;
    if flags & 0x80 != 0 {
        p += 2;
    }
    if flags & 0x40 != 0 {
        p += 1 + *d.get(p)? as usize;
    }
    if flags & 0x20 != 0 {
        p += 2;
    }
    let (tag, _) = desc(&mut p)?;
    if tag != 4 || *d.get(p)? != 0x40 {
        return None;
    }
    p += 13;
    let (tag, len) = desc(&mut p)?;
    if tag != 5 || p + len > end {
        return None;
    }
    Asc::parse(d.get(p..p + len)?)
}

fn find_deep(d: &[u8], from: usize, to: usize, kind: &[u8; 4], depth: u32) -> Option<Atom> {
    let list = super::boxes::children(d, from, to).ok()?;
    if let Some(a) = find(&list, kind) {
        return Some(*a);
    }
    if depth == 0 {
        return None;
    }
    list.iter().filter(|a| &a.kind == b"wave" || &a.kind == b"sinf").find_map(|a| find_deep(d, a.body, a.end, kind, depth - 1))
}

pub(super) fn entry(d: &[u8], e: &Atom) -> Entry {
    let mut out = Entry {
        media: Media::Other,
        nal_len: 4,
        params: None,
        asc: None,
        channels: 0,
        width: 0,
        height: 0,
        encrypted: false,
    };
    let mut kind = e.kind;
    if &kind == b"encv" || &kind == b"enca" {
        out.encrypted = true;
        let from = if &kind == b"encv" { e.body + 78 } else { e.body + 28 };
        if let Some(frma) = find_deep(d, from, e.end, b"frma", 2) {
            if let Some(k) = d.get(frma.body..frma.body + 4) {
                kind.copy_from_slice(k);
            }
        }
    }
    match &kind {
        b"avc1" | b"avc3" | b"hvc1" | b"hev1" => {
            out.width = be16(d, e.body + 24).unwrap_or(0);
            out.height = be16(d, e.body + 26).unwrap_or(0);
            let avc = kind.starts_with(b"avc");
            let codec = if avc { Codec::Avc } else { Codec::Hevc };
            let conf = find_deep(d, e.body + 78, e.end, if avc { b"avcC" } else { b"hvcC" }, 0);
            if let Some(c) = conf {
                if let Some((ls, params)) = config(d.get(c.body..c.end).unwrap_or(&[]), codec) {
                    out.nal_len = ls;
                    out.params = Some(params);
                    out.media = Media::Video(codec);
                }
            }
        }
        b"mp4a" => {
            let version = be16(d, e.body + 8).unwrap_or(0);
            out.channels = be16(d, e.body + 16).unwrap_or(0);
            let extra = match version {
                1 => 16,
                2 => 36,
                _ => 0,
            };
            if let Some(a) = find_deep(d, e.body + 28 + extra, e.end, b"esds", 2) {
                out.asc = esds(d, &a);
                if out.asc.is_some() {
                    out.media = Media::Aac;
                }
            }
        }
        _ => {}
    }
    out
}

pub(super) fn config(c: &[u8], codec: Codec) -> Option<(usize, Params)> {
    let mut params = Params::new(codec);
    match codec {
        Codec::Avc => {
            if c.len() < 7 || c[0] != 1 {
                return None;
            }
            let ls = (c[4] & 3) as usize + 1;
            let mut p = 6;
            for _ in 0..c[5] & 31 {
                let n = be16(c, p)? as usize;
                params.add(c.get(p + 2..p + 2 + n)?);
                p += 2 + n;
            }
            let count = *c.get(p)?;
            p += 1;
            for _ in 0..count {
                let n = be16(c, p)? as usize;
                params.add(c.get(p + 2..p + 2 + n)?);
                p += 2 + n;
            }
            Some((ls, params))
        }
        Codec::Hevc => {
            if c.len() < 23 {
                return None;
            }
            let ls = (c[21] & 3) as usize + 1;
            let mut p = 23;
            for _ in 0..c[22] {
                p += 1;
                let n = be16(c, p)?;
                p += 2;
                for _ in 0..n {
                    let len = be16(c, p)? as usize;
                    params.add(c.get(p + 2..p + 2 + len)?);
                    p += 2 + len;
                }
            }
            Some((ls, params))
        }
    }
}

fn table(d: &[u8], a: Option<&Atom>, fields: usize, width: usize, head_len: usize) -> Result<Vec<u64>, String> {
    let Some(a) = a else { return Ok(Vec::new()) };
    let n = be32(d, a.body + head_len - 4).ok_or("short table")? as usize;
    let room = a.end.saturating_sub(a.body + head_len);
    let each = fields * width;
    if n.checked_mul(each).is_none_or(|need| need > room) {
        return Err(format!("{} count does not fit its box", String::from_utf8_lossy(&a.kind)));
    }
    let mut out = Vec::with_capacity(n * fields);
    for i in 0..n * fields {
        out.push(be(d, a.body + head_len + i * width, width).ok_or("short table")?);
    }
    Ok(out)
}

fn pairs(v: Vec<u64>) -> Vec<(u64, u64)> {
    v.chunks(2).map(|c| (c[0], *c.get(1).unwrap_or(&0))).collect()
}

const MOST: usize = 20_000_000;

fn samples(d: &[u8], stbl: &[Atom], entries: usize, t: &mut Track) -> Result<(), String> {
    let stts = find(stbl, b"stts");
    let stsc = find(stbl, b"stsc");
    let stsz = find(stbl, b"stsz");
    let stz2 = find(stbl, b"stz2");
    let stco = find(stbl, b"stco");
    let co64 = find(stbl, b"co64");
    let ctts = find(stbl, b"ctts");
    let stss = find(stbl, b"stss");
    let mut sizes: Vec<u32> = Vec::new();
    let mut count = 0usize;
    let mut fixed = 0u32;
    if let Some(a) = stsz {
        fixed = be32(d, a.body + 4).ok_or("short stsz")?;
        count = be32(d, a.body + 8).ok_or("short stsz")? as usize;
        if fixed == 0 {
            sizes = table(d, Some(a), 1, 4, 12)?.into_iter().map(|v| v as u32).collect();
        } else if count > MOST || (fixed as u64).saturating_mul(count as u64) > d.len() as u64 * 2 {
            return Err("too many samples".into());
        }
    } else if let Some(a) = stz2 {
        let field = *d.get(a.body + 7).ok_or("short stz2")? as usize;
        count = be32(d, a.body + 8).ok_or("short stz2")? as usize;
        if ![4, 8, 16].contains(&field) || count.saturating_mul(field) / 8 > a.end.saturating_sub(a.body + 12) {
            return Err("stz2 does not fit".into());
        }
        for i in 0..count {
            let bit = i * field;
            let p = a.body + 12 + bit / 8;
            let v = match field {
                4 => (*d.get(p).ok_or("short")? >> (4 - (bit % 8) as u8)) as u32 & 15,
                8 => *d.get(p).ok_or("short")? as u32,
                _ => be16(d, p).ok_or("short")?,
            };
            sizes.push(v);
        }
    }
    t.sizes_fixed = fixed != 0;
    if count > MOST {
        return Err("too many samples".into());
    }
    let offsets: Vec<u64> = match (stco, co64) {
        (Some(a), _) => table(d, Some(a), 1, 4, 8)?,
        (None, Some(a)) => table(d, Some(a), 1, 8, 8)?,
        _ => Vec::new(),
    };
    let times = pairs(table(d, stts, 2, 4, 8)?);
    let comp = pairs(table(d, ctts, 2, 4, 8)?);
    let map: Vec<u64> = table(d, stsc, 3, 4, 8)?;
    let map: Vec<(u64, u64, u64)> = map.chunks(3).map(|c| (c[0], c[1], c[2])).collect();
    let sync = table(d, stss, 1, 4, 8)?;
    if count == 0 && offsets.is_empty() {
        return Ok(());
    }
    if stsz.is_none() && stz2.is_none() {
        return Err("no sample sizes".into());
    }
    let total: u64 = times.iter().map(|p| p.0).sum();
    if total != count as u64 {
        return Err(format!("stts counts {total} samples, stsz {count}"));
    }
    let ctotal: u64 = comp.iter().map(|p| p.0).sum();
    if ctotal > count as u64 {
        return Err(format!("ctts counts {ctotal} samples, stsz {count}"));
    }
    let chunks = offsets.len() as u64;
    if map.is_empty() || map[0].0 != 1 {
        return Err("stsc does not start at chunk 1".into());
    }
    for w in map.windows(2) {
        if w[1].0 <= w[0].0 {
            return Err("stsc chunks out of order".into());
        }
    }
    let mut placed = 0u64;
    let mut layout = Vec::with_capacity(offsets.len());
    for (i, e) in map.iter().enumerate() {
        let last = map.get(i + 1).map_or(chunks + 1, |n| n.0);
        if e.1 == 0 || e.2 == 0 || e.2 > entries as u64 || e.0 > chunks || last > chunks + 1 {
            return Err("stsc entry is out of range".into());
        }
        for c in e.0..last {
            placed = placed.checked_add(e.1).ok_or("stsc overflow")?;
            if placed > count as u64 {
                return Err(format!("stsc places more than {count} samples"));
            }
            layout.push((offsets[(c - 1) as usize], e.1 as u32, e.2 as u32));
        }
    }
    if placed != count as u64 {
        return Err(format!("stsc places {placed} samples, stsz {count}"));
    }
    let mut prev = 0;
    for &s in &sync {
        if s <= prev || s > count as u64 {
            return Err("stss entry is out of range".into());
        }
        prev = s;
    }
    let mut out = Vec::with_capacity(count);
    let mut durs = times.iter().flat_map(|&(n, v)| std::iter::repeat_n(v as u32, n as usize));
    let mut ctos = comp.iter().flat_map(|&(n, v)| std::iter::repeat_n(v as u32 as i32, n as usize));
    let mut sync_iter = sync.iter().peekable();
    for &(off, n, desc) in &layout {
        let mut at = off;
        for _ in 0..n {
            let i = out.len();
            let size = if fixed != 0 { fixed } else { sizes[i] };
            let num = i as u64 + 1;
            let key = if stss.is_none() {
                true
            } else if sync_iter.peek() == Some(&&num) {
                sync_iter.next();
                true
            } else {
                false
            };
            out.push(Sample {
                at,
                size,
                dur: durs.next().unwrap_or(0),
                cto: ctos.next().unwrap_or(0),
                key,
                desc,
            });
            at = at.checked_add(size as u64).ok_or("offset overflow")?;
        }
    }
    t.chunks = layout;
    t.samples = out;
    Ok(())
}

fn parse_track(d: &[u8], trak: &Atom) -> Result<Track, Broken> {
    let list = inside(d, trak)?;
    let tkhd = need(&list, trak, b"tkhd")?;
    let mdia = need(&list, trak, b"mdia")?;
    let v = full_version(d, tkhd).unwrap_or(0);
    let id = be32(d, tkhd.body + if v == 1 { 20 } else { 12 }).unwrap_or(0);
    let mlist = inside(d, mdia)?;
    let mdhd = need(&mlist, mdia, b"mdhd")?;
    let hdlr = need(&mlist, mdia, b"hdlr")?;
    let minf = need(&mlist, mdia, b"minf")?;
    let mv = full_version(d, mdhd).unwrap_or(0);
    let timescale = be32(d, mdhd.body + if mv == 1 { 20 } else { 12 }).unwrap_or(0);
    let mut handler = [0u8; 4];
    if let Some(h) = d.get(hdlr.body + 8..hdlr.body + 12) {
        handler.copy_from_slice(h);
    }
    let ilist = inside(d, minf)?;
    let stbl = need(&ilist, minf, b"stbl")?;
    let slist = inside(d, stbl)?;
    let stsd = need(&slist, stbl, b"stsd")?;
    need(&slist, stbl, b"stts")?;
    need(&slist, stbl, b"stsc")?;
    if find(&slist, b"stz2").is_none() {
        need(&slist, stbl, b"stsz")?;
    }
    if find(&slist, b"co64").is_none() {
        need(&slist, stbl, b"stco")?;
    }
    let mhd = ilist
        .iter()
        .find(|a| matches!(&a.kind, b"vmhd" | b"smhd" | b"gmhd" | b"nmhd" | b"sthd" | b"hmhd"))
        .map(|a| bytes(d, a))
        .unwrap_or_default();
    let mut external = false;
    if let Some(dinf) = find(&ilist, b"dinf") {
        let dl = inside(d, dinf)?;
        if let Some(dref) = find(&dl, b"dref").copied() {
            if let Ok(refs) = super::boxes::children(d, dref.body + 8, dref.end) {
                external = refs.iter().any(|r| be32(d, r.body).is_some_and(|f| f & 1 == 0));
            }
        }
    }
    let count = be32(d, stsd.body + 4).unwrap_or(0) as usize;
    let mut entries = Vec::new();
    let es = super::boxes::children(d, stsd.body + 8, stsd.end).map_err(Broken::At)?;
    for e in es.iter().take(count) {
        entries.push(entry(d, e));
    }
    let mut elst = Vec::new();
    if let Some(edts) = find(&list, b"edts") {
        if let Some(e) = find(&inside(d, edts)?, b"elst").copied() {
            let v = full_version(d, &e).unwrap_or(0);
            let n = be32(d, e.body + 4).unwrap_or(0) as usize;
            let w = if v == 1 { 20 } else { 12 };
            if e.body + 8 + n.saturating_mul(w) > e.end {
                return Err(Broken::At(e.start));
            }
            for i in 0..n.min(1000) {
                let p = e.body + 8 + i * w;
                if p + w > e.end {
                    break;
                }
                let (dur, mt) = if v == 1 {
                    (be64(d, p).unwrap_or(0), be64(d, p + 8).unwrap_or(0) as i64)
                } else {
                    (be32(d, p).unwrap_or(0) as u64, be32(d, p + 4).unwrap_or(0) as i32 as i64)
                };
                elst.push((dur, mt));
            }
        }
    }
    let mut t = Track {
        id,
        handler,
        timescale,
        tkhd: bytes(d, tkhd),
        hdlr: bytes(d, hdlr),
        mhd,
        mdhd: bytes(d, mdhd),
        stsd: bytes(d, stsd),
        entries,
        elst,
        samples: Vec::new(),
        tables: Ok(()),
        external,
        stbl: Some(*stbl),
        chunks: Vec::new(),
        sizes_fixed: false,
    };
    if count == 0 || t.entries.len() != count {
        t.tables = Err("sample descriptions do not fit".into());
    } else {
        let n = t.entries.len();
        t.tables = samples(d, &slist, n, &mut t);
    }
    if t.tables.is_err() {
        t.samples.clear();
    }
    Ok(t)
}

pub(super) fn fragments(d: &[u8], moofs: &[Atom], movie: &mut Movie) -> Result<(), String> {
    for moof in moofs {
        let list = kids(d, moof).ok_or("a fragment's boxes do not fit")?;
        let mut next_base = moof.start as u64;
        let mut first = true;
        for traf in list.iter().filter(|a| &a.kind == b"traf") {
            let tl = kids(d, traf).ok_or("a fragment's boxes do not fit")?;
            let tfhd = find(&tl, b"tfhd").ok_or("a fragment has no tfhd")?;
            let flags = be32(d, tfhd.body).ok_or("short tfhd")? & 0xff_ffff;
            let id = be32(d, tfhd.body + 4).ok_or("short tfhd")?;
            let Some(ti) = movie.tracks.iter().position(|t| t.id == id) else {
                return Err("a fragment names a track that does not exist".into());
            };
            let trex = movie.trex.iter().find(|t| t[0] == id).copied().unwrap_or([id, 1, 0, 0, 0]);
            let mut p = tfhd.body + 8;
            let mut take = |n: usize| -> Option<u64> {
                let v = be(d, p, n);
                p += n;
                v
            };
            let base = if flags & 1 != 0 {
                take(8).ok_or("short tfhd")?
            } else if flags & 0x2_0000 != 0 || first {
                moof.start as u64
            } else {
                next_base
            };
            let desc = if flags & 2 != 0 { take(4).ok_or("short tfhd")? as u32 } else { trex[1] };
            let dd = if flags & 8 != 0 { take(4).ok_or("short tfhd")? as u32 } else { trex[2] };
            let ds = if flags & 0x10 != 0 { take(4).ok_or("short tfhd")? as u32 } else { trex[3] };
            let df = if flags & 0x20 != 0 { take(4).ok_or("short tfhd")? as u32 } else { trex[4] };
            first = false;
            let mut pos = base;
            for trun in tl.iter().filter(|a| &a.kind == b"trun") {
                let tf = be32(d, trun.body).ok_or("short trun")? & 0xff_ffff;
                let n = be32(d, trun.body + 4).ok_or("short trun")? as usize;
                let mut q = trun.body + 8;
                if tf & 1 != 0 {
                    let off = be32(d, q).ok_or("short trun")? as i32 as i64;
                    pos = (base as i64 + off).max(0) as u64;
                    q += 4;
                }
                let mut first_flags = None;
                if tf & 4 != 0 {
                    first_flags = Some(be32(d, q).ok_or("short trun")?);
                    q += 4;
                }
                let per = [0x100, 0x200, 0x400, 0x800].iter().filter(|&&b| tf & b != 0).count() * 4;
                if n.saturating_mul(per) > trun.end.saturating_sub(q) || n > MOST {
                    return Err("a fragment's sample list does not fit".into());
                }
                let t = &mut movie.tracks[ti];
                for i in 0..n {
                    let mut f = |bit: u32, dv: u32| -> u32 {
                        if tf & bit != 0 {
                            let v = be32(d, q).unwrap_or(0);
                            q += 4;
                            v
                        } else {
                            dv
                        }
                    };
                    let dur = f(0x100, dd);
                    let size = f(0x200, ds);
                    let fl = f(0x400, if i == 0 { first_flags.unwrap_or(df) } else { df });
                    let cto = f(0x800, 0) as i32;
                    t.samples.push(Sample {
                        at: pos,
                        size,
                        dur,
                        cto,
                        key: fl & 0x1_0000 == 0,
                        desc,
                    });
                    pos = pos.saturating_add(size as u64);
                }
            }
            next_base = pos;
        }
    }
    Ok(())
}
