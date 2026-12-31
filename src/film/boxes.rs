use super::bits::{be32, be64};

#[derive(Clone, Copy, PartialEq, Debug)]
pub(super) struct Atom {
    pub kind: [u8; 4],
    pub start: usize,
    pub body: usize,
    pub end: usize,
    pub size_at: usize,
    pub wide: bool,
    pub open: bool,
}

pub(super) const KNOWN: &[&[u8; 4]] = &[
    b"ftyp", b"moov", b"mdat", b"free", b"skip", b"wide", b"uuid", b"meta", b"moof", b"mfra", b"sidx", b"styp", b"pdin", b"emsg",
    b"prft", b"mvhd", b"trak", b"tkhd", b"edts", b"elst", b"mdia", b"mdhd", b"hdlr", b"minf", b"vmhd", b"smhd", b"gmhd", b"nmhd",
    b"sthd", b"dinf", b"dref", b"stbl", b"stsd", b"stts", b"ctts", b"stsc", b"stsz", b"stz2", b"stco", b"co64", b"stss", b"sdtp",
    b"sgpd", b"sbgp", b"cslg", b"stps", b"udta", b"mvex", b"trex", b"mehd", b"tref", b"iods", b"mfhd", b"traf", b"tfhd", b"tfdt",
    b"trun", b"senc", b"saiz", b"saio", b"tfra", b"mfro", b"pssh", b"load", b"clip", b"matt", b"keys", b"ilst", b"colr", b"pasp",
    b"btrt", b"avcC", b"hvcC", b"esds", b"wave", b"frma", b"chan", b"gama", b"fiel", b"clap", b"sinf", b"schm", b"schi", b"tenc",
    b"stps", b"txas", b"xml ", b"name", b"ctry", b"lang", b"elng", b"kind", b"tapt", b"titl", b"sgrp", b"subs", b"padb", b"sdtp",
];

fn printable(kind: &[u8; 4]) -> bool {
    kind.iter().all(|&c| (0x20..0x7f).contains(&c) || c == 0xa9)
}

pub(super) fn known(kind: &[u8; 4]) -> bool {
    KNOWN.contains(&kind)
}

pub(super) fn head(d: &[u8], at: usize, limit: usize) -> Option<Atom> {
    let limit = limit.min(d.len());
    if at.checked_add(8)? > limit {
        return None;
    }
    let size = be32(d, at)? as u64;
    let kind: [u8; 4] = d.get(at + 4..at + 8)?.try_into().ok()?;
    if !printable(&kind) {
        return None;
    }
    let (body, end, wide, open) = match size {
        0 => (at + 8, limit, false, true),
        1 => {
            let large = be64(d, at + 8)?;
            if large < 16 || at as u64 + large > limit as u64 {
                return None;
            }
            (at + 16, at + large as usize, true, false)
        }
        2..=7 => return None,
        s => {
            if at as u64 + s > limit as u64 {
                return None;
            }
            (at + 8, at + s as usize, false, false)
        }
    };
    let body = if &kind == b"uuid" { body + 16 } else { body };
    if body > end {
        return None;
    }
    Some(Atom {
        kind,
        start: at,
        body,
        end,
        size_at: at,
        wide,
        open,
    })
}

pub(super) fn claimed_end(d: &[u8], at: usize) -> Option<u64> {
    let size = be32(d, at)? as u64;
    match size {
        0 => None,
        1 => Some(at as u64 + be64(d, at + 8)?),
        s => Some(at as u64 + s),
    }
}

pub(super) fn children(d: &[u8], from: usize, to: usize) -> Result<Vec<Atom>, usize> {
    let mut out = Vec::new();
    let mut at = from;
    while at < to {
        let blank = d.get(at..to).is_some_and(|t| t.iter().all(|&b| b == 0));
        if to - at < 8 {
            if blank {
                break;
            }
            return Err(at);
        }
        match head(d, at, to) {
            Some(a) if !a.open => {
                at = a.end;
                out.push(a);
            }
            _ if blank && to - at <= 8 => break,
            _ if to - at == 8 && d.get(at..to) == Some(&[0, 0, 0, 8, 0, 0, 0, 0]) => break,
            _ => return Err(at),
        }
    }
    Ok(out)
}

pub(super) fn find<'a>(list: &'a [Atom], kind: &[u8; 4]) -> Option<&'a Atom> {
    list.iter().find(|a| &a.kind == kind)
}

pub(super) fn kids(d: &[u8], a: &Atom) -> Option<Vec<Atom>> {
    children(d, a.body, a.end).ok()
}


pub(super) struct Top {
    pub boxes: Vec<Atom>,
    pub broke: Option<usize>,
}

pub(super) fn top(d: &[u8]) -> Top {
    let mut boxes = Vec::new();
    let mut at = 0;
    while at < d.len() {
        if d.len() - at < 8 {
            return Top { boxes, broke: Some(at) };
        }
        match head(d, at, d.len()) {
            Some(a) => {
                at = a.end;
                boxes.push(a);
            }
            None => return Top { boxes, broke: Some(at) },
        }
    }
    Top { boxes, broke: None }
}

pub(super) fn distance(a: &[u8; 4], b: &[u8; 4]) -> u32 {
    a.iter().zip(b).map(|(x, y)| (x ^ y).count_ones()).sum()
}

pub(super) struct Out {
    pub d: Vec<u8>,
}
impl Out {
    pub fn new() -> Self {
        Out { d: Vec::new() }
    }
    pub fn open(&mut self, kind: &[u8; 4]) -> usize {
        let at = self.d.len();
        self.d.extend_from_slice(&[0, 0, 0, 0]);
        self.d.extend_from_slice(kind);
        at
    }
    pub fn full(&mut self, kind: &[u8; 4], version: u8, flags: u32) -> usize {
        let at = self.open(kind);
        self.u32(((version as u32) << 24) | (flags & 0xff_ffff));
        at
    }
    pub fn close(&mut self, at: usize) {
        let size = (self.d.len() - at) as u32;
        self.d[at..at + 4].copy_from_slice(&size.to_be_bytes());
    }
    pub fn u8(&mut self, v: u8) {
        self.d.push(v)
    }
    pub fn u16(&mut self, v: u16) {
        self.d.extend_from_slice(&v.to_be_bytes())
    }
    pub fn u32(&mut self, v: u32) {
        self.d.extend_from_slice(&v.to_be_bytes())
    }
    pub fn u64(&mut self, v: u64) {
        self.d.extend_from_slice(&v.to_be_bytes())
    }
    pub fn bytes(&mut self, v: &[u8]) {
        self.d.extend_from_slice(v)
    }
    pub fn zeros(&mut self, n: usize) {
        self.d.resize(self.d.len() + n, 0)
    }
}
