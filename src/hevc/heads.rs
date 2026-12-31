use crate::film::bits::{unescape, Bits};
use crate::film::nal::ref_set;

#[derive(Clone, Default, Debug)]
pub struct Sps {
    pub id: u32,
    pub chroma: u32,
    pub wide: usize,
    pub high: usize,
    pub depth: [u32; 2],
    poc: u32,
    pub min_cb: u32,
    pub ctb: u32,
    pub min_tb: u32,
    pub max_tb: u32,
    pub levels: u32,
    pub sao: bool,
    pub raw: Option<([u32; 2], u32, u32)>,
    sets: Vec<u32>,
    long: Option<u32>,
    motion: bool,
    pub cols: usize,
    pub rows: usize,
}

#[derive(Clone, Default, Debug)]
pub struct Pps {
    pub id: u32,
    pub sps: u32,
    pub dependent: bool,
    pub switch: usize,
    output: bool,
    extra: u32,
    pub hide: bool,
    pub quant: i32,
    pub skip: bool,
    pub delta: Option<u32>,
    offsets: bool,
    pub bypass: bool,
    pub waves: bool,
    pub across: bool,
    loose: bool,
    unfiltered: bool,
    pub col: Vec<usize>,
    pub row: Vec<usize>,
    pub tiled: bool,
    pub extension: bool,
}

pub struct Slice {
    pub address: usize,
    pub dependent: bool,
    pub quant: i32,
    pub sao: [bool; 2],
    pub start: usize,
    pub listed: usize,
    pub picture: usize,
    pub first: bool,
    pub rows: Vec<usize>,
}

fn lists(b: &mut Bits) -> Option<()> {
    for size in 0..4u32 {
        for _ in (0..6).step_by(if size == 3 { 3 } else { 1 }) {
            if !b.flag()? {
                b.ue()?;
                continue;
            }
            if size > 1 {
                b.se()?;
            }
            for _ in 0..64.min(1 << (4 + 2 * size)) {
                b.se()?;
            }
        }
    }
    Some(())
}

pub fn sps(nal: &[u8]) -> Option<Sps> {
    let d = unescape(nal.get(2..)?, 8192);
    let mut b = Bits::new(&d);
    b.read(4)?;
    let layers = b.read(3)?;
    b.flag()?;
    b.skip(96)?;
    let sub: Vec<(bool, bool)> = (0..layers).map(|_| Some((b.flag()?, b.flag()?))).collect::<Option<_>>()?;
    if layers > 0 {
        b.skip(2 * (8 - layers as usize))?;
    }
    for (p, l) in sub {
        b.skip(if p { 88 } else { 0 } + if l { 8 } else { 0 })?;
    }
    let mut s = Sps { id: b.ue()?, chroma: b.ue()?, ..Sps::default() };
    if s.chroma > 3 || s.chroma == 3 && b.flag()? {
        return None;
    }
    (s.wide, s.high) = (b.ue()? as usize, b.ue()? as usize);
    if b.flag()? {
        for _ in 0..4 {
            b.ue()?;
        }
    }
    s.depth = [b.ue()? + 8, b.ue()? + 8];
    s.poc = b.ue()? + 4;
    let ordering = b.flag()?;
    for _ in if ordering { 0 } else { layers }..=layers {
        (0..3).try_for_each(|_| b.ue().map(|_| ()))?;
    }
    s.min_cb = b.ue()? + 3;
    s.ctb = s.min_cb.checked_add(b.ue()?)?;
    s.min_tb = b.ue()? + 2;
    s.max_tb = s.min_tb.checked_add(b.ue()?)?;
    b.ue()?;
    s.levels = b.ue()?;
    if b.flag()? && b.flag()? {
        lists(&mut b)?;
    }
    b.flag()?;
    s.sao = b.flag()?;
    if b.flag()? {
        let depth = [b.read(4)? + 1, b.read(4)? + 1];
        let low = b.ue()? + 3;
        s.raw = Some((depth, low, low + b.ue()?));
        b.flag()?;
    }
    let count = b.ue()? as usize;
    if count > 64 {
        return None;
    }
    for i in 0..count {
        ref_set(&mut b, i, count, &mut s.sets)?;
    }
    if b.flag()? {
        let n = b.ue()?;
        for _ in 0..n.min(33) {
            b.read(s.poc)?;
            b.flag()?;
        }
        s.long = Some(n);
    }
    s.motion = b.flag()?;
    b.flag()?;
    if s.wide == 0 || s.high == 0 || s.wide > 16888 || s.high > 16888 || !(4..=6).contains(&s.ctb) || s.min_cb > s.ctb || s.max_tb > 5 || s.min_tb >= s.min_cb || s.depth.iter().any(|&d| d > 16) || s.levels > 4 || s.wide % (1 << s.min_cb) != 0 || s.high % (1 << s.min_cb) != 0 {
        return None;
    }
    (s.cols, s.rows) = (s.wide.div_ceil(1 << s.ctb), s.high.div_ceil(1 << s.ctb));
    Some(s)
}

pub fn pps(nal: &[u8], all: &[Sps]) -> Option<Pps> {
    let d = unescape(nal.get(2..)?, 8192);
    let mut b = Bits::new(&d);
    let mut p = Pps { id: b.ue()?, sps: b.ue()?, ..Pps::default() };
    let s = all.iter().find(|s| s.id == p.sps)?;
    p.switch = d.len() * 8 - b.left();
    p.dependent = b.flag()?;
    p.output = b.flag()?;
    p.extra = b.read(3)?;
    p.hide = b.flag()?;
    b.flag()?;
    b.ue()?;
    b.ue()?;
    p.quant = 26 + b.se()?;
    b.flag()?;
    p.skip = b.flag()?;
    if b.flag()? {
        p.delta = Some(s.ctb.checked_sub(b.ue()?)?);
    }
    b.se()?;
    b.se()?;
    p.offsets = b.flag()?;
    b.flag()?;
    b.flag()?;
    p.bypass = b.flag()?;
    p.tiled = b.flag()?;
    p.waves = b.flag()?;
    (p.col, p.row) = (vec![0, s.cols], vec![0, s.rows]);
    if p.tiled {
        let (nc, nr) = (b.ue()? as usize + 1, b.ue()? as usize + 1);
        if nc > s.cols || nr > s.rows {
            return None;
        }
        if b.flag()? {
            p.col = (0..=nc).map(|k| k * s.cols / nc).collect();
            p.row = (0..=nr).map(|k| k * s.rows / nr).collect();
        } else {
            for (list, n, most) in [(&mut p.col, nc, s.cols), (&mut p.row, nr, s.rows)] {
                *list = vec![0];
                for _ in 1..n {
                    let next = list.last()? + b.ue()? as usize + 1;
                    if next >= most {
                        return None;
                    }
                    list.push(next);
                }
                list.push(most);
            }
        }
        b.flag()?;
    }
    p.across = b.flag()?;
    if b.flag()? {
        p.loose = b.flag()?;
        p.unfiltered = b.flag()?;
        if !p.unfiltered {
            b.se()?;
            b.se()?;
        }
    }
    if b.flag()? {
        lists(&mut b)?;
    }
    b.flag()?;
    b.ue()?;
    p.extension = b.flag()?;
    if b.flag()? && b.read(8)? & 128 != 0 {
        return None;
    }
    Some(p)
}

pub fn slice(d: &[u8], sort: u8, s: &[Sps], p: &[Pps]) -> Option<(usize, usize, Slice)> {
    let mut b = Bits::new(d);
    let first = b.flag()?;
    if (16..=23).contains(&sort) {
        b.flag()?;
    }
    let id = b.ue()?;
    let pi = p.iter().position(|p| p.id == id)?;
    let p = &p[pi];
    let si = s.iter().position(|s| s.id == p.sps)?;
    let s = &s[si];
    let mut out = Slice { address: 0, dependent: false, quant: 0, sao: [false; 2], start: 0, listed: 0, picture: id as usize, first, rows: Vec::new() };
    if !first {
        out.dependent = p.dependent && b.flag()?;
        let units = (s.cols * s.rows) as u32;
        out.address = b.read(32 - (units - 1).leading_zeros())? as usize;
        if out.address == 0 || out.address >= units as usize {
            return None;
        }
    }
    if !out.dependent {
        b.read(p.extra)?;
        if b.ue()? != 2 {
            return None;
        }
        if p.output {
            b.flag()?;
        }
        if sort != 19 && sort != 20 {
            b.read(s.poc)?;
            if !b.flag()? {
                ref_set(&mut b, s.sets.len(), s.sets.len(), &mut s.sets.clone())?;
            } else if s.sets.len() > 1 {
                b.read(32 - (s.sets.len() as u32 - 1).leading_zeros())?;
            }
            if s.long.is_some() {
                return None;
            }
            if s.motion {
                b.flag()?;
            }
        }
        if s.sao {
            out.sao = [b.flag()?, s.chroma != 0 && b.flag()?];
        }
        out.quant = p.quant + b.se()?;
        if p.offsets {
            b.se()?;
            b.se()?;
        }
        let mut plain = p.unfiltered;
        if p.loose && b.flag()? {
            plain = b.flag()?;
            if !plain {
                b.se()?;
                b.se()?;
            }
        }
        if p.across && (out.sao[0] || out.sao[1] || !plain) {
            b.flag()?;
        }
    }
    out.listed = d.len() * 8 - b.left();
    if p.tiled || p.waves {
        let n = b.ue()?;
        if n > 20000 {
            return None;
        }
        if n > 0 {
            let long = b.ue()? + 1;
            if long > 32 {
                return None;
            }
            for _ in 0..n {
                let high = if long > 16 { b.read(long - 16)? } else { 0 };
                out.rows.push(((high as usize) << 16 | b.read(long.min(16))? as usize) + 1);
            }
        }
    }
    if p.extension {
        let n = b.ue()?;
        b.skip(n.checked_mul(8)? as usize)?;
    }
    if !b.flag()? {
        return None;
    }
    let at = d.len() * 8 - b.left();
    if (0..(8 - at % 8) % 8).any(|_| b.flag() == Some(true)) || !(-60..=60).contains(&out.quant) {
        return None;
    }
    out.start = at.div_ceil(8);
    Some((si, pi, out))
}
