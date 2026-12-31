use super::huffman::{parse_dht, Table};
use std::rc::Rc;

pub const MAX_BLOCKS: usize = 1 << 21;

#[derive(Clone)]
pub struct Comp {
    pub id: u8,
    pub h: usize,
    pub v: usize,
    pub tq: usize,
    pub bw: usize,
    pub bh: usize,
    pub stride: usize,
    pub rows: usize,
}

#[derive(Clone)]
pub struct Frame {
    pub x: usize,
    pub y: usize,
    pub comps: Vec<Comp>,
    pub mcux: usize,
    pub mcuy: usize,
    pub qt: Vec<[u16; 64]>,
}

#[derive(Clone, Default)]
pub struct Tables {
    pub dc: [Option<Rc<Table>>; 4],
    pub ac: [Option<Rc<Table>>; 4],
    pub ri: usize,
}

#[derive(Clone)]
pub struct Scan {
    pub region: usize,
    pub sos: usize,
    pub start: usize,
    pub end: usize,
    pub comps: Vec<usize>,
    pub dc: Vec<Option<Rc<Table>>>,
    pub ac: Vec<Option<Rc<Table>>>,
    pub ss: usize,
    pub se: usize,
    pub ah: u8,
    pub al: u8,
    pub ri: usize,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tail {
    Eoi(usize),
    Cut,
    Broken(usize),
}

#[derive(Clone)]
pub struct Layout {
    pub frame: Frame,
    pub first: usize,
    pub scans: Vec<Scan>,
    pub tail: Tail,
}

fn be16(d: &[u8], i: usize) -> Option<usize> {
    Some(((*d.get(i)? as usize) << 8) | *d.get(i + 1)? as usize)
}

fn frame(seg: &[u8]) -> Option<Frame> {
    if seg.len() < 6 || seg[0] != 8 {
        return None;
    }
    let y = be16(seg, 1)?;
    let x = be16(seg, 3)?;
    let n = seg[5] as usize;
    if x == 0 || y == 0 || !(1..=4).contains(&n) || seg.len() != 6 + 3 * n {
        return None;
    }
    let mut comps = Vec::new();
    for c in 0..n {
        let id = seg[6 + 3 * c];
        let (h, v) = ((seg[7 + 3 * c] >> 4) as usize, (seg[7 + 3 * c] & 15) as usize);
        let tq = seg[8 + 3 * c] as usize;
        if !(1..=4).contains(&h) || !(1..=4).contains(&v) || tq > 3 || comps.iter().any(|k: &Comp| k.id == id) {
            return None;
        }
        comps.push(Comp { id, h, v, tq, bw: 0, bh: 0, stride: 0, rows: 0 });
    }
    let hmax = comps.iter().map(|c| c.h).max()?;
    let vmax = comps.iter().map(|c| c.v).max()?;
    let mcux = x.div_ceil(8 * hmax);
    let mcuy = y.div_ceil(8 * vmax);
    let mut total = 0;
    for c in &mut comps {
        c.bw = (x * c.h).div_ceil(hmax).div_ceil(8);
        c.bh = (y * c.v).div_ceil(vmax).div_ceil(8);
        c.stride = mcux * c.h;
        c.rows = mcuy * c.v;
        total += c.stride * c.rows;
    }
    (total <= MAX_BLOCKS).then_some(Frame { x, y, comps, mcux, mcuy, qt: Vec::new() })
}

fn dqt(seg: &[u8], qt: &mut [[u16; 64]; 4]) -> bool {
    let mut j = 0;
    if seg.is_empty() {
        return false;
    }
    while j < seg.len() {
        let (pq, tq) = (seg[j] >> 4, (seg[j] & 15) as usize);
        let n = if pq == 0 { 64 } else { 128 };
        if pq > 1 || tq > 3 || j + 1 + n > seg.len() {
            return false;
        }
        for k in 0..64 {
            qt[tq][k] = if pq == 0 {
                seg[j + 1 + k] as u16
            } else {
                ((seg[j + 1 + 2 * k] as u16) << 8) | seg[j + 2 + 2 * k] as u16
            };
        }
        j += 1 + n;
    }
    true
}

pub fn entropy_end(data: &[u8], start: usize) -> usize {
    let mut t = start;
    while t + 1 < data.len() {
        if data[t] == 255 {
            let y = data[t + 1];
            if y == 0 || (0xd0..=0xd7).contains(&y) {
                t += 2;
                continue;
            }
            return t;
        }
        t += 1;
    }
    data.len()
}

pub fn sos(seg: &[u8], frame: &Frame, t: &Tables) -> Option<Scan> {
    let ns = *seg.first()? as usize;
    if !(1..=4).contains(&ns) || seg.len() != 4 + 2 * ns {
        return None;
    }
    let mut comps = Vec::new();
    let (mut dc, mut ac) = (Vec::new(), Vec::new());
    for k in 0..ns {
        let id = seg[1 + 2 * k];
        let c = frame.comps.iter().position(|c| c.id == id)?;
        if comps.last().is_some_and(|&p| p >= c) {
            return None;
        }
        let (td, ta) = ((seg[2 + 2 * k] >> 4) as usize, (seg[2 + 2 * k] & 15) as usize);
        if td > 3 || ta > 3 {
            return None;
        }
        comps.push(c);
        dc.push(t.dc[td].clone());
        ac.push(t.ac[ta].clone());
    }
    let (ss, se) = (seg[1 + 2 * ns] as usize, seg[2 + 2 * ns] as usize);
    let (ah, al) = (seg[3 + 2 * ns] >> 4, seg[3 + 2 * ns] & 15);
    if ss > se || se > 63 || (ss == 0) != (se == 0) || (ss > 0 && ns != 1) || ah > 13 || al > 13 {
        return None;
    }
    let blocks: usize = comps.iter().map(|&c| frame.comps[c].h * frame.comps[c].v).sum();
    if ns > 1 && blocks > 10 {
        return None;
    }
    Some(Scan { region: 0, sos: 0, start: 0, end: 0, comps, dc, ac, ss, se, ah, al, ri: t.ri })
}

pub enum Step {
    Tables,
    Scan(Scan),
    Eoi(usize),
    Cut,
    Bad,
}

pub fn step(data: &[u8], i: usize, frame: &Frame, t: &mut Tables) -> (Step, usize) {
    let n = data.len();
    if i >= n {
        return (Step::Cut, i);
    }
    if data[i] != 255 {
        return (Step::Bad, i);
    }
    let mut j = i;
    while j < n && data[j] == 255 {
        j += 1;
    }
    if j >= n {
        return (Step::Cut, i);
    }
    let m = data[j];
    if m == 0xd9 {
        return (Step::Eoi(j - 1), j + 1);
    }
    let Some(l) = be16(data, j + 1) else {
        return (Step::Cut, i);
    };
    if l < 2 || matches!(m, 0 | 1 | 0xd0..=0xd8) {
        return (Step::Bad, i);
    }
    if j + 1 + l > n {
        return (Step::Cut, i);
    }
    let seg = &data[j + 3..j + 1 + l];
    let next = j + 1 + l;
    match m {
        0xc4 => {
            let (mut dc, mut ac) = (t.dc.clone(), t.ac.clone());
            if !parse_dht(seg, &mut dc, &mut ac) {
                return (Step::Bad, i);
            }
            t.dc = dc;
            t.ac = ac;
            (Step::Tables, next)
        }
        0xdd if l == 4 => {
            t.ri = be16(seg, 0).unwrap_or(0);
            (Step::Tables, next)
        }
        0xdb => {
            let mut q = [[0u16; 64]; 4];
            if dqt(seg, &mut q) {
                (Step::Tables, next)
            } else {
                (Step::Bad, i)
            }
        }
        0xe0..=0xef | 0xfe => (Step::Tables, next),
        0xda => match sos(seg, frame, t) {
            Some(mut s) => {
                s.sos = j - 1;
                s.start = next;
                s.end = entropy_end(data, next);
                let e = s.end;
                (Step::Scan(s), e)
            }
            None => (Step::Bad, i),
        },
        _ => (Step::Bad, i),
    }
}

pub fn header(data: &[u8]) -> Option<(Frame, Tables, usize)> {
    if data.len() < 4 || data[0] != 255 || data[1] != 0xd8 {
        return None;
    }
    let mut i = 2;
    let mut t = Tables::default();
    let mut qt = [[0u16; 64]; 4];
    let mut fr: Option<Frame> = None;
    loop {
        if data.get(i) != Some(&255) {
            return None;
        }
        let mut j = i;
        while data.get(j) == Some(&255) {
            j += 1;
        }
        let m = *data.get(j)?;
        let l = be16(data, j + 1)?;
        if l < 2 || j + 1 + l > data.len() {
            return None;
        }
        let seg = &data[j + 3..j + 1 + l];
        match m {
            0xc2 => {
                if fr.is_some() {
                    return None;
                }
                fr = Some(frame(seg)?);
            }
            0xc0 | 0xc1 | 0xc3 | 0xc5..=0xc7 | 0xc9..=0xcb | 0xcd..=0xcf => return None,
            0xc4 => {
                let (mut dc, mut ac) = (t.dc.clone(), t.ac.clone());
                if !parse_dht(seg, &mut dc, &mut ac) {
                    return None;
                }
                t.dc = dc;
                t.ac = ac;
            }
            0xdb => {
                if !dqt(seg, &mut qt) {
                    return None;
                }
            }
            0xdd if l == 4 => t.ri = be16(seg, 0)?,
            0xe0..=0xef | 0xfe => {}
            0xda => {
                let mut f = fr?;
                f.qt = f.comps.iter().map(|c| qt[c.tq]).collect();
                return Some((f, t, j - 1));
            }
            _ => return None,
        }
        i = j + 1 + l;
    }
}

pub fn applies(data: &[u8]) -> bool {
    header(data).is_some()
}

pub fn parse(data: &[u8]) -> Option<Layout> {
    let (frame, mut t, first) = header(data)?;
    let mut scans = Vec::new();
    let mut i = first;
    let mut region = first;
    let tail = loop {
        let (s, next) = step(data, i, &frame, &mut t);
        match s {
            Step::Tables => i = next,
            Step::Scan(mut s) => {
                s.region = region;
                scans.push(s);
                i = next;
                region = next;
            }
            Step::Eoi(at) => break Tail::Eoi(at),
            Step::Cut => break Tail::Cut,
            Step::Bad => break Tail::Broken(i),
        }
    };
    Some(Layout { frame, first, scans, tail })
}
