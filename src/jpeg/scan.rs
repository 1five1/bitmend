use crate::numpy::{mm8, sum_by, FxMap};
use std::fmt;
use std::cell::RefCell;
use std::rc::{Rc, Weak};

pub const ZIGZAG: [usize; 64] = [
    0, 1, 8, 16, 9, 2, 3, 10, 17, 24, 32, 25, 18, 11, 4, 5, 12, 19, 26, 33, 40, 48, 41, 34, 27, 20, 13, 6, 7, 14, 21, 28,
    35, 42, 49, 56, 57, 50, 43, 36, 29, 22, 15, 23, 30, 37, 44, 51, 58, 59, 52, 45, 38, 31, 39, 46, 53, 60, 61, 54, 47, 55,
    62, 63,
];

#[derive(Debug, Clone)]
pub struct JpegError(pub String);

impl fmt::Display for JpegError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for JpegError {}

fn err<T>(msg: impl Into<String>) -> Result<T, JpegError> {
    Err(JpegError(msg.into()))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Component {
    pub id: u8,
    pub h: usize,
    pub v: usize,
    pub tq: u8,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScanComp {
    pub id: u8,
    pub td: u8,
    pub ta: u8,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HuffTable {
    pub bits: [u8; 16],
    pub vals: Vec<u8>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Header {
    pub x: usize,
    pub y: usize,
    pub comps: Vec<Component>,
    pub qt: [Option<[u16; 64]>; 16],
    pub dc: [Option<HuffTable>; 16],
    pub ac: [Option<HuffTable>; 16],
    pub ri: usize,
    pub scan: Vec<ScanComp>,
    pub scan_start: usize,
    pub allow_ycbcr: bool,
}

fn byte(data: &[u8], i: usize) -> Result<u8, JpegError> {
    data.get(i).copied().ok_or_else(|| JpegError("truncated header".into()))
}

pub fn parse_headers(data: &[u8]) -> Result<Header, JpegError> {
    if data.len() < 2 || data[0] != 0xFF || data[1] != 0xD8 {
        return err("no SOI");
    }
    let mut i = 2usize;
    let mut qt: [Option<[u16; 64]>; 16] = Default::default();
    let mut dct: [Option<HuffTable>; 16] = Default::default();
    let mut act: [Option<HuffTable>; 16] = Default::default();
    let mut ri = 0usize;
    let mut allow_ycbcr = true;
    let mut frame: Option<(usize, usize, Vec<Component>)> = None;
    let n = data.len();
    while i < n {
        if data[i] != 0xFF {
            return err(format!("expected marker at {i}"));
        }
        while i < n && data[i] == 0xFF {
            i += 1;
        }
        let mk = byte(data, i)?;
        i += 1;
        if mk == 0xD8 || mk == 0x01 || (0xD0..=0xD7).contains(&mk) {
            continue;
        }
        let l = ((byte(data, i)? as usize) << 8) | byte(data, i + 1)? as usize;
        let seg_end = (i + l).min(n);
        let seg = if i + 2 <= seg_end {
            &data[i + 2..seg_end]
        } else {
            &data[0..0]
        };
        let sb = |j: usize| byte(seg, j);
        match mk {
            0xEE if seg.starts_with(b"Adobe") => {
                allow_ycbcr &= seg.get(11) == Some(&1);
            }
            0xDB => {
                let mut j = 0;
                while j < seg.len() {
                    let pq = seg[j] >> 4;
                    let tq = (seg[j] & 15) as usize;
                    j += 1;
                    let mut vals = [0u16; 64];
                    if pq == 0 {
                        for (t, v) in vals.iter_mut().enumerate() {
                            *v = sb(j + t)? as u16;
                        }
                        j += 64;
                    } else {
                        for (t, v) in vals.iter_mut().enumerate() {
                            *v = ((sb(j + 2 * t)? as u16) << 8) | sb(j + 2 * t + 1)? as u16;
                        }
                        j += 128;
                    }
                    let mut nat = [0u16; 64];
                    for k in 0..64 {
                        nat[ZIGZAG[k]] = vals[k];
                    }
                    qt[tq] = Some(nat);
                }
            }
            0xC4 => {
                let mut j = 0;
                while j < seg.len() {
                    let tc = seg[j] >> 4;
                    let th = (seg[j] & 15) as usize;
                    let mut bits = [0u8; 16];
                    for (t, b) in bits.iter_mut().enumerate() {
                        *b = seg.get(j + 1 + t).copied().unwrap_or(0);
                    }
                    let nv: usize = bits.iter().map(|&b| b as usize).sum();
                    let lo = (j + 17).min(seg.len());
                    let hi = (j + 17 + nv).min(seg.len());
                    let vals = seg[lo..hi].to_vec();
                    j += 17 + nv;
                    let t = HuffTable { bits, vals };
                    if tc == 0 {
                        dct[th] = Some(t);
                    } else {
                        act[th] = Some(t);
                    }
                }
            }
            0xC0 | 0xC1 => {
                if sb(0)? != 8 {
                    return err("only 8-bit");
                }
                let y = ((sb(1)? as usize) << 8) | sb(2)? as usize;
                let x = ((sb(3)? as usize) << 8) | sb(4)? as usize;
                let nf = sb(5)? as usize;
                let mut comps = Vec::with_capacity(nf);
                for c in 0..nf {
                    let hv = sb(7 + 3 * c)?;
                    comps.push(Component {
                        id: sb(6 + 3 * c)?,
                        h: (hv >> 4) as usize,
                        v: (hv & 15) as usize,
                        tq: sb(8 + 3 * c)?,
                    });
                }
                frame = Some((x, y, comps));
            }
            0xC2 | 0xC3 | 0xC5 | 0xC6 | 0xC7 | 0xC9 | 0xCA | 0xCB | 0xCD | 0xCE | 0xCF => {
                return err(format!("unsupported SOF {mk:02x} (baseline only)"));
            }
            0xDD => {
                ri = ((sb(0)? as usize) << 8) | sb(1)? as usize;
            }
            0xDA => {
                let ns = sb(0)? as usize;
                let mut sc = Vec::with_capacity(ns);
                for c in 0..ns {
                    let t = sb(2 + 2 * c)?;
                    sc.push(ScanComp {
                        id: sb(1 + 2 * c)?,
                        td: t >> 4,
                        ta: t & 15,
                    });
                }
                let Some((x, y, comps)) = frame else {
                    return err("SOS before SOF");
                };
                return Ok(Header {
                    x,
                    y,
                    comps,
                    qt,
                    allow_ycbcr,
                    dc: dct,
                    ac: act,
                    ri,
                    scan: sc,
                    scan_start: i + l,
                });
            }
            0xD9 => return err("EOI before SOS"),
            _ => {}
        }
        i += l;
    }
    err("no SOS")
}

#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Entry {
    pub n: u8,
    pub t: u8,
    pub run: i8,
    pub val: i16,
}

impl Entry {
    #[inline(always)]
    pub fn some(self) -> bool {
        self.n != 0
    }
}

pub type Lut = Vec<Entry>;
const LUT_LEN: usize = 1 << 16;

fn codes(t: &HuffTable) -> Result<Vec<(u32, u32, u8)>, JpegError> {
    let mut code = 0u32;
    let mut k = 0usize;
    let mut out = Vec::new();
    for l in 1..=16u32 {
        for _ in 0..t.bits[l as usize - 1] {
            let v = *t.vals.get(k).ok_or_else(|| JpegError("short Huffman table".into()))?;
            out.push((l, code, v));
            k += 1;
            code += 1;
        }
        code <<= 1;
    }
    Ok(out)
}

#[inline(always)]
pub fn ext(v: i64, t: u32) -> i64 {
    if v < (1 << (t - 1)) {
        v - (1 << t) + 1
    } else {
        v
    }
}

fn fill_symbol(lut: &mut Lut, length: u32, code: u32, width: u32, run: Option<i8>) -> Result<(), JpegError> {
    let start = (code as usize) << (16 - length);
    let span = 1usize << (16 - length);
    if start + span > LUT_LEN {
        return err("oversubscribed Huffman table");
    }
    debug_assert!(lut.len() <= start);
    lut.resize(start, Entry::default());
    let run_v = run.unwrap_or(0);
    if width == 0 || length + width > 16 {
        let e = Entry {
            n: length as u8,
            t: width as u8,
            run: run_v,
            val: 0,
        };
        lut.resize(start + span, e);
        return Ok(());
    }
    let copies = span >> width;
    for value in 0..(1i64 << width) {
        let e = Entry {
            n: (length + width) as u8,
            t: 0,
            run: run_v,
            val: ext(value, width) as i16,
        };
        lut.resize(lut.len() + copies, e);
    }
    Ok(())
}

pub fn build_dc_lut(table: &HuffTable) -> Result<Lut, JpegError> {
    let mut lut = Vec::with_capacity(LUT_LEN);
    for (length, code, width) in codes(table)? {
        if width <= 11 {
            fill_symbol(&mut lut, length, code, width as u32, None)?;
        }
    }
    lut.resize(LUT_LEN, Entry::default());
    Ok(lut)
}

pub fn build_ac_lut(table: &HuffTable) -> Result<Lut, JpegError> {
    let mut lut = Vec::with_capacity(LUT_LEN);
    for (length, code, symbol) in codes(table)? {
        let run = (symbol >> 4) as i8;
        let width = (symbol & 15) as u32;
        if width > 10 || (width == 0 && run != 0 && run != 15) {
            continue;
        }
        fill_symbol(&mut lut, length, code, width, Some(if symbol == 0 { -1 } else { run }))?;
    }
    lut.resize(LUT_LEN, Entry::default());
    Ok(lut)
}

pub struct Unstuffed {
    pub buf: Vec<u8>,
    pub intervals: Vec<(usize, usize, Option<u8>)>,
    pub r2u: Vec<i64>,
    pub eoi: Option<usize>,
    pub bogus: Vec<usize>,
}

fn find_ff(raw: &[u8], from: usize) -> Option<usize> {
    raw.get(from..)?.iter().position(|&b| b == 0xFF).map(|p| p + from)
}

pub fn unstuff(raw: &[u8], start: usize) -> Unstuffed {
    let n = raw.len();
    let mut r2u = vec![-1i64; n.saturating_sub(start)];
    let mut buf = Vec::with_capacity(n.saturating_sub(start));
    let mut intervals = Vec::new();
    let mut bogus = Vec::new();
    let mut ib = 0usize;
    let mut i = start;
    let mut eoi = None;
    let mut rst_no: Option<u8> = None;
    loop {
        let j = find_ff(raw, i);
        if j.is_none() || j.unwrap() + 1 >= n {
            let end = match j {
                None => n,
                Some(j) => j + 1,
            };
            let end = end.max(i);
            for (t, r) in (i..end).enumerate() {
                r2u[r - start] = (buf.len() + t) as i64;
            }
            buf.extend_from_slice(&raw[i.min(n)..end.min(n)]);
            break;
        }
        let j = j.unwrap();
        for (t, r) in (i..j).enumerate() {
            r2u[r - start] = (buf.len() + t) as i64;
        }
        buf.extend_from_slice(&raw[i..j]);
        let nx = raw[j + 1];
        if nx == 0x00 {
            r2u[j - start] = buf.len() as i64;
            buf.push(0xFF);
            i = j + 2;
        } else if (0xD0..=0xD7).contains(&nx) {
            intervals.push((ib, buf.len(), rst_no));
            rst_no = Some(nx - 0xD0);
            ib = buf.len();
            i = j + 2;
        } else if nx == 0xD9 {
            eoi = Some(j);
            break;
        } else {
            bogus.push(j);
            r2u[j - start] = buf.len() as i64;
            r2u[j + 1 - start] = buf.len() as i64 + 1;
            buf.push(0xFF);
            buf.push(nx);
            i = j + 2;
        }
    }
    intervals.push((ib, buf.len(), rst_no));
    Unstuffed {
        buf,
        intervals,
        r2u,
        eoi,
        bogus,
    }
}

pub fn windows32(buf: &[u8]) -> Vec<u32> {
    let mut b = Vec::with_capacity(buf.len() + 2048);
    b.extend_from_slice(buf);
    b.resize(buf.len() + 2048, 0);
    (0..b.len() - 3)
        .map(|i| u32::from_be_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]]))
        .collect()
}

pub trait Words {
    fn word(&self, j: usize) -> u32;
}

impl Words for Vec<u32> {
    #[inline(always)]
    fn word(&self, j: usize) -> u32 {
        self[j]
    }
}

impl Words for [u32] {
    #[inline(always)]
    fn word(&self, j: usize) -> u32 {
        self[j]
    }
}

#[derive(Debug, Clone)]
pub struct Geometry {
    pub x: usize,
    pub y: usize,
    pub hmax: usize,
    pub vmax: usize,
    pub scomp: Vec<usize>,
    pub ncomp: usize,
    pub mcux: usize,
    pub mcuy: usize,
    pub slots: Vec<(usize, usize, usize)>,
    pub bw: Vec<usize>,
    pub bh: Vec<usize>,
    pub hv: Vec<(usize, usize)>,
    pub nslots: usize,
    pub nmcu: usize,
    pub slot_comp: Vec<usize>,
    pub blk_comp: Vec<usize>,
    pub blk_bx: Vec<usize>,
    pub blk_by: Vec<usize>,
}

fn ceil_div(a: usize, b: usize) -> usize {
    a.div_ceil(b)
}

impl Geometry {
    pub fn new(hdr: &Header) -> Result<Geometry, JpegError> {
        let comps = &hdr.comps;
        if comps.is_empty() {
            return err("no components");
        }
        let hmax = comps.iter().map(|c| c.h).max().unwrap();
        let vmax = comps.iter().map(|c| c.v).max().unwrap();
        if hmax == 0 || vmax == 0 || comps.iter().any(|c| c.h == 0 || c.v == 0) {
            return err("bad sampling factors");
        }
        let mut scomp = Vec::new();
        for s in &hdr.scan {
            let Some(ci) = comps.iter().rposition(|c| c.id == s.id) else {
                return err("scan component not in frame");
            };
            scomp.push(ci);
        }
        if hdr.scan.len() != comps.len() {
            return err("multi-scan sequential files not supported");
        }
        let (x, y) = (hdr.x, hdr.y);
        if x == 0 || y == 0 {
            return err("empty JPEG dimensions");
        }
        let (mcux, mcuy, slots, bw, bh, hv);
        if scomp.len() == 1 {
            let c = &comps[scomp[0]];
            let cw = ceil_div(x * c.h, hmax);
            let ch = ceil_div(y * c.v, vmax);
            mcux = ceil_div(cw, 8);
            mcuy = ceil_div(ch, 8);
            slots = vec![(0, 0, 0)];
            bw = vec![mcux];
            bh = vec![mcuy];
            hv = vec![(1, 1)];
        } else {
            mcux = ceil_div(x, 8 * hmax);
            mcuy = ceil_div(y, 8 * vmax);
            let mut sl = Vec::new();
            for (si, &ci) in scomp.iter().enumerate() {
                let c = &comps[ci];
                for sy in 0..c.v {
                    for sx in 0..c.h {
                        sl.push((si, sx, sy));
                    }
                }
            }
            slots = sl;
            bw = scomp.iter().map(|&ci| mcux * comps[ci].h).collect();
            bh = scomp.iter().map(|&ci| mcuy * comps[ci].v).collect();
            hv = scomp.iter().map(|&ci| (comps[ci].h, comps[ci].v)).collect();
        }
        let nslots = slots.len();
        let nmcu = mcux * mcuy;
        if nmcu == 0 {
            return err("empty frame");
        }
        let slot_comp: Vec<usize> = slots.iter().map(|s| s.0).collect();
        let nblk = nmcu * nslots;
        let mut blk_comp = Vec::with_capacity(nblk);
        let mut blk_bx = Vec::with_capacity(nblk);
        let mut blk_by = Vec::with_capacity(nblk);
        for g in 0..nblk {
            let (m, s) = (g / nslots, g % nslots);
            let sc = slot_comp[s];
            let (hh, vv) = hv[sc];
            blk_comp.push(sc);
            blk_bx.push((m % mcux) * hh + slots[s].1);
            blk_by.push((m / mcux) * vv + slots[s].2);
        }
        Ok(Geometry {
            x,
            y,
            hmax,
            vmax,
            scomp,
            ncomp: comps.len(),
            mcux,
            mcuy,
            slots,
            bw,
            bh,
            hv,
            nslots,
            nmcu,
            slot_comp,
            blk_comp,
            blk_bx,
            blk_by,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Why {
    Code,
    Overflow,
    Eod,
    Bogus,
    Short,
    BitsLeft(i64),
    RstSequence,
    MissingData,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    End,
    Err(Why),
    Sync { mr: i64 },
    Limit,
}

pub(super) fn toggle_bit(words: &mut [u32], p: usize) {
    let i = p / 8;
    for j in i.saturating_sub(3)..=i {
        words[j] ^= 1 << (31 - 8 * (i - j) - p % 8);
    }
}

pub struct Ctx {
    pub dcl: Vec<Rc<Lut>>,
    pub acl: Vec<Rc<Lut>>,
    pub slot_comp: Vec<usize>,
    pub nslots: usize,
}

#[derive(Default, Clone, Debug)]
pub struct Rec {
    pub rp: Vec<i64>,
    pub rd: Vec<i64>,
    pub ra: Vec<i64>,
}

fn put(out: &mut Vec<u8>, v: i64) {
    let mut v = ((v << 1) ^ (v >> 63)) as u64;
    while v >= 128 {
        out.push(v as u8 | 128);
        v >>= 7;
    }
    out.push(v as u8);
}

fn take(from: &mut std::slice::Iter<u8>) -> i64 {
    let (mut v, mut at) = (0u64, 0);
    for &b in from {
        v |= ((b & 127) as u64) << at;
        at += 7;
        if b < 128 {
            break;
        }
    }
    (v >> 1) as i64 ^ -((v & 1) as i64)
}

impl Rec {
    pub fn pack(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(16 + 2 * (self.rp.len() + self.rd.len() + self.ra.len()));
        for list in [&self.rp, &self.rd, &self.ra] {
            put(&mut out, list.len() as i64);
        }
        let mut last = 0;
        for &p in &self.rp {
            put(&mut out, p - last);
            last = p;
        }
        for &d in &self.rd {
            put(&mut out, d);
        }
        last = 0;
        for &a in &self.ra {
            put(&mut out, (a >> 11) - last);
            put(&mut out, (a & 2047) - 1024);
            last = a >> 11;
        }
        out.shrink_to_fit();
        out
    }

    pub fn unpack(packed: &[u8]) -> Self {
        let from = &mut packed.iter();
        let [p, d, a] = [take(from), take(from), take(from)];
        let mut last = 0;
        let rp = (0..p)
            .map(|_| {
                last += take(from);
                last
            })
            .collect();
        let rd = (0..d).map(|_| take(from)).collect();
        last = 0;
        let ra = (0..a)
            .map(|_| {
                last += take(from);
                (last << 11) | (take(from) + 1024)
            })
            .collect();
        Self { rp, rd, ra }
    }
}

pub struct SpanEnd {
    pub kind: Kind,
    pub pos: i64,
    pub m: i64,
    pub s: usize,
}

pub struct SyncRef<'a> {
    pub map: &'a FxMap<i64, i64>,
    pub from: i64,
    pub shift_thr: i64,
    pub shift_bits: i64,
}

pub const FAR: i64 = 1 << 62;

#[inline(always)]
fn peek16<W: Words + ?Sized>(w: &W, pos: i64) -> usize {
    ((w.word((pos >> 3) as usize) >> (16 - (pos & 7))) & 0xFFFF) as usize
}

#[inline(always)]
fn extra<W: Words + ?Sized>(w: &W, pos: i64, t: u32) -> i64 {
    let v = (w.word((pos >> 3) as usize) as u64 >> (32 - (pos & 7) as u32 - t)) & ((1u64 << t) - 1);
    ext(v as i64, t)
}

#[allow(clippy::too_many_arguments)]
pub fn decode_span<W: Words + ?Sized>(
    w: &W,
    mut pos: i64,
    mut m: i64,
    mut s: usize,
    preds: &mut [i64],
    m_rec_end: i64,
    m_hard: i64,
    bit_end: i64,
    ctx: &Ctx,
    rec: &mut Rec,
    g_off: i64,
    sync: Option<&SyncRef>,
    max_blocks: i64,
    mut mcu_starts: Option<&mut Vec<i64>>,
) -> SpanEnd {
    let nslots = ctx.nslots;
    let mut nb = 0i64;
    loop {
        if s == 0 {
            if m >= m_hard {
                return SpanEnd {
                    kind: Kind::End,
                    pos,
                    m,
                    s,
                };
            }
            if let Some(st) = mcu_starts.as_deref_mut() {
                st.push(pos);
            }
        }
        if let Some(sr) = sync {
            if pos > sr.from {
                let p = if pos >= sr.shift_thr { pos - sr.shift_bits } else { pos };
                if let Some(&mr) = sr.map.get(&(p * 16 + s as i64)) {
                    return SpanEnd {
                        kind: Kind::Sync { mr },
                        pos,
                        m,
                        s,
                    };
                }
            }
        }
        if nb >= max_blocks {
            return SpanEnd {
                kind: Kind::Limit,
                pos,
                m,
                s,
            };
        }
        nb += 1;
        let bstart = pos;
        let c = ctx.slot_comp[s];
        let e = ctx.dcl[s][peek16(w, pos)];
        if !e.some() {
            return SpanEnd {
                kind: Kind::Err(Why::Code),
                pos: bstart,
                m,
                s,
            };
        }
        pos += e.n as i64;
        let mut diff = e.val as i64;
        if e.t != 0 {
            diff = extra(w, pos, e.t as u32);
            pos += e.t as i64;
        }
        let dc = preds[c] + diff;
        preds[c] = dc;
        let g = (m * nslots as i64 + s as i64 - g_off) << 17;
        let recording = m < m_rec_end;
        if recording {
            rec.rp.push(bstart);
            rec.rd.push(dc);
        }
        let lut = &ctx.acl[s];
        let mut k = 1i64;
        while k < 64 {
            let e = lut[peek16(w, pos)];
            if !e.some() {
                return SpanEnd {
                    kind: Kind::Err(Why::Code),
                    pos: bstart,
                    m,
                    s,
                };
            }
            pos += e.n as i64;
            if e.run < 0 {
                break;
            }
            let mut val = e.val as i64;
            if e.t != 0 {
                val = extra(w, pos, e.t as u32);
                pos += e.t as i64;
            }
            k += e.run as i64;
            if k > 63 {
                return SpanEnd {
                    kind: Kind::Err(Why::Overflow),
                    pos: bstart,
                    m,
                    s,
                };
            }
            if val != 0 && recording {
                rec.ra.push(g | (k << 11) | (val + 1024));
            }
            k += 1;
        }
        if pos > bit_end {
            return SpanEnd {
                kind: Kind::Err(Why::Eod),
                pos: bstart,
                m,
                s,
            };
        }
        s += 1;
        if s == nslots {
            s = 0;
            m += 1;
        }
    }
}

pub fn padding_ok(buf: &[u8], pos: i64, bit_end: i64) -> bool {
    let n = bit_end - pos;
    if !(0..=7).contains(&n) {
        return false;
    }
    if n == 0 {
        return true;
    }
    let Some(&b) = buf.get((pos >> 3) as usize) else {
        return false;
    };
    let mask = (1u32 << n) - 1;
    (b as u32 & mask) == mask
}

pub struct Shared {
    pub hdr: Header,
    pub geo: Geometry,
    pub ctx: Ctx,
}

thread_local! {
    static LIVE_TABLES: RefCell<Weak<Shared>> = const { RefCell::new(Weak::new()) };
}

impl Shared {
    pub fn new(data: &[u8]) -> Result<Rc<Shared>, JpegError> {
        Self::from_header(parse_headers(data)?)
    }

    pub(super) fn from_header(hdr: Header) -> Result<Rc<Shared>, JpegError> {
        let active = LIVE_TABLES.try_with(|cell| cell.borrow().upgrade()).ok().flatten();
        if let Some(previous) = active.filter(|s| s.hdr == hdr) {
            return Ok(previous);
        }
        let geo = Geometry::new(&hdr)?;
        let mut dc_cache: FxMap<u8, Rc<Lut>> = FxMap::default();
        let mut ac_cache: FxMap<u8, Rc<Lut>> = FxMap::default();
        for sc in &hdr.scan {
            if !dc_cache.contains_key(&sc.td) {
                let t = hdr.dc[sc.td as usize]
                    .as_ref()
                    .ok_or_else(|| JpegError("missing DC table".into()))?;
                dc_cache.insert(sc.td, Rc::new(build_dc_lut(t)?));
            }
            if !ac_cache.contains_key(&sc.ta) {
                let t = hdr.ac[sc.ta as usize]
                    .as_ref()
                    .ok_or_else(|| JpegError("missing AC table".into()))?;
                ac_cache.insert(sc.ta, Rc::new(build_ac_lut(t)?));
            }
        }
        let dcl = geo
            .slot_comp
            .iter()
            .map(|&sc| dc_cache[&hdr.scan[sc].td].clone())
            .collect();
        let acl = geo
            .slot_comp
            .iter()
            .map(|&sc| ac_cache[&hdr.scan[sc].ta].clone())
            .collect();
        let ctx = Ctx {
            dcl,
            acl,
            slot_comp: geo.slot_comp.clone(),
            nslots: geo.nslots,
        };
        for c in &geo.scomp {
            let Some(table) = hdr.qt.get(hdr.comps[*c].tq as usize).and_then(Option::as_ref) else {
                return err("missing quantization table");
            };
            if table.contains(&0) {
                return err("zero JPEG quantizer");
            }
        }
        let tables = Rc::new(Shared { hdr, geo, ctx });
        let _ = LIVE_TABLES.try_with(|cell| *cell.borrow_mut() = Rc::downgrade(&tables));
        Ok(tables)
    }
}

#[derive(Debug, Clone)]
pub struct Interval {
    pub k: usize,
    pub m0: i64,
    pub m1: i64,
    pub has_data: bool,
    pub valid: bool,
    pub why: Option<Why>,
    pub err_mcu: Option<i64>,
    pub starts: Vec<i64>,
    pub bit_end: i64,
    pub kind: Kind,
    pub end_pos: i64,
    pub end_mcu: i64,
    pub ub: i64,
    pub ue: i64,
    pub rst: Option<u8>,
}

pub struct Decoded {
    pub data: Rc<Vec<u8>>,
    pub sh: Rc<Shared>,
    pub start: usize,
    pub buf: Vec<u8>,
    pub intervals: Vec<(usize, usize, Option<u8>)>,
    pub r2u: Vec<i64>,
    pub eoi: Option<usize>,
    pub bogus: Vec<usize>,
    pub w: Vec<u32>,
    pub n: usize,
    pub iv_mcus: Vec<(i64, i64)>,
    pub blk_pos: Vec<i64>,
    pub dc: Vec<i64>,
    pub known: Vec<bool>,
    pub ac: Vec<i64>,
    pub iv: Vec<Interval>,
    pub sync: FxMap<i64, i64>,
    pub valid: bool,
}

impl Decoded {
    pub fn new(data: Rc<Vec<u8>>, sh: Rc<Shared>) -> Decoded {
        let start = sh.hdr.scan_start;
        let un = unstuff(&data, start);
        let w = windows32(&un.buf);
        let n = sh.geo.nmcu;
        let ri = sh.hdr.ri;
        let iv_mcus = if ri > 0 {
            (0..n.div_ceil(ri))
                .map(|k| ((k * ri) as i64, ((k + 1) * ri).min(n) as i64))
                .collect()
        } else {
            vec![(0, n as i64)]
        };
        let mut d = Decoded {
            data,
            sh,
            start,
            buf: un.buf,
            intervals: un.intervals,
            r2u: un.r2u,
            eoi: un.eoi,
            bogus: un.bogus,
            w,
            n,
            iv_mcus,
            blk_pos: Vec::new(),
            dc: Vec::new(),
            known: Vec::new(),
            ac: Vec::new(),
            iv: Vec::new(),
            sync: FxMap::default(),
            valid: false,
        };
        d.decode_all();
        d
    }

    pub fn geo(&self) -> &Geometry {
        &self.sh.geo
    }

    pub fn hdr(&self) -> &Header {
        &self.sh.hdr
    }

    pub fn interval_of_mcu(&self, m: i64) -> usize {
        let ri = self.sh.hdr.ri as i64;
        if ri > 0 {
            (m / ri) as usize
        } else {
            0
        }
    }

    #[inline]
    pub fn u_of(&self, rb: usize) -> i64 {
        self.r2u[rb - self.start]
    }

    fn decode_all(&mut self) {
        let ns = self.sh.geo.nslots;
        let nblk = self.n * ns;
        self.blk_pos = vec![-1; nblk + 1];
        self.dc = vec![0; nblk];
        self.known = vec![false; nblk];
        let mut ac_all = Vec::new();
        let mut ivs = Vec::new();
        let bogus_u: Vec<i64> = self.bogus.iter().map(|&b| self.r2u[b - self.start]).collect();
        let n_iv_data = self.intervals.len();
        let ncomp = self.sh.geo.ncomp;
        for (k, &(m0, m1)) in self.iv_mcus.iter().enumerate() {
            if k >= n_iv_data {
                ivs.push(Interval {
                    k,
                    m0,
                    m1,
                    has_data: false,
                    valid: false,
                    why: Some(Why::MissingData),
                    err_mcu: Some(m0),
                    starts: Vec::new(),
                    bit_end: 0,
                    kind: Kind::End,
                    end_pos: 0,
                    end_mcu: 0,
                    ub: 0,
                    ue: 0,
                    rst: None,
                });
                continue;
            }
            let (ub, ue, rst) = self.intervals[k];
            let bit_end = ue as i64 * 8;
            let mut rec = Rec::default();
            let mut starts = Vec::new();
            let extra = (m1 - m0) + 2;
            let mut preds = vec![0i64; ncomp];
            let end = decode_span(
                &self.w,
                ub as i64 * 8,
                m0,
                0,
                &mut preds,
                m1,
                m1 + extra,
                bit_end,
                &self.sh.ctx,
                &mut rec,
                0,
                None,
                FAR,
                Some(&mut starts),
            );
            let nrec = rec.rp.len();
            let g0 = m0 as usize * ns;
            self.blk_pos[g0..g0 + nrec].copy_from_slice(&rec.rp);
            self.dc[g0..g0 + nrec].copy_from_slice(&rec.rd);
            for kk in &mut self.known[g0..g0 + nrec] {
                *kk = true;
            }
            ac_all.extend_from_slice(&rec.ra);
            for j in 0..nrec {
                self.sync.insert(rec.rp[j] * 16 + (j % ns) as i64, m0 + (j / ns) as i64);
            }
            if end.kind == Kind::End {
                starts.push(end.pos);
            }
            let why = match end.kind {
                Kind::Err(w) => Some(w),
                _ => None,
            };
            let mut info = Interval {
                k,
                m0,
                m1,
                has_data: true,
                valid: false,
                why,
                err_mcu: None,
                starts,
                bit_end,
                kind: end.kind,
                end_pos: end.pos,
                end_mcu: end.m,
                ub: ub as i64,
                ue: ue as i64,
                rst,
            };
            let (valid, why2, err_mcu) = self.check_interval(&info, &bogus_u);
            info.valid = valid;
            info.why = why2;
            info.err_mcu = err_mcu;
            ivs.push(info);
        }
        self.ac = ac_all;
        self.iv = ivs;
        self.valid = self.iv.iter().all(|i| i.valid) && self.eoi.is_some() && self.intervals.len() == self.iv_mcus.len();
    }

    fn check_interval(&self, info: &Interval, bogus_u: &[i64]) -> (bool, Option<Why>, Option<i64>) {
        let (m0, m1) = (info.m0, info.m1);
        let need = (m1 - m0) as usize;
        let starts = &info.starts;
        let failed_at = m0 + (starts.len() as i64 - 1).max(0);
        for &b in bogus_u {
            if info.ub <= b && b < info.ue {
                return (false, Some(Why::Bogus), Some(failed_at));
            }
        }
        if starts.len() <= need {
            return (false, Some(info.why.unwrap_or(Why::Short)), Some(failed_at));
        }
        let endp = starts[need];
        if !padding_ok(&self.buf, endp, info.bit_end) {
            if endp > info.bit_end {
                return (false, Some(Why::Eod), Some(m1 - 1));
            }
            return (false, Some(Why::BitsLeft(info.bit_end - endp)), Some(m1));
        }
        let k = info.k;
        if self.sh.hdr.ri > 0 && k > 0 && info.rst != Some(((k - 1) % 8) as u8) {
            return (false, Some(Why::RstSequence), Some(m0));
        }
        (true, None, None)
    }

    pub(crate) fn coef_block(&self, g: usize) -> Block {
        let mut coef = [0.; 64];
        coef[0] = self.dc[g] as f32;
        let lo = self.ac.partition_point(|a| (a >> 17) < g as i64);
        for &a in &self.ac[lo..] {
            if (a >> 17) != g as i64 {
                break;
            }
            coef[ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
        }
        coef
    }

    pub fn coef_array(&self) -> Vec<[f32; 64]> {
        let nblk = self.n * self.sh.geo.nslots;
        let mut out = vec![[0.0f32; 64]; nblk];
        for (g, o) in out.iter_mut().enumerate() {
            o[0] = self.dc[g] as f32;
        }
        for &a in &self.ac {
            let g = (a >> 17) as usize;
            if g < nblk {
                let k = ((a >> 11) & 63) as usize;
                out[g][ZIGZAG[k]] = ((a & 2047) - 1024) as f32;
            }
        }
        out
    }
}

pub fn qtables(sh: &Shared) -> Vec<[f32; 64]> {
    sh.geo
        .scomp
        .iter()
        .map(|&ci| {
            let t = sh.hdr.qt[sh.hdr.comps[ci].tq as usize & 15].unwrap();
            std::array::from_fn(|i| t[i] as f32)
        })
        .collect()
}

pub type Block = [f32; 64];

pub(crate) fn outside8(b: &Block) -> bool {
    b.iter().any(|&x| x < -128. || x > 127.)
}

pub(crate) fn block_variation(b: &Block) -> f32 {
    let v: f32 = sum_by(56, |k| (b[k + 8] - b[k]).abs());
    let h: f32 = sum_by(56, |k| {
        let i = k + k / 7;
        (b[i + 1] - b[i]).abs()
    });
    v + h
}

pub fn dct_basis() -> &'static Block {
    use std::sync::OnceLock;
    static A: OnceLock<Block> = OnceLock::new();
    A.get_or_init(|| {
        std::array::from_fn(|i| {
            let (x, u) = (i / 8, i % 8);
            let s = if u == 0 { 0.5f64.sqrt() } else { 1.0 };
            let ang = ((2 * x + 1) * u) as f64 * std::f64::consts::PI / 16.0;
            (s / 2.0 * ang.cos()) as f32
        })
    })
}

pub fn idct_block(coef: &Block, qt: &Block) -> Block {
    let a = dct_basis();
    let f: Block = std::array::from_fn(|i| coef[i] * qt[i]);
    let t = mm8(a, false, &f, false);
    mm8(&t, false, a, true)
}

pub fn sample_conflicts(blocks: &[Block], qt: &Block) -> Vec<bool> {
    let a = dct_basis();
    let unc: Block = std::array::from_fn(|i| qt[i] * 0.5 + 0.25);
    let mut conflicts = vec![false; blocks.len()];
    let mut ids: Vec<usize> = (0..blocks.len())
        .filter(|&i| {
            let b = &blocks[i];
            b.iter().any(|&v| v < -128.0) || b.iter().any(|&v| v > 127.0)
        })
        .collect();
    let mut current: Vec<Block> = ids.iter().map(|&i| blocks[i]).collect();
    for _ in 0..12 {
        if ids.is_empty() {
            break;
        }
        let mut next_ids = Vec::new();
        let mut next_cur = Vec::new();
        for (j, &id) in ids.iter().enumerate() {
            let cur = &current[j];
            let clipped: Block = std::array::from_fn(|i| cur[i].clamp(-128.0, 127.0));
            let r: Block = std::array::from_fn(|i| cur[i] - clipped[i]);
            let norm2: f32 = sum_by(64, |i| r[i] * r[i]);
            let dct = mm8(&mm8(a, true, &r, false), false, a, false);
            let bound: f32 = sum_by(64, |i| dct[i].abs() * unc[i]);
            let orig = &blocks[id];
            let delta: Block = std::array::from_fn(|i| orig[i] - clipped[i]);
            let dot: f32 = sum_by(64, |i| delta[i] * r[i]);
            let separated = dot > bound + 2.0f32 * norm2.sqrt();
            if separated {
                conflicts[id] = true;
            }
            if !separated && norm2 > 4.0 {
                let off = mm8(&mm8(a, true, &delta, false), false, a, false);
                let off: Block = std::array::from_fn(|i| off[i].clamp(-unc[i], unc[i]));
                let back = mm8(&mm8(a, false, &off, false), false, a, true);
                next_cur.push(std::array::from_fn(|i| orig[i] - back[i]));
                next_ids.push(id);
            }
        }
        ids = next_ids;
        current = next_cur;
    }
    conflicts
}

pub fn planes_from_blocks(geo: &Geometry, pix: &[Block], g_lo: usize, g_hi: usize) -> (Vec<Plane>, usize) {
    let m_lo = g_lo / geo.nslots;
    let m_hi = (g_hi - 1) / geo.nslots + 1;
    let r0 = m_lo / geo.mcux;
    let r1 = (m_hi - 1) / geo.mcux + 1;
    let mut planes: Vec<Plane> = (0..geo.scomp.len())
        .map(|si| {
            let (_, v) = geo.hv[si];
            Plane::zeros((r1 - r0) * v * 8, geo.bw[si] * 8)
        })
        .collect();
    for g in g_lo..g_hi {
        let si = geo.blk_comp[g];
        let v = geo.hv[si].1;
        let by = geo.blk_by[g] - r0 * v;
        let bx = geo.blk_bx[g];
        planes[si].put_block(by, bx, &pix[g - g_lo]);
    }
    (planes, r0)
}

#[derive(Clone, Debug)]
pub struct Plane {
    pub h: usize,
    pub w: usize,
    pub d: Vec<f32>,
}

impl Plane {
    pub fn zeros(h: usize, w: usize) -> Plane {
        Plane {
            h,
            w,
            d: vec![0.0; h * w],
        }
    }
    #[inline(always)]
    pub fn at(&self, y: usize, x: usize) -> f32 {
        self.d[y * self.w + x]
    }
    pub fn put_block(&mut self, by: usize, bx: usize, b: &Block) {
        for r in 0..8 {
            let o = (by * 8 + r) * self.w + bx * 8;
            self.d[o..o + 8].copy_from_slice(&b[r * 8..r * 8 + 8]);
        }
    }
    pub fn crop(&self, y0: usize, y1: usize, x0: usize, x1: usize) -> Plane {
        let mut p = Plane::zeros(y1 - y0, x1 - x0);
        for y in y0..y1 {
            p.d[(y - y0) * p.w..(y - y0 + 1) * p.w].copy_from_slice(&self.d[y * self.w + x0..y * self.w + x1]);
        }
        p
    }
}
