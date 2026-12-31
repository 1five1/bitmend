use super::super::scan::{build_ac_lut, build_dc_lut, ext, HuffTable, Lut, ZIGZAG};
use super::harvest::Table;

const FINAL: u16 = 0x100;

pub(super) struct Stream {
    pub buf: Vec<u8>,
    pub marks: Vec<(usize, u16)>,
    pub raw: Vec<u32>,
    pub base: usize,
    pub end: usize,
    pub eoi: bool,
}

pub(super) fn unstuff(data: &[u8], base: usize) -> Stream {
    let last = data
        .get(base..)
        .and_then(|d| d.windows(2).rposition(|w| w == [0xff, 0xd9]))
        .map(|p| p + base);
    let end = last.unwrap_or(data.len());
    let mut buf = Vec::with_capacity(end.saturating_sub(base) + 8);
    let mut marks = Vec::new();
    let mut raw = vec![0u32; end.saturating_sub(base) + 1];
    let mut i = base;
    while i < end {
        raw[i - base] = buf.len() as u32;
        let b = data[i];
        if b != 0xff {
            buf.push(b);
            i += 1;
            continue;
        }
        match data.get(i + 1) {
            Some(0) => {
                buf.push(0xff);
                raw[i + 1 - base] = buf.len() as u32;
                i += 2;
            }
            Some(0xff) => i += 1,
            Some(&m) if i + 1 < end => {
                marks.push((buf.len(), u16::from(m)));
                raw[i + 1 - base] = buf.len() as u32;
                i += 2;
            }
            _ => {
                buf.push(0xff);
                i += 1;
            }
        }
    }
    raw[end - base] = buf.len() as u32;
    marks.push((buf.len(), FINAL));
    buf.extend_from_slice(&[0; 8]);
    Stream {
        buf,
        marks,
        raw,
        base,
        end,
        eoi: last.is_some(),
    }
}

impl Stream {
    pub fn barrier(&self) -> usize {
        self.marks
            .iter()
            .rev()
            .find(|m| !(0xd0..=0xd7).contains(&m.1) && m.1 != FINAL)
            .map_or(0, |m| m.0)
    }
    #[inline(always)]
    fn peek(&self, pos: u64) -> u32 {
        let b = (pos >> 3) as usize;
        let w = u32::from_be_bytes([self.buf[b], self.buf[b + 1], self.buf[b + 2], self.buf[b + 3]]);
        (w << (pos & 7)) >> 16
    }
}

pub(super) struct Part {
    pub h: usize,
    pub v: usize,
    pub dc: usize,
    pub ac: usize,
}

pub(super) struct Plan {
    pub parts: Vec<Part>,
    pub ri: Option<usize>,
}

impl Plan {
    pub fn per_mcu(&self) -> usize {
        self.parts.iter().map(|p| p.h * p.v).sum()
    }
}

pub(super) struct Luts {
    pub dc: Vec<Lut>,
    pub ac: Vec<Lut>,
}

pub(super) fn luts(dc: &[Table], ac: &[Table]) -> Option<Luts> {
    let conv = |t: &Table| HuffTable {
        bits: t.bits,
        vals: t.vals.clone(),
    };
    Some(Luts {
        dc: dc.iter().map(|t| build_dc_lut(&conv(t)).ok()).collect::<Option<_>>()?,
        ac: ac.iter().map(|t| build_ac_lut(&conv(t)).ok()).collect::<Option<_>>()?,
    })
}

#[derive(Default, Clone)]
pub(super) struct Dec {
    pub mcus: usize,
    pub blocks: Vec<[i16; 64]>,
    pub starts: Vec<u64>,
    pub preds: Vec<[i16; 4]>,
    pub ri: usize,
    pub meet: Option<(usize, usize, [i32; 4])>,
}

struct Reader<'a> {
    s: &'a Stream,
    pos: u64,
    limit: u64,
}

impl Reader<'_> {
    #[inline(always)]
    fn bits(&mut self, t: u32) -> i32 {
        let v = self.s.peek(self.pos) >> (16 - t);
        self.pos += u64::from(t);
        ext(i64::from(v), t) as i32
    }
    fn block(&mut self, dc: &Lut, ac: &Lut, pred: &mut i32, out: &mut [i16; 64]) -> bool {
        *out = [0; 64];
        let e = dc[self.s.peek(self.pos) as usize];
        if e.n == 0 {
            return false;
        }
        self.pos += u64::from(e.n);
        let diff = if e.t == 0 { i32::from(e.val) } else { self.bits(u32::from(e.t)) };
        *pred += diff;
        if pred.abs() > 2047 || self.pos > self.limit {
            return false;
        }
        out[0] = *pred as i16;
        let mut k = 1;
        while k < 64 {
            if self.pos > self.limit {
                return false;
            }
            let e = ac[self.s.peek(self.pos) as usize];
            if e.n == 0 {
                return false;
            }
            self.pos += u64::from(e.n);
            if e.run < 0 {
                break;
            }
            k += e.run as usize;
            if e.t == 0 && e.val == 0 {
                k += 1;
                if k > 63 {
                    return false;
                }
                continue;
            }
            if k > 63 {
                return false;
            }
            let v = if e.t == 0 { i32::from(e.val) } else { self.bits(u32::from(e.t)) };
            out[ZIGZAG[k]] = v as i16;
            k += 1;
        }
        self.pos <= self.limit
    }
}

pub(super) fn decode(
    s: &Stream,
    start: usize,
    luts: &Luts,
    plan: &Plan,
    refer: Option<&Dec>,
    keep: bool,
    budget: &mut usize,
) -> Option<Dec> {
    let per = plan.per_mcu();
    let mut mi = s.marks.partition_point(|m| m.0 < start);
    let mut r = Reader {
        s,
        pos: start as u64 * 8,
        limit: s.marks[mi].0 as u64 * 8,
    };
    let mut d = Dec::default();
    let mut preds = [0i32; 4];
    let mut scratch = [0i16; 64];
    let (mut in_iv, mut seen, mut ri, mut j) = (0usize, 0usize, plan.ri.unwrap_or(0), 0usize);
    let fixed = plan.ri.is_some();
    loop {
        if let Some(rf) = refer {
            while j < rf.starts.len() && rf.starts[j] < r.pos {
                j += 1;
            }
            let aligned = rf.ri == 0 || (in_iv == j % rf.ri && seen == j / rf.ri);
            if j < rf.starts.len() && rf.starts[j] == r.pos && aligned {
                d.meet = Some((d.mcus, j, preds));
                d.mcus += rf.mcus - j;
                d.ri = rf.ri;
                return Some(d);
            }
        }
        if keep {
            d.starts.push(r.pos);
            d.preds.push(preds.map(|p| p as i16));
        }
        for (c, part) in plan.parts.iter().enumerate() {
            for _ in 0..part.h * part.v {
                let out = if keep {
                    d.blocks.push([0; 64]);
                    d.blocks.last_mut().unwrap()
                } else {
                    &mut scratch
                };
                if !r.block(&luts.dc[part.dc], &luts.ac[part.ac], &mut preds[c], out) {
                    return None;
                }
            }
        }
        d.mcus += 1;
        in_iv += 1;
        *budget = budget.checked_sub(per)?;
        if ri > 0 && in_iv > ri {
            return None;
        }
        let rem = r.limit - r.pos;
        if rem < 8 && (rem == 0 || s.peek(r.pos) >> (16 - rem) == (1 << rem) - 1) {
            let code = s.marks[mi].1;
            if code == FINAL {
                d.ri = ri;
                return Some(d);
            }
            if !(0xd0..=0xd7).contains(&code) || usize::from(code - 0xd0) != seen % 8 {
                return None;
            }
            if ri == 0 && !fixed {
                ri = in_iv;
            } else if in_iv != ri {
                return None;
            }
            seen += 1;
            in_iv = 0;
            preds = [0; 4];
            r.pos = r.limit;
            mi += 1;
            r.limit = s.marks[mi].0 as u64 * 8;
        }
    }
}
