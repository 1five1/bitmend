use super::layout::{Frame, Scan};

pub type Coefs = Vec<Vec<i16>>;

pub fn blank(frame: &Frame) -> Coefs {
    frame.comps.iter().map(|c| vec![0i16; c.stride * c.rows * 64]).collect()
}

pub struct Stream {
    pub buf: Vec<u8>,
    pub raw: Vec<u32>,
    pub segs: Vec<(u32, u32, bool)>,
    pub mark: Vec<u8>,
}

impl Stream {
    pub fn new(data: &[u8], scan: &Scan) -> Stream {
        let mut buf = Vec::with_capacity(scan.end - scan.start + 4);
        let mut raw = Vec::with_capacity(scan.end - scan.start + 4);
        let mut segs = Vec::new();
        let mut mark = vec![0u8];
        let mut from = 0u32;
        let mut ok = true;
        let mut i = scan.start;
        while i < scan.end {
            let x = data[i];
            if x == 255 && i + 1 < scan.end {
                let y = data[i + 1];
                if y == 0 {
                    buf.push(255);
                    raw.push(i as u32);
                } else {
                    let to = buf.len() as u32 * 8;
                    let want = 0xd0 + (segs.len() % 8) as u8;
                    segs.push((from, to, ok));
                    mark.push(y);
                    from = to;
                    ok = y == want;
                }
                i += 2;
                continue;
            }
            buf.push(x);
            raw.push(i as u32);
            i += 1;
        }
        let end = buf.len() as u32 * 8;
        segs.push((from, end, ok));
        Stream { buf, raw, segs, mark }
    }

    #[inline]
    fn peek(&self, pos: u32) -> u32 {
        let i = (pos >> 3) as usize;
        let w = if i + 3 <= self.buf.len() {
            ((self.buf[i] as u32) << 16) | ((self.buf[i + 1] as u32) << 8) | self.buf[i + 2] as u32
        } else {
            let b = |k: usize| *self.buf.get(i + k).unwrap_or(&0) as u32;
            (b(0) << 16) | (b(1) << 8) | b(2)
        };
        (w >> (8 - (pos & 7))) & 0xffff
    }

    pub fn flip(&mut self, bit: usize) {
        self.buf[bit >> 3] ^= 0x80 >> (bit & 7);
    }

    pub fn bits(&self) -> usize {
        self.buf.len() * 8
    }
}

pub struct Plan {
    pub comp: Vec<u8>,
    pub slot: Vec<u8>,
    pub at: Vec<u32>,
    pub bpm: usize,
}

impl Plan {
    pub fn new(frame: &Frame, scan: &Scan) -> Plan {
        let (mut comp, mut slot, mut at) = (Vec::new(), Vec::new(), Vec::new());
        if scan.comps.len() == 1 {
            let c = scan.comps[0];
            let fc = &frame.comps[c];
            for by in 0..fc.bh {
                for bx in 0..fc.bw {
                    comp.push(c as u8);
                    slot.push(0);
                    at.push((by * fc.stride + bx) as u32);
                }
            }
            return Plan { comp, slot, at, bpm: 1 };
        }
        let mut bpm = 0;
        for my in 0..frame.mcuy {
            for mx in 0..frame.mcux {
                bpm = 0;
                for (s, &c) in scan.comps.iter().enumerate() {
                    let fc = &frame.comps[c];
                    for y in 0..fc.v {
                        for x in 0..fc.h {
                            comp.push(c as u8);
                            slot.push(s as u8);
                            at.push(((my * fc.v + y) * fc.stride + mx * fc.h + x) as u32);
                            bpm += 1;
                        }
                    }
                }
            }
        }
        Plan { comp, slot, at, bpm }
    }

    pub fn len(&self) -> usize {
        self.at.len()
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct State {
    pub pos: u32,
    pub eob: u32,
    pub pred: [i32; 4],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Why {
    Code,
    Band,
    Short,
    Padding,
    Excess,
    Marker,
    Table,
}

impl Why {
    pub fn text(self) -> &'static str {
        match self {
            Why::Code => "an invalid Huffman code",
            Why::Band => "a coefficient index past the spectral band",
            Why::Short => "too few blocks for the entropy data",
            Why::Padding => "invalid padding bits",
            Why::Excess => "excess entropy data",
            Why::Marker => "an unexpected restart marker",
            Why::Table => "a missing Huffman table",
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Break {
    pub why: Why,
    pub pos: usize,
    pub block: usize,
}

pub type Memo = std::collections::HashMap<(u32, u32, u32), bool>;

pub enum Stop {
    Known(bool),
    Broke(Break),
    Synced(usize),
    Shifted(usize, usize, [i32; 4]),
    Spent,
}

#[derive(Default, Clone)]
pub struct Chain {
    pub pos: Vec<u32>,
    pub eob: Vec<u32>,
    pub pred: Vec<[i32; 4]>,
    pub phase: Vec<u8>,
    pub vals: Vec<i16>,
    pub first_err: usize,
    pub restart: usize,
    pub end: u32,
}

#[derive(Default, Clone)]
pub struct Trace {
    pub states: Vec<State>,
}

pub enum Src<'a> {
    Work,
    Snap(&'a Coefs),
    Overlay { base: &'a [i16], cur: &'a [[i16; 64]], lo: usize, mask: &'a [bool; 64] },
}

pub struct Sync<'a> {
    pub trace: &'a Trace,
    pub after: usize,
    pub upto: usize,
    pub full: bool,
    pub shift: bool,
    pub memo: Option<&'a Memo>,
    pub seen: Option<&'a std::cell::RefCell<Vec<(u32, u32, u32)>>>,
    pub past: u32,
}

pub struct Decoder<'a> {
    pub scan: &'a Scan,
    pub plan: &'a Plan,
    pub stream: &'a Stream,
}

#[inline]
fn extend(v: u32, s: u32) -> i32 {
    if s == 0 {
        0
    } else if v < 1 << (s - 1) {
        v as i32 - (1 << s) + 1
    } else {
        v as i32
    }
}

impl<'a> Decoder<'a> {
    #[inline]
    fn take(&self, pos: &mut u32, n: u32, end: u32) -> Result<u32, Why> {
        if n == 0 {
            return Ok(0);
        }
        if *pos + n > end {
            return Err(Why::Short);
        }
        let v = self.stream.peek(*pos) >> (16 - n);
        *pos += n;
        Ok(v)
    }

    #[inline]
    fn sym(&self, t: &super::huffman::Table, pos: &mut u32, end: u32) -> Result<u8, Why> {
        let w = self.stream.peek(*pos);
        let Some((s, len)) = t.decode(w) else {
            return Err(if *pos + 16 > end { Why::Short } else { Why::Code });
        };
        if *pos + len > end {
            return Err(Why::Short);
        }
        *pos += len;
        Ok(s)
    }

    pub fn block(&self, b: &mut [i16; 64], slot: usize, st: &mut State, end: u32) -> Result<(), Why> {
        self.block_with(b, slot, st, end, &mut |_, _| {})
    }

    fn block_with<M: FnMut(u32, u32)>(&self, b: &mut [i16; 64], slot: usize, st: &mut State, end: u32, raw: &mut M) -> Result<(), Why> {
        let sc = self.scan;
        let al = sc.al as u32;
        if sc.ss == 0 {
            if sc.ah == 0 {
                let t = sc.dc[slot].as_deref().ok_or(Why::Table)?;
                let s = self.sym(t, &mut st.pos, end)? as u32;
                if s > 11 {
                    return Err(Why::Code);
                }
                raw(st.pos, s);
                let v = self.take(&mut st.pos, s, end)?;
                st.pred[slot] = st.pred[slot].wrapping_add(extend(v, s));
                b[0] = (st.pred[slot] << al) as i16;
            } else {
                raw(st.pos, 1);
                if self.take(&mut st.pos, 1, end)? == 1 {
                    b[0] |= 1 << al;
                }
            }
            return Ok(());
        }
        let t = sc.ac[0].as_deref().ok_or(Why::Table)?;
        let (ss, se) = (sc.ss, sc.se);
        if sc.ah == 0 {
            for v in &mut b[ss..=se] {
                *v = 0;
            }
            if st.eob > 0 {
                st.eob -= 1;
                return Ok(());
            }
            let mut k = ss;
            while k <= se {
                let rs = self.sym(t, &mut st.pos, end)? as u32;
                let (r, s) = (rs >> 4, rs & 15);
                if s == 0 {
                    if r < 15 {
                        st.eob = (1 << r) - 1 + self.take(&mut st.pos, r, end)?;
                        break;
                    }
                    k += 16;
                    if k > se + 1 {
                        return Err(Why::Band);
                    }
                    continue;
                }
                if s > 10 {
                    return Err(Why::Code);
                }
                k += r as usize;
                if k > se {
                    return Err(Why::Band);
                }
                raw(st.pos, s);
                let v = self.take(&mut st.pos, s, end)?;
                b[k] = (extend(v, s) << al) as i16;
                k += 1;
            }
            return Ok(());
        }
        let p1 = 1i32 << al;
        let mut k = ss;
        if st.eob == 0 {
            while k <= se {
                let rs = self.sym(t, &mut st.pos, end)? as u32;
                let (mut r, s) = (rs >> 4, rs & 15);
                let mut val = 0i32;
                if s != 0 {
                    if s != 1 {
                        return Err(Why::Code);
                    }
                    raw(st.pos, 1);
                    val = if self.take(&mut st.pos, 1, end)? == 1 { p1 } else { -p1 };
                } else if r != 15 {
                    st.eob = (1 << r) + self.take(&mut st.pos, r, end)?;
                    break;
                }
                let mut placed = false;
                while k <= se {
                    let c = b[k] as i32;
                    if c != 0 {
                        raw(st.pos, 1);
                        if self.take(&mut st.pos, 1, end)? == 1 && c & p1 == 0 {
                            b[k] = (if c >= 0 { c + p1 } else { c - p1 }) as i16;
                        }
                    } else {
                        if r == 0 {
                            placed = true;
                            break;
                        }
                        r -= 1;
                    }
                    k += 1;
                }
                if !placed {
                    return Err(Why::Band);
                }
                if val != 0 {
                    b[k] = val as i16;
                }
                k += 1;
            }
        }
        if st.eob > 0 {
            while k <= se {
                let c = b[k] as i32;
                if c != 0 {
                    raw(st.pos, 1);
                }
                if c != 0 && self.take(&mut st.pos, 1, end)? == 1 && c & p1 == 0 {
                    b[k] = (if c >= 0 { c + p1 } else { c - p1 }) as i16;
                }
                k += 1;
            }
            st.eob -= 1;
        }
        Ok(())
    }

    pub fn free_run(&self, keep: bool) -> (Vec<usize>, Vec<[i16; 64]>, Vec<[i32; 4]>) {
        let (mut ends, mut vals, mut preds) = (Vec::new(), Vec::new(), Vec::new());
        if self.stream.segs.len() != 1 || self.plan.len() == 0 {
            return (ends, vals, preds);
        }
        let (start, end) = (self.stream.segs[0].0, self.stream.segs[0].1);
        let mut st = State { pos: start, ..Default::default() };
        let mut b = [0i16; 64];
        let n = self.plan.len();
        let bpm = self.plan.bpm.max(1);
        for j in 0..n * 2 + 64 {
            if st.eob == 0 && self.padded(st.pos, end).is_ok() {
                ends.push(j);
                if ends.len() > 4 {
                    break;
                }
            }
            let slot = self.plan.slot[if j < n { j } else { j % bpm }] as usize;
            if keep {
                preds.push(st.pred);
            }
            if self.block(&mut b, slot, &mut st, end).is_err() {
                break;
            }
            if keep {
                vals.push(b);
            }
        }
        (ends, vals, preds)
    }

    pub fn padded(&self, pos: u32, end: u32) -> Result<(), Why> {
        let rem = (8 - (pos & 7)) & 7;
        if pos + rem > end {
            return Err(Why::Short);
        }
        if rem > 0 && self.stream.peek(pos) >> (16 - rem) != (1 << rem) - 1 {
            return Err(Why::Padding);
        }
        if pos + rem < end {
            return Err(Why::Excess);
        }
        Ok(())
    }

    fn ahead(&self, pos: u32, phase: usize, end: u32, pat: &[u8], budget: &mut u64) -> usize {
        let mut st = State { pos, ..Default::default() };
        let mut b = [0i16; 64];
        let bpm = pat.len();
        for i in 0..48 {
            if st.eob == 0 && self.padded(st.pos, end).is_ok() {
                return 64;
            }
            if *budget == 0 {
                return i;
            }
            *budget -= 1;
            if self.block(&mut b, pat[(phase + i) % bpm] as usize, &mut st, end).is_err() {
                return i;
            }
        }
        48
    }

    pub fn chain(&self, seg: usize, budget: &mut u64) -> Option<Chain> {
        let n = self.plan.len();
        let bpm = self.plan.bpm.max(1);
        if self.scan.ah > 0 || n < bpm {
            return None;
        }
        let pat: Vec<u8> = self.plan.slot[..bpm].to_vec();
        let (start, end, _) = *self.stream.segs.get(seg)?;
        let (ss, se) = (self.scan.ss, self.scan.se);
        let mut ch = Chain { first_err: usize::MAX, ..Default::default() };
        let mut st = State { pos: start, ..Default::default() };
        let mut q = 0usize;
        let mut b = [0i16; 64];
        let cap = n * 3 + 256;
        loop {
            if st.eob == 0 && self.padded(st.pos, end).is_ok() {
                ch.end = st.pos;
                break;
            }
            if ch.pos.len() > cap || *budget == 0 {
                return None;
            }
            *budget -= 1;
            let mut nx = st;
            for v in &mut b[ss..=se] {
                *v = 0;
            }
            match self.block(&mut b, pat[q % bpm] as usize, &mut nx, end) {
                Ok(()) => {
                    ch.pos.push(st.pos);
                    ch.eob.push(st.eob);
                    ch.pred.push(st.pred);
                    ch.phase.push((q % bpm) as u8);
                    ch.vals.extend_from_slice(&b[ss..=se]);
                    st = nx;
                    q += 1;
                }
                Err(_) => {
                    if ch.first_err == usize::MAX {
                        ch.first_err = ch.pos.len();
                    }
                    let p = st.pos + 1;
                    if p + 8 >= end {
                        return None;
                    }
                    st = State { pos: p, ..Default::default() };
                    q = 0;
                    if bpm > 1 {
                        let mut best = 0;
                        for ph in 0..bpm {
                            let got = self.ahead(p, ph, end, &pat, budget);
                            if got > best {
                                best = got;
                                q = ph;
                            }
                        }
                    }
                    ch.restart = ch.pos.len();
                }
            }
        }
        if ch.first_err == usize::MAX {
            ch.first_err = ch.pos.len();
        }
        Some(ch)
    }

    pub fn raw_bits(&self, old: &Coefs) -> Vec<u64> {
        let mut mask = vec![0u64; self.stream.bits() / 64 + 2];
        let mut work: Coefs = old.clone();
        let n = self.plan.len();
        let per = self.per();
        let (lo_k, hi_k) = (self.scan.ss, self.scan.se + 1);
        let mut b = [0i16; 64];
        let mut mark = |p: u32, k: u32| {
            for q in p..p + k {
                mask[(q >> 6) as usize] |= 1u64 << (q & 63);
            }
        };
        for iv in 0..n.div_ceil(per) {
            let Some(&(start, end, _)) = self.stream.segs.get(iv) else {
                break;
            };
            let mut st = State { pos: start, ..Default::default() };
            for j in iv * per..((iv + 1) * per).min(n) {
                let c = self.plan.comp[j] as usize;
                let at = self.plan.at[j] as usize * 64;
                b[lo_k..hi_k].copy_from_slice(&work[c][at + lo_k..at + hi_k]);
                if self.block_with(&mut b, self.plan.slot[j] as usize, &mut st, end, &mut mark).is_err() {
                    return mask;
                }
                work[c][at + lo_k..at + hi_k].copy_from_slice(&b[lo_k..hi_k]);
            }
        }
        mask
    }

    pub fn per(&self) -> usize {
        if self.scan.ri > 0 {
            self.scan.ri * self.plan.bpm
        } else {
            self.plan.len().max(1)
        }
    }

    pub fn interval(&self, work: &mut Coefs, iv: usize, seg: usize, states: &mut Vec<State>) -> Result<(), Break> {
        let n = self.plan.len();
        let per = self.per();
        let (lo, hi) = (iv * per, ((iv + 1) * per).min(n));
        let (start, end, _) = self.stream.segs[seg];
        let mut st = State { pos: start, ..Default::default() };
        let mut b = [0i16; 64];
        let (lo_k, hi_k) = (self.scan.ss, self.scan.se + 1);
        states.clear();
        for j in lo..hi {
            states.push(st);
            let c = self.plan.comp[j] as usize;
            let at = self.plan.at[j] as usize * 64;
            b[lo_k..hi_k].copy_from_slice(&work[c][at + lo_k..at + hi_k]);
            if let Err(why) = self.block(&mut b, self.plan.slot[j] as usize, &mut st, end) {
                return Err(Break { why, pos: st.pos as usize, block: j });
            }
            work[c][at + lo_k..at + hi_k].copy_from_slice(&b[lo_k..hi_k]);
        }
        states.push(st);
        if st.eob != 0 {
            return Err(Break { why: Why::Short, pos: st.pos as usize, block: hi });
        }
        self.padded(st.pos, end).map_err(|why| Break { why, pos: st.pos as usize, block: hi })
    }

    #[allow(clippy::too_many_arguments)]
    pub fn run(
        &self,
        old: &Src,
        work: &mut Coefs,
        from: usize,
        mut st: State,
        mut trace: Option<&mut Trace>,
        sync: Option<Sync>,
        budget: &mut u64,
    ) -> Result<(), Stop> {
        let n = self.plan.len();
        let per = if self.scan.ri > 0 { self.scan.ri * self.plan.bpm } else { n.max(1) };
        let intervals = n.div_ceil(per);
        let segs = &self.stream.segs;
        let fail = |why, pos: u32, block| Err(Stop::Broke(Break { why, pos: pos as usize, block }));
        let mut j = from;
        let mut b = [0i16; 64];
        while j < n {
            let iv = j / per;
            let Some(&(_, end, ok)) = segs.get(iv) else {
                return fail(Why::Short, st.pos, j);
            };
            if !ok {
                return fail(Why::Marker, st.pos, j);
            }
            if let Some(t) = trace.as_deref_mut() {
                if t.states.len() == j {
                    t.states.push(st);
                }
            }
            if let Some(s) = &sync {
                if j > from && j > s.after && j <= s.upto {
                    if let Some(o) = s.trace.states.get(j) {
                        if o.pos == st.pos && o.eob == st.eob && (!s.full || o.pred == st.pred) {
                            return Err(Stop::Synced(j));
                        }
                    }
                    if s.shift {
                        let states = &s.trace.states[..=s.upto.min(s.trace.states.len().saturating_sub(1))];
                        let mut q = states.partition_point(|o| o.pos < st.pos);
                        while q < states.len() && states[q].pos == st.pos {
                            if states[q].eob == st.eob && q != j && j.abs_diff(q) % self.plan.bpm.max(1) == 0 {
                                return Err(Stop::Shifted(j, q, st.pred));
                            }
                            q += 1;
                        }
                    }
                }
            }
            if let Some(s) = &sync {
                if j > from && j > s.after && j % 4 == 0 && st.pos > s.past {
                    let key = (j as u32, st.pos, st.eob);
                    if let Some(&ok) = s.memo.and_then(|m| m.get(&key)) {
                        return Err(Stop::Known(ok));
                    }
                    if let Some(v) = s.seen {
                        v.borrow_mut().push(key);
                    }
                }
            }
            if *budget == 0 {
                return Err(Stop::Spent);
            }
            *budget -= 1;
            let c = self.plan.comp[j] as usize;
            let at = self.plan.at[j] as usize * 64;
            let (lo_k, hi_k) = (self.scan.ss, self.scan.se + 1);
            match old {
                Src::Work => b[lo_k..hi_k].copy_from_slice(&work[c][at + lo_k..at + hi_k]),
                Src::Snap(o) => b[lo_k..hi_k].copy_from_slice(&o[c][at + lo_k..at + hi_k]),
                Src::Overlay { base, cur, lo, mask } => {
                    b[lo_k..hi_k].copy_from_slice(&base[at + lo_k..at + hi_k]);
                    if j >= *lo && j - lo < cur.len() {
                        let v = &cur[j - lo];
                        for q in lo_k..hi_k {
                            if mask[q] {
                                b[q] = v[q];
                            }
                        }
                    }
                }
            }
            if let Err(why) = self.block(&mut b, self.plan.slot[j] as usize, &mut st, end) {
                return fail(why, st.pos, j);
            }
            work[c][at + lo_k..at + hi_k].copy_from_slice(&b[lo_k..hi_k]);
            j += 1;
            if j % per == 0 || j == n {
                if st.eob != 0 {
                    return fail(Why::Short, st.pos, j - 1);
                }
                if let Err(why) = self.padded(st.pos, end) {
                    return fail(why, st.pos, j - 1);
                }
                if j < n {
                    let Some(&(next, _, _)) = segs.get(iv + 1) else {
                        return fail(Why::Short, st.pos, j - 1);
                    };
                    st = State { pos: next, eob: 0, pred: [0; 4] };
                }
            }
        }
        if segs.len() > intervals {
            return fail(Why::Marker, segs[intervals].0, n.saturating_sub(1));
        }
        Ok(())
    }
}

pub fn levels_advance(levels: &mut [[i8; 64]], scan: &Scan) -> bool {
    for &c in &scan.comps {
        if scan.ss > 0 && levels[c][0] < 0 {
            return false;
        }
        for k in scan.ss..=scan.se {
            let l = levels[c][k];
            let ok = if scan.ah == 0 { l < 0 } else { l == scan.ah as i8 && scan.al + 1 == scan.ah };
            if !ok {
                return false;
            }
        }
    }
    for &c in &scan.comps {
        for k in scan.ss..=scan.se {
            levels[c][k] = scan.al as i8;
        }
    }
    true
}
