mod cabac;
mod fill;
mod heads;

use crate::film::bits::unescape;
use cabac::*;
use heads::{Pps, Slice, Sps};

#[derive(Default, Clone)]
pub struct Heads {
    sps: Vec<Sps>,
    pps: Vec<Pps>,
}

impl Heads {
    pub fn add(&mut self, nal: &[u8]) {
        match nal.first().map_or(0, |b| b >> 1 & 63) {
            33 => if let Some(s) = heads::sps(nal) {
                self.sps.retain(|o| o.id != s.id);
                self.sps.push(s);
            },
            34 => if let Some(p) = heads::pps(nal, &self.sps) {
                self.pps.retain(|o| o.id != p.id);
                self.pps.push(p);
            },
            _ => (),
        }
    }
}

#[derive(Debug, PartialEq, Clone, Copy)]
pub enum Read {
    Whole,
    Torn(usize),
    Foreign,
}

#[derive(Clone)]
struct State<'a> {
    c: Cabac<'a>,
    depth: Vec<u8>,
    mode: Vec<u8>,
    owner: Vec<u32>,
    saved: States,
    told: bool,
    unit: usize,
    slice: u32,
}

struct Job<'b> {
    s: &'b Sps,
    p: &'b Pps,
    h: Slice,
    fours: usize,
}

const UP: [[(u8, u8); 16]; 3] = orders();

const fn orders() -> [[(u8, u8); 16]; 3] {
    let mut o = [[(0, 0); 16]; 3];
    let (mut k, mut sum) = (0, 0);
    while sum < 7 {
        let mut y = sum as i32;
        while y >= 0 {
            let x = sum as i32 - y;
            if x < 4 && y < 4 {
                o[0][k] = (x as u8, y as u8);
                k += 1;
            }
            y -= 1;
        }
        sum += 1;
    }
    let mut n = 0;
    while n < 16 {
        o[1][n] = (n as u8 % 4, n as u8 / 4);
        o[2][n] = (n as u8 / 4, n as u8 % 4);
        n += 1;
    }
    o
}

const DIAGONAL8: [(u8, u8); 64] = big();

const fn big() -> [(u8, u8); 64] {
    let mut o = [(0, 0); 64];
    let (mut k, mut sum) = (0, 0);
    while sum < 15 {
        let mut y = sum as i32;
        while y >= 0 {
            let x = sum as i32 - y;
            if x < 8 && y < 8 {
                o[k] = (x as u8, y as u8);
                k += 1;
            }
            y -= 1;
        }
        sum += 1;
    }
    o
}

const MAP: [u8; 15] = [0, 1, 4, 5, 2, 3, 4, 5, 6, 6, 8, 8, 7, 7, 8];
const SHAPE: [[u8; 16]; 4] = [
    [2, 1, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0],
    [2, 2, 2, 2, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
    [2, 1, 0, 0, 2, 1, 0, 0, 2, 1, 0, 0, 2, 1, 0, 0],
    [2; 16],
];

type Go = Result<(), ()>;

struct Cu {
    bypass: bool,
    nxn: bool,
    luma: [u8; 4],
    chroma: [u8; 4],
}

impl Job<'_> {
    fn group(n: usize, scan: usize, k: usize) -> (usize, usize) {
        let (x, y) = match (n, scan) {
            (1, _) => (0, 0),
            (2, 0) => [(0, 0), (0, 1), (1, 0), (1, 1)][k],
            (2, 1) => (k as u8 % 2, k as u8 / 2),
            (2, _) => (k as u8 / 2, k as u8 % 2),
            (4, s) => UP[s][k],
            _ => DIAGONAL8[k],
        };
        (x as usize, y as usize)
    }

    fn residual(&self, c: &mut Cabac, size: u32, comp: usize, mode: u8, bypass: bool) -> Go {
        let chroma = usize::from(comp > 0);
        if self.p.skip && !bypass && size == 2 {
            c.bin(SKIP + chroma);
        }
        let (base, shift) = if comp == 0 { (3 * (size - 2) + ((size - 1) >> 2), (size + 1) >> 2) } else { (15, size - 2) };
        let most = 2 * size - 1;
        let prefix = |c: &mut Cabac, from: usize| {
            let mut n = 0;
            while n < most && c.bin(from + (base + (n >> shift)) as usize) {
                n += 1;
            }
            n
        };
        let (px, py) = (prefix(c, LASTX), prefix(c, LASTY));
        let suffix = |c: &mut Cabac, p: u32| if p > 3 { (1 << ((p >> 1) - 1)) * (2 + (p & 1)) + c.number((p >> 1) - 1) } else { p } as usize;
        let mut lx = suffix(c, px);
        let mut ly = suffix(c, py);
        let scan = if size == 2 || size == 3 && (comp == 0 || self.s.chroma == 3) { match mode { 6..=14 => 2, 22..=30 => 1, _ => 0 } } else { 0 };
        if scan == 2 {
            std::mem::swap(&mut lx, &mut ly);
        }
        let n = 1usize << (size - 2);
        let mut last = (0..n * n).find(|&k| Self::group(n, scan, k) == (lx >> 2, ly >> 2)).ok_or(())?;
        let mut from = (0..16).find(|&k| (UP[scan][k].0 as usize, UP[scan][k].1 as usize) == (lx & 3, ly & 3)).ok_or(())? as i32;
        let end = last;
        let mut flags = [false; 81];
        let mut carry = true;
        let mut started = false;
        loop {
            let (gx, gy) = Self::group(n, scan, last);
            let (right, below) = (flags[gy * 9 + gx + 1], flags[(gy + 1) * 9 + gx]);
            let mut guess = false;
            let coded = if last < end && last > 0 {
                guess = true;
                c.bin(GROUP + 2 * chroma + usize::from(right || below))
            } else {
                true
            };
            flags[gy * 9 + gx] = coded;
            let mut list = [0u8; 16];
            let mut count = 0;
            if last == end {
                list[0] = from as u8;
                count = 1;
                from -= 1;
            } else {
                from = 15;
            }
            if coded {
                let shape = &SHAPE[usize::from(right) + 2 * usize::from(below)];
                let plus = if comp == 0 { (if gx + gy > 0 { 3 } else { 0 }) + if size == 3 { if scan == 0 { 9 } else { 15 } } else { 21 } } else { 27 + if size == 3 { 9 } else { 12 } };
                for k in (0..=from).rev() {
                    if k == 0 && guess {
                        list[count] = 0;
                        count += 1;
                        break;
                    }
                    let (x, y) = (UP[scan][k as usize].0 as usize, UP[scan][k as usize].1 as usize);
                    let ctx = if size == 2 { MAP[(y << 2) + x] as usize + 27 * chroma } else if k == 0 && last == 0 { 27 * chroma } else { shape[(y << 2) + x] as usize + plus };
                    if c.bin(SIG + ctx) {
                        list[count] = k as u8;
                        count += 1;
                        guess = false;
                    }
                }
            }
            if count > 0 {
                let mut set = if last == 0 || comp > 0 { 0 } else { 2 };
                if started && !carry {
                    set += 1;
                }
                started = true;
                let mut ctx = 1;
                let mut big = [1u32; 16];
                let mut second = None;
                for (k, b) in big.iter_mut().enumerate().take(count.min(8)) {
                    if c.bin(ONE + 16 * chroma + 4 * set + ctx) {
                        *b = 2;
                        ctx = 0;
                        second = second.or(Some(k));
                    } else if ctx > 0 && ctx < 3 {
                        ctx += 1;
                    }
                }
                carry = ctx != 0;
                if let Some(k) = second {
                    big[k] += c.bin(TWO + 4 * chroma + set) as u32;
                }
                let hidden = self.p.hide && !bypass && list[0] - list[count - 1] > 3;
                c.number((count - usize::from(hidden)) as u32);
                let mut rice = 0;
                for k in 0..count {
                    let limit = if k < 8 { if second == Some(k) { 3 } else { 2 } } else { 1 };
                    if big[k] == limit {
                        let mut ones = 0;
                        while c.even() {
                            ones += 1;
                            if ones > 20 {
                                return Err(());
                            }
                        }
                        let more = if ones <= 3 { (ones << rice) + c.number(rice) } else { (((1 << (ones - 3)) + 2) << rice) + c.number(ones - 3 + rice) };
                        if big[k] + more > 3 << rice {
                            rice = (rice + 1).min(4);
                        }
                        if big[k] + more > 32768 {
                            return Err(());
                        }
                    }
                }
            }
            if last == 0 {
                return Ok(());
            }
            last -= 1;
        }
    }

    fn delta(&self, st: &mut State, some: bool) -> Go {
        if some && self.p.delta.is_some() && !st.told {
            st.told = true;
            let mut n = 0;
            while n < 5 && st.c.bin(DELTA + usize::from(n > 0)) {
                n += 1;
            }
            if n == 5 {
                let mut k = 0;
                while st.c.even() {
                    n += 1 << k;
                    k += 1;
                    if k > 7 {
                        return Err(());
                    }
                }
                n += st.c.number(k);
            }
            if n > 26 + 3 * (self.s.depth[0] - 8) {
                return Err(());
            }
            if n > 0 {
                st.c.even();
            }
        }
        Ok(())
    }

    fn tree(&self, st: &mut State, cu: &Cu, size: u32, level: u32, part: usize, blk: usize, above: [bool; 2]) -> Go {
        let split = if size <= self.s.max_tb && size > self.s.min_tb && level < self.s.levels + cu.nxn as u32 && !(cu.nxn && level == 0) {
            st.c.bin(TREE + 5 - size as usize)
        } else {
            size > self.s.max_tb || cu.nxn && level == 0
        };
        let kind = self.s.chroma;
        let mut tint = [false; 2];
        if kind != 0 && size > 2 || kind == 3 {
            for (t, a) in tint.iter_mut().zip(above) {
                *t = (level == 0 || a) && st.c.bin(CBF + level as usize);
            }
        } else if size == 2 {
            tint = above;
        }
        if split {
            for k in 0..4 {
                let part = if cu.nxn && level == 0 { k } else { part };
                self.tree(st, cu, size - 1, level + 1, part, k, tint)?;
            }
            return Ok(());
        }
        let luma = st.c.bin(LUMA + usize::from(level == 0));
        self.delta(st, luma || tint[0] || tint[1])?;
        if luma {
            self.residual(&mut st.c, size, 0, cu.luma[part], cu.bypass)?;
        }
        let small = size == 2 && kind != 3;
        if kind == 0 || small && blk != 3 {
            return Ok(());
        }
        for (k, t) in tint.iter().enumerate() {
            if *t {
                let size = if kind == 3 || small { size } else { size - 1 };
                self.residual(&mut st.c, size, k + 1, cu.chroma[if kind == 3 { part } else { 0 }], cu.bypass)?;
            }
        }
        Ok(())
    }

    fn near(&self, st: &State, x: usize, y: usize, dx: usize, dy: usize) -> Option<usize> {
        if x < dx || y < dy {
            return None;
        }
        let at = (y - dy) / 4 * self.fours + (x - dx) / 4;
        (st.owner[at] == st.slice).then_some(at)
    }

    fn unit(&self, st: &mut State, x: usize, y: usize, size: u32, depth: u8) -> Go {
        let n = 1usize << size;
        let mut cu = Cu { bypass: self.p.bypass && st.c.bin(BYPASS), nxn: false, luma: [1; 4], chroma: [1; 4] };
        let fours = n / 4;
        let mark = |st: &mut State, x: usize, y: usize, n: usize, mode: u8| {
            for r in 0..n {
                let at = (y / 4 + r) * self.fours + x / 4;
                st.mode[at..at + n].fill(mode);
                st.owner[at..at + n].fill(st.slice);
                st.depth[at..at + n].fill(depth);
            }
        };
        cu.nxn = size == self.s.min_cb && !st.c.bin(PART);
        if let Some((bits, ..)) = self.s.raw.filter(|r| !cu.nxn && (r.1..=r.2).contains(&size)) {
            if st.c.end() {
                let start = st.c.stop().div_ceil(8);
                let tint = match self.s.chroma { 0 => 0, 1 => n * n / 2, 2 => n * n, _ => 2 * n * n };
                let long = (n * n * bits[0] as usize + tint * bits[1] as usize).div_ceil(8);
                st.c.restart(start + long);
                mark(st, x, y, fours, 1);
                return Ok(());
            }
        }
        let parts = if cu.nxn { 4 } else { 1 };
        let mut prev = [false; 4];
        prev[..parts].iter_mut().for_each(|p| *p = st.c.bin(PREV));
        let each = if cu.nxn { n / 2 } else { n };
        for k in 0..parts {
            let (px, py) = (x + k % 2 * each, y + k / 2 * each);
            let pick = if prev[k] { if st.c.even() { 1 + st.c.even() as usize } else { 0 } } else { st.c.number(5) as usize };
            let a = self.near(st, px, py, 1, 0).map_or(1, |at| st.mode[at]);
            let b = if py % (1 << self.s.ctb) == 0 { 1 } else { self.near(st, px, py, 0, 1).map_or(1, |at| st.mode[at]) };
            let mut c = if a == b {
                if a < 2 { [0, 1, 26] } else { [a, 2 + (a + 29) % 32, 2 + (a - 2 + 1) % 32] }
            } else {
                [a, b, if a != 0 && b != 0 { 0 } else if a != 1 && b != 1 { 1 } else { 26 }]
            };
            cu.luma[k] = if prev[k] { c[pick] } else {
                c.sort_unstable();
                c.iter().fold(pick as u8, |m, &v| m + u8::from(m >= v))
            };
            mark(st, px, py, (each / 4).max(1), cu.luma[k]);
        }
        if parts == 1 {
            cu.luma = [cu.luma[0]; 4];
        }
        if self.s.chroma != 0 {
            for k in 0..if self.s.chroma == 3 { parts } else { 1 } {
                let l = cu.luma[k];
                cu.chroma[k] = if st.c.bin(CHROMA) {
                    let m = [0, 26, 10, 1][st.c.number(2) as usize];
                    if m == l { 34 } else { m }
                } else {
                    l
                };
            }
            if parts == 1 {
                cu.chroma = [cu.chroma[0]; 4];
            }
        }
        self.tree(st, &cu, size, 0, 0, 0, [true; 2])
    }

    fn quad(&self, st: &mut State, x: usize, y: usize, size: u32, depth: u8) -> Go {
        let n = 1usize << size;
        let split = if x + n <= self.s.wide && y + n <= self.s.high {
            size > self.s.min_cb && {
                let more = |at: Option<usize>| usize::from(at.is_some_and(|at| st.depth[at] > depth));
                let ctx = more(self.near(st, x, y, 1, 0)) + more(self.near(st, x, y, 0, 1));
                st.c.bin(SPLIT + ctx)
            }
        } else {
            size > self.s.min_cb
        };
        if self.p.delta.is_some_and(|d| size >= d) {
            st.told = false;
        }
        if !split {
            return self.unit(st, x, y, size, depth);
        }
        for k in 0..4 {
            let (x, y) = (x + k % 2 * n / 2, y + k / 2 * n / 2);
            if x < self.s.wide && y < self.s.high {
                self.quad(st, x, y, size - 1, depth + 1)?;
            }
        }
        Ok(())
    }

    fn sao(&self, st: &mut State, x: usize, y: usize) {
        let n = 1usize << self.s.ctb;
        if self.near(st, x * n, y * n, 1, 0).is_some() && st.c.bin(MERGE) || self.near(st, x * n, y * n, 0, 1).is_some() && st.c.bin(MERGE) {
            return;
        }
        let mut sort = 0;
        for comp in 0..if self.s.chroma == 0 { 1 } else { 3 } {
            if !self.h.sao[usize::from(comp > 0)] {
                continue;
            }
            if comp < 2 {
                sort = if !st.c.bin(SAO) { 0 } else if st.c.even() { 2 } else { 1 };
            }
            if sort == 0 {
                continue;
            }
            let most = (1 << (self.s.depth[usize::from(comp > 0)].min(10) - 5)) - 1;
            let mut some = 0;
            for _ in 0..4 {
                let mut v = 0;
                while v < most && st.c.even() {
                    v += 1;
                }
                some += u32::from(v > 0);
            }
            if sort == 1 {
                st.c.number(some + 5);
            } else if comp < 2 {
                st.c.number(2);
            }
        }
    }

    fn place(&self, unit: usize) -> (usize, usize, bool, bool) {
        let (nc, mut k) = (self.p.col.len() - 1, unit);
        for r in self.p.row.windows(2) {
            for c in 0..nc {
                let (w, h) = (self.p.col[c + 1] - self.p.col[c], r[1] - r[0]);
                if k < w * h {
                    return (self.p.col[c] + k % w, r[0] + k / w, k == 0, k % w == 0);
                }
                k -= w * h;
            }
        }
        (0, 0, false, false)
    }

    fn turn(&self, address: usize) -> usize {
        if !self.p.tiled {
            return address;
        }
        let (x, y) = (address % self.s.cols, address / self.s.cols);
        (0..self.s.cols * self.s.rows).find(|&u| { let p = self.place(u); (p.0, p.1) == (x, y) }).unwrap_or(0)
    }

    fn restore(&self, st: &mut State, from: &State) {
        let side = (1usize << self.s.ctb) / 4;
        let high = st.owner.len() / self.fours;
        for unit in from.unit..=st.unit.min(self.s.cols * self.s.rows - 1) {
            let (x, y, _, _) = self.place(unit);
            let (x, y) = (x * side, y * side);
            let end = (x + side).min(self.fours);
            for r in y..(y + side).min(high) {
                let (a, b) = (r * self.fours + x, r * self.fours + end);
                st.depth[a..b].copy_from_slice(&from.depth[a..b]);
                st.mode[a..b].copy_from_slice(&from.mode[a..b]);
                st.owner[a..b].copy_from_slice(&from.owner[a..b]);
            }
        }
    }

    fn run<'a>(&self, st: &mut State<'a>, d: &[u8], mut each: impl FnMut(&State<'a>, bool)) -> Result<usize, usize> {
        let (all, n) = (self.s.cols * self.s.rows, 1usize << self.s.ctb);
        loop {
            let unit = st.unit;
            let (x, y, _, side) = self.place(unit);
            each(st, false);
            if self.h.sao[0] || self.h.sao[1] {
                self.sao(st, x, y);
            }
            self.quad(st, x * n, y * n, self.s.ctb, 0).map_err(|_| unit)?;
            if st.c.loaded() > d.len() + 12 {
                return Err(unit);
            }
            each(st, true);
            if self.p.waves && !side && self.p.col.contains(&(x - 1)) {
                st.saved = st.c.states;
            }
            st.unit += 1;
            if st.c.end() {
                let at = st.c.stop();
                let stopped = d.get((at - 1) / 8).is_some_and(|b| b >> (7 - (at - 1) % 8) & 1 == 1 && (*b as u32) << (1 + (at - 1) % 8) & 255 == 0);
                let rest = d.get((at - 1) / 8 + 1..).is_some_and(|r| r.iter().all(|&b| b == 0));
                return if stopped && rest && st.unit <= all { Ok(st.unit) } else { Err(unit) };
            }
            if st.unit >= all {
                return Err(unit);
            }
            let (nx, _, new, start) = self.place(st.unit);
            if self.p.tiled && new || self.p.waves && start {
                if !st.c.end() {
                    return Err(unit);
                }
                let at = st.c.stop();
                if at > d.len() * 8 {
                    return Err(unit);
                }
                let states = if new || self.p.col.contains(&(nx + 1)) { fresh(self.h.quant) } else { st.saved };
                st.c = Cabac::new(st.c.data(), at.div_ceil(8), states);
                if new {
                    st.slice = st.slice.wrapping_add(1 << 16);
                }
            }
        }
    }
}

#[derive(Default)]
struct Carry {
    depth: Vec<u8>,
    mode: Vec<u8>,
    owner: Vec<u32>,
    states: Option<(States, States)>,
    slice: u32,
    quant: i32,
    sao: [bool; 2],
}

fn start<'a>(d: &'a [u8], job: &mut Job, carry: Carry, k: u32) -> State<'a> {
    let cells = job.fours * job.s.high.div_ceil(4);
    let mut s = State { c: Cabac::new(d, 0, [0; ALL]), depth: vec![0; cells], mode: vec![1; cells], owner: vec![0; cells], saved: [0; ALL], told: false, unit: 0, slice: k + 1 };
    let mut states = None;
    s.unit = job.turn(job.h.address);
    if job.h.dependent && carry.depth.len() == cells {
        (s.depth, s.mode, s.owner, s.slice) = (carry.depth, carry.mode, carry.owner, carry.slice);
        (job.h.quant, job.h.sao) = (carry.quant, carry.sao);
        if let Some((now, saved)) = carry.states {
            s.saved = saved;
            let side = job.p.waves && s.unit % job.s.cols == 0;
            states = if !side { Some(now) } else if job.s.cols > 1 { Some(saved) } else { None };
        }
    }
    s.c = Cabac::new(d, job.h.start, states.unwrap_or_else(|| fresh(job.h.quant)));
    s
}

fn units(d: &[u8], width: usize) -> Option<Vec<(usize, usize)>> {
    let (mut at, mut list) = (0, Vec::new());
    while at < d.len() {
        let n = d.get(at..at + width)?.iter().fold(0, |v, &b| v << 8 | b as usize);
        if n < 3 || at + width + n > d.len() {
            return None;
        }
        list.push((at + width, n));
        at += width + n;
    }
    Some(list)
}

pub fn picture(heads: &Heads, d: &[u8], width: usize) -> Read {
    let Some(list) = units(d, width) else { return Read::Torn(0) };
    let mut heads = heads.clone();
    let (mut done, mut all, mut seen, mut carry) = (0, 0, 0u32, Carry::default());
    for (at, n) in list {
        let nal = &d[at..at + n];
        let sort = nal[0] >> 1 & 63;
        if matches!(sort, 33 | 34) {
            heads.add(nal);
        }
        if sort > 31 {
            continue;
        }
        if spoiled(nal).is_some() {
            return Read::Torn(0);
        }
        let plain = unescape(&nal[2..], usize::MAX);
        let Some((s, p, h)) = heads::slice(&plain, sort, &heads.sps, &heads.pps) else { return Read::Foreign };
        let mut job = Job { s: &heads.sps[s], p: &heads.pps[p], h, fours: heads.sps[s].wide.div_ceil(4) };
        if job.s.chroma == 2 || job.h.dependent && job.p.tiled || job.p.waves && job.p.tiled {
            return Read::Foreign;
        }
        all = job.s.cols * job.s.rows;
        if job.turn(job.h.address) != done {
            return Read::Torn(done);
        }
        let mut st = start(&plain, &mut job, carry, seen);
        seen += 1;
        match job.run(&mut st, &plain, |_, _| ()) {
            Ok(end) => done = end,
            Err(unit) => return Read::Torn(unit),
        }
        carry = Carry { depth: st.depth, mode: st.mode, owner: st.owner, states: Some((st.c.states, st.saved)), slice: st.slice, quant: job.h.quant, sao: job.h.sao };
    }
    if done == all && all > 0 { Read::Whole } else { Read::Torn(done) }
}

pub struct Patch {
    pub data: Vec<u8>,
    pub kept: usize,
    pub units: (usize, usize),
    pub side: usize,
    pub switch: Option<(usize, usize)>,
}

fn escaped(d: &[u8], marks: &mut [usize]) -> Vec<u8> {
    let mut out = Vec::with_capacity(d.len() + d.len() / 64 + 4);
    let (mut zeros, mut next) = (0, 0);
    for (k, &b) in d.iter().enumerate() {
        if zeros >= 2 && b <= 3 {
            out.push(3);
            zeros = 0;
        }
        while next < marks.len() && marks[next] == k {
            marks[next] = out.len();
            next += 1;
        }
        zeros = if b == 0 { zeros + 1 } else { 0 };
        out.push(b);
    }
    marks[next..].fill(out.len());
    out
}

pub fn spoiled(d: &[u8]) -> Option<usize> {
    d.windows(3).position(|w| w[0] == 0 && w[1] == 0 && w[2] < 3)
}

pub fn patch(heads: &Heads, d: &[u8], width: usize, limit: usize, most: usize) -> Option<Patch> {
    let long = d.get(..width)?.iter().fold(0, |v, &b| v << 8 | b as usize);
    let end = (width + long).min(d.len()).min(limit.max(width));
    let nal = d.get(width..end)?;
    let sort = nal.first()? >> 1 & 63;
    if nal.len() < 8 || sort > 31 {
        return None;
    }
    let plain = unescape(&nal[2..], usize::MAX);
    let (s, p, h) = heads::slice(&plain, sort, &heads.sps, &heads.pps)?;
    let (s, p) = (&heads.sps[s], &heads.pps[p]);
    if p.tiled || s.chroma == 2 || h.dependent || !h.first {
        return None;
    }
    let all = s.cols * s.rows;
    let (quant, sao, listed, picture, begin) = (h.quant, h.sao, h.listed, h.picture, h.start);
    let mut job = Job { s, p, h, fours: s.wide.div_ceil(4) };
    let mut st = start(&plain, &mut job, Carry::default(), 0);
    let good = plain.len() * 8;
    let mut last: Option<State> = None;
    let mut turns = vec![begin];
    let mut done = false;
    let _ = job.run(&mut st, &plain, |now, after| {
        if !after {
            return;
        }
        done |= now.c.used() > good;
        if !done {
            last = Some(now.clone());
        }
        if p.waves && now.unit % s.cols == 0 && now.unit > 0 && !done {
            turns.push(now.c.origin());
        }
    });
    let kept = last.as_ref().map_or(0, |l| l.unit + 1).min(all - 1).min(most);
    if kept == 0 {
        last = None;
    }
    let mut out = Vec::new();
    let mut push = |rbsp: &[u8], marks: &mut [usize]| {
        let body = escaped(rbsp, marks);
        out.extend_from_slice(&(body.len() as u64 + 2).to_be_bytes()[8 - width..]);
        out.extend_from_slice(&nal[..2]);
        out.extend_from_slice(&body);
    };
    let cells = job.fours * s.high.div_ceil(4);
    let mut paint = fill::Plain { s, p, sao, quant, depth: last.as_ref().map_or_else(|| vec![0; cells], |l| l.depth.clone()), fours: job.fours };
    let (mut states, mut saved) = last.as_ref().map_or_else(|| (fresh(quant), fresh(quant)), |l| (l.c.states, if l.unit % s.cols == 1 { l.c.states } else { l.saved }));
    let tail = |w: &mut fill::Put| {
        if p.extension {
            w.golomb(0);
        }
        w.align();
    };
    if let Some(l) = &last {
        let used = l.c.used();
        let mut body = plain[..used.div_ceil(8)].to_vec();
        let (now, range) = l.c.window();
        let odd = body[(used - 1) / 8] >> (7 - (used - 1) % 8) & 1 == 1;
        let to = if ((range - 2 - now) % 2 == 0) == odd { range - 2 } else { range - 1 };
        let mut add = (to - now) << ((8 - used % 8) % 8);
        for b in body.iter_mut().rev() {
            let v = *b as i64 + (add & 255);
            *b = v as u8;
            add = (add >> 8) + (v >> 8);
            if add == 0 {
                break;
            }
        }
        if used % 8 > 0 {
            *body.last_mut()? &= 0xffu8 << (8 - used % 8);
        }
        let rows = l.unit / s.cols;
        turns.truncate(rows + 1);
        if p.waves {
            let mut marks: Vec<usize> = turns.iter().map(|t| t - begin).collect();
            escaped(&body[begin..], &mut marks);
            let mut w = fill::Put::copy(&plain, listed);
            w.golomb(rows as u32);
            if rows > 0 {
                w.golomb(31);
                marks.windows(2).for_each(|m| w.number((m[1] - m[0] - 1) as u32, 32));
            }
            tail(&mut w);
            w.out.extend_from_slice(&body[begin..]);
            push(&w.out, &mut []);
        } else {
            push(&body, &mut []);
        }
    }
    let mut at = kept;
    while at < all {
        let to = if p.waves { (at / s.cols + 1) * s.cols } else { all };
        if p.waves && at % s.cols == 0 {
            states = if at == 0 || s.cols == 1 { fresh(quant) } else { saved };
        }
        let (body, after) = paint.run(at..to, states, &mut saved);
        states = after;
        let mut w = if at == 0 { fill::Put::copy(&plain, listed) } else { head(sort, picture, at, all) };
        if p.waves {
            w.golomb(0);
        }
        tail(&mut w);
        w.out.extend_from_slice(&body);
        push(&w.out, &mut []);
        at = to;
    }
    let split = kept > 0 || p.waves && s.rows > 1;
    Some(Patch { data: out, kept, units: (s.cols, s.rows), side: 1 << s.ctb, switch: (split && !p.dependent).then_some((picture, p.switch)) })
}

const NEARBY: usize = 40;
const WORK: usize = 3_000_000;

fn turn(ends: &[usize]) -> usize {
    let n = ends.len();
    let level: Vec<f64> = ends.iter().enumerate().map(|(k, e)| ((e.saturating_sub(if k > 0 { ends[k - 1] } else { 0 }) + 8) as f64).ln()).collect();
    let all: f64 = level.iter().sum();
    let (mut best, mut sum) = ((n / 2, 0.), 0.);
    for (k, v) in level.iter().enumerate().take(n.saturating_sub(1)) {
        sum += v;
        let (a, b) = ((k + 1) as f64, (n - k - 1) as f64);
        let gain = ((all - sum) / b - sum / a).abs() * (a * b / n as f64).sqrt();
        if gain > best.1 {
            best = (k + 1, gain);
        }
    }
    best.0
}

pub fn single(heads: &Heads, d: &[u8], width: usize) -> Option<(usize, u8)> {
    let long = d.get(..width)?.iter().fold(0, |v, &b| v << 8 | b as usize);
    if width + long != d.len() || spoiled(&d[width..]).is_some() {
        return None;
    }
    let whole = |at: usize, mask: u8| {
        let mut t = d.to_vec();
        t[at] ^= mask;
        picture(heads, &t, width) == Read::Whole
    };
    let nal = &d[width..];
    let plain = unescape(nal.get(2..)?, usize::MAX);
    let sort = nal[0] >> 1 & 63;
    let read = heads::slice(&plain, sort, &heads.sps, &heads.pps);
    let begin = read.as_ref().map_or(24, |r| r.2.start).min(64);
    for at in width..(width + 2 + begin).min(d.len()) {
        for bit in 0..8 {
            if whole(at, 1 << bit) {
                return Some((at, 1 << bit));
            }
        }
    }
    let (s, p, h) = read?;
    let (s, p) = (&heads.sps[s], &heads.pps[p]);
    if p.tiled || s.chroma == 2 || h.dependent || !h.first {
        return None;
    }
    let mut job = Job { s, p, h, fours: s.wide.div_ceil(4) };
    let all = s.cols * s.rows;
    let mut st = start(&plain, &mut job, Carry::default(), 0);
    let mut spots = Vec::new();
    let mut ends = Vec::new();
    let _ = job.run(&mut st, &plain, |now, after| if after { ends.push(now.c.used()) } else { spots.push(now.clone()) });
    let (mut low, mut high) = (begin, plain.len());
    if let Some(last) = spots.last().filter(|_| p.waves && job.h.rows.len() + 1 == s.rows) {
        low = last.c.origin().max(begin);
        high = job.h.rows.get(last.unit / s.cols).map_or(high, |n| (low + n + 2).min(high));
    }
    let near = ends.get(turn(&ends).saturating_sub(1)).copied().unwrap_or(0) / 8;
    let place = |at: usize| spots.partition_point(|s| s.c.loaded() <= at).saturating_sub(1);
    let mut tried = vec![false; plain.len()];
    let (mut reach, mut spent) = (NEARBY, 0);
    loop {
        let (from, to) = (near.saturating_sub(reach).clamp(low, high), (near + reach / 2).clamp(low, high));
        let ring: Vec<usize> = (from..to.max(from)).filter(|&k| !std::mem::replace(&mut tried[k], true)).collect();
        let far = if p.waves { s.cols } else { all };
        spent += ring.iter().map(|&at| 8 * (all - place(at).min(all)).min(far)).sum::<usize>();
        if spent > WORK {
            return None;
        }
        let hits = crate::sums::shared(ring.len(), |range| {
            let mut trial = plain.clone();
            let mut found = Vec::new();
            let mut held: Option<(usize, [Vec<u8>; 2], Vec<u32>)> = None;
            for &at in &ring[range] {
                let k = place(at);
                let spot = &spots[k];
                if held.as_ref().is_none_or(|h| h.0 != k) {
                    held = Some((k, [spot.depth.clone(), spot.mode.clone()], spot.owner.clone()));
                }
                for bit in 0..8 {
                    let Some((_, [depth, mode], owner)) = &mut held else { continue };
                    trial[at] ^= 1 << bit;
                    let mut st = State { c: spot.c.clone().over(&trial), depth: std::mem::take(depth), mode: std::mem::take(mode), owner: std::mem::take(owner), ..*spot };
                    if job.run(&mut st, &trial, |_, _| ()) == Ok(all) {
                        found.push((at, 1u8 << bit));
                    }
                    job.restore(&mut st, spot);
                    (*depth, *mode, *owner) = (st.depth, st.mode, st.owner);
                    trial[at] ^= 1 << bit;
                }
            }
            found
        });
        if let [(at, mask)] = hits[..] {
            let raw = place_in(&nal[2..], at)? + width + 2;
            return whole(raw, mask).then_some((raw, mask));
        }
        if !hits.is_empty() || from == low && to == high {
            return None;
        }
        reach *= 3;
    }
}

fn place_in(nal: &[u8], at: usize) -> Option<usize> {
    let (mut zeros, mut count) = (0, 0);
    for (k, &b) in nal.iter().enumerate() {
        if zeros >= 2 && b == 3 {
            zeros = 0;
            continue;
        }
        if count == at {
            return Some(k);
        }
        count += 1;
        zeros = if b == 0 { zeros + 1 } else { 0 };
    }
    None
}

fn head(sort: u8, picture: usize, at: usize, all: usize) -> fill::Put {
    let mut w = fill::Put::new();
    w.bit(false);
    if (16..=23).contains(&sort) {
        w.bit(false);
    }
    w.golomb(picture as u32);
    w.bit(true);
    w.number(at as u32, 32 - (all as u32 - 1).leading_zeros());
    w
}
