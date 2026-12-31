use crate::sums::shared_over;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};
use std::sync::Arc;

pub const MOST: usize = 128 << 10;
const LITS: [i16; 36] = [4, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 2, 1, 1, 1, 1, 1, -1, -1, -1, -1];
const LENS: [i16; 53] = [
    1, 4, 3, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1, -1, -1,
];
const BACK: [i16; 29] = [1, 1, 1, 1, 1, 1, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1];
const LIT: [(u32, u8); 20] = [
    (16, 1), (18, 1), (20, 1), (22, 1), (24, 2), (28, 2), (32, 3), (40, 3), (48, 4), (64, 6), (128, 7), (256, 8), (512, 9), (1024, 10), (2048, 11), (4096, 12), (8192, 13), (16384, 14), (32768, 15), (65536, 16),
];
const LEN: [(u32, u8); 21] = [
    (35, 1), (37, 1), (39, 1), (41, 1), (43, 2), (47, 2), (51, 3), (59, 3), (67, 4), (83, 4), (99, 5), (131, 7), (259, 8), (515, 9), (1027, 10), (2051, 11), (4099, 12), (8195, 13), (16387, 14), (32771, 15), (65539, 16),
];

#[derive(Clone, Copy, Default)]
struct Cell {
    sign: u8,
    bits: u8,
    base: u16,
}

pub struct Table {
    cells: Vec<Cell>,
    log: u32,
}

fn table(norm: &[i16], log: u32) -> Option<Table> {
    let size = 1usize << log;
    let mut cells = vec![Cell::default(); size];
    let mut next = [0u32; 256];
    let mut high = size;
    for (s, &n) in norm.iter().enumerate() {
        if n == -1 {
            high -= 1;
            cells[high].sign = s as u8;
            next[s] = 1;
        }
    }
    let (step, mask, mut at) = ((size >> 1) + (size >> 3) + 3, size - 1, 0);
    for (s, &n) in norm.iter().enumerate().filter(|n| *n.1 > 0) {
        next[s] = n as u32;
        for _ in 0..n {
            cells[at].sign = s as u8;
            at = (at + step) & mask;
            while at >= high {
                at = (at + step) & mask;
            }
        }
    }
    if at != 0 {
        return None;
    }
    for c in &mut cells {
        let x = next[c.sign as usize];
        next[c.sign as usize] += 1;
        c.bits = (log - (31 - x.leading_zeros())) as u8;
        c.base = ((x << c.bits) - size as u32) as u16;
    }
    Some(Table { cells, log })
}

fn counts(d: &[u8], signs: usize, most: u32) -> Option<(Table, usize)> {
    let mut at = 0;
    let peek = |at: usize, n: u32| -> u32 {
        let v = (0..4).fold(0u64, |v, k| v | (d.get(at / 8 + k).copied().unwrap_or(0) as u64) << (8 * k));
        (v >> (at % 8)) as u32 & ((1 << n) - 1)
    };
    let log = peek(at, 4) + 5;
    at += 4;
    if log > most {
        return None;
    }
    let mut left = 1i32 << log;
    let mut norm = Vec::with_capacity(64);
    while left > 0 {
        if norm.len() >= signs {
            return None;
        }
        let bits = 32 - (left as u32 + 1).leading_zeros();
        let mut v = peek(at, bits);
        let (low, edge) = ((1 << (bits - 1)) - 1, (1 << bits) - 1 - (left as u32 + 1));
        if v & low < edge {
            at += bits as usize - 1;
            v &= low;
        } else {
            at += bits as usize;
            if v > low {
                v -= edge;
            }
        }
        let n = v as i32 - 1;
        left -= n.abs();
        norm.push(n as i16);
        if n == 0 {
            loop {
                let r = peek(at, 2);
                at += 2;
                norm.extend((0..r).map(|_| 0));
                if r != 3 {
                    break;
                }
            }
        }
    }
    let end = at.div_ceil(8);
    if left != 0 || end > d.len() || norm.len() > signs {
        return None;
    }
    Some((table(&norm, log)?, end))
}

struct Back<'a> {
    d: &'a [u8],
    at: isize,
}

impl<'a> Back<'a> {
    fn new(d: &'a [u8]) -> Option<Self> {
        let last = *d.last()?;
        (last != 0).then(|| Back { d, at: d.len() as isize * 8 - 1 - last.leading_zeros() as isize })
    }

    #[inline(always)]
    fn peek(&self, n: u32) -> u64 {
        if n == 0 {
            return 0;
        }
        let from = self.at - n as isize;
        if from >= 0 {
            let p = from as usize / 8;
            let v = match self.d.get(p..p + 8) {
                Some(s) => u64::from_le_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]]),
                None => self.d[p..].iter().rev().fold(0, |v, &b| v << 8 | b as u64),
            };
            return v >> (from % 8) & ((1 << n) - 1);
        }
        if self.at <= 0 {
            return 0;
        }
        let have = self.at as u32;
        let v = self.d.iter().take(8).rev().fold(0u64, |v, &b| v << 8 | b as u64) & ((1 << have) - 1);
        v << (n - have) & ((1 << n) - 1)
    }

    #[inline(always)]
    fn read(&mut self, n: u32) -> u64 {
        let v = self.peek(n);
        self.at -= n as isize;
        v
    }
}

pub struct Tree {
    cells: Vec<(u8, u8)>,
    bits: u32,
}

fn tree(d: &[u8]) -> Option<(Tree, usize)> {
    let head = *d.first()? as usize;
    let mut w = Vec::with_capacity(256);
    let used;
    if head >= 128 {
        let n = head - 127;
        used = 1 + n.div_ceil(2);
        let raw = d.get(1..used)?;
        w.extend((0..n).map(|k| if k % 2 == 0 { raw[k / 2] >> 4 } else { raw[k / 2] & 15 }));
    } else {
        used = 1 + head;
        let raw = d.get(1..used)?;
        let (t, n) = counts(raw, 16, 6)?;
        let mut b = Back::new(&raw[n..])?;
        let mut s = [b.read(t.log) as usize, b.read(t.log) as usize];
        if b.at < 0 {
            return None;
        }
        'all: loop {
            for k in 0..2 {
                let c = t.cells[s[k]];
                w.push(c.sign);
                s[k] = c.base as usize + b.read(c.bits as u32) as usize;
                if b.at < 0 {
                    w.push(t.cells[s[1 - k]].sign);
                    break 'all;
                }
                if w.len() > 254 {
                    return None;
                }
            }
        }
    }
    let sum: u32 = w.iter().map(|&w| if w > 0 { 1u32 << (w - 1).min(20) } else { 0 }).sum();
    if sum == 0 || w.iter().any(|&w| w > 11) || w.len() > 255 {
        return None;
    }
    let bits = 32 - sum.leading_zeros();
    let left = (1 << bits) - sum;
    if bits > 11 || !left.is_power_of_two() {
        return None;
    }
    w.push(32 - left.leading_zeros() as u8);
    let mut cells = Vec::with_capacity(1 << bits);
    for level in 1..=bits as u8 {
        for (s, _) in w.iter().enumerate().filter(|w| *w.1 == level) {
            cells.resize(cells.len() + (1 << (level - 1)), (s as u8, bits as u8 + 1 - level));
        }
    }
    (cells.len() == 1 << bits).then_some((Tree { cells, bits }, used))
}

fn stream(t: &Tree, d: &[u8], n: usize, out: &mut Vec<u8>) -> Option<()> {
    let mut b = Back::new(d)?;
    for _ in 0..n {
        let c = t.cells[b.peek(t.bits) as usize];
        out.push(c.0);
        b.at -= c.1 as isize;
        if b.at < 0 {
            return None;
        }
    }
    (b.at == 0).then_some(())
}

#[derive(Clone, Default)]
pub struct State {
    tree: Option<Arc<Tree>>,
    tables: [Option<Arc<Table>>; 3],
    recent: [usize; 3],
}

#[derive(Clone, Copy)]
pub struct Seq {
    plain: u32,
    long: u32,
    back: u32,
}

#[derive(Clone, Copy)]
struct Turn {
    at: isize,
    cells: [usize; 3],
    recent: [usize; 3],
    out: usize,
    from: usize,
}

struct Shape {
    head: usize,
    long: usize,
    n: usize,
    sort: u8,
    streams: Vec<(usize, usize, usize)>,
}

struct Rest {
    count: usize,
    bits: usize,
    tables: [Arc<Table>; 3],
}

struct Room {
    before: usize,
    window: usize,
    lits: usize,
    exact: Option<usize>,
}

fn shape(d: &[u8], old: &mut Option<Arc<Tree>>) -> Option<Shape> {
    let (sort, form) = (d.first()? & 3, d[0] >> 2 & 3);
    let get = |n: usize| Some(d.get(..n)?.iter().rev().fold(0u64, |v, &b| v << 8 | b as u64));
    if sort < 2 {
        let (head, n) = match form { 1 => (2, get(2)? >> 4), 3 => (3, get(3)? >> 4), _ => (1, get(1)? >> 3) };
        let long = if sort == 0 { n as usize } else { 1 };
        return (n as usize <= MOST && head + long <= d.len()).then_some(Shape { head, long, n: n as usize, sort, streams: Vec::new() });
    }
    let (head, bits) = match form { 0 | 1 => (3, 10), 2 => (4, 14), _ => (5, 18) };
    let v = get(head)? >> 4;
    let (n, long) = ((v & ((1 << bits) - 1)) as usize, (v >> bits) as usize);
    let end = head + long;
    if n > MOST || end > d.len() {
        return None;
    }
    let mut at = head;
    if sort == 2 {
        let (t, used) = tree(&d[head..end])?;
        *old = Some(Arc::new(t));
        at += used;
    }
    old.as_ref()?;
    let mut streams = Vec::new();
    if form == 0 {
        streams.push((at, end, n));
    } else {
        let j: Vec<usize> = d[at..end].get(..6)?.chunks(2).map(|c| c[0] as usize | (c[1] as usize) << 8).collect();
        at += 6;
        let each = n.div_ceil(4);
        for size in j {
            streams.push((at, at + size, each));
            at += size;
        }
        streams.push((at, end, n.checked_sub(3 * each)?));
        if at > end {
            return None;
        }
    }
    Some(Shape { head, long, n, sort, streams })
}

impl Room {
    fn plan(&self, d: &[u8], r: &Rest, from: Option<Turn>, seqs: &mut Vec<Seq>, mut note: impl FnMut(Turn)) -> Option<[usize; 3]> {
        let [tl, to, tm] = &r.tables;
        let mut b = Back::new(d.get(r.bits..)?)?;
        let mut t = from?;
        b.at = t.at;
        for k in seqs.len()..r.count {
            t.at = b.at;
            note(t);
            let (cl, co, cm) = (tl.cells[t.cells[0]], to.cells[t.cells[1]], tm.cells[t.cells[2]]);
            if co.sign > 31 || b.at < 0 {
                return None;
            }
            let v = (1usize << co.sign) + b.read(co.sign as u32) as usize;
            let (base, bits) = if cm.sign < 32 { (cm.sign as u32 + 3, 0) } else { *LEN.get(cm.sign as usize - 32)? };
            let long = base as usize + b.read(bits as u32) as usize;
            let (base, bits) = if cl.sign < 16 { (cl.sign as u32, 0) } else { *LIT.get(cl.sign as usize - 16)? };
            let plain = base as usize + b.read(bits as u32) as usize;
            if k + 1 < r.count {
                t.cells[0] = cl.base as usize + b.read(cl.bits as u32) as usize;
                t.cells[2] = cm.base as usize + b.read(cm.bits as u32) as usize;
                t.cells[1] = co.base as usize + b.read(co.bits as u32) as usize;
            }
            let r = &mut t.recent;
            let back = if v > 3 {
                *r = [v - 3, r[0], r[1]];
                v - 3
            } else {
                let i = v - 1 + usize::from(plain == 0);
                let x = if i < 3 { r[i] } else { r[0].checked_sub(1)? };
                if i > 0 {
                    *r = if i == 1 { [x, r[0], r[2]] } else { [x, r[0], r[1]] };
                }
                x
            };
            t.from += plain;
            t.out += plain;
            if back == 0 || back > self.before + t.out || back > self.window.max(1) || t.out + long > MOST || t.from > self.lits {
                return None;
            }
            t.out += long;
            seqs.push(Seq { plain: plain as u32, long: long as u32, back: back as u32 });
        }
        t.at = b.at;
        note(t);
        let size = t.out + self.lits - t.from;
        (b.at == 0 && size <= MOST && self.exact.is_none_or(|e| e == size)).then_some(t.recent)
    }
}

fn play(seqs: &[Seq], lits: &[u8], out: &mut Vec<u8>) {
    let mut from = 0;
    for s in seqs {
        let (plain, long, back) = (s.plain as usize, s.long as usize, s.back as usize);
        out.extend_from_slice(&lits[from..from + plain]);
        from += plain;
        let start = out.len() - back;
        if back >= long {
            out.extend_from_within(start..start + long);
        } else {
            for i in 0..long {
                let b = out[start + i];
                out.push(b);
            }
        }
    }
    out.extend_from_slice(&lits[from..]);
}

impl State {
    pub fn new() -> Self {
        State { recent: [1, 4, 8], ..State::default() }
    }

    fn rest(&mut self, d: &[u8], mut at: usize) -> Option<Option<Rest>> {
        let first = *d.get(at)? as usize;
        let count = match first {
            0..=127 => { at += 1; first }
            128..=254 => { at += 2; (first - 128) << 8 | *d.get(at - 1)? as usize }
            _ => { at += 3; *d.get(at - 2)? as usize + ((*d.get(at - 1)? as usize) << 8) + 0x7f00 }
        };
        if count == 0 {
            return (at == d.len() && first == 0).then_some(None);
        }
        let modes = *d.get(at)?;
        at += 1;
        if modes & 3 != 0 {
            return None;
        }
        let plan: [(&[i16], u32, u32); 3] = [(&LITS, 6, 9), (&BACK, 5, 8), (&LENS, 6, 9)];
        for (k, (norm, log, most)) in plan.into_iter().enumerate() {
            match modes >> (6 - 2 * k) & 3 {
                0 => self.tables[k] = Some(Arc::new(table(norm, log)?)),
                1 => {
                    let s = *d.get(at)?;
                    at += 1;
                    if s as usize >= [36, 32, 53][k] {
                        return None;
                    }
                    self.tables[k] = Some(Arc::new(Table { cells: vec![Cell { sign: s, bits: 0, base: 0 }], log: 0 }));
                }
                2 => {
                    let (t, used) = counts(d.get(at..)?, [36, 32, 53][k], most)?;
                    at += used;
                    self.tables[k] = Some(Arc::new(t));
                }
                _ => (),
            }
        }
        let tables = [self.tables[0].clone()?, self.tables[1].clone()?, self.tables[2].clone()?];
        Some(Some(Rest { count, bits: at, tables }))
    }

    fn begin(&self, d: &[u8], r: &Rest) -> Option<Turn> {
        let mut b = Back::new(d.get(r.bits..)?)?;
        let [l, o, m] = &r.tables;
        let cells = [b.read(l.log) as usize, b.read(o.log) as usize, b.read(m.log) as usize];
        Some(Turn { at: b.at, cells, recent: self.recent, out: 0, from: 0 })
    }

    pub fn block(&mut self, d: &[u8], out: &mut Vec<u8>, before: usize, window: usize, spare: &mut Spare) -> Option<()> {
        let Spare { lits, seqs } = spare;
        lits.clear();
        seqs.clear();
        let s = shape(d, &mut self.tree)?;
        match s.sort {
            0 => lits.extend_from_slice(&d[s.head..s.head + s.n]),
            1 => lits.resize(s.n, d[s.head]),
            _ => {
                let t = self.tree.clone()?;
                for &(a, b, n) in &s.streams {
                    stream(&t, d.get(a..b)?, n, lits)?;
                }
            }
        }
        if let Some(r) = self.rest(d, s.head + s.long)? {
            let room = Room { before, window, lits: lits.len(), exact: None };
            self.recent = room.plan(d, &r, self.begin(d, &r), seqs, |_| ())?;
        }
        play(seqs, lits, out);
        Some(())
    }
}

#[derive(Default)]
pub struct Spare {
    lits: Vec<u8>,
    seqs: Vec<Seq>,
}

struct Walk {
    from: usize,
    n: usize,
    start: usize,
    turns: Vec<u32>,
    place: Vec<u32>,
    signs: Vec<u8>,
    whole: bool,
}

impl Walk {
    fn new(t: &Tree, d: &[u8], (a, b, n): (usize, usize, usize), start: usize) -> Option<Self> {
        let mut r = Back::new(d.get(a..b)?)?;
        let mut place = vec![u32::MAX; r.at as usize + 1];
        let (mut turns, mut signs) = (Vec::new(), Vec::new());
        while r.at > 0 {
            place[r.at as usize] = turns.len() as u32;
            turns.push(r.at as u32);
            let c = t.cells[r.peek(t.bits) as usize];
            signs.push(c.0);
            r.at -= c.1 as isize;
        }
        if r.at == 0 {
            place[0] = turns.len() as u32;
        }
        Some(Walk { from: a, n, start, turns, place, signs, whole: r.at == 0 })
    }

    fn good(&self) -> bool {
        self.whole && self.signs.len() == self.n
    }

    fn flipped(&self, t: &Tree, d: &[u8], bit: usize, new: &mut Vec<u8>) -> Option<(usize, usize)> {
        let i = self.turns.partition_point(|&p| p as usize > bit).checked_sub(1)?;
        let mut r = Back { d, at: self.turns[i] as isize };
        new.clear();
        loop {
            let c = t.cells[r.peek(t.bits) as usize];
            new.push(c.0);
            r.at -= c.1 as isize;
            if r.at < 0 || i + new.len() > self.n {
                return None;
            }
            let j = self.place[r.at as usize];
            if j != u32::MAX && r.at as usize <= bit {
                return (self.whole && i + new.len() + self.signs.len() - j as usize == self.n).then_some((i, j as usize));
            }
            if r.at == 0 {
                return (i + new.len() == self.n).then_some((i, self.signs.len()));
            }
        }
    }
}

pub struct Try<'a> {
    pub body: &'a [u8],
    pub state: &'a State,
    pub out: &'a [u8],
    pub before: usize,
    pub window: usize,
    pub exact: Option<usize>,
}

#[derive(Clone, Copy)]
enum Place {
    Any(usize),
    Lit(usize, usize),
    Seq(usize),
}

impl Try<'_> {
    pub fn find(&self, most: &AtomicUsize, test: impl Fn(&mut Vec<u8>, &State) -> usize + Sync, sealed: bool) -> Vec<(usize, u8)> {
        let d = self.body;
        let mut state = self.state.clone();
        let mut list: Vec<Place> = Vec::new();
        let any = |list: &mut Vec<Place>, a: usize, b: usize| list.extend((a..b.min(d.len())).map(Place::Any));
        let shape = shape(d, &mut state.tree);
        let Some(s) = shape else {
            any(&mut list, 0, 150);
            return self.go(&list, most, &test, sealed, None);
        };
        let edge = s.head + s.long;
        let rest = state.rest(d, edge);
        let mut walks = Vec::new();
        let mut lits = Vec::new();
        any(&mut list, 0, s.streams.first().map_or(s.head + usize::from(s.sort == 1), |x| x.0));
        any(&mut list, edge, rest.as_ref().map_or(edge + 150, |r| r.as_ref().map_or(d.len(), |r| r.bits)));
        let tree = state.tree.clone();
        if let Some(t) = tree.as_ref().filter(|_| s.sort > 1) {
            for &w in &s.streams {
                any(&mut list, w.1.saturating_sub(1), w.1);
                let walk = Walk::new(t, d, w, lits.len());
                lits.extend(walk.iter().flat_map(|w| &w.signs).copied().chain(std::iter::repeat(0)).take(w.2));
                walks.push(walk);
            }
        } else if s.sort == 1 {
            lits.resize(s.n, d[s.head]);
        } else {
            lits.extend_from_slice(&d[s.head..edge]);
        }
        let Some(rest) = rest else { return self.go(&list, most, &test, sealed, None) };
        let room = Room { before: self.before, window: self.window, lits: s.n, exact: self.exact };
        let (mut seqs, mut turns) = (Vec::new(), Vec::new());
        let last = match &rest {
            Some(r) => {
                any(&mut list, d.len() - 1, d.len());
                room.plan(d, r, self.state.begin(d, r), &mut seqs, |t| turns.push(t))
            }
            None => self.exact.is_none_or(|e| e == s.n).then_some(self.state.recent),
        };
        let bad: Vec<usize> = (0..walks.len()).filter(|&k| walks[k].as_ref().is_none_or(|w| !w.good())).collect();
        if last.is_some() && bad.len() < 2 {
            if s.sort == 0 {
                list.extend((s.head..edge).map(|at| Place::Lit(usize::MAX, at)));
            }
            for (k, w) in s.streams.iter().enumerate().filter(|(k, _)| bad.first().is_none_or(|b| b == k)) {
                list.extend((w.0..w.1.saturating_sub(1)).map(|at| Place::Lit(k, at)));
            }
        }
        if let Some(r) = rest.as_ref().filter(|_| bad.is_empty()) {
            let low = if last.is_some() { 0 } else { turns.last().map_or(0, |t| (t.at - 64).max(0) as usize / 8) };
            list.extend((r.bits + low..d.len() - 1).map(Place::Seq));
        }
        self.go(&list, most, &test, sealed, Some(Known { tree, walks, lits, rest, room, seqs, turns, state, last }))
    }

    fn go(&self, list: &[Place], most: &AtomicUsize, test: &(impl Fn(&mut Vec<u8>, &State) -> usize + Sync), sealed: bool, known: Option<Known>) -> Vec<(usize, u8)> {
        let parts: Vec<&[Place]> = list.chunks(64).collect();
        let over = AtomicBool::new(false);
        let hits = shared_over(&parts, |part| {
            let mut found = Vec::new();
            if over.load(Relaxed) {
                return found;
            }
            let mut d = self.body.to_vec();
            let mut out = self.out.to_vec();
            let (mut spare, mut new) = (Spare::default(), Vec::new());
            let (mut lits, mut seqs) = known.as_ref().map_or((Vec::new(), Vec::new()), |k| (k.lits.clone(), k.seqs.clone()));
            let mut spent = out.len() + d.len();
            for &place in *part {
                let (Place::Any(at) | Place::Lit(_, at) | Place::Seq(at)) = place;
                for bit in 0..8 {
                    d[at] ^= 1 << bit;
                    out.truncate(self.out.len());
                    let state = match (place, &known) {
                        (Place::Lit(k, _), Some(n)) => (|| {
                            let mut state = n.state.clone();
                            state.recent = n.last?;
                            if k == usize::MAX {
                                let i = at + n.lits.len() - self.edge(n);
                                lits[i] ^= 1 << bit;
                                play(&seqs, &lits, &mut out);
                                lits[i] ^= 1 << bit;
                                return Some(state);
                            }
                            let w = n.walks[k].as_ref()?;
                            spent += 100;
                            let (i, j) = w.flipped(n.tree.as_ref()?, &d[w.from..], (at - w.from) * 8 + bit, &mut new)?;
                            let area = w.start..w.start + w.n;
                            let mine = &mut lits[area.clone()];
                            mine[i..i + new.len()].copy_from_slice(&new);
                            mine[i + new.len()..].copy_from_slice(&w.signs[j..]);
                            play(&seqs, &lits, &mut out);
                            lits[area.start + i..area.end].copy_from_slice(&n.lits[area.start + i..area.end]);
                            Some(state)
                        })(),
                        (Place::Seq(_), Some(n)) => (|| {
                            let r = n.rest.as_ref()?;
                            let x = ((at - r.bits) * 8 + bit) as isize;
                            let k = n.turns.partition_point(|t| t.at > x);
                            let from = if k == 0 { self.state.begin(&d, r) } else { Some(n.turns[k - 1]) };
                            let k = k.saturating_sub(1);
                            seqs.truncate(k);
                            let last = n.room.plan(&d, r, from, &mut seqs, |_| ());
                            spent += (seqs.len() - k) * 8 + 16;
                            if last.is_some() {
                                play(&seqs, &lits, &mut out);
                            }
                            seqs.truncate(k);
                            seqs.extend_from_slice(&n.seqs[k..]);
                            let mut state = n.state.clone();
                            state.recent = last?;
                            Some(state)
                        })(),
                        _ => {
                            let mut state = self.state.clone();
                            spent += self.exact.unwrap_or(MOST);
                            let good = state.block(&d, &mut out, self.before, self.window, &mut spare).is_some();
                            (good && self.exact.is_none_or(|e| e == out.len() - self.out.len())).then_some(state)
                        }
                    };
                    d[at] ^= 1 << bit;
                    let Some(state) = state else { continue };
                    let cost = test(&mut out, &state);
                    spent += out.len() - self.out.len() + cost;
                    if cost == 0 {
                        found.push((at, 1u8 << bit));
                        if sealed {
                            over.store(true, Relaxed);
                        }
                    }
                }
            }
            if most.fetch_update(Relaxed, Relaxed, |m| Some(m.saturating_sub(spent))).is_ok_and(|m| m <= spent) {
                over.store(true, Relaxed);
            }
            found
        });
        hits.into_iter().flatten().collect()
    }

    fn edge(&self, n: &Known) -> usize {
        shape(self.body, &mut n.tree.clone()).map_or(0, |s| s.head + s.long)
    }
}

struct Known {
    tree: Option<Arc<Tree>>,
    walks: Vec<Option<Walk>>,
    lits: Vec<u8>,
    rest: Option<Rest>,
    room: Room,
    seqs: Vec<Seq>,
    turns: Vec<Turn>,
    state: State,
    last: Option<[usize; 3]>,
}
