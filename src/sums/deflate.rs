mod adler;
use super::{
    crc::{flip, Crc, Edit},
    le16, Budget,
};
use crate::png::{
    crc_update,
    inflate::{dynamic_tables, Bits, Huff, DBASE, DEXT, LBASE, LEXT},
};
pub(super) use adler::{adler_edit, adler_edits};
use std::{
    collections::VecDeque,
    sync::Arc,
};

const OUTPUT_LIMIT: usize = 128 << 20;
const TRACED: usize = 32 << 20;
const KEPT: usize = 40000;
const NEAR: usize = 16;
const NOTES: usize = 480 << 20;
const SPREAD: usize = 256 << 20;
const STEP: usize = 4096;

#[derive(Clone, Default)]
struct State {
    bit: usize,
    len: usize,
    hashed: usize,
    crc: u32,
    last: bool,
    codes: Option<Arc<(Huff, Huff)>>,
}

#[derive(Default)]
struct Marks {
    set: Vec<(u64, u32)>,
    lens: Vec<u32>,
}

impl Marks {
    fn new(bytes: usize) -> Self {
        Self { set: vec![(0, 0); bytes.div_ceil(8)], lens: Vec::new() }
    }

    fn is_empty(&self) -> bool {
        self.set.is_empty()
    }

    fn add(&mut self, bit: usize, len: usize) {
        let Some(word) = self.set.get_mut(bit / 64) else { return };
        let one = 1u64 << (bit % 64);
        if word.0 == 0 {
            word.1 = self.lens.len() as u32;
        }
        if word.0 & one == 0 {
            word.0 |= one;
            self.lens.push(len as u32);
        } else if let Some(last) = self.lens.last_mut() {
            *last = len as u32;
        }
    }

    fn last(&self, low: usize, bit: usize) -> Option<(usize, usize)> {
        let mut at = bit / 64;
        let mut word = self.set.get(at)?.0 & (u64::MAX >> (63 - bit % 64));
        while word == 0 {
            if at * 64 <= low {
                return None;
            }
            at -= 1;
            word = self.set[at].0;
        }
        let found = at * 64 + 63 - word.leading_zeros() as usize;
        let len = self.lens[self.set[at].1 as usize + word.count_ones() as usize - 1] as usize;
        (found >= low).then_some((found, len))
    }

    #[inline(always)]
    fn get(&self, bit: usize) -> Option<usize> {
        let &(word, before) = self.set.get(bit / 64)?;
        let one = 1u64 << (bit % 64);
        (word & one != 0).then(|| self.lens[before as usize + (word & (one - 1)).count_ones() as usize] as usize)
    }
}

#[derive(Clone, Copy)]
struct Copied {
    at: u32,
    len: u16,
    back: u16,
}

#[derive(Default)]
struct Trace {
    checking: bool,
    invalid: Option<&'static str>,
    saved: VecDeque<State>,
    stored: Vec<(usize, usize, usize)>,
    coded: bool,
    failure: usize,
    clean: usize,
    blocks: usize,
    points: Marks,
    copies: Vec<Copied>,
    far: usize,
}

struct Suffix {
    points: Marks,
    nearest: Vec<u32>,
    effect: Vec<u32>,
    original: Vec<u8>,
    copies: Vec<Copied>,
    stats: Stats,
}

enum Joined {
    Not,
    Wrong,
    Same(Stats),
    Shifted(usize),
}

fn advance(v: u32) -> u32 {
    (v >> 1) ^ if v & 1 != 0 { 0xedb88320 } else { 0 }
}

impl Suffix {
    fn new(trace: &mut Trace, out: &[u8], stats: Stats) -> Option<Self> {
        if trace.points.is_empty() || 6 * out.len() + 8 * trace.copies.len() + 4 * trace.points.lens.len() > NOTES {
            return None;
        }
        let mut copies = trace.copies.iter().rev().peekable();
        let mut nearest = Vec::with_capacity(out.len() / NEAR + 1);
        for (k, c) in trace.copies.iter().enumerate() {
            let end = (c.at as usize + c.len as usize).div_ceil(NEAR);
            if end > nearest.len() {
                nearest.resize(end, k as u32);
            }
        }
        nearest.resize(out.len() / NEAR + 1, trace.copies.len() as u32);
        let mut effect = vec![0; out.len()];
        let mut v = 0xedb88320;
        for i in (0..out.len()).rev() {
            effect[i] ^= v;
            while copies.next_if(|c| c.at as usize > i).is_some() {}
            if let Some(c) = copies.peek().filter(|c| i < c.at as usize + c.len as usize) {
                effect[i - c.back as usize] ^= effect[i]
            }
            for _ in 0..8 {
                v = advance(v)
            }
        }
        Some(Self {
            points: std::mem::take(&mut trace.points),
            nearest,
            effect,
            original: out.to_vec(),
            copies: std::mem::take(&mut trace.copies),
            stats,
        })
    }

    fn delta(&self, i: usize, x: u8) -> u32 {
        let mut v = self.effect[i];
        let mut delta = 0;
        for k in (0..8).rev() {
            if x & (1 << k) != 0 {
                delta ^= v
            }
            v = advance(v);
        }
        delta
    }

    fn replay(&self, old: usize, out: &mut Vec<u8>) -> Option<()> {
        let mut at = old;
        for c in &self.copies[self.copies.partition_point(|c| (c.at as usize) < old)..] {
            let (p, n, dist) = (c.at as usize, c.len as usize, c.back as usize);
            out.extend_from_slice(&self.original[at..p]);
            let from = out.len().checked_sub(dist)?;
            let end = out.len() + n;
            while out.len() < end {
                let n = (end - out.len()).min(out.len() - from);
                out.extend_from_within(from..from + n);
            }
            at = p + n;
        }
        out.extend_from_slice(self.original.get(at..)?);
        Some(())
    }

    fn rejoin(&self, pos: usize, out: &[u8], first: usize, limit: usize) -> Joined {
        let Some(old) = self.points.get(pos) else {
            return Joined::Not;
        };
        if out.len() + self.stats.size - old != limit {
            return Joined::Wrong;
        }
        if out.len() != old {
            return Joined::Shifted(old);
        }
        let mut stats = self.stats;
        let mut next = self.nearest[first / NEAR] as usize;
        let mut at = first;
        while at < old {
            while self.copies.get(next).is_some_and(|c| c.at as usize + c.len as usize <= at) {
                next += 1
            }
            let (end, right) = match self.copies.get(next) {
                Some(c) if c.at as usize <= at => {
                    let end = old.min(c.at as usize + c.len as usize);
                    (end, &out[at - c.back as usize..end - c.back as usize])
                }
                c => {
                    let end = old.min(c.map_or(old, |c| c.at as usize));
                    (end, &self.original[at..end])
                }
            };
            if out[at..end] != *right {
                for (k, (&a, &b)) in out[at..end].iter().zip(right).enumerate() {
                    if a != b {
                        stats.crc ^= self.delta(at + k, a ^ b)
                    }
                }
            }
            at = end;
        }
        Joined::Same(stats)
    }
}

pub(crate) fn fixed() -> Option<(Huff, Huff)> {
    let mut l = [8; 288];
    l[144..256].fill(9);
    l[256..280].fill(7);
    Some((Huff::new(&l, false).ok()?, Huff::new(&[5; 32], false).ok()?))
}

pub(crate) fn position(b: &Bits) -> usize {
    b.pos * 8 - b.cnt as usize
}

#[derive(Clone, Copy, PartialEq)]
pub(super) struct Stats {
    pub used: usize,
    pub size: usize,
    pub crc: u32,
}

#[derive(Clone, Copy)]
enum Resume<'a> {
    Zip(&'a Suffix),
    Adler(Option<&'a adler::Tail>),
}

fn invalid<T>(trace: &mut Option<&mut Trace>, br: &Bits, why: &'static str) -> Option<T> {
    if let Some(t) = trace.as_deref_mut().filter(|_| !br.overrun()) {
        t.invalid = Some(why);
        if t.checking {
            t.failure = position(br)
        }
    }
    None
}

fn decode(
    src: &[u8],
    out: &mut Vec<u8>,
    start: &State,
    limit: usize,
    mut trace: Option<&mut Trace>,
    trial: Option<(Resume, usize)>,
    budget: &mut Budget,
) -> Option<Stats> {
    let mut br = Bits::new(src, start.bit / 8);
    br.bits((start.bit % 8) as u32);
    out.truncate(start.len);
    let mut last = start.last;
    let mut codes = start.codes.clone();
    let mut crc = start.crc;
    let mut hashed = start.hashed;
    let mut next = start.bit;
    let mut first = None;
    loop {
        let pos = position(&br);
        if br.overrun() {
            return None;
        }
        if let Some(t) = trace.as_deref_mut() {
            t.failure = pos;
            t.clean = out.len();
            t.points.add(pos, out.len());
            if !t.checking && (pos >= next || codes.is_none()) {
                crc = !crc_update(!crc, &out[hashed..]);
                hashed = out.len();
                t.saved.push_back(State {
                    bit: pos,
                    len: hashed,
                    hashed,
                    crc,
                    last,
                    codes: codes.clone(),
                });
                if t.saved.len()
                    > if t.points.is_empty() {
                        4096
                    } else {
                        KEPT
                    }
                {
                    t.saved.pop_front();
                }
                next = pos + t.far.max(1024);
            }
        }
        if let Some(pair) = codes.as_ref() {
            if let Some((suffix, bit)) = trial {
                if start.codes.as_ref().is_some_and(|c| Arc::ptr_eq(c, pair)) {
                    if pos <= bit {
                        first = Some(out.len())
                    } else {
                        match suffix {
                            Resume::Zip(s) => match s.rejoin(pos, out, first?, limit) {
                                Joined::Not => {}
                                Joined::Wrong => return None,
                                Joined::Same(stats) => return Some(stats),
                                Joined::Shifted(old) => {
                                    budget.spend((s.original.len() - old) / 4 + 64)?;
                                    s.replay(old, out)?;
                                    return Some(Stats { used: s.stats.used, size: out.len(), crc: !crc_update(!crc, &out[hashed..]) });
                                }
                            },
                            Resume::Adler(Some(s)) => {
                                if let Some(result) = s.rejoin(pos, out, first?, budget) {
                                    return result;
                                }
                            }
                            Resume::Adler(None) => {}
                        }
                    }
                }
            }
            let Ok(code) = pair.0.decode(&mut br) else {
                return invalid(&mut trace, &br, "invalid literal code");
            };
            let symbol = code as usize;
            match symbol {
                0..=255 => {
                    budget.spend(2)?;
                    if out.len() >= limit {
                        return None;
                    }
                    out.push(symbol as u8);
                    continue;
                }
                256 => codes = None,
                257..=285 => {
                    let i = symbol - 257;
                    let len = LBASE[i] as usize + br.bits(LEXT[i] as u32) as usize;
                    let Ok(code) = pair.1.decode(&mut br) else {
                        return invalid(&mut trace, &br, "invalid distance code");
                    };
                    let j = code as usize;
                    let Some(&base) = DBASE.get(j) else {
                        return invalid(&mut trace, &br, "reserved distance code");
                    };
                    let dist = base as usize + br.bits(DEXT[j] as u32) as usize;
                    let Some(from) = out.len().checked_sub(dist) else {
                        return invalid(&mut trace, &br, "distance exceeds decoded history");
                    };
                    if out.len() + len > limit {
                        return None;
                    }
                    budget.spend(len + 6)?;
                    if let Some(t) = trace.as_deref_mut().filter(|t| !t.points.is_empty()) {
                        if t.copies.len() < 1 << 25 {
                            t.copies.push(Copied { at: out.len() as u32, len: len as u16, back: dist as u16 })
                        } else {
                            t.points = Marks::default()
                        }
                    }
                    let end = out.len() + len;
                    while out.len() < end {
                        let n = (end - out.len()).min(out.len() - from);
                        out.extend_from_within(from..from + n);
                    }
                    continue;
                }
                _ => return invalid(&mut trace, &br, "reserved length code"),
            }
        } else {
            budget.spend(512)?;
            if let Some(t) = trace.as_deref_mut() {
                t.blocks += 1;
                if t.blocks > 65536 {
                    return budget.stop();
                }
            }
            last = br.bits(1) != 0;
            let ty = br.bits(2);
            match ty {
                0 => {
                    let at = position(&br).div_ceil(8);
                    let head = src.get(at..at + 4)?;
                    let n = le16(head, 0);
                    if n ^ le16(head, 2) != 65535 {
                        return invalid(&mut trace, &br, "inconsistent stored block length");
                    }
                    if out.len() + n > limit {
                        return None;
                    }
                    let begin = at + 4;
                    budget.spend(n)?;
                    if let Some(t) = trace.as_deref_mut() {
                        t.stored.push((out.len(), begin, n))
                    }
                    out.extend_from_slice(src.get(begin..begin + n)?);
                    br = Bits::new(src, begin + n);
                }
                1 | 2 => {
                    let tables = if ty == 1 {
                        fixed()
                    } else {
                        dynamic_tables(&mut br).ok()
                    };
                    if let Some(t) = trace.as_deref_mut() {
                        t.failure = position(&br);
                        t.coded = true;
                    }
                    let Some(pair) = tables else {
                        return invalid(&mut trace, &br, "invalid Huffman table");
                    };
                    codes = Some(Arc::new(pair));
                    next = position(&br);
                    continue;
                }
                _ => return invalid(&mut trace, &br, "reserved block type"),
            }
        }
        if last {
            if br.overrun() {
                return None;
            }
            let used = position(&br).div_ceil(8);
            if let Some(t) = trace.as_deref_mut() {
                t.failure = position(&br)
            }
            return Some(Stats {
                used,
                size: out.len(),
                crc: if matches!(trial, Some((Resume::Adler(_), _))) {
                    budget.spend(out.len())?;
                    crate::png::inflate::adler32(out)
                } else {
                    !crc_update(!crc, &out[hashed..])
                },
            });
        }
    }
}

pub(super) fn probe(src: &[u8], budget: &mut Budget) -> Option<Stats> {
    let mut out = Vec::new();
    let result = decode(
        src,
        &mut out,
        &State::default(),
        OUTPUT_LIMIT,
        None,
        None,
        budget,
    );
    if result.is_none() && out.len() >= OUTPUT_LIMIT - 65535 {
        budget.limited = true
    }
    result
}

pub fn reach(src: &[u8], size: usize, budget: &mut Budget) -> usize {
    let mut trace = Trace::default();
    let limit = size.saturating_add(65536).min(OUTPUT_LIMIT);
    match decode(
        src,
        &mut Vec::new(),
        &State::default(),
        limit,
        Some(&mut trace),
        None,
        budget,
    ) {
        Some(_) => src.len() * 8,
        None => trace.failure + 48,
    }
}

pub fn fix(
    src: &mut [u8],
    size: usize,
    crc: u32,
    trailer: bool,
    budget: &mut Budget,
) -> Option<u32> {
    if size > OUTPUT_LIMIT || src.len() > 128 << 20 {
        return budget.stop();
    }
    let want = Stats {
        size,
        crc,
        used: src.len(),
    };
    let mut out = Vec::new();
    let mut trace = Trace::default();
    if src.len() <= if super::patient() { TRACED } else { 4 << 20 } {
        trace.points = Marks::new(src.len());
        trace.far = src.len() * 9 / KEPT
    }
    let base = decode(
        src,
        &mut out,
        &State::default(),
        (size + 65536).min(OUTPUT_LIMIT),
        Some(&mut trace),
        None,
        budget,
    );
    if base == Some(want) {
        return Some(crc);
    }
    if budget.limited {
        return None;
    }
    let footer = base.filter(|g| {
        trailer && g.used == src.len() && g.size == size && (g.crc ^ crc).count_ones() == 1
    });
    let mut answer: Option<Edit> = footer.map(|_| Vec::new());
    if let Some(got) = base.filter(|g| g.used == src.len() && g.size == size && !trace.coded) {
        for mut edit in Crc::Zip.solve(0..size, None, got.crc ^ crc, budget)? {
            for (p, _) in &mut edit {
                let idx = trace
                    .stored
                    .partition_point(|&(start, _, n)| start + n <= *p);
                let (start, offset, _) = *trace.stored.get(idx)?;
                *p = offset + (*p - start);
            }
            if answer.replace(edit).is_some() {
                return None;
            }
        }
    } else {
        let end = (trace.failure + 48).min(src.len() * 8);
        let suffix = base.and_then(|g| Suffix::new(&mut trace, &out, g));
        let lower = end.saturating_sub(if suffix.is_some() {
            TRACED * 8
        } else if super::patient() {
            usize::MAX
        } else if budget.deep {
            262144
        } else {
            131072
        });
        if lower > 0 {
            budget.window_limit = true
        }
        let sure = end - lower <= 430_000;
        let stop = end - lower <= 1 << 25;
        let hunt = Hunt { base: &out, trace: &trace, suffix: suffix.as_ref(), want, size };
        let cores = super::cores().min((SPREAD / (src.len() + out.len()).max(1)).max(2));
        let (source, start) = (&*src, &out);
        let tag = Crc::Zip.sum(src) ^ crc;
        let place = |len: usize| {
            let k = trace.saved.partition_point(|c| c.len <= len);
            trace.saved.get(k).map_or(end, |c| c.bit).clamp(lower, end)
        };
        let (low, high) = if base.is_some_and(|g| g.size == size) || src.len() < 65536 {
            (lower, end)
        } else {
            let odd = super::onset(&out);
            (place(odd.saturating_sub(49152)), place(odd + 16384))
        };
        let mut before = 0;
        for range in [low..high, lower..low, high..end] {
            if range.is_empty() || (stop && answer.is_some()) {
                continue;
            }
            let span = range.len();
            let hit = super::hunt(
                tag,
                range,
                (before, end - lower),
                STEP,
                cores,
                stop,
                budget,
                || (source.to_vec(), start.clone()),
                |(src, out), bit, budget| Some(hunt.attempt(src, out, bit, budget)?.then(|| (bit / 8, 1u8 << (bit % 8)))),
            )?;
            before += span;
            if let Some(change) = hit {
                budget.doubt |= !sure && hunt.gain(&mut source.to_vec(), change.0, change.1) < 8.;
                if answer.replace(vec![change]).is_some() {
                    return None;
                }
            }
        }
    }
    if answer.is_none() && !super::patient() {
        super::cut_short();
    }
    let edit = answer?;
    if let Some(g) = footer {
        return Some(g.crc);
    }
    flip(src, &edit);
    (probe(src, budget) == Some(want)).then_some(crc)
}

struct Hunt<'a> {
    base: &'a [u8],
    trace: &'a Trace,
    suffix: Option<&'a Suffix>,
    want: Stats,
    size: usize,
}

impl Hunt<'_> {
    fn attempt(&self, src: &mut [u8], out: &mut Vec<u8>, bit: usize, budget: &mut Budget) -> Option<bool> {
        let (at, mask) = (bit / 8, 1u8 << (bit % 8));
        if let Some(s) = self.suffix {
            let k = self.trace.stored.partition_point(|&(_, off, _)| off <= at);
            if let Some(&(start, off, _)) = k.checked_sub(1).map(|k| &self.trace.stored[k]).filter(|&&(_, off, n)| at < off + n) {
                return Some(s.stats.used == src.len() && s.stats.size == self.size && s.stats.crc ^ s.delta(start + at - off, mask) == self.want.crc);
            }
        }
        let k = self.trace.saved.partition_point(|c| c.bit <= bit);
        let Some(checkpoint) = k.checked_sub(1).and_then(|k| self.trace.saved.get(k)) else {
            return budget.stop();
        };
        let near = self.suffix.and_then(|s| {
            let (from, len) = s.points.last(checkpoint.bit, bit)?;
            (from > checkpoint.bit && checkpoint.codes.is_some()).then(|| State { bit: from, len, hashed: checkpoint.len, crc: checkpoint.crc, last: checkpoint.last, codes: checkpoint.codes.clone() })
        });
        if let Some(start) = near.filter(|n| n.len >= checkpoint.len) {
            src[at] ^= mask;
            let trial = decode(src, out, &start, self.size, None, self.suffix.map(|s| (Resume::Zip(s), bit)), budget);
            src[at] ^= mask;
            if budget.limited {
                return None;
            }
            return Some(trial == Some(self.want));
        }
        src[at] ^= mask;
        let trial = decode(src, out, checkpoint, self.size, None, self.suffix.map(|s| (Resume::Zip(s), bit)), budget);
        src[at] ^= mask;
        if budget.limited {
            return None;
        }
        Some(trial == Some(self.want))
    }

    fn gain(&self, src: &mut [u8], at: usize, mask: u8) -> f64 {
        src[at] ^= mask;
        let good = plain(src, self.size, &mut Budget::world());
        src[at] ^= mask;
        good.map_or(0., |g| super::gain(self.base, &g))
    }
}

pub(super) fn beginning(src: &[u8], limit: usize, budget: &mut Budget) -> (Vec<u8>, bool) {
    let mut out = Vec::new();
    let mut trace = Trace { checking: true, ..Trace::default() };
    let done = decode(src, &mut out, &State::default(), limit.min(OUTPUT_LIMIT), Some(&mut trace), None, budget);
    if done.is_none() {
        out.truncate(trace.clean);
        let bit = trace.failure;
        let head = |b: usize| src.get(b / 8).map_or(1, |v| v >> (b % 8) & 1);
        let at = (bit + 3).div_ceil(8);
        if head(bit + 1) == 0 && head(bit + 2) == 0 {
            if let Some(&[a, b, c, d]) = src.get(at..).and_then(|s| s.first_chunk::<4>()) {
                let n = u16::from_le_bytes([a, b]);
                if n == !u16::from_le_bytes([c, d]) && n as usize > src.len() - at - 4 {
                    out.extend(&src[at + 4..]);
                    out.truncate(limit);
                    return (out, true);
                }
            }
        }
    }
    out.truncate(limit);
    (out, done.is_none() && trace.failure + 64 >= src.len() * 8)
}

pub(super) fn unpacked(src: &[u8], size: usize, budget: &mut Budget) -> Option<Vec<u8>> {
    let mut out = Vec::new();
    let mut trace = Trace { checking: true, ..Trace::default() };
    decode(src, &mut out, &State::default(), (size + 1).min(OUTPUT_LIMIT), Some(&mut trace), None, budget)?;
    (out.len() == size && !trace.coded).then_some(out)
}

pub(crate) fn plain(src: &[u8], limit: usize, budget: &mut Budget) -> Option<Vec<u8>> {
    let mut out = Vec::new();
    let stats = decode(src, &mut out, &State::default(), limit, None, None, budget)?;
    (stats.used == src.len()).then_some(out)
}

pub(super) fn zlib_header(src: &[u8]) -> bool {
    src.len() >= 8
        && src[0] & 15 == 8
        && src[0] >> 4 <= 7
        && src[1] & 32 == 0
        && u16::from_be_bytes([src[0], src[1]]) % 31 == 0
}

pub(super) fn zlib(src: &[u8], budget: &mut Budget) -> Option<Vec<u8>> {
    if !zlib_header(src) {
        return None;
    }
    let end = src.len() - 4;
    let mut out = Vec::new();
    let g = decode(
        &src[2..end],
        &mut out,
        &State::default(),
        OUTPUT_LIMIT,
        None,
        None,
        budget,
    );
    if g.is_none() && out.len() >= OUTPUT_LIMIT - 65535 {
        return budget.stop();
    }
    let expected = u32::from_be_bytes(src[end..].try_into().ok()?);
    (g?.used == end - 2 && crate::png::inflate::adler32(&out) == expected).then_some(out)
}

pub(super) fn piece(src: &[u8], budget: &mut Budget) -> Option<(usize, usize)> {
    if !zlib_header(src) {
        return None;
    }
    let mut out = Vec::new();
    let end = decode(&src[2..], &mut out, &State::default(), OUTPUT_LIMIT, None, None, budget)?.used + 2;
    let want = u32::from_be_bytes(src.get(end..end + 4)?.try_into().ok()?);
    (crate::png::inflate::adler32(&out) == want).then_some((out.len(), end + 4))
}

pub(super) enum Flate {
    Verified(usize),
    Unknown(&'static str),
    Damaged(&'static str, Option<usize>),
}

pub(super) fn check_zlib(src: &[u8], payload: usize, budget: &mut Budget) -> Flate {
    use Flate::*;
    if !zlib_header(src) {
        return Unknown("short or unsupported zlib header");
    }
    let mut trace = Trace {
        checking: true,
        ..Trace::default()
    };
    let mut out = Vec::new();
    let stats = decode(
        &src[2..],
        &mut out,
        &State::default(),
        OUTPUT_LIMIT,
        Some(&mut trace),
        None,
        budget,
    );
    let Some(g) = stats else {
        if budget.limited || out.len() >= OUTPUT_LIMIT - 65535 {
            return Unknown("inflater work or output limit");
        }
        if trace.failure > payload.saturating_sub(2) * 8 {
            return Unknown("stream ended inside a code");
        }
        return match trace.invalid {
            Some(why) => Damaged(why, None),
            None => Unknown("incomplete DEFLATE data"),
        };
    };
    let end = g.used + 2;
    let Some(bytes) = src.get(end..end + 4) else {
        return Unknown("missing or incomplete Adler-32");
    };
    if !matches!(&src[end + 4..], b"" | b"\r" | b"\n" | b"\r\n") {
        return Unknown("bytes after zlib stream");
    }
    let expected = u32::from_be_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
    if crate::png::inflate::adler32(&out) == expected {
        Verified(end + 4)
    } else {
        Damaged("Adler-32 mismatch", Some(end + 4))
    }
}
