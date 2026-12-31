use super::Budget;
use std::collections::VecDeque;
const MAX: usize = 128 << 20;

struct Decoder<'a> {
    bytes: &'a [u8],
    pos: usize,
    range: u32,
    code: u32,
}
impl Decoder<'_> {
    fn normalize(&mut self) -> Option<()> {
        if self.range < 1 << 24 {
            self.code = (self.code << 8) | *self.bytes.get(self.pos)? as u32;
            self.pos += 1;
            self.range <<= 8;
        }
        Some(())
    }
    fn bit(&mut self, p: &mut u16) -> Option<usize> {
        self.normalize()?;
        let bound = (self.range >> 11) * (*p as u32);
        if self.code < bound {
            self.range = bound;
            *p += (2048 - *p) >> 5;
            Some(0)
        } else {
            self.range -= bound;
            self.code -= bound;
            *p -= *p >> 5;
            Some(1)
        }
    }
    fn tree(&mut self, probs: &mut [u16], n: usize, reverse: bool) -> Option<usize> {
        let (mut i, mut rev) = (1, 0);
        for j in 0..n {
            let bit = self.bit(&mut probs[i])?;
            i = i * 2 + bit;
            rev |= bit << j;
        }
        Some(if reverse { rev } else { i - (1 << n) })
    }
    fn length(&mut self, p: &mut [u16; 514], ps: usize) -> Option<usize> {
        if self.bit(&mut p[0])? == 0 {
            Some(2 + self.tree(&mut p[2 + 8 * ps..], 3, false)?)
        } else if self.bit(&mut p[1])? == 0 {
            Some(10 + self.tree(&mut p[130 + 8 * ps..], 3, false)?)
        } else {
            Some(18 + self.tree(&mut p[258..], 8, false)?)
        }
    }
    fn distance(&mut self, m: &mut Model, len: usize) -> Option<usize> {
        let slot = self.tree(&mut m.slots[(len - 2).min(3)], 6, false)?;
        if slot < 4 {
            return Some(slot);
        }
        let n = slot / 2 - 1;
        let top = (slot % 2 + 2) << n;
        if slot < 14 {
            return Some(top + self.tree(&mut m.dist[top - slot..], n, true)?);
        }
        let mut v = top;
        for i in (4..n).rev() {
            self.normalize()?;
            self.range >>= 1;
            if self.code >= self.range {
                self.code -= self.range;
                v |= 1 << i
            }
        }
        Some(v + self.tree(&mut m.align, 4, true)?)
    }
    fn symbol(
        &mut self,
        m: &mut Model,
        out: &mut Vec<u8>,
        base: usize,
        end: usize,
        dict: usize,
        budget: &mut Budget,
    ) -> Option<bool> {
        let pos = out.len() - base;
        let ps = pos & ((1 << m.pb) - 1);
        let state = m.state;
        budget.spend(32)?;
        if self.bit(&mut m.matches[state][ps])? == 0 {
            if out.len() >= end {
                return None;
            }
            let prev = if pos == 0 {
                0
            } else {
                out[out.len() - 1] as usize
            };
            let ctx = ((pos & ((1 << m.lp) - 1)) << m.lc) + (prev >> (8 - m.lc));
            let p = &mut m.literal[768 * ctx..];
            let mut i = 1;
            if state >= 7 {
                let mut byte = *out.get(out.len().checked_sub(m.rep[0])?)?;
                while i < 256 {
                    let b = (byte >> 7) as usize;
                    byte <<= 1;
                    let bit = self.bit(&mut p[256 + 256 * b + i])?;
                    i = i * 2 + bit;
                    if bit != b {
                        break;
                    }
                }
            }
            while i < 256 {
                i = i * 2 + self.bit(&mut p[i])?
            }
            out.push(i as u8);
            m.state = match state {
                0..=3 => 0,
                4..=9 => state - 3,
                _ => state - 6,
            };
            return Some(true);
        }
        let len;
        if self.bit(&mut m.is_rep[state])? == 0 {
            len = self.length(&mut m.length, ps)?;
            let dist = self.distance(m, len)?;
            if dist == u32::MAX as usize {
                return Some(false);
            }
            m.rep.rotate_right(1);
            m.rep[0] = dist + 1;
            m.state = if state < 7 { 7 } else { 10 };
        } else {
            let mut short = false;
            if self.bit(&mut m.g0[state])? == 0 {
                short = self.bit(&mut m.long[state][ps])? == 0
            } else {
                let i = if self.bit(&mut m.g1[state])? == 0 {
                    1
                } else {
                    2 + self.bit(&mut m.g2[state])?
                };
                m.rep[..=i].rotate_right(1)
            }
            if short {
                len = 1;
                m.state = if state < 7 { 9 } else { 11 }
            } else {
                len = self.length(&mut m.rep_len, ps)?;
                m.state = if state < 7 { 8 } else { 11 }
            }
        }
        if m.rep[0] > pos.min(dict) || out.len() + len > end {
            return None;
        }
        budget.spend(len)?;
        for _ in 0..len {
            out.push(out[out.len() - m.rep[0]])
        }
        Some(true)
    }
}
#[derive(Clone)]
struct Model {
    state: usize,
    rep: [usize; 4],
    lc: usize,
    lp: usize,
    pb: usize,
    literal: Vec<u16>,
    matches: [[u16; 16]; 12],
    long: [[u16; 16]; 12],
    is_rep: [u16; 12],
    g0: [u16; 12],
    g1: [u16; 12],
    g2: [u16; 12],
    slots: [[u16; 64]; 4],
    dist: [u16; 128],
    align: [u16; 16],
    length: [u16; 514],
    rep_len: [u16; 514],
}
impl Model {
    fn new(prop: u8, two: bool, budget: &mut Budget) -> Option<Self> {
        let prop = prop as usize;
        let (lc, lp, pb) = (prop % 9, prop / 9 % 5, prop / 45);
        if pb > 4 || (two && lc + lp > 4) {
            return None;
        }
        let count = 768 << (lc + lp);
        budget.spend(512 + count / 4)?;
        Some(Self {
            state: 0,
            rep: [1; 4],
            lc,
            lp,
            pb,
            literal: vec![1024; count],
            matches: [[1024; 16]; 12],
            long: [[1024; 16]; 12],
            is_rep: [1024; 12],
            g0: [1024; 12],
            g1: [1024; 12],
            g2: [1024; 12],
            slots: [[1024; 64]; 4],
            dist: [1024; 128],
            align: [1024; 16],
            length: [1024; 514],
            rep_len: [1024; 514],
        })
    }
    fn run(
        &mut self,
        bytes: &[u8],
        out: &mut Vec<u8>,
        base: usize,
        end: usize,
        dict: usize,
        one: bool,
        failed: &mut usize,
        trace: Option<&mut Trace>,
        budget: &mut Budget,
    ) -> Option<()> {
        if bytes.first() != Some(&0) {
            return None;
        }
        let r = Decoder {
            bytes,
            pos: 5,
            range: u32::MAX,
            code: u32::from_be_bytes(bytes.get(1..5)?.try_into().ok()?),
        };
        if r.code == u32::MAX {
            return None;
        }
        self.finish(r, out, base, end, dict, one, failed, trace, budget)
    }
    fn finish(
        &mut self,
        mut r: Decoder,
        out: &mut Vec<u8>,
        base: usize,
        end: usize,
        dict: usize,
        one: bool,
        failed: &mut usize,
        mut trace: Option<&mut Trace>,
        budget: &mut Budget,
    ) -> Option<()> {
        let start = *failed;
        while out.len() < end {
            if let Some(t) = trace.as_deref_mut() {
                t.save(self, &r, start, out.len(), base, end)
            }
            let ok = r.symbol(self, out, base, end, dict, budget);
            *failed = start + r.pos;
            if !ok? {
                return None;
            }
        }
        r.normalize()?;
        if one && (r.pos != r.bytes.len() || r.code != 0) {
            if r.symbol(self, out, base, end, dict, budget)? {
                return None;
            }
            r.normalize()?;
        }
        *failed = start + r.pos;
        (r.code == 0 && r.pos == r.bytes.len()).then_some(())
    }
}

struct Point {
    at: usize,
    output: usize,
    base: usize,
    end: usize,
    limit: usize,
    range: u32,
    code: u32,
    model: Model,
}

#[derive(Default)]
pub(super) struct Trace {
    points: VecDeque<Point>,
    bytes: usize,
    failed: usize,
    pub raw: Vec<(usize, usize, usize)>,
}
impl Trace {
    fn save(
        &mut self,
        m: &Model,
        r: &Decoder,
        start: usize,
        output: usize,
        base: usize,
        end: usize,
    ) {
        let at = start + r.pos;
        if self.points.back().is_some_and(|prev| at < prev.at + 64) {
            return;
        }
        let cost = std::mem::size_of::<Point>() + m.literal.len() * 2;
        while self.bytes + cost > 24 << 20 {
            let Some(first) = self.points.pop_front() else {
                return;
            };
            self.bytes -= std::mem::size_of::<Point>() + first.model.literal.len() * 2;
        }
        self.bytes += cost;
        self.points.push_back(Point {
            at,
            output,
            base,
            end,
            limit: start + r.bytes.len(),
            range: r.range,
            code: r.code,
            model: m.clone(),
        });
    }
    pub fn window(&self, low: usize, high: usize, len: usize) -> std::ops::Range<usize> {
        let lower = if low == 0 {
            0
        } else {
            self.points
                .iter()
                .rev()
                .find(|p| p.output <= low)
                .map_or(0, |p| p.at.saturating_sub(8))
        };
        let upper = self
            .points
            .iter()
            .find(|p| p.output >= high)
            .map_or(self.failed.saturating_add(10), |p| p.at);
        let hi = len.min(upper);
        lower.max(hi.saturating_sub(if super::patient() { usize::MAX } else { 1 << 18 }))..hi
    }
}

pub(super) fn damaged_framing(d: &[u8], size: usize) -> Option<Vec<usize>> {
    let mut fields = Vec::new();
    let mut at = 0;
    let mut total = 0;
    while let Some(&c) = d.get(at) {
        if fields.len() > 32768 {
            return None;
        }
        let n = match c {
            0 | 3..=127 => 1,
            1 | 2 => 3,
            128..=191 => 5,
            _ => 6,
        };
        fields.extend(at..(at + n).min(d.len()));
        if c == 0 {
            return (at + 1 != d.len() || total != size).then_some(fields);
        }
        if n == 1 || at + n > d.len() {
            break;
        }
        let raw = 1 + u16::from_be_bytes([d[at + 1], d[at + 2]]) as usize;
        let packed = if c <= 2 {
            raw
        } else {
            1 + u16::from_be_bytes([d[at + 3], d[at + 4]]) as usize
        };
        total += raw + if c <= 2 { 0 } else { ((c & 31) as usize) << 16 };
        if total > size {
            break;
        }
        at += n + packed;
    }
    Some(fields)
}

pub(super) fn traced(
    d: &[u8],
    size: usize,
    props: &[u8],
    two: bool,
    out: &mut Vec<u8>,
    trace: &mut Trace,
    budget: &mut Budget,
) -> Option<()> {
    let mut failed = 0;
    let result = stream(
        d,
        size,
        props,
        two,
        out,
        &mut failed,
        Some(trace),
        None,
        budget,
    );
    trace.failed = failed;
    result
}

pub(super) fn retry(
    d: &[u8],
    size: usize,
    props: &[u8],
    two: bool,
    out: &mut Vec<u8>,
    trace: &Trace,
    at: usize,
    budget: &mut Budget,
) -> Option<()> {
    let i = trace.points.partition_point(|p| p.at <= at);
    let point = i.checked_sub(1).and_then(|j| trace.points.get(j));
    stream(d, size, props, two, out, &mut 0, None, point, budget)
}

fn stream(
    d: &[u8],
    size: usize,
    props: &[u8],
    two: bool,
    out: &mut Vec<u8>,
    failed: &mut usize,
    mut trace: Option<&mut Trace>,
    resume: Option<&Point>,
    budget: &mut Budget,
) -> Option<()> {
    if size > MAX {
        return None;
    }
    let dict = if two {
        let prop = *props.first()?;
        if prop > 40 {
            return None;
        }
        if prop == 40 {
            u32::MAX as usize
        } else {
            (2 + (prop as usize & 1)) << (11 + prop / 2)
        }
    } else {
        if props.len() != 5 {
            return None;
        }
        (super::le32(props, 1) as usize).max(4096)
    };
    let mut model = None;
    let mut property = None;
    let (mut p, mut base) = (0, 0);
    if let Some(saved) = resume {
        if saved.output > out.len() {
            return None;
        }
        out.truncate(saved.output);
        budget.spend(256 + saved.model.literal.len() / 16)?;
        let mut m = saved.model.clone();
        base = saved.base;
        p = saved.limit;
        property = Some((m.lc + 9 * m.lp + 45 * m.pb) as u8);
        let r = Decoder {
            bytes: d.get(..p)?,
            pos: saved.at,
            range: saved.range,
            code: saved.code,
        };
        m.finish(r, out, base, saved.end, dict, !two, failed, None, budget)?;
        if !two {
            return Some(());
        }
        model = Some(m);
    } else {
        out.clear();
        if !two {
            return Model::new(props[0], false, budget)?
                .run(d, out, 0, size, dict, true, failed, trace, budget);
        }
    }
    loop {
        *failed = p;
        let c = *d.get(p)?;
        p += 1;
        if c == 0 {
            return (p == d.len() && out.len() == size).then_some(());
        }
        if c == 1 || c >= 224 {
            base = out.len();
            property = None
        } else if p == 1 {
            return None;
        }
        let mut n = u16::from_be_bytes(d.get(p..p + 2)?.try_into().ok()?) as usize + 1;
        p += 2;
        if c <= 2 {
            if out.len() + n > size {
                return None;
            }
            budget.spend(n + 64)?;
            let bytes = d.get(p..p + n)?;
            if let Some(t) = trace.as_deref_mut() {
                if t.raw.len() >= 65536 {
                    return None;
                }
                t.raw.push((out.len(), p, n))
            }
            out.extend_from_slice(bytes);
            p += n;
            model = None;
            continue;
        }
        if c < 128 {
            return None;
        }
        n += ((c & 31) as usize) << 16;
        if out.len() + n > size {
            return None;
        }
        let len = u16::from_be_bytes(d.get(p..p + 2)?.try_into().ok()?) as usize + 1;
        p += 2;
        if c >= 192 {
            property = Some(*d.get(p)?);
            p += 1
        }
        if c >= 160 {
            model = Some(Model::new(property?, true, budget)?)
        }
        *failed = p;
        let end = out.len() + n;
        model.as_mut()?.run(
            d.get(p..p + len)?,
            out,
            base,
            end,
            dict,
            false,
            failed,
            trace.as_deref_mut(),
            budget,
        )?;
        p += len;
    }
}

pub(super) fn one(d: &[u8], size: usize, props: &[u8], budget: &mut Budget) -> Option<Vec<u8>> {
    let mut out = Vec::new();
    stream(d, size, props, false, &mut out, &mut 0, None, None, budget)?;
    Some(out)
}
pub(super) fn two(
    d: &[u8],
    size: usize,
    prop: u8,
    failed: &mut usize,
    budget: &mut Budget,
) -> Option<Vec<u8>> {
    let mut out = Vec::new();
    stream(d, size, &[prop], true, &mut out, failed, None, None, budget)?;
    Some(out)
}

pub(super) struct Hunt<'a> {
    pub base: &'a [u8],
    pub size: usize,
    pub props: &'a [u8],
    pub two: bool,
    pub trace: &'a Trace,
    pub right: &'a (dyn Fn(&[u8]) -> bool + Sync),
}

impl Hunt<'_> {
    pub fn fits(&self, src: &mut [u8], plain: &mut Vec<u8>, i: usize, mask: u8, budget: &mut Budget) -> Option<bool> {
        budget.spend(64)?;
        src[i] ^= mask;
        let ok = retry(src, self.size, self.props, self.two, plain, self.trace, i, budget).is_some();
        src[i] ^= mask;
        if budget.limited {
            return None;
        }
        if ok {
            budget.spend(self.size)?;
        }
        Some(ok && (self.right)(plain))
    }

    pub fn sweep(&self, src: &[u8], plain: &[u8], bounds: std::ops::Range<usize>, budget: &mut Budget) -> Option<Option<(usize, u8)>> {
        let cores = if src.len().max(plain.len()) > 16 << 20 { 2 } else { super::cores() };
        let sure = bounds.len() <= 54_000;
        let stop = bounds.len() <= 1 << 22;
        let place = |len: usize| {
            let k = self.trace.points.partition_point(|p| p.output <= len);
            self.trace.points.get(k).map_or(bounds.end, |p| p.at).clamp(bounds.start, bounds.end)
        };
        let (low, high) = if bounds.len() < 65536 {
            (bounds.start, bounds.end)
        } else {
            let odd = super::onset(plain);
            (place(odd.saturating_sub(49152)), place(odd + 16384))
        };
        let tag = crate::png::crc32(src);
        let mut answer = None;
        let mut before = 0;
        let last = bounds.end.saturating_sub(16384).max(bounds.start);
        let (low, high) = (low.min(last), high.min(last));
        for range in [last..bounds.end, low..high, bounds.start..low, high..last] {
            if range.is_empty() || (stop && answer.is_some()) {
                continue;
            }
            let hit = super::hunt(
                tag,
                8 * range.start..8 * range.end,
                (before, 8 * bounds.len()),
                1024,
                cores,
                stop,
                budget,
                || (src.to_vec(), plain.to_vec()),
                |(src, plain), bit, budget| {
                    let (i, mask) = (bit / 8, 1u8 << (bit % 8));
                    Some(self.fits(src, plain, i, mask, budget)?.then_some((i, mask)))
                },
            )?;
            before += 8 * range.len();
            if let Some((i, mask)) = hit.filter(|_| !sure) {
                let (mut src, mut good) = (src.to_vec(), plain.to_vec());
                let gain = match self.fits(&mut src, &mut good, i, mask, &mut Budget::world()) {
                    Some(true) => super::gain(self.base, &good),
                    _ => 0.,
                };
                budget.doubt |= !sure && gain < 8.;
            }
            if hit.is_some() && std::mem::replace(&mut answer, hit).is_some() {
                return None;
            }
        }
        if answer.is_none() && !super::patient() {
            super::cut_short();
        }
        Some(answer)
    }
}
