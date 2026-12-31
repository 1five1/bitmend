use crate::jpeg::scan::{ext, windows32, Shared, Words, ZIGZAG};
use crate::numpy::FxMap;

pub(super) struct Segment {
    pub blanks: Vec<(i64, i64)>,
    pub skips: Vec<(i64, i64)>,
    pub base: i64,
    pub words: Vec<u32>,
    pub bytes: Vec<u8>,
    pub bits: i64,
    pub rst: Option<u8>,
}

pub(super) struct Entropy {
    pub segments: Vec<Segment>,
    pub eoi: bool,
}

fn calm(t: &Tables, byte: u8) -> bool {
    let w = windows32(&[byte; 256]);
    (0..8).any(|phase| {
        let mut pos = phase;
        (0..2 * t.nslots()).all(|i| {
            let mut ac = [0i16; 64];
            block(&w, &mut pos, i % t.nslots(), t, Some(&mut ac)) == Some(0) && ac == [0; 64]
        })
    })
}

fn dense(data: &[u8]) -> bool {
    let (mut stuffed, mut odd) = (0, 0);
    for w in data.windows(2).filter(|w| w[0] == 0xFF) {
        match w[1] {
            0 => stuffed += 1,
            0xD0..=0xD7 | 0xFF => {}
            _ => odd += 1,
        }
    }
    stuffed > 6 * odd + data.len() / 4000
}

fn reads(data: &[u8], t: &Tables) -> bool {
    if data.iter().all(|&b| b == data[0]) {
        return false;
    }
    let mut plain = Vec::with_capacity(data.len());
    for (i, &b) in data.iter().enumerate() {
        if b != 0 || i == 0 || data[i - 1] != 0xFF {
            plain.push(b);
        }
    }
    let (w, bits, ns) = (windows32(&plain), plain.len() as i64 * 8, t.nslots());
    (0..256).any(|from| {
        (0..ns).any(|first| {
            let mut pos = from;
            (0..48 * ns).all(|i| block(&w, &mut pos, (first + i) % ns, t, None).is_some() && pos <= bits)
        })
    })
}

fn finish(data: &[u8], start: usize, t: &Tables) -> Option<usize> {
    let tail = data.get(start..)?;
    let ends: Vec<usize> = tail.windows(2).enumerate().filter(|(_, w)| *w == [0xFF, 0xD9]).map(|(i, _)| i).collect();
    let last = *ends.last()?;
    if let Some(size) = listed(&data[..start], data.len()) {
        if let Some(&e) = ends.iter().find(|&&e| start + e + 2 <= size && size <= start + e + 2 + 64) {
            return Some(e);
        }
    }
    for &e in &ends {
        let rest = &tail[e + 2..];
        if rest.len() < 256 {
            return Some(e);
        }
        let skip = rest.iter().take_while(|&&b| b == 0).count().min(4096);
        let next = &rest[skip..];
        if next.starts_with(&[0xFF, 0xD8, 0xFF]) && next.len() > 1000 && matches!(next[3], 0xE0..=0xE2 | 0xDB | 0xEE) {
            return Some(e);
        }
        let same = rest.chunks(8192).take(64).filter(|c| c.len() > 2000 && (dense(c) || reads(c, t))).count();
        if same == 0 && e != last {
            return Some(e);
        }
    }
    Some(last)
}

fn listed(head: &[u8], len: usize) -> Option<usize> {
    let mut i = 2;
    while i + 4 < head.len() && head[i] == 0xFF {
        let size = usize::from(head[i + 2]) << 8 | usize::from(head[i + 3]);
        let body = head.get(i + 4..(i + 2 + size).min(head.len()))?;
        if head[i + 1] == 0xE2 && body.starts_with(b"MPF\0") {
            let t = &body[4..];
            let big = t.starts_with(b"MM");
            let n = |o: usize, k: usize| -> Option<usize> {
                let b = t.get(o..o + k)?;
                Some(b.iter().enumerate().map(|(j, &x)| usize::from(x) << (8 * if big { k - 1 - j } else { j })).sum())
            };
            let at = n(4, 4)?;
            for k in 0..n(at, 2)?.min(32) {
                let e = at + 2 + 12 * k;
                if n(e, 2)? == 0xB002 {
                    let size = n(n(e + 8, 4)? + 4, 4)?;
                    return (size > head.len() && size <= len).then_some(size);
                }
            }
        }
        i += 2 + size;
    }
    None
}

pub(super) fn split(data: &[u8], start: usize, restarts: bool, t: &Tables) -> Entropy {
    let tail = data.get(start..).unwrap_or_default();
    let (stop, eoi) = match finish(data, start, t) {
        Some(e) => (e, true),
        None => (tail.len(), false),
    };
    let mut segments = Vec::new();
    let mut buf = Vec::with_capacity(stop);
    let mut rst = None;
    let mut blanks = Vec::new();
    let mut skips: Vec<(i64, i64)> = Vec::new();
    let mut i = 0;
    let mut base = 0;
    while i < stop {
        let b = tail[i];
        if b != 0xFF {
            buf.push(b);
            i += 1;
            continue;
        }
        if i + 1 >= stop {
            buf.push(b);
            break;
        }
        let nx = tail[i + 1];
        let at = buf.len() as i64 * 8;
        if nx == 0 {
            buf.push(0xFF);
            i += 2;
        } else if nx == 0xFF {
            match skips.last_mut() {
                Some(l) if l.0 == at => l.1 += 8,
                _ => skips.push((at, 8)),
            }
            i += 1;
        } else if restarts && (0xD0..=0xD7).contains(&nx) {
            segments.push(Segment::new(
                std::mem::take(&mut buf),
                rst,
                std::mem::take(&mut blanks),
                std::mem::take(&mut skips),
                base,
                t,
            ));
            rst = Some(nx - 0xD0);
            i += 2;
            base = i as i64 * 8;
        } else {
            blanks.push((at, at + 16));
            buf.push(0xFF);
            buf.push(nx);
            i += 2;
        }
    }
    segments.push(Segment::new(buf, rst, blanks, skips, base, t));
    Entropy { segments, eoi }
}

impl Segment {
    fn new(
        bytes: Vec<u8>,
        rst: Option<u8>,
        mut blanks: Vec<(i64, i64)>,
        skips: Vec<(i64, i64)>,
        base: i64,
        t: &Tables,
    ) -> Segment {
        let mut known = [None; 256];
        let mut a = 0;
        while a < bytes.len() {
            let v = bytes[a];
            let mut b = a + 1;
            while b < bytes.len() && bytes[b] == v {
                b += 1;
            }
            if b - a >= 12 && !*known[v as usize].get_or_insert_with(|| calm(t, v)) {
                blanks.push((a as i64 * 8, b as i64 * 8));
            }
            a = b;
        }
        blanks.extend(skips.iter().filter(|s| s.1 >= 32 && s.0 < bytes.len() as i64 * 8).map(|s| (s.0 - 1, s.0 + 1)));
        blanks.sort_unstable();
        Segment { blanks, skips, base, words: windows32(&bytes), bits: bytes.len() as i64 * 8, bytes, rst }
    }

    pub fn empty(&self) -> bool {
        self.blanks.iter().any(|b| b.1 - b.0 >= 256) || self.skips.iter().any(|s| s.1 >= 256 && s.0 < self.bits)
    }

    pub fn raw(&self, bit: i64) -> i64 {
        self.base + bit + self.skips.iter().take_while(|s| s.0 <= bit).map(|s| s.1).sum::<i64>()
    }

    fn ends_at(&self, pos: i64) -> bool {
        let n = self.bits - pos;
        if !(0..=7).contains(&n) {
            return false;
        }
        if n == 0 {
            return true;
        }
        let b = self.bytes[(pos >> 3) as usize] as u32;
        let mask = (1u32 << n) - 1;
        b & mask == mask
    }
}

pub(super) struct Tables<'a> {
    pub sh: &'a Shared,
    pub qz: Vec<[f32; 64]>,
    pub qn: Vec<[f32; 64]>,
    pub energy: Vec<f64>,
}

impl<'a> Tables<'a> {
    pub fn new(sh: &'a Shared) -> Tables<'a> {
        let qn: Vec<[f32; 64]> = crate::jpeg::scan::qtables(sh);
        let qz = qn.iter().map(|q| std::array::from_fn(|k| q[ZIGZAG[k]])).collect();
        let energy = qn
            .iter()
            .map(|q| {
                let norm = q.iter().map(|&x| f64::from(x).powi(2)).sum::<f64>().sqrt();
                (1024. + norm * 0.5 + 16.).powi(2)
            })
            .collect();
        Tables { sh, qz, qn, energy }
    }

    pub fn nslots(&self) -> usize {
        self.sh.geo.nslots
    }
}

#[inline(always)]
fn peek16(w: &[u32], pos: i64) -> usize {
    ((w.word((pos >> 3) as usize) >> (16 - (pos & 7))) & 0xFFFF) as usize
}

#[inline(always)]
fn extra(w: &[u32], pos: i64, t: u32) -> i64 {
    let v = (w.word((pos >> 3) as usize) as u64 >> (32 - (pos & 7) as u32 - t)) & ((1u64 << t) - 1);
    ext(v as i64, t)
}

fn block(w: &[u32], pos: &mut i64, s: usize, t: &Tables, out: Option<&mut [i16; 64]>) -> Option<i64> {
    let ctx = &t.sh.ctx;
    let c = ctx.slot_comp[s];
    let e = ctx.dcl[s][peek16(w, *pos)];
    if !e.some() {
        return None;
    }
    *pos += e.n as i64;
    let mut diff = e.val as i64;
    if e.t != 0 {
        diff = extra(w, *pos, e.t as u32);
        *pos += e.t as i64;
    }
    let lut = &ctx.acl[s];
    let qz = &t.qz[c];
    let mut energy = 0f64;
    let mut out = out;
    let mut k = 1usize;
    while k < 64 {
        let e = lut[peek16(w, *pos)];
        if !e.some() {
            return None;
        }
        *pos += e.n as i64;
        if e.run < 0 {
            break;
        }
        let mut val = e.val as i64;
        if e.t != 0 {
            val = extra(w, *pos, e.t as u32);
            *pos += e.t as i64;
        }
        k += e.run as usize;
        if k > 63 {
            return None;
        }
        if val != 0 {
            energy += (val as f64 * f64::from(qz[k])).powi(2);
            if let Some(o) = out.as_deref_mut() {
                o[k] = val as i16;
            }
        }
        k += 1;
    }
    if energy > t.energy[c] {
        return None;
    }
    Some(diff)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub(super) enum Stop {
    #[default]
    Clean,
    Short,
    Error,
    Full,
}

#[derive(Clone, Default)]
pub(super) struct Path {
    pub bits: Vec<i64>,
    pub dc: Vec<i32>,
    pub ac: Vec<[i16; 64]>,
    pub stop: Stop,
    pub fail: i64,
    pub off: [i32; 4],
    pub edges: Vec<[[f32; 8]; 4]>,
    pub span: Vec<(f32, f32)>,
    pub blanks: Vec<(i64, i64)>,
}

impl Path {
    pub fn blank(&self, m: usize) -> bool {
        let end = self.bits.get(m + 1).copied().unwrap_or(i64::MAX);
        let i = self.blanks.partition_point(|b| b.1 <= self.bits[m]);
        self.blanks[i..].iter().take(4).any(|b| end > b.0 && self.bits[m] < b.1)
    }

    pub fn blanked(&self, from: usize, to: usize) -> bool {
        !self.blanks.is_empty() && (from..to).any(|m| self.blank(m))
    }

    pub fn part(&self, from: usize, to: usize, ns: usize) -> Path {
        let slots = from * ns..to * ns;
        Path {
            bits: self.bits[from..=to].to_vec(),
            dc: self.dc[slots.clone()].to_vec(),
            ac: self.ac[slots.clone()].to_vec(),
            stop: self.stop,
            fail: self.fail,
            off: [0; 4],
            edges: self.edges[slots.clone()].to_vec(),
            span: self.span[slots].to_vec(),
            blanks: self.blanks.clone(),
        }
    }

    pub fn chain(paths: &[Path]) -> Path {
        let mut out = Path {
            bits: vec![0],
            dc: Vec::new(),
            ac: Vec::new(),
            stop: Stop::Clean,
            fail: 0,
            off: [0; 4],
            edges: Vec::new(),
            span: Vec::new(),
            blanks: Vec::new(),
        };
        for p in paths {
            let at = out.bits[out.bits.len() - 1] - p.bits[0];
            out.bits.extend(p.bits[1..].iter().map(|b| b + at));
            out.dc.extend_from_slice(&p.dc);
            out.ac.extend_from_slice(&p.ac);
            out.edges.extend_from_slice(&p.edges);
            out.span.extend_from_slice(&p.span);
        }
        out
    }

    pub fn len(&self) -> usize {
        self.bits.len().saturating_sub(1)
    }
}

pub(super) fn decode(seg: &Segment, t: &Tables, from: i64, slot: usize, limit: usize) -> Path {
    let ns = t.nslots();
    let mut path = Path {
        bits: Vec::new(),
        dc: Vec::new(),
        ac: Vec::new(),
        stop: Stop::Short,
        fail: from,
        off: [0; 4],
        edges: Vec::new(),
        span: Vec::new(),
        blanks: seg.blanks.clone(),
    };
    let w = &seg.words[..];
    let mut pos = from;
    let mut preds = [0i64; 4];
    let mut s = slot;
    while s != 0 {
        let at = pos;
        if block(w, &mut pos, s, t, None).is_none() || pos > seg.bits {
            path.stop = Stop::Error;
            path.fail = at;
            path.bits.push(at);
            return path;
        }
        s = (s + 1) % ns;
    }
    let mut cur = [[0i16; 64]; 10];
    let mut dcs = [0i32; 10];
    loop {
        path.bits.push(pos);
        if seg.ends_at(pos) {
            path.stop = Stop::Clean;
            path.fail = pos;
            return path;
        }
        if path.len() >= limit {
            path.stop = Stop::Full;
            path.fail = pos;
            return path;
        }
        let mut bad = None;
        for s in 0..ns {
            cur[s] = [0; 64];
            let at = pos;
            let Some(diff) = block(w, &mut pos, s, t, Some(&mut cur[s])) else {
                bad = Some((Stop::Error, at));
                break;
            };
            if pos > seg.bits {
                bad = Some((Stop::Short, at));
                break;
            }
            let c = t.sh.ctx.slot_comp[s];
            let dc = preds[c] + diff;
            if dc.abs() > 1 << 20 {
                bad = Some((Stop::Error, at));
                break;
            }
            preds[c] = dc;
            dcs[s] = dc as i32;
        }
        if let Some((stop, at)) = bad {
            path.stop = stop;
            path.fail = at;
            return path;
        }
        for s in 0..ns {
            path.dc.push(dcs[s]);
            path.ac.push(cur[s]);
        }
    }
}

pub(super) fn follow(seg: &Segment, t: &Tables, from: i64, need: usize, budget: &mut usize) -> Option<(i64, usize)> {
    let ns = t.nslots();
    let w = &seg.words[..];
    let need = (need * ns) as u32;
    let mut left: FxMap<i64, u32> = FxMap::default();
    let mut seen = Vec::new();
    for p in from.max(0)..seg.bits {
        for first in 0..ns {
            seen.clear();
            let (mut pos, mut s) = (p, first);
            let more = loop {
                let key = pos * 16 + s as i64;
                if let Some(&l) = left.get(&key) {
                    break l;
                }
                seen.push(key);
                if seen.len() as u32 >= need || s == 0 && seg.ends_at(pos) {
                    return Some((p, first));
                }
                if *budget == 0 {
                    return None;
                }
                *budget -= 1;
                if block(w, &mut pos, s, t, None).is_none() || pos > seg.bits {
                    break 0;
                }
                s = (s + 1) % ns;
            };
            let total = seen.len() as u32 + more;
            if total >= need {
                return Some((p, first));
            }
            for (i, &k) in seen.iter().enumerate() {
                left.insert(k, total - i as u32);
            }
        }
    }
    None
}
