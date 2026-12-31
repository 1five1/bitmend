use super::bits::{Bits, Writer};
use std::collections::HashMap;

const RATES: [u32; 13] = [96000, 88200, 64000, 48000, 44100, 32000, 24000, 22050, 16000, 12000, 11025, 8000, 7350];

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Asc {
    pub object: u32,
    pub rate: u32,
    pub channels: u32,
    pub raw: Vec<u8>,
}
impl Asc {
    pub fn parse(raw: &[u8]) -> Option<Asc> {
        let mut b = Bits::new(raw);
        let mut object = b.read(5)?;
        if object == 31 {
            object = 32 + b.read(6)?;
        }
        let fi = b.read(4)?;
        let rate = if fi == 15 { b.read(24)? } else { *RATES.get(fi as usize)? };
        let channels = b.read(4)?;
        Some(Asc {
            object,
            rate,
            channels,
            raw: raw.to_vec(),
        })
    }
    pub fn build(rate: u32, channels: u32) -> Asc {
        let mut w = Writer::new();
        w.put(2, 5);
        match RATES.iter().position(|&r| r == rate) {
            Some(i) => w.put(i as u32, 4),
            None => {
                w.put(15, 4);
                w.put(rate, 24);
            }
        }
        w.put(channels, 4);
        w.put(0, 3);
        Asc {
            object: 2,
            rate,
            channels,
            raw: w.finish(),
        }
    }
    pub fn plain(&self) -> bool {
        self.object == 2 && (1..=2).contains(&self.channels)
    }
}

pub(super) fn nearest_rate(r: f64) -> u32 {
    let mut best = 48000;
    for &c in RATES.iter() {
        if (c as f64 - r).abs() < (best as f64 - r).abs() {
            best = c;
        }
    }
    best
}

fn bands(rate: u32) -> (u32, u32) {
    match rate {
        88200..=96000 => (41, 12),
        64000 => (47, 12),
        44100 | 48000 => (49, 14),
        32000 => (51, 14),
        22050 | 24000 => (47, 15),
        11025..=16000 => (43, 15),
        7350 | 8000 => (40, 15),
        _ => (51, 15),
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Shape {
    pub channels: u32,
    pub rate: u32,
    pub tag: u32,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Head {
    pub elem: u32,
    pub max_sfb: u32,
    pub window: u32,
    pub shape: u32,
    pub gain: u32,
}

fn ics_info(b: &mut Bits, rate: u32) -> Option<(u32, u32, u32, u32)> {
    if b.bit()? != 0 {
        return None;
    }
    let window = b.read(2)?;
    let shape = b.bit()?;
    let (long, short) = bands(rate);
    if window == 2 {
        let max_sfb = b.read(4)?;
        let grouping = b.read(7)?;
        if max_sfb > short {
            return None;
        }
        Some((window, max_sfb, 1 + (7 - grouping.count_ones()), shape))
    } else {
        let max_sfb = b.read(6)?;
        if max_sfb > long || b.bit()? != 0 {
            return None;
        }
        Some((window, max_sfb, 1, shape))
    }
}

fn sections(b: &mut Bits, window: u32, max_sfb: u32, groups: u32) -> Option<()> {
    let bits = if window == 2 { 3 } else { 5 };
    let esc = (1 << bits) - 1;
    for _ in 0..groups {
        let mut k = 0;
        while k < max_sfb {
            let cb = b.read(4)?;
            if cb == 12 || cb >= 14 {
                return None;
            }
            let mut len = 0;
            loop {
                let inc = b.read(bits)?;
                len += inc;
                if inc != esc {
                    break;
                }
                if len > 64 {
                    return None;
                }
            }
            if len == 0 {
                return None;
            }
            k += len;
            if k > max_sfb {
                return None;
            }
        }
    }
    Some(())
}

pub(super) fn head(d: &[u8], shape: &Shape) -> Option<Head> {
    let mut b = Bits::new(d.get(..d.len().min(600))?);
    let mut elem = b.read(3)?;
    for _ in 0..4 {
        match elem {
            6 => {
                let mut n = b.read(4)?;
                if n == 15 {
                    n += b.read(8)?;
                    n -= 1;
                }
                b.skip(8 * n as usize)?;
            }
            _ => break,
        }
        elem = b.read(3)?;
    }
    let tag = b.read(4)?;
    if tag != shape.tag {
        return None;
    }
    match (elem, shape.channels) {
        (0, 0 | 1) | (1, 0 | 2) => {}
        _ => return None,
    }
    if elem == 1 && b.flag()? {
        let (window, max_sfb, groups, shape) = ics_info(&mut b, shape.rate)?;
        let ms = b.read(2)?;
        if ms == 3 {
            return None;
        }
        if ms == 1 {
            b.skip((max_sfb * groups) as usize)?;
        }
        let gain = b.read(8)?;
        sections(&mut b, window, max_sfb, groups)?;
        return Some(Head { elem, max_sfb, window, shape, gain });
    }
    let gain = b.read(8)?;
    let (window, max_sfb, groups, shape) = ics_info(&mut b, shape.rate)?;
    sections(&mut b, window, max_sfb, groups)?;
    Some(Head { elem, max_sfb, window, shape, gain })
}

pub(super) fn ends(d: &[u8]) -> bool {
    let Some(&last) = d.last() else { return false };
    if last == 0 || d.len() < 2 {
        return false;
    }
    let tz = last.trailing_zeros() as usize;
    let end = d.len() * 8 - tz;
    let mut b = Bits::at(d, end - 3);
    b.read(3) == Some(7)
}

pub(super) fn frame_ok(d: &[u8], shape: &Shape) -> bool {
    d.len() >= 4 && ends(d) && head(d, shape).is_some()
}

pub(super) fn silent(channels: u32, tag: u32) -> Vec<u8> {
    let mut w = Writer::new();
    let info = |w: &mut Writer| {
        w.put(0, 1);
        w.put(0, 2);
        w.put(0, 1);
        w.put(0, 6);
        w.put(0, 1);
    };
    let tail = |w: &mut Writer| w.put(0, 3);
    if channels == 2 {
        w.put(1, 3);
        w.put(tag, 4);
        w.put(1, 1);
        info(&mut w);
        w.put(0, 2);
        for _ in 0..2 {
            w.put(100, 8);
            tail(&mut w);
        }
    } else {
        w.put(0, 3);
        w.put(tag, 4);
        w.put(100, 8);
        info(&mut w);
        tail(&mut w);
    }
    w.put(7, 3);
    w.finish()
}

pub(super) struct Split {
    pub frames: Vec<(usize, usize)>,
    pub lost: Option<(usize, usize)>,
}

pub(super) struct Want {
    pub target: usize,
    pub slack: usize,
}

#[derive(Clone, Copy, Default, Debug)]
pub(super) struct Hints {
    pub sfb: Option<u32>,
    pub shape: Option<u32>,
    pub avg: f64,
}

pub(super) fn follows(prev: u32, next: u32) -> bool {
    match prev {
        0 | 3 => next == 0 || next == 1,
        1 | 2 => next == 2 || next == 3,
        _ => true,
    }
}

fn score(len: usize, h: &Head, prev: Option<&Head>, hints: &Hints, avg: f64) -> f64 {
    let mut s = 0.3;
    if let Some(sfb) = hints.sfb {
        if h.window != 2 {
            s += if sfb == h.max_sfb { 0.6 } else { -0.3 };
        }
    }
    if hints.shape.is_some_and(|x| x != h.shape) {
        s -= 0.6;
    }
    if let Some(p) = prev {
        if !follows(p.window, h.window) {
            s -= 1.5;
        }
        s -= (p.gain.abs_diff(h.gain).saturating_sub(8)).min(60) as f64 / 15.0;
    }
    if avg > 0.0 {
        s -= 0.5 * ((len as f64 - avg) / avg).abs().min(3.0);
    }
    s
}

pub(super) fn learn(d: &[u8], frames: &[(usize, usize)], shape: &Shape) -> Hints {
    let mut sfb = [0usize; 64];
    let mut sh = [0usize; 2];
    let mut lens: Vec<usize> = Vec::new();
    for &(a, b) in frames {
        if let Some(h) = head(&d[a..b], shape) {
            if h.window != 2 {
                sfb[h.max_sfb as usize & 63] += 1;
            }
            sh[h.shape as usize & 1] += 1;
            lens.push(b - a);
        }
    }
    let n = lens.len();
    if n < 8 {
        return Hints::default();
    }
    lens.sort_unstable();
    let top = (0..64).max_by_key(|&i| sfb[i]).unwrap_or(0);
    Hints {
        sfb: (sfb[top] * 10 >= n * 6).then_some(top as u32),
        shape: (sh[0].max(sh[1]) * 10 >= n * 9).then_some(if sh[1] > sh[0] { 1 } else { 0 }),
        avg: lens[n / 2] as f64,
    }
}

pub(super) fn split(d: &[u8], from: usize, to: usize, shape: &Shape, want: Option<&Want>, hints: &Hints, prev: Option<Head>) -> Split {
    let to = to.min(d.len());
    let none = Split {
        frames: Vec::new(),
        lost: (from < to).then_some((from, to)),
    };
    if from >= to {
        return none;
    }
    let most = 800 * shape.channels.max(2) as usize;
    let mut starts: Vec<(usize, Head)> = Vec::new();
    for i in from..to {
        if let Some(h) = head(&d[i..to], shape) {
            starts.push((i, h));
        }
        if starts.len() > 2_000_000 {
            return none;
        }
    }
    let n = starts.len();
    let pos: Vec<usize> = starts.iter().map(|s| s.0).chain(std::iter::once(to)).collect();
    let edge_list: Vec<Vec<usize>> = (0..n)
        .map(|i| {
            let a = pos[i];
            let lo = pos.partition_point(|&p| p < a + 4);
            let hi = pos.partition_point(|&p| p <= a + most);
            (lo..hi).filter(|&j| ends(&d[a..pos[j]])).collect()
        })
        .collect();
    let avg = if hints.avg > 0.0 {
        hints.avg
    } else if let Some(w) = want.filter(|w| w.target > 0) {
        (to - from) as f64 / w.target as f64
    } else {
        0.0
    };
    if let Some(w) = want.filter(|_| to - from <= 4 << 20 && n > 0 && pos[0] == from) {
        let cap = w.target + w.slack + 1;
        let mut best: Vec<HashMap<usize, (f64, usize, Option<Head>)>> = vec![HashMap::new(); n + 1];
        best[0].insert(0, (0.0, usize::MAX, prev));
        for i in 0..n {
            if best[i].is_empty() {
                continue;
            }
            let here: Vec<(usize, f64, Option<Head>)> = best[i].iter().map(|(&c, &(s, _, p))| (c, s, p)).collect();
            let h = starts[i].1;
            for &j in &edge_list[i] {
                let len = pos[j] - pos[i];
                for &(c, sc, p) in &here {
                    if c + 1 > cap {
                        continue;
                    }
                    let s = sc + score(len, &h, p.as_ref(), hints, avg);
                    let e = best[j].entry(c + 1).or_insert((f64::MIN, usize::MAX, None));
                    if s > e.0 {
                        *e = (s, i, Some(h));
                    }
                }
            }
        }
        let pick = best[n]
            .iter()
            .filter(|(&c, _)| c + w.slack >= w.target && c <= w.target + w.slack)
            .map(|(&c, &(s, _, _))| (c.abs_diff(w.target), -s, c))
            .min_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
        if let Some((_, _, mut c)) = pick {
            let mut frames = Vec::new();
            let mut j = n;
            while j != 0 {
                let Some(&(_, i, _)) = best[j].get(&c) else { break };
                if i == usize::MAX {
                    break;
                }
                frames.push((pos[i], pos[j]));
                j = i;
                c -= 1;
            }
            frames.reverse();
            if frames.first().map(|f| f.0) == Some(from) {
                return Split { frames, lost: None };
            }
        }
    }
    let mut best: Vec<Option<(f64, usize, Option<Head>)>> = vec![None; n + 1];
    if n > 0 && pos[0] == from {
        best[0] = Some((0.0, usize::MAX, prev));
    }
    for i in 0..n {
        let Some((sc, _, p)) = best[i] else { continue };
        let h = starts[i].1;
        for &j in &edge_list[i] {
            let s = sc + score(pos[j] - pos[i], &h, p.as_ref(), hints, avg);
            if best[j].is_none_or(|(b, _, _)| s > b) {
                best[j] = Some((s, i, Some(h)));
            }
        }
    }
    let walk = |best: &Vec<Option<(f64, usize, Option<Head>)>>, mut j: usize| {
        let mut frames = Vec::new();
        while let Some((_, i, _)) = best[j] {
            if i == usize::MAX {
                break;
            }
            frames.push((pos[i], pos[j]));
            j = i;
        }
        frames.reverse();
        frames
    };
    if best[n].is_some() {
        return Split {
            frames: walk(&best, n),
            lost: None,
        };
    }
    let reach = (0..n).rev().find(|&j| best[j].is_some() && j > 0);
    let mut frames = reach.map(|j| walk(&best, j)).unwrap_or_default();
    let front = frames.last().map_or(from, |f| f.1);
    let mut back: Vec<Option<usize>> = vec![None; n + 1];
    back[n] = Some(n);
    for i in (0..n).rev() {
        if pos[i] < front {
            break;
        }
        if let Some(&j) = edge_list[i].iter().find(|&&j| back[j].is_some()) {
            back[i] = Some(j);
        }
    }
    if let Some(first) = (0..n).find(|&i| pos[i] > front && back[i].is_some()) {
        let mut i = first;
        while i < n {
            let Some(j) = back[i] else { break };
            frames.push((pos[i], pos[j]));
            i = j;
        }
        return Split {
            frames,
            lost: Some((front, pos[first])),
        };
    }
    Split {
        frames,
        lost: Some((front, to)),
    }
}

pub(super) fn last_head(d: &[u8], s: &Split, shape: &Shape) -> Option<Head> {
    let f = s.frames.last()?;
    head(&d[f.0..f.1], shape)
}
