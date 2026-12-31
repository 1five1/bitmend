use super::{decode, zlib_header, Budget, Marks, Resume, State, Stats, Trace, OUTPUT_LIMIT};
use crate::png::inflate::adler32;
use std::cell::RefCell;
const MOD: i64 = 65521;

fn combine(a: i64, b: i64) -> u32 {
    a.rem_euclid(MOD) as u32 | (b.rem_euclid(MOD) as u32) << 16
}

fn literal(got: u32, want: u32) -> Option<(usize, i64)> {
    let delta = ((want & 65535) as i64 - (got & 65535) as i64).rem_euclid(MOD);
    let delta = if delta > MOD / 2 { delta - MOD } else { delta };
    if delta == 0 || delta.abs() > 255 {
        return None;
    }
    let b = (want >> 16) as i64 - (got >> 16) as i64;
    let (mut x, mut y, mut a, mut c) = (delta.abs(), MOD, 1, 0);
    while y != 0 {
        let q = x / y;
        (x, y) = (y, x - q * y);
        (a, c) = (c, a - q * c);
    }
    Some(((b * a * delta.signum()).rem_euclid(MOD) as usize, delta))
}

#[derive(Default, Clone, Copy)]
struct Boundary {
    pos: usize,
    a: i64,
    b: i64,
    invalid: i32,
}

pub(super) struct Tail {
    stats: Stats,
    points: Marks,
    bytes: Vec<u8>,
    distances: Vec<u16>,
    weight: Vec<(u16, u16)>,
    prefix: Vec<u16>,
    heads: Vec<u32>,
    links: Vec<u32>,
    boundaries: RefCell<Vec<Boundary>>,
    target: Option<(usize, i64)>,
}

impl Tail {
    fn new(trace: &mut Trace, bytes: &[u8], mut stats: Stats, expected: u32) -> Option<Self> {
        if trace.points.is_empty() || bytes.len() > 8 << 20 {
            return None;
        }
        let mut distances = vec![0; bytes.len()];
        for c in &trace.copies {
            distances[c.at as usize..][..c.len as usize].fill(c.back)
        }
        let mut heads = vec![u32::MAX; bytes.len()];
        let mut links = vec![u32::MAX; bytes.len()];
        for (i, &dist) in distances.iter().enumerate() {
            if dist != 0 {
                links[i] = std::mem::replace(&mut heads[i - dist as usize], i as u32)
            }
        }
        let mut weight = vec![(0u16, 0u16); bytes.len()];
        for i in (0..bytes.len()).rev() {
            let (a, b) = weight[i];
            let a = (1 + a as usize) % 65521;
            let b = (bytes.len() - i + b as usize) % 65521;
            weight[i] = (a as u16, b as u16);
            if distances[i] != 0 {
                let w = &mut weight[i - distances[i] as usize];
                *w = (
                    ((w.0 as usize + a) % 65521) as u16,
                    ((w.1 as usize + b) % 65521) as u16,
                )
            }
        }
        let mut prefix = Vec::with_capacity(bytes.len() + 1);
        let mut a = 1;
        prefix.push(1);
        for &x in bytes {
            a = (a + x as usize) % 65521;
            prefix.push(a as u16)
        }
        stats.crc = adler32(bytes);
        Some(Self {
            stats,
            points: std::mem::take(&mut trace.points),
            bytes: bytes.to_vec(),
            distances,
            weight,
            prefix,
            heads,
            links,
            boundaries: RefCell::new(vec![Boundary::default(); 257]),
            target: literal(stats.crc, expected),
        })
    }

    fn direct(&self, i: usize, delta: i64) -> bool {
        self.target == Some(((self.bytes.len() - i) % 65521, delta))
    }

    fn contribution(
        &self,
        state: &mut Boundary,
        child: usize,
        parent: usize,
        shift: i64,
        sign: i64,
    ) {
        let shifted = parent as i64 + shift;
        if shifted < 0 {
            state.invalid += sign as i32;
            return;
        }
        let diff = self.bytes.get(shifted as usize).copied().unwrap_or(0) as i64
            - self.bytes[parent] as i64;
        let (x, y) = self.weight[child];
        state.a += sign * diff * x as i64;
        state.b += sign * diff * y as i64;
    }

    fn crossing(
        &self,
        old: usize,
        first: usize,
        out: &[u8],
        budget: &mut Budget,
    ) -> Option<(i64, i64)> {
        let shift = out.len() as i64 - old as i64;
        let mut cache = self.boundaries.borrow_mut();
        let mut spare = Boundary::default();
        let state = if shift.abs() <= 128 {
            &mut cache[(shift + 128) as usize]
        } else {
            &mut spare
        };
        if state.pos.abs_diff(old) > 32768 {
            *state = Boundary {
                pos: old,
                ..Default::default()
            };
            let end = (old + 32768).min(self.bytes.len());
            budget.spend(end - old)?;
            for i in old..end {
                let parent = i - self.distances[i] as usize;
                if parent < old {
                    self.contribution(state, i, parent, shift, 1)
                }
            }
        } else {
            let sign = if old > state.pos { 1 } else { -1 };
            budget.spend(old.abs_diff(state.pos))?;
            for i in state.pos.min(old)..state.pos.max(old) {
                let mut child = self.heads[i];
                while child != u32::MAX {
                    budget.spend(1)?;
                    self.contribution(state, child as usize, i, shift, sign);
                    child = self.links[child as usize];
                }
                if self.distances[i] != 0 {
                    self.contribution(state, i, i - self.distances[i] as usize, shift, -sign);
                }
            }
            state.pos = old;
        }
        if state.invalid != 0 {
            return None;
        }
        let (mut a, mut b) = (state.a, state.b);
        for j in first..out.len() {
            let parent = j as i64 - shift;
            if parent < 0 {
                continue;
            }
            let diff = out[j] as i64 - self.bytes.get(j).copied().unwrap_or(0) as i64;
            if diff == 0 {
                continue;
            }
            let mut child = self.heads[parent as usize];
            while child != u32::MAX && child as usize >= old {
                budget.spend(1)?;
                let (x, y) = self.weight[child as usize];
                a += diff * x as i64;
                b += diff * y as i64;
                child = self.links[child as usize];
            }
        }
        Some((a, b))
    }

    fn changed(&self, first: usize, old: usize, out: &[u8], budget: &mut Budget) -> Option<Stats> {
        let n = self.bytes.len();
        let new = out.len();
        let mut a = (self.stats.crc & 65535) as i64;
        let mut b = (self.stats.crc >> 16) as i64;
        if old == new {
            for i in first..old {
                let d = self.distances[i] as usize;
                let before = if d == 0 { self.bytes[i] } else { out[i - d] };
                let diff = out[i] as i64 - before as i64;
                let (x, y) = self.weight[i];
                if old == first + 1
                    && (x, y) == (1, ((n - i) % 65521) as u16)
                    && !self.direct(i, diff)
                {
                    return None;
                }
                a += diff * x as i64;
                b += diff * y as i64;
            }
        } else {
            let shift = new as i64 - old as i64;
            b += shift * self.prefix[first] as i64;
            for i in first..old {
                a -= self.bytes[i] as i64;
                b -= self.bytes[i] as i64 * (n - i) as i64;
            }
            for i in first..new {
                a += out[i] as i64;
                b += out[i] as i64 * (n - old + new - i) as i64;
            }
            let (da, db) = self.crossing(old, first, out, budget)?;
            a += da;
            b += db;
        }
        Some(Stats {
            used: self.stats.used,
            size: n - old + new,
            crc: combine(a, b),
        })
    }

    pub(super) fn rejoin(
        &self,
        pos: usize,
        out: &[u8],
        first: usize,
        budget: &mut Budget,
    ) -> Option<Option<Stats>> {
        let old = self.points.get(pos)?;
        Some(self.changed(first, old, out, budget))
    }
}

pub(crate) fn adler_edit(src: &[u8], budget: &mut Budget) -> Result<(usize, u8), &'static str> {
    adler_edits(src, budget, &mut Vec::new())
}

pub(crate) fn adler_edits(src: &[u8], budget: &mut Budget, ties: &mut Vec<(usize, u8)>) -> Result<(usize, u8), &'static str> {
    if !zlib_header(src) {
        return Err("unsupported zlib header");
    }
    if src.len() > 1 << 20 {
        return Err("stream exceeds 1 MiB repair limit");
    }
    if super::super::erased(src) {
        return Err("long erasure");
    }
    let end = src.len() - 4;
    let expected = u32::from_be_bytes(src[end..].try_into().map_err(|_| "missing Adler-32")?);
    let mut raw = src[2..end].to_vec();
    let mut out = Vec::new();
    let mut trace = Trace {
        points: Marks::new(raw.len()),
        ..Trace::default()
    };
    let got = decode(
        &raw,
        &mut out,
        &State::default(),
        OUTPUT_LIMIT,
        Some(&mut trace),
        None,
        budget,
    );
    if budget.limited || out.len() >= OUTPUT_LIMIT - 65535 {
        return Err("inflater work or output limit");
    }
    let mut answers: Vec<(usize, u8)> = Vec::new();
    if got.is_some_and(|g| g.used == raw.len()) {
        let delta = adler32(&out) ^ expected;
        if delta.count_ones() == 1 {
            let bit = delta.trailing_zeros() as usize;
            answers.push((end + 3 - bit / 8, 1u8 << (bit % 8)));
        }
    }
    let tail = got.and_then(|stats| Tail::new(&mut trace, &out, stats, expected));
    if let Some(t) = &tail {
        if t.stats.used == raw.len() {
            for &(start, off, n) in &trace.stored {
                if let Some((distance, diff)) = t.target {
                    let first = (out.len() - start + 65521 - distance) % 65521;
                    for j in (first..n).step_by(65521) {
                        let i = start + j;
                        if t.weight[i] != (1, distance as u16) {
                            continue;
                        }
                        let old = t.bytes[i];
                        let Ok(new) = u8::try_from(old as i64 + diff) else {
                            continue;
                        };
                        let mask = old ^ new;
                        if mask.is_power_of_two() {
                            answers.push((off + j + 2, mask));
                        }
                    }
                }
                if !trace.coded {
                    continue;
                }
                for i in start..start + n {
                    let (a, b) = t.weight[i];
                    if (a, b) == (1, ((out.len() - i) % 65521) as u16) {
                        continue;
                    }
                    let old = t.bytes[i];
                    for bit in 0..8 {
                        let mask = 1 << bit;
                        let diff = (old ^ mask) as i64 - old as i64;
                        if combine(
                            (t.stats.crc & 65535) as i64 + diff * a as i64,
                            (t.stats.crc >> 16) as i64 + diff * b as i64,
                        ) == expected
                        {
                            answers.push((off + i - start + 2, mask));
                        }
                    }
                }
            }
        }
    }
    let mut bit = (trace.failure + 64).min(raw.len() * 8);
    while bit > 0 {
        bit -= 1;
        if tail.is_some() {
            while trace
                .stored
                .last()
                .is_some_and(|&(_, off, _)| off > bit / 8)
            {
                trace.stored.pop();
            }
            if let Some(&(_, off, _)) = trace
                .stored
                .last()
                .filter(|&&(_, off, n)| bit / 8 < off + n)
            {
                bit = off * 8;
                continue;
            }
        }
        while trace.saved.back().is_some_and(|s| s.bit > bit) {
            trace.saved.pop_back();
        }
        let Some(start) = trace.saved.back() else {
            return Err("inflater checkpoint limit");
        };
        let mask = 1 << (bit % 8);
        raw[bit / 8] ^= mask;
        let trial = decode(
            &raw,
            &mut out,
            start,
            OUTPUT_LIMIT,
            None,
            Some((Resume::Adler(tail.as_ref()), bit)),
            budget,
        );
        raw[bit / 8] ^= mask;
        if budget.limited || out.len() >= OUTPUT_LIMIT - 65535 {
            return Err("inflater work or output limit");
        }
        if trial.is_some_and(|g| g.used == raw.len() && g.crc == expected) {
            answers.push((bit / 8 + 2, mask));
        }
    }
    answers.sort_unstable();
    answers.dedup();
    if answers.len() > 1 {
        ties.clone_from(&answers);
    }
    match answers[..] {
        [] => Err("no one-bit correction matches"),
        [one] => Ok(one),
        _ if answers.len() > 24 => Err("multiple one-bit corrections match"),
        _ => settle(src, &answers).ok_or("multiple one-bit corrections match"),
    }
}

fn settle(src: &[u8], answers: &[(usize, u8)]) -> Option<(usize, u8)> {
    let plain: Vec<Vec<u8>> = answers
        .iter()
        .map(|&(at, mask)| {
            let mut d = src.to_vec();
            d[at] ^= mask;
            super::zlib(&d, &mut Budget::world())
        })
        .collect::<Option<_>>()?;
    let mut score: Vec<(f64, usize)> = if plain.iter().any(|d| scrambled(d)) {
        plain.iter().enumerate().map(|(k, d)| (if scrambled(d) { 100. } else { 0. }, k)).collect()
    } else if font(&plain[0]).is_some() {
        plain.iter().enumerate().map(|(k, d)| (40. * font(d).unwrap_or(0) as f64, k)).collect()
    } else {
        likely(&plain).into_iter().enumerate().map(|(k, s)| (s, k)).collect()
    };
    score.sort_by(|a, b| b.0.total_cmp(&a.0));
    (score[0].0 > score[1].0 + 12.).then(|| answers[score[0].1])
}

fn scrambled(d: &[u8]) -> bool {
    let Some(at) = d.windows(6).position(|w| w == b"eexec\n" || w == b"eexec\r").filter(|_| d.starts_with(b"%!")) else { return false };
    let mut key = 55665u16;
    let plain: Vec<u8> = d[at + 6..]
        .iter()
        .skip(usize::from(d[at + 5..].starts_with(b"\r\n")))
        .map(|&c| {
            let v = c ^ (key >> 8) as u8;
            key = (c as u16).wrapping_add(key).wrapping_mul(52845).wrapping_add(22719);
            v
        })
        .collect();
    plain.windows(9).any(|w| w == b"closefile")
}

fn font(d: &[u8]) -> Option<usize> {
    let long = |at: usize| d.get(at..at + 4).map(|s| u32::from_be_bytes([s[0], s[1], s[2], s[3]]));
    if !matches!(long(0)?, 0x10000 | 0x4f54544f | 0x74727565) {
        return None;
    }
    let count = u16::from_be_bytes([*d.get(4)?, *d.get(5)?]) as usize;
    let right = |k: usize| {
        let at = 12 + 16 * k;
        let (sum, from, size) = (long(at + 4)?, long(at + 8)? as usize, long(at + 12)? as usize);
        let body = d.get(from..from.checked_add(size)?)?;
        let mut all = body.chunks(4).fold(0u32, |s, c| s.wrapping_add((0..4).fold(0, |v, i| v << 8 | c.get(i).copied().unwrap_or(0) as u32)));
        if d.get(at..at + 4)? == b"head" {
            all = all.wrapping_sub(long(from + 8)?);
        }
        (all == sum).then_some(())
    };
    Some((0..count).filter(|&k| right(k).is_some()).count())
}

fn likely(plain: &[Vec<u8>]) -> Vec<f64> {
    let first = &plain[0];
    let head = plain.iter().map(|p| p.iter().zip(first).take_while(|(a, b)| a == b).count()).min().unwrap_or(0);
    let tail = plain.iter().map(|p| p.iter().rev().zip(first.iter().rev()).take_while(|(a, b)| a == b).count()).min().unwrap_or(0);
    let tail = plain.iter().map(|p| tail.min(p.len() - head.min(p.len()))).min().unwrap_or(0);
    let mut pairs = vec![0u32; 65536];
    let mut ones = [0u32; 256];
    for part in [&first[..head], &first[first.len() - tail..]] {
        for w in part.windows(2) {
            pairs[(w[0] as usize) << 8 | w[1] as usize] += 1;
            ones[w[0] as usize] += 1;
        }
    }
    let odds = |a: u8, b: u8| ((pairs[(a as usize) << 8 | b as usize] as f64 + 0.05) / (ones[a as usize] as f64 + 12.8)).ln();
    plain.iter().map(|p| p[head.saturating_sub(1)..(p.len() - tail + 1).min(p.len())].windows(2).map(|w| odds(w[0], w[1]) + 5.5).sum()).collect()
}
