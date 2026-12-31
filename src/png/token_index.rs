use super::inflate::{dynamic_tables, Bits, Huff, DBASE, DEXT, LBASE, LEXT};

const INVALID: u32 = u32::MAX;

fn position(br: &Bits<'_>) -> usize {
    br.pos * 8 - br.cnt as usize
}

fn reader(bytes: &[u8], p: usize) -> Bits<'_> {
    let mut b = Bits::new(bytes, p / 8);
    b.bits((p & 7) as u32);
    b
}

pub(super) struct Tables {
    pub(super) codes: (Huff, Huff),
    pub(super) window: usize,
}

impl Tables {
    #[inline]
    pub(super) fn token(&self, br: &mut Bits<'_>) -> Option<(u32, u32, u8)> {
        let sym = self.codes.0.decode(br).ok()? as usize;
        let (length, distance) = match sym {
            0..=255 => (1, 0),
            256 => (0, 0),
            257..=285 => {
                let i = sym - 257;
                let len = u32::from(LBASE[i]) + br.bits(u32::from(LEXT[i]));
                let j = self.codes.1.decode(br).ok()? as usize;
                let dist = u32::from(*DBASE.get(j)?) + br.bits(u32::from(DEXT[j]));
                if dist as usize > self.window {
                    return None;
                }
                (len, dist)
            }
            _ => return None,
        };
        (!br.overrun()).then_some((length, distance, sym as u8))
    }
}

struct Effects {
    row: Vec<Effect>,
    decoded: Vec<u8>,
    remaining: Vec<(i64, i64)>,
}

const MODULUS: i64 = 65521;
const MAX_LOCAL: usize = 16;

#[derive(Clone, Copy)]
pub(super) enum Window {
    Skip,
    Full,
    Join(usize),
}

struct Effect {
    bit: u32,
    source: u32,
    literal: u8,
    a: u32,
    b: u32,
}

impl Effect {
    #[inline]
    fn subtract(&self, totals: &mut (i64, i64), delta: i64) {
        totals.0 -= i64::from(self.a) * delta;
        totals.1 -= i64::from(self.b) * delta;
    }
}

impl Effects {
    fn feasible(&self, start: usize, end: usize, filters: &[bool]) -> bool {
        let mut weights = [(0i64, 0i64, 0i64); MAX_LOCAL];
        let weights = &mut weights[..end - start];
        for i in start..end {
            let e = &self.row[i];
            let (a, b) = (i64::from(e.a), i64::from(e.b));
            weights[i - start].0 += a;
            weights[i - start].1 += b;
            if e.source != INVALID && e.source as usize >= start {
                let w = &mut weights[e.source as usize - start];
                w.0 -= a;
                w.1 -= b;
            }
        }
        let (mut total, mut weighted) = self.remaining[self.row.len()];
        let origin = (self.row.len() - start) as i64;
        weighted -= origin * total;
        let mut capacity = 0;
        for (k, (a, b, cap)) in weights.iter_mut().enumerate() {
            *a = a.rem_euclid(MODULUS);
            *b = (*b - origin * *a + MODULUS / 2).rem_euclid(MODULUS) - MODULUS / 2;
            if *a == 0 {
                return true;
            }
            *cap = if filters[start + k] { 4 } else { 255 };
            let old = i64::from(self.decoded[start + k]);
            capacity += *cap * *a;
            total += old * *a;
            weighted += old * *b;
        }
        let target = total.rem_euclid(MODULUS);
        if target > capacity {
            return false;
        }
        if target + MODULUS <= capacity {
            return true;
        }
        weights.sort_unstable_by(|x, y| (x.1 * y.0).cmp(&(y.1 * x.0)));
        let (mut low, mut high) = (0, 0);
        let (mut left, mut right) = (target, target);
        for (&(a, b, cap), &(c, d, limit)) in weights.iter().zip(weights.iter().rev()) {
            let n = left.min(a * cap);
            low += (b * n).div_euclid(a);
            left -= n;
            let m = right.min(c * limit);
            high -= (-d * m).div_euclid(c);
            right -= m;
        }
        low + (weighted - low).rem_euclid(MODULUS) <= high
    }

    fn new(z: &[u8], tables: &Tables, need: &[u32], raw: u32, decoded: Vec<u8>) -> Option<Self> {
        let p = need.iter().position(|&n| n != INVALID)?;
        let mut out = need[p];
        let end = z.len() - 4;
        let mut br = reader(&z[..end], p);
        let mut row: Vec<_> = (0..raw)
            .map(|i| Effect {
                bit: INVALID,
                source: INVALID,
                literal: 0,
                a: 1,
                b: raw - i,
            })
            .collect();
        while out < raw {
            let bit = position(&br);
            let (n, d, v) = tables.token(&mut br)?;
            if n == 0 || out + n > raw || d > out {
                return None;
            }
            row[out as usize].bit = bit as u32;
            for i in out..out + n {
                let e = &mut row[i as usize];
                if d == 0 {
                    e.literal = v;
                } else {
                    e.source = i - d;
                }
            }
            out += n;
        }

        let want = super::be32(z, end);
        let mut totals = (
            i64::from(want & 65535) - 1,
            i64::from(want >> 16) - i64::from(raw),
        );
        for i in (0..row.len()).rev() {
            let e = &row[i];
            if e.source == INVALID {
                e.subtract(&mut totals, i64::from(e.literal));
            } else {
                let (a, b, source) = (e.a, e.b, e.source);
                let src = &mut row[source as usize];
                src.a = (src.a + a) % 65521;
                src.b = (src.b + b) % 65521;
            }
        }
        let mut remaining = Vec::with_capacity(decoded.len() + 1);
        remaining.push(totals);
        for (i, &v) in decoded.iter().enumerate() {
            let e = &row[i];
            let old = if e.source == INVALID {
                e.literal
            } else {
                decoded[e.source as usize]
            };
            e.subtract(&mut totals, i64::from(v) - i64::from(old));
            remaining.push(totals);
        }
        Some(Self {
            row,
            decoded,
            remaining,
        })
    }

    fn possible(&self, tables: &Tables, mut br: Bits<'_>, start: usize, stop: usize) -> bool {
        let mut local = [0u8; 96];
        let mut out = start;
        let mut totals = self.remaining[start];
        while out < self.row.len() {
            let p = position(&br);
            if p >= stop * 8 && self.row[out].bit as usize == p {
                break;
            }
            let Some((n, d, v)) = tables.token(&mut br) else {
                return false;
            };
            if n == 0 || d as usize > out || out + n as usize > self.row.len() {
                return false;
            }
            if out + n as usize - start > local.len() {
                return true;
            }
            for _ in 0..n {
                let sample = |i: usize| {
                    if i < start {
                        self.decoded[i]
                    } else {
                        local[i - start]
                    }
                };
                let value = if d == 0 { v } else { sample(out - d as usize) };
                let e = &self.row[out];
                let old = if e.source == INVALID {
                    e.literal
                } else {
                    sample(e.source as usize)
                };
                e.subtract(&mut totals, i64::from(value) - i64::from(old));
                local[out - start] = value;
                out += 1;
            }
        }
        totals.0 % MODULUS == 0 && totals.1 % MODULUS == 0
    }
}

pub(super) struct Index {
    tables: Option<Tables>,
    start: usize,
    prefix: Vec<Option<(usize, u32)>>,
    need: Vec<u32>,
    raw: u32,
    filters: Vec<bool>,
    effects: Option<Effects>,
}

impl Index {
    pub(super) fn new(z: &[u8], image: super::Ihdr) -> Option<Self> {
        let raw = image.raw_size() as usize;
        let mut filters = vec![false; raw];
        let mut at = 0;
        for (width, height) in image.passes() {
            let row = 1 + (width * image.bits_pp()).div_ceil(8) as usize;
            for _ in 0..height {
                filters[at] = true;
                at += row;
            }
        }
        let end = z.len().checked_sub(4)?;
        let body = z.get(..end)?;
        if body.len() < 3
            || body[0] >> 4 > 7
            || body[0] & 15 != 8
            || body[1] & 32 != 0
            || u16::from_be_bytes([body[0], body[1]]) % 31 != 0
        {
            return None;
        }
        let mut br = Bits::new(body, 2);
        if br.bits(3) != 5 {
            return None;
        }
        let codes = dynamic_tables(&mut br);
        let start = position(&br);
        let raw = u32::try_from(raw).ok()?;
        let mut index = Self {
            tables: None,
            start,
            prefix: vec![],
            need: vec![],
            raw,
            filters,
            effects: None,
        };
        let Ok(codes) = codes else { return Some(index) };
        if br.overrun() {
            return Some(index);
        }
        let tables = Tables {
            codes,
            window: 1usize << ((body[0] >> 4) + 8),
        };
        let mut need = vec![INVALID; end * 8 + 1];
        for p in (start..end * 8).rev() {
            let mut cursor = reader(body, p);
            let Some((n, dist, literal)) = tables.token(&mut cursor) else {
                continue;
            };
            let next = position(&cursor);
            if n == 0 {
                if next.div_ceil(8) == end {
                    need[p] = raw;
                }
            } else if need[next] != INVALID && need[next] >= n + dist {
                let at = need[next] - n;
                if dist != 0 || literal <= 4 || !index.filters[at as usize] {
                    need[p] = at;
                }
            }
        }
        let mut prefix = vec![None; end];
        let mut decoded = Vec::with_capacity(raw as usize);
        let mut out = 0;
        'tokens: loop {
            let p = position(&br);
            if p >= end * 8 {
                break;
            }
            let symbol = tables.token(&mut br);
            let next = position(&br);
            let left = p.div_ceil(8);
            let right = next.div_ceil(8).min(end);
            if left < right {
                prefix[left..right].fill(Some((p, out)));
            }
            let Some((n, d, literal)) = symbol else { break };
            if n == 0 || d > out || n > raw - out {
                break;
            }
            for _ in 0..n {
                let i = decoded.len();
                let v = if d == 0 {
                    literal
                } else {
                    decoded[i - d as usize]
                };
                if index.filters[i] && v > 4 {
                    break 'tokens;
                }
                decoded.push(v);
            }
            out += n;
        }
        index.effects = Effects::new(z, &tables, &need, raw, decoded);
        index.tables = Some(tables);
        index.need = need;
        index.prefix = prefix;
        Some(index)
    }

    pub(super) fn table_work(&self, first: usize, placements: usize, trials: usize) -> usize {
        let headers = self.start.div_ceil(8).saturating_sub(first).min(placements);
        headers * trials * (3 * 1024 * std::mem::size_of::<u16>())
    }

    pub(super) fn placement(&self, at: usize, stop: usize) -> bool {
        if at * 8 < self.start {
            return true;
        }
        let Some(&Some((_, out))) = self.prefix.get(at) else {
            return false;
        };
        let bit = stop * 8;
        bit + 48 >= self.need.len()
            || self.need[bit..bit + 48]
                .iter()
                .any(|&v| v != INVALID && v > out)
    }

    pub(super) fn local_plan(
        &self,
        first: usize,
        positions: usize,
        width: usize,
        limit: usize,
    ) -> Option<Vec<Window>> {
        let effects = self.effects.as_ref()?;
        let raw = self.raw as usize;
        if self.need.get(self.start) != Some(&0) || effects.decoded.len() != raw {
            return None;
        }
        let mut plan = Vec::with_capacity(positions);
        'extent: for extent in [MAX_LOCAL, 12, 9, 7, 6, 5] {
            plan.clear();
            let mut count = 0;
            for at in first..first + positions {
                let stop = at + width;
                let window = if at * 8 < self.start || stop + 6 >= self.prefix.len() {
                    Window::Full
                } else {
                    let (_, start) = self.prefix[at]?;
                    let start = start as usize;
                    if start + extent >= raw {
                        Window::Full
                    } else {
                        let mut end = start + extent;
                        while end > start && effects.row[end].bit == INVALID {
                            end -= 1;
                        }
                        if end > start
                            && effects.row[end].bit as usize >= stop * 8
                            && effects.feasible(start, end, &self.filters)
                        {
                            Window::Join(end)
                        } else {
                            Window::Skip
                        }
                    }
                };
                if !matches!(window, Window::Skip) {
                    count += 1;
                    if count > limit {
                        continue 'extent;
                    }
                }
                plan.push(window);
            }
            return Some(plan);
        }
        None
    }

    pub(super) fn channel_windows(
        &self,
        z: &[u8],
        image: &super::Ihdr,
        first: usize,
        positions: usize,
        width: usize,
    ) -> Option<Vec<usize>> {
        let decoded = &self.effects.as_ref()?.decoded;
        if self.need.get(self.start) != Some(&0)
            || decoded.len() != self.raw as usize
            || super::inflate::adler32(decoded) == super::be32(z, z.len() - 4)
        {
            return None;
        }
        let suspect = super::scattered::disagreements(image, decoded)?;
        let near = neighborhoods(z, &suspect)?;
        let mut offsets = Vec::new();
        for i in 0..positions {
            let at = first + i;
            if near.get(8 * at..8 * (at + width))?.iter().any(|&b| b) {
                if offsets.len() == 256 {
                    return None;
                }
                offsets.push(i);
            }
        }
        (!offsets.is_empty()).then_some(offsets)
    }

    pub(super) fn possible(&self, z: &[u8], at: usize, stop: usize, window: Window) -> bool {
        let boundary = match window {
            Window::Skip => return false,
            Window::Full => stop * 8,
            Window::Join(k) => {
                let Some(effects) = &self.effects else {
                    return false;
                };
                effects.row[k].bit as usize
            }
        };
        if at * 8 < self.start {
            if z[2] & 7 != 5 {
                return true;
            }
            let mut b = reader(&z[..z.len() - 4], 19);
            let Ok((lit, _)) = dynamic_tables(&mut b) else {
                return false;
            };
            return lit.decode(&mut b).is_ok_and(|v| v <= 4) && !b.overrun();
        }
        let Some(tables) = &self.tables else {
            return false;
        };
        let Some((p, mut out)) = self.prefix[at] else {
            return false;
        };
        let end = z.len() - 4;
        let start = out as usize;
        let mut br = reader(&z[..end], p);
        while position(&br) < boundary {
            let Some((n, d, literal)) = tables.token(&mut br) else {
                return false;
            };
            if n == 0 {
                return matches!(window, Window::Full)
                    && out == self.raw
                    && position(&br).div_ceil(8) == end;
            }
            if d > out
                || n > self.raw - out
                || (d == 0 && literal > 4 && self.filters[out as usize])
            {
                return false;
            }
            out += n;
            if let Window::Join(k) = window {
                if out as usize >= k {
                    break;
                }
            }
        }
        if let Window::Join(k) = window {
            if position(&br) != boundary || out as usize != k {
                return false;
            }
        }
        self.need[position(&br)] == out
            && match &self.effects {
                None => true,
                Some(e) => e.possible(tables, reader(&z[..end], p), start, stop),
            }
    }
}

pub(super) fn neighborhoods(z: &[u8], samples: &[bool]) -> Option<Vec<bool>> {
    let end = z.len().checked_sub(4)?;
    let body = z.get(..end)?;
    if body.len() < 3 || body[0] >> 4 > 7 || body[2] & 7 != 5 {
        return None;
    }
    let mut br = Bits::new(body, 2);
    br.bits(3);
    let tables = Tables {
        codes: dynamic_tables(&mut br).ok()?,
        window: 1usize << ((body[0] >> 4) + 8),
    };
    let mut out = 0usize;
    let mut near = vec![false; z.len() * 8];
    while !br.overrun() {
        let start = position(&br);
        let (n, dist, _) = tables.token(&mut br)?;
        if n == 0 {
            return (out == samples.len() && position(&br).div_ceil(8) == end).then_some(near);
        }
        if dist as usize > out {
            return None;
        }
        let next = out + n as usize;
        if samples.get(out..next)?.iter().any(|&v| v) {
            for p in start.saturating_sub(32).max(16)..(position(&br) + 16).min(8 * end) {
                near[p ^ 7] = true;
            }
        }
        out = next;
    }
    None
}
