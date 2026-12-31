use super::bits::{Bits, Writer};
use super::tables::{Odds, AC, CHANGES, COEFFS, DC, SMALL};

const BANDS: [usize; 17] = [0, 1, 2, 3, 6, 4, 5, 6, 6, 6, 6, 6, 6, 6, 6, 7, 0];
const ORDER: [usize; 16] = [0, 1, 4, 8, 5, 2, 3, 6, 9, 12, 13, 10, 7, 11, 14, 15];
const CATS: [&[u8]; 4] = [&[173, 148, 140], &[176, 155, 140, 135], &[180, 157, 141, 134, 130], &[254, 254, 243, 230, 196, 177, 153, 140, 133, 130, 129]];

#[derive(Clone, Copy, PartialEq, Default)]
pub struct Mode {
    pub split: bool,
    pub luma: u8,
    pub small: [u8; 16],
    pub chroma: u8,
    pub part: u8,
    pub skip: bool,
}

#[derive(Clone, Copy, Default)]
struct Steps {
    luma: [i32; 2],
    second: [i32; 2],
    chroma: [i32; 2],
}

pub struct Frame {
    pub wide: usize,
    pub high: usize,
    pub cols: usize,
    pub rows: usize,
    pub first: usize,
    pub spare: isize,
    pub parts: Vec<(usize, usize)>,
    steps: [Steps; 4],
    odds: Box<Odds>,
    skips: bool,
    pub modes: Vec<Mode>,
}

pub type Near = [u8; 9];

fn le(d: &[u8], p: usize, n: usize) -> Option<usize> {
    Some(d.get(p..p + n)?.iter().rev().fold(0, |v, &b| v << 8 | b as usize))
}

impl Frame {
    pub fn read(d: &[u8], loose: bool) -> Option<Frame> {
        let tag = le(d, 0, 3)?;
        if tag & 1 != 0 || tag & 16 == 0 || tag & 14 > 6 || d.get(3..6)? != [157, 1, 42] {
            return None;
        }
        let (wide, high) = (le(d, 6, 2)? & 16383, le(d, 8, 2)? & 16383);
        let first = 10 + (tag >> 5);
        if wide == 0 || high == 0 || first > d.len() {
            return None;
        }
        let (cols, rows) = (wide.div_ceil(16), high.div_ceil(16));
        let mut b = Bits::new(&d[10..first]);
        b.number(2);
        let (mut map, mut fixed) = (false, false);
        let (mut change, mut trees) = ([0; 4], [255u8; 3]);
        let segmented = b.even();
        if segmented {
            map = b.even();
            if b.even() {
                fixed = b.even();
                change = std::array::from_fn(|_| b.maybe(7));
                for _ in 0..4 {
                    b.maybe(6);
                }
            }
            if map {
                trees = std::array::from_fn(|_| if b.even() { b.number(8) as u8 } else { 255 });
            }
        }
        b.number(10);
        if b.even() && b.even() {
            for _ in 0..8 {
                b.maybe(6);
            }
        }
        let count = 1usize << b.number(2);
        let base = b.number(7);
        let shift: [i32; 5] = std::array::from_fn(|_| b.maybe(4));
        let steps = std::array::from_fn(|k| {
            let q = if !segmented { base } else if fixed { change[k] } else { base + change[k] };
            let at = |t: &[i32; 128], d: i32, most: i32| t[(q.clamp(0, 127) + d).clamp(0, most) as usize];
            Steps { luma: [at(&DC, shift[0], 127), at(&AC, 0, 127)], second: [at(&DC, shift[1], 127) * 2, (at(&AC, shift[2], 127) * 155 / 100).max(8)], chroma: [at(&DC, shift[3], 117), at(&AC, shift[4], 127)] }
        });
        b.even();
        let mut odds = Box::new(COEFFS);
        for (t, u) in odds.iter_mut().flatten().flatten().flatten().zip(CHANGES.iter().flatten().flatten().flatten()) {
            if b.get(*u) {
                *t = b.number(8) as u8;
            }
        }
        let skips = b.even();
        let rare = if skips { b.number(8) as u8 } else { 0 };
        let mut modes = Vec::with_capacity(cols * rows);
        let mut above = vec![0u8; cols * 4];
        for _ in 0..rows {
            let mut left = [0u8; 4];
            for x in 0..cols {
                let mut m = Mode::default();
                if map {
                    m.part = if b.get(trees[0]) { 2 + b.get(trees[2]) as u8 } else { b.get(trees[1]) as u8 };
                }
                m.skip = skips && b.get(rare);
                let top = &mut above[4 * x..4 * x + 4];
                if b.get(145) {
                    m.luma = if b.get(156) { if b.get(128) { 1 } else { 3 } } else if b.get(163) { 2 } else { 0 };
                    m.small = [m.luma; 16];
                    top.fill(m.luma);
                    left = [m.luma; 4];
                } else {
                    m.split = true;
                    for y in 0..4 {
                        for (k, t) in top.iter_mut().enumerate() {
                            let p = &SMALL[*t as usize][left[y] as usize];
                            let v = if !b.get(p[0]) { 0 }
                                else if !b.get(p[1]) { 1 }
                                else if !b.get(p[2]) { 2 }
                                else if !b.get(p[3]) { if !b.get(p[4]) { 3 } else { 5 + b.get(p[5]) as u8 } }
                                else if !b.get(p[6]) { 4 }
                                else if !b.get(p[7]) { 7 }
                                else { 8 + b.get(p[8]) as u8 };
                            m.small[4 * y + k] = v;
                            *t = v;
                            left[y] = v;
                        }
                    }
                }
                m.chroma = if !b.get(142) { 0 } else if !b.get(114) { 2 } else if b.get(183) { 1 } else { 3 };
                modes.push(m);
            }
            if !loose && b.used() > (first - 10) * 8 + 16 {
                return None;
            }
        }
        let mut at = first + 3 * (count - 1);
        let mut parts = Vec::with_capacity(count);
        for k in 0..count {
            let n = if k + 1 < count { le(d, first + 3 * k, 3)? } else { d.len().checked_sub(at)? };
            if at > d.len() || at + n > d.len() && !loose {
                return None;
            }
            parts.push((at.min(d.len()), (at + n).min(d.len())));
            at += n;
        }
        let spare = (first as isize - 10) * 8 - b.used() as isize;
        Some(Frame { wide, high, cols, rows, first, spare, parts, steps, odds, skips, modes })
    }

    fn block(&self, b: &mut Bits, sort: usize, near: u8, mut n: usize, step: [i32; 2], out: &mut [i16]) -> usize {
        let odds = &self.odds[sort];
        let mut p = &odds[BANDS[n]][near as usize];
        while n < 16 {
            if !b.get(p[0]) {
                return n;
            }
            while !b.get(p[1]) {
                n += 1;
                if n == 16 {
                    return 16;
                }
                p = &odds[BANDS[n]][0];
            }
            let next = &odds[BANDS[n + 1]];
            let v = if !b.get(p[2]) {
                p = &next[1];
                1
            } else {
                let v = if !b.get(p[3]) {
                    if !b.get(p[4]) { 2 } else { 3 + b.get(p[5]) as i32 }
                } else if !b.get(p[6]) {
                    if !b.get(p[7]) { 5 + b.get(159) as i32 } else { 7 + 2 * b.get(165) as i32 + b.get(145) as i32 }
                } else {
                    let high = b.get(p[8]) as usize;
                    let cat = 2 * high + b.get(p[9 + high]) as usize;
                    CATS[cat].iter().fold(0, |v, &o| 2 * v + b.get(o) as i32) + 3 + (8 << cat)
                };
                p = &next[2];
                v
            };
            let v = if b.even() { -v } else { v };
            out[ORDER[n]] = (v * step[usize::from(n > 0)]) as i16;
            n += 1;
        }
        16
    }

    pub fn tokens(&self, b: &mut Bits, m: &Mode, top: &mut Near, left: &mut Near, out: &mut [i16; 400]) -> bool {
        out.fill(0);
        if m.skip && self.skips {
            let (t, l) = (top[8], left[8]);
            *top = [0; 9];
            *left = [0; 9];
            if m.split {
                top[8] = t;
                left[8] = l;
            }
            return false;
        }
        let s = &self.steps[m.part as usize];
        let (mut sort, mut first, mut any) = (3, 0, false);
        if !m.split {
            let n = self.block(b, 1, top[8] + left[8], 0, s.second, &mut out[384..]);
            let some = u8::from(n > 0);
            top[8] = some;
            left[8] = some;
            any |= n > 0;
            (sort, first) = (0, 1);
        }
        for y in 0..4 {
            for x in 0..4 {
                let k = 16 * (4 * y + x);
                let n = self.block(b, sort, top[x] + left[y], first, s.luma, &mut out[k..k + 16]);
                let some = u8::from(n > first);
                top[x] = some;
                left[y] = some;
                any |= n > first;
            }
        }
        for c in 0..2 {
            for y in 0..2 {
                for x in 0..2 {
                    let k = 256 + 64 * c + 16 * (2 * y + x);
                    let (t, l) = (4 + 2 * c + x, 4 + 2 * c + y);
                    let n = self.block(b, 2, top[t] + left[l], 0, s.chroma, &mut out[k..k + 16]);
                    let some = u8::from(n > 0);
                    top[t] = some;
                    left[l] = some;
                    any |= n > 0;
                }
            }
        }
        any
    }

    fn write_block(&self, w: &mut Writer, sort: usize, near: u8, mut n: usize, step: [i32; 2], v: &[i16]) -> bool {
        let odds = &self.odds[sort];
        let first = n;
        let last = (n..16).rev().find(|&k| v[ORDER[k]] != 0);
        let mut p = &odds[BANDS[n]][near as usize];
        let Some(last) = last else {
            w.put(false, p[0]);
            return false;
        };
        while n <= last {
            w.put(true, p[0]);
            while v[ORDER[n]] == 0 {
                w.put(false, p[1]);
                n += 1;
                p = &odds[BANDS[n]][0];
            }
            w.put(true, p[1]);
            let c = v[ORDER[n]] as i32 / step[usize::from(n > 0)];
            let size = c.abs();
            let next = &odds[BANDS[n + 1]];
            if size == 1 {
                w.put(false, p[2]);
                p = &next[1];
            } else {
                w.put(true, p[2]);
                match size {
                    2..=4 => {
                        w.put(false, p[3]);
                        w.put(size > 2, p[4]);
                        if size > 2 {
                            w.put(size == 4, p[5]);
                        }
                    }
                    5..=10 => {
                        w.put(true, p[3]);
                        w.put(false, p[6]);
                        w.put(size > 6, p[7]);
                        if size <= 6 {
                            w.put(size == 6, 159);
                        } else {
                            w.put(size >= 9, 165);
                            w.put((size - 7) & 1 == 1, 145);
                        }
                    }
                    _ => {
                        w.put(true, p[3]);
                        w.put(true, p[6]);
                        let cat = match size { 11..=18 => 0, 19..=34 => 1, 35..=66 => 2, _ => 3 };
                        w.put(cat > 1, p[8]);
                        w.put(cat & 1 == 1, p[9 + cat / 2]);
                        let extra = size - 3 - (8 << cat);
                        let n = CATS[cat].len();
                        for (k, &o) in CATS[cat].iter().enumerate() {
                            w.put(extra >> (n - 1 - k) & 1 == 1, o);
                        }
                    }
                }
                p = &next[2];
            }
            w.put(c < 0, 128);
            n += 1;
        }
        if n < 16 {
            w.put(false, p[0]);
        }
        last >= first
    }

    pub fn write(&self, w: &mut Writer, m: &Mode, top: &mut Near, left: &mut Near, v: &[i16; 400]) {
        if m.skip && self.skips {
            let (t, l) = (top[8], left[8]);
            *top = [0; 9];
            *left = [0; 9];
            if m.split {
                top[8] = t;
                left[8] = l;
            }
            return;
        }
        let s = &self.steps[m.part as usize];
        let (mut sort, mut first) = (3, 0);
        if !m.split {
            let some = self.write_block(w, 1, top[8] + left[8], 0, s.second, &v[384..]) as u8;
            top[8] = some;
            left[8] = some;
            (sort, first) = (0, 1);
        }
        for y in 0..4 {
            for x in 0..4 {
                let k = 16 * (4 * y + x);
                let some = self.write_block(w, sort, top[x] + left[y], first, s.luma, &v[k..k + 16]) as u8;
                top[x] = some;
                left[y] = some;
            }
        }
        for c in 0..2 {
            for y in 0..2 {
                for x in 0..2 {
                    let k = 256 + 64 * c + 16 * (2 * y + x);
                    let (t, l) = (4 + 2 * c + x, 4 + 2 * c + y);
                    let some = self.write_block(w, 2, top[t] + left[l], 0, s.chroma, &v[k..k + 16]) as u8;
                    top[t] = some;
                    left[l] = some;
                }
            }
        }
    }
}
