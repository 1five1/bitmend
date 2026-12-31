use std::collections::HashMap;

#[derive(Clone, Copy)]
struct State {
    bits: usize,
    next: usize,
    prev: Option<usize>,
    pos: usize,
    count: usize,
}

impl State {
    fn new(min: u8, pos: usize) -> Self {
        Self {
            bits: min as usize + 1,
            next: (1 << min) + 2,
            prev: None,
            pos,
            count: 0,
        }
    }

    fn read(&mut self, data: &[u8]) -> Option<usize> {
        if self.pos + self.bits > data.len() * 8 {
            return None;
        }
        let i = self.pos / 8;
        let x = data[i] as usize
            | ((data.get(i + 1).copied().unwrap_or(0) as usize) << 8)
            | ((data.get(i + 2).copied().unwrap_or(0) as usize) << 16);
        let code = (x >> (self.pos % 8)) & ((1 << self.bits) - 1);
        self.pos += self.bits;
        Some(code)
    }

    fn push(&mut self, code: usize, dict: &mut Dict) -> bool {
        if code > self.next || (code == self.next && self.prev.is_none()) {
            return false;
        }
        if let Some(prev) = self.prev {
            if self.next < 4096 {
                let first = dict.first[if code == self.next { prev } else { code }];
                dict.parent[self.next] = prev as u16;
                dict.last[self.next] = first;
                dict.first[self.next] = dict.first[prev];
                dict.len[self.next] = dict.len[prev] + 1;
                self.next += 1;
                if self.next == 1 << self.bits && self.bits < 12 {
                    self.bits += 1;
                }
            }
        }
        self.prev = Some(code);
        self.count = self.count.saturating_add(dict.len[code] as usize);
        true
    }
}

struct Dict {
    parent: [u16; 4096],
    len: [u16; 4096],
    first: [u8; 4096],
    last: [u8; 4096],
}

impl Dict {
    fn new() -> Self {
        let first = std::array::from_fn(|i| i as u8);
        Self {
            parent: [0; 4096],
            len: [1; 4096],
            first,
            last: first,
        }
    }
}

pub(super) struct Decoded {
    pub count: usize,
    pub end: bool,
    pub exhausted: bool,
    pub pixels: Vec<u8>,
}

pub(super) fn decode(data: &[u8], min: u8, limit: usize, render: bool) -> Decoded {
    let clear = 1usize << min;
    let mut dict = Dict::new();
    let mut s = State::new(min, 0);
    let mut pixels = Vec::new();
    let (end, exhausted) = loop {
        let Some(mut code) = s.read(data) else {
            break (false, true);
        };
        if code == clear + 1 {
            break (true, false);
        }
        if code == clear {
            s = State {
                count: s.count,
                ..State::new(min, s.pos)
            };
            continue;
        }
        let before = s.count;
        if before == limit && code == 0 && data.len() * 8 - (s.pos - s.bits) < 8 {
            break (false, true);
        }
        if !s.push(code, &mut dict) || s.count > limit {
            break (false, false);
        }
        if render {
            pixels.resize(s.count, 0);
            for j in (before..s.count).rev() {
                pixels[j] = dict.last[code];
                code = dict.parent[code] as usize;
            }
        }
    };
    Decoded {
        count: s.count,
        end,
        exhausted,
        pixels,
    }
}

struct Search<'a> {
    data: &'a [u8],
    min: u8,
    limit: usize,
    left: usize,
    tails: HashMap<usize, Option<usize>>,
}

impl Search<'_> {
    fn tail(&mut self, pos: usize) -> Option<usize> {
        if let Some(v) = self.tails.get(&pos) {
            return *v;
        }
        let mut s = State::new(self.min, pos);
        let mut dict = Dict::new();
        let clear = 1 << self.min;
        let count = loop {
            self.left = self.left.checked_sub(1)?;
            let Some(code) = s.read(self.data) else {
                break None;
            };
            if code == clear + 1 {
                break Some(s.count);
            }
            if code == clear {
                s = State {
                    count: s.count,
                    ..State::new(self.min, s.pos)
                };
            } else if !s.push(code, &mut dict) || s.count > self.limit {
                break None;
            }
        };
        self.tails.insert(pos, count);
        count
    }

    fn fits(&mut self, mut s: State, mut code: usize, dict: &mut Dict) -> bool {
        let clear = 1 << self.min;
        while self.left > 0 {
            self.left -= 1;
            if code == clear + 1 {
                return s.count == self.limit;
            }
            if code == clear {
                return self.tail(s.pos) == Some(self.limit - s.count);
            }
            if !s.push(code, dict) || s.count > self.limit {
                break;
            }
            let Some(c) = s.read(self.data) else { break };
            code = c;
        }
        false
    }
}

struct Effects {
    count: usize,
    weights: Vec<u32>,
    fault: Option<usize>,
}

fn effects(data: &[u8], min: u8) -> Option<Effects> {
    let clear = 1 << min;
    let mut s = State::new(min, 0);
    let mut dict = Dict::new();
    let mut trace = Vec::new();
    let mut fault = None;
    loop {
        let Some(code) = s.read(data) else {
            fault = Some(usize::MAX);
            break;
        };
        if code == clear + 1 {
            break;
        }
        if trace.len() >= 4_000_000 {
            return None;
        }
        if code == clear {
            trace.push((clear as u16, 0u16));
            s = State {
                count: s.count,
                ..State::new(min, s.pos)
            };
        } else if s.push(code, &mut dict) {
            trace.push((code as u16, s.next as u16));
        } else {
            fault = Some(s.pos);
            break;
        }
    }
    let mut weights = vec![0; trace.len()];
    if fault.is_none() {
        let mut uses = [0u32; 4097];
        for (i, &(code, next)) in trace.iter().enumerate().rev() {
            if code as usize == clear {
                uses.fill(0);
                continue;
            }
            let weight = 1 + uses[next as usize];
            weights[i] = weight;
            uses[code as usize] += weight;
        }
    }
    Some(Effects {
        count: s.count,
        weights,
        fault,
    })
}

pub(super) fn flips(data: &[u8], min: u8, limit: usize) -> Option<Vec<usize>> {
    let mut search = Search {
        data,
        min,
        limit,
        left: 64_000_000,
        tails: HashMap::new(),
    };
    let mut s = State::new(min, 0);
    let clear = 1 << min;
    let mut dict = Dict::new();
    let effects = effects(data, min)?;
    let mut index = 0;
    let mut hits = vec![];
    while let Some(code) = s.read(data) {
        for bit in 0..s.bits {
            let alt = code ^ (1 << bit);
            let control = |c| c == clear || c == clear + 1;
            let fits = if control(code) || control(alt) || effects.fault == Some(s.pos) {
                search.fits(s, alt, &mut dict)
            } else if effects.fault.is_some() || alt > s.next || (alt == s.next && s.prev.is_none())
            {
                false
            } else {
                let length = |index: usize| {
                    if index == s.next {
                        dict.len[s.prev.unwrap_or(0)] + 1
                    } else {
                        dict.len[index]
                    }
                };
                let change = i64::from(length(alt)) - i64::from(length(code));
                effects.count as i64 + change * i64::from(effects.weights[index]) == limit as i64
            };
            if fits {
                hits.push(s.pos - s.bits + bit);
                if hits.len() > 64 {
                    return None;
                }
            }
            if search.left == 0 {
                return None;
            }
        }
        index += 1;
        if code == clear + 1 {
            break;
        }
        if code == clear {
            s = State {
                count: s.count,
                ..State::new(min, s.pos)
            };
        } else if !s.push(code, &mut dict) || s.count > limit {
            break;
        }
    }
    Some(hits)
}

pub(super) fn write(out: &mut Vec<u8>, min: u8, pixels: &[u8]) {
    let clear = 1usize << min;
    let bits = min + 1;
    let mut block = Vec::new();
    let (mut word, mut n) = (0usize, 0);
    let mut emit = |code: usize| {
        word |= code << n;
        n += bits;
        while n >= 8 {
            block.push(word as u8);
            n -= 8;
            word >>= 8;
        }
    };
    for part in pixels.chunks(clear - 2) {
        emit(clear);
        for &p in part {
            emit(p as usize)
        }
    }
    emit(clear + 1);
    if n != 0 {
        block.push(word as u8)
    }
    for b in block.chunks(255) {
        out.push(b.len() as u8);
        out.extend_from_slice(b);
    }
    out.push(0);
}

pub(super) fn repeated_errors(data: &[u8], min: u8) -> Option<usize> {
    let mut s = State::new(min, 0);
    let clear = 1 << min;
    let mut dict = Dict::new();
    while let Some(code) = s.read(data) {
        if code == clear + 1 {
            return None;
        }
        if code == clear {
            s = State {
                count: s.count,
                ..State::new(min, s.pos)
            };
        } else if !s.push(code, &mut dict) {
            let first = (s.pos - s.bits) / 8;
            for j in 1..=2 {
                if s.read(data)? <= s.next + j {
                    return None;
                }
            }
            return Some(first);
        }
    }
    None
}

pub(super) fn region(data: &[u8], min: u8, bit: usize) -> Option<(usize, usize)> {
    let clear = 1 << min;
    let mut dict = Dict::new();
    let mut s = State::new(min, 0);
    let mut region = None;
    let mut pairs = std::collections::HashSet::new();
    while let Some(code) = s.read(data) {
        let at = s.count;
        if code == clear + 1 {
            if (s.pos..data.len() * 8).any(|j| data[j / 8] & (1 << (j % 8)) != 0) {
                return None;
            }
            return region;
        }
        if code == clear {
            pairs.clear();
            s = State {
                count: at,
                ..State::new(min, s.pos)
            };
        } else {
            let prev = s.prev;
            let next = s.next;
            if !s.push(code, &mut dict) {
                return None;
            }
            if let Some(prefix) = prev.filter(|_| next < 4096) {
                if !pairs.insert((prefix, dict.first[code])) {
                    return None;
                }
            }
        }
        if bit >= s.pos - s.bits && bit < s.pos {
            region = Some((at, s.count))
        }
    }
    None
}
