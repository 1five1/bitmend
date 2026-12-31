use super::cabac::*;
use super::heads::{Pps, Sps};

pub struct Put {
    pub out: Vec<u8>,
    acc: u32,
    n: u32,
}

impl Put {
    pub fn new() -> Self {
        Put { out: Vec::new(), acc: 0, n: 0 }
    }

    pub fn copy(d: &[u8], bits: usize) -> Self {
        let mut p = Put::new();
        (0..bits).for_each(|k| p.bit(d[k / 8] >> (7 - k % 8) & 1 == 1));
        p
    }

    pub fn bit(&mut self, v: bool) {
        self.acc = self.acc << 1 | v as u32;
        self.n += 1;
        if self.n == 8 {
            self.out.push(self.acc as u8);
            (self.acc, self.n) = (0, 0);
        }
    }

    pub fn number(&mut self, v: u32, bits: u32) {
        (0..bits).rev().for_each(|k| self.bit(v >> k & 1 == 1));
    }

    pub fn golomb(&mut self, v: u32) {
        let long = 32 - (v + 1).leading_zeros();
        self.number(0, long - 1);
        self.number(v + 1, long);
    }

    pub fn align(&mut self) {
        self.bit(true);
        while self.n > 0 {
            self.bit(false);
        }
    }
}

struct Code {
    put: Put,
    low: u32,
    range: u32,
    wait: u32,
    first: bool,
    states: States,
}

impl Code {
    fn new(states: States) -> Self {
        Code { put: Put::new(), low: 0, range: 510, wait: 0, first: true, states }
    }

    fn out(&mut self, v: bool) {
        if !std::mem::replace(&mut self.first, false) {
            self.put.bit(v);
        }
        for _ in 0..std::mem::take(&mut self.wait) {
            self.put.bit(!v);
        }
    }

    fn renew(&mut self) {
        while self.range < 256 {
            if self.low < 256 {
                self.out(false);
            } else if self.low >= 512 {
                self.low -= 512;
                self.out(true);
            } else {
                self.low -= 256;
                self.wait += 1;
            }
            self.range <<= 1;
            self.low <<= 1;
        }
    }

    fn bin(&mut self, ctx: usize, v: bool) {
        let s = self.states[ctx];
        let state = (s >> 1) as usize;
        let small = SPAN[state][(self.range >> 6 & 3) as usize] as u32;
        self.range -= small;
        if v != (s & 1 == 1) {
            self.low += self.range;
            self.range = small;
            self.states[ctx] = FALL[state] << 1 | (s & 1 ^ u8::from(state == 0));
        } else if state < 62 {
            self.states[ctx] += 2;
        }
        self.renew();
    }

    fn zero(&mut self) {
        self.low <<= 1;
        if self.low >= 1024 {
            self.low -= 1024;
            self.out(true);
        } else if self.low < 512 {
            self.out(false);
        } else {
            self.low -= 512;
            self.wait += 1;
        }
    }

    fn end(&mut self, v: bool) {
        self.range -= 2;
        if !v {
            return self.renew();
        }
        self.low += self.range;
        self.range = 2;
        self.renew();
        self.out(self.low >> 9 & 1 == 1);
        self.put.number(self.low >> 7 & 3 | 1, 2);
        while self.put.n > 0 {
            self.put.bit(false);
        }
    }
}

pub struct Plain<'b> {
    pub s: &'b Sps,
    pub p: &'b Pps,
    pub sao: [bool; 2],
    pub quant: i32,
    pub depth: Vec<u8>,
    pub fours: usize,
}

impl Plain<'_> {
    fn quad(&mut self, c: &mut Code, x: usize, y: usize, size: u32, level: u8) {
        let n = 1usize << size;
        let whole = x + n <= self.s.wide && y + n <= self.s.high;
        if whole && size > self.s.min_cb {
            let more = |s: &Self, x: usize, y: usize| usize::from(s.depth[y / 4 * s.fours + x / 4] > level);
            let ctx = if x > 0 { more(self, x - 1, y) } else { 0 } + if y > 0 { more(self, x, y - 1) } else { 0 };
            c.bin(SPLIT + ctx, false);
        }
        if !whole && size > self.s.min_cb {
            for k in 0..4 {
                let (x, y) = (x + k % 2 * n / 2, y + k / 2 * n / 2);
                if x < self.s.wide && y < self.s.high {
                    self.quad(c, x, y, size - 1, level + 1);
                }
            }
            return;
        }
        for r in 0..n / 4 {
            let at = (y / 4 + r) * self.fours + x / 4;
            self.depth[at..at + n / 4].fill(level);
        }
        if self.p.bypass {
            c.bin(BYPASS, false);
        }
        if size == self.s.min_cb {
            c.bin(PART, true);
        }
        if self.s.raw.is_some_and(|r| (r.1..=r.2).contains(&size)) {
            c.end(false);
        }
        c.bin(PREV, true);
        c.zero();
        if self.s.chroma != 0 {
            c.bin(CHROMA, false);
        }
        self.tree(c, size, 0);
    }

    fn tree(&self, c: &mut Code, size: u32, level: usize) {
        if size <= self.s.max_tb && size > self.s.min_tb && (level as u32) < self.s.levels {
            c.bin(TREE + 5 - size as usize, false);
        }
        if level == 0 && self.s.chroma != 0 {
            c.bin(CBF, false);
            c.bin(CBF, false);
        }
        if size > self.s.max_tb {
            (0..4).for_each(|_| self.tree(c, size - 1, level + 1));
        } else {
            c.bin(LUMA + usize::from(level == 0), false);
        }
    }

    pub fn run(&mut self, units: std::ops::Range<usize>, states: States, saved: &mut States) -> (Vec<u8>, States) {
        let mut c = Code::new(states);
        let end = units.end;
        for unit in units {
            let (x, y) = (unit % self.s.cols, unit / self.s.cols);
            if self.sao[0] || self.sao[1] {
                if x > 0 {
                    c.bin(MERGE, false);
                }
                if y > 0 {
                    c.bin(MERGE, false);
                }
                self.sao.iter().filter(|s| **s).for_each(|_| c.bin(SAO, false));
            }
            self.quad(&mut c, x << self.s.ctb, y << self.s.ctb, self.s.ctb, 0);
            if x == 1 {
                *saved = c.states;
            }
            c.end(unit + 1 == end);
        }
        (c.put.out, c.states)
    }
}
