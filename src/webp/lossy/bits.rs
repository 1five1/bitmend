#[derive(Clone, Copy)]
pub struct Bits<'a> {
    data: &'a [u8],
    pos: usize,
    value: u64,
    range: u32,
    bits: i32,
}

impl<'a> Bits<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        let mut b = Bits { data, pos: 0, value: 0, range: 254, bits: -8 };
        b.load();
        b
    }

    pub fn over(self, data: &'a [u8]) -> Self {
        Bits { data, ..self }
    }

    #[inline(always)]
    fn load(&mut self) {
        if let Some(s) = self.data.get(self.pos..self.pos + 4) {
            self.value = self.value << 32 | u32::from_be_bytes([s[0], s[1], s[2], s[3]]) as u64;
            self.pos += 4;
            self.bits += 32;
        } else {
            self.value = self.value << 8 | self.data.get(self.pos).copied().unwrap_or(0) as u64;
            self.pos += 1;
            self.bits += 8;
        }
    }

    pub fn nudged(&self, bit: usize, up: bool) -> Option<Self> {
        let Some(low) = (self.pos * 8).checked_sub(1 + bit) else { return Some(*self) };
        if low >= 56 {
            return None;
        }
        let value = if up { self.value.checked_add(1 << low)? } else { self.value.checked_sub(1 << low)? };
        (value >> self.bits.max(0) <= self.range as u64).then_some(Bits { value, ..*self })
    }

    pub fn used(&self) -> usize {
        (self.pos * 8).saturating_sub((self.bits + 8) as usize)
    }

    pub fn loaded(&self) -> usize {
        self.pos
    }

    #[inline(always)]
    pub fn get(&mut self, odds: u8) -> bool {
        if self.bits < 0 {
            self.load();
        }
        let split = (self.range * odds as u32) >> 8;
        let one = (self.value >> self.bits) as u32 > split;
        let range = if one {
            self.value -= (split as u64 + 1) << self.bits;
            self.range - split
        } else {
            split + 1
        };
        let shift = range.leading_zeros() as i32 - 24;
        self.bits -= shift;
        self.range = (range << shift) - 1;
        one
    }

    pub fn even(&mut self) -> bool {
        self.get(128)
    }

    pub fn number(&mut self, n: usize) -> i32 {
        (0..n).fold(0, |v, _| v * 2 + self.even() as i32)
    }

    pub fn signed(&mut self, n: usize) -> i32 {
        let v = self.number(n);
        if self.even() { -v } else { v }
    }

    pub fn maybe(&mut self, n: usize) -> i32 {
        if self.even() { self.signed(n) } else { 0 }
    }
}

pub struct Writer {
    out: Vec<u8>,
    range: u32,
    value: u32,
    run: usize,
    bits: i32,
}

impl Writer {
    pub fn new() -> Self {
        Writer { out: Vec::new(), range: 254, value: 0, run: 0, bits: -8 }
    }

    fn flush(&mut self) {
        let s = 8 + self.bits;
        let bits = self.value >> s;
        self.value -= bits << s;
        self.bits -= 8;
        if bits & 0xff == 0xff {
            self.run += 1;
            return;
        }
        if bits & 0x100 != 0 {
            if let Some(last) = self.out.last_mut() {
                *last = last.wrapping_add(1);
            }
        }
        let fill = if bits & 0x100 != 0 { 0 } else { 0xff };
        self.out.resize(self.out.len() + std::mem::take(&mut self.run), fill);
        self.out.push(bits as u8);
    }

    pub fn put(&mut self, bit: bool, odds: u8) {
        let split = (self.range * odds as u32) >> 8;
        if bit {
            self.value += split + 1;
            self.range -= split + 1;
        } else {
            self.range = split;
        }
        if self.range < 127 {
            let shift = (self.range + 1).leading_zeros() as i32 - 24;
            self.range = ((self.range + 1) << shift) - 1;
            self.value <<= shift;
            self.bits += shift;
            if self.bits > 0 {
                self.flush();
            }
        }
    }

    pub fn done(mut self) -> Vec<u8> {
        for _ in 0..9 - self.bits {
            self.put(false, 128);
        }
        self.bits = 0;
        self.flush();
        self.out
    }
}
