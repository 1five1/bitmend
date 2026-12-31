pub(super) fn be(d: &[u8], at: usize, n: usize) -> Option<u64> {
    let part = d.get(at..at.checked_add(n)?)?;
    Some(part.iter().fold(0u64, |v, &b| (v << 8) | b as u64))
}
pub(super) fn be16(d: &[u8], at: usize) -> Option<u32> {
    be(d, at, 2).map(|v| v as u32)
}
pub(super) fn be32(d: &[u8], at: usize) -> Option<u32> {
    be(d, at, 4).map(|v| v as u32)
}
pub(super) fn be64(d: &[u8], at: usize) -> Option<u64> {
    be(d, at, 8)
}

pub(crate) struct Bits<'a> {
    d: &'a [u8],
    pos: usize,
}
impl<'a> Bits<'a> {
    pub fn new(d: &'a [u8]) -> Self {
        Bits { d, pos: 0 }
    }
    pub fn at(d: &'a [u8], pos: usize) -> Self {
        Bits { d, pos }
    }
    pub fn left(&self) -> usize {
        (self.d.len() * 8).saturating_sub(self.pos)
    }
    pub fn bit(&mut self) -> Option<u32> {
        let byte = *self.d.get(self.pos / 8)?;
        let v = (byte >> (7 - self.pos % 8)) & 1;
        self.pos += 1;
        Some(v as u32)
    }
    pub fn flag(&mut self) -> Option<bool> {
        self.bit().map(|b| b == 1)
    }
    pub fn read(&mut self, n: u32) -> Option<u32> {
        if n > 32 || self.left() < n as usize {
            return None;
        }
        let mut v = 0u64;
        for _ in 0..n {
            v = (v << 1) | self.bit()? as u64;
        }
        Some(v as u32)
    }
    pub fn skip(&mut self, n: usize) -> Option<()> {
        if self.left() < n {
            return None;
        }
        self.pos += n;
        Some(())
    }
    pub fn ue(&mut self) -> Option<u32> {
        let mut zeros = 0;
        while self.bit()? == 0 {
            zeros += 1;
            if zeros > 31 {
                return None;
            }
        }
        let rest = self.read(zeros)? as u64;
        let v = (1u64 << zeros) - 1 + rest;
        u32::try_from(v).ok()
    }
    pub fn se(&mut self) -> Option<i32> {
        let k = self.ue()? as i64;
        let v = if k % 2 == 1 { (k + 1) / 2 } else { -(k / 2) };
        i32::try_from(v).ok()
    }
    pub fn aligned(&self) -> bool {
        self.pos % 8 == 0
    }
}

pub(crate) fn unescape(d: &[u8], most: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(d.len().min(most));
    let mut zeros = 0;
    for &b in d {
        if out.len() >= most {
            break;
        }
        if zeros >= 2 && b == 3 {
            zeros = 0;
            continue;
        }
        zeros = if b == 0 { zeros + 1 } else { 0 };
        out.push(b);
    }
    out
}

pub(super) fn clean_escapes(d: &[u8]) -> bool {
    if d.last() == Some(&0) {
        return false;
    }
    let mut zeros = 0;
    for &b in d {
        if zeros >= 2 && b <= 2 {
            return false;
        }
        zeros = if b == 0 { zeros + 1 } else { 0 };
    }
    true
}

pub(super) struct Writer {
    pub out: Vec<u8>,
    acc: u32,
    n: u32,
}
impl Writer {
    pub fn new() -> Self {
        Writer { out: Vec::new(), acc: 0, n: 0 }
    }
    pub fn put(&mut self, v: u32, bits: u32) {
        for i in (0..bits).rev() {
            self.acc = (self.acc << 1) | ((v >> i) & 1);
            self.n += 1;
            if self.n == 8 {
                self.out.push(self.acc as u8);
                self.acc = 0;
                self.n = 0;
            }
        }
    }
    pub fn finish(mut self) -> Vec<u8> {
        while self.n != 0 {
            self.put(0, 1);
        }
        self.out
    }
}
