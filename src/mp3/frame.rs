#[derive(Clone, Copy)]
pub(super) struct Header(pub [u8; 4]);

impl Header {
    pub fn read(d: &[u8], p: usize) -> Option<Self> {
        let b: [u8; 4] = d.get(p..p + 4)?.try_into().ok()?;
        if b[0] != 255
            || b[1] & 0xe6 != 0xe2
            || b[1] & 24 == 8
            || b[2] & 12 == 12
            || b[2] >> 4 == 15
        {
            return None;
        }
        Some(Self(b))
    }

    pub fn same(self, b: Self) -> bool {
        self.0[1] & 24 == b.0[1] & 24 && self.0[2] & 12 == b.0[2] & 12
    }

    pub fn layout(self, b: Self) -> bool {
        self.same(b) && self.0[3] >> 6 == b.0[3] >> 6
    }

    pub fn one(self) -> bool {
        self.0[1] & 24 == 24
    }
    pub fn protected(self) -> bool {
        self.0[1] & 1 == 0
    }
    pub fn free(self) -> bool {
        self.0[2] >> 4 == 0
    }
    pub fn pad(self) -> usize {
        usize::from(self.0[2] & 2 != 0)
    }
    pub fn side(self) -> usize {
        match (self.one(), self.0[3] >> 6 == 3) {
            (true, true) => 17,
            (true, false) => 32,
            (false, true) => 9,
            (false, false) => 17,
        }
    }
    pub fn start(self) -> usize {
        if self.protected() {
            6
        } else {
            4
        }
    }
    pub fn size(self, free: usize) -> Option<usize> {
        let v = (self.0[1] >> 3) & 3;
        let hz = [44100, 48000, 32000][(self.0[2] as usize >> 2) & 3]
            >> if v == 3 {
                0
            } else if v == 2 {
                1
            } else {
                2
            };
        let idx = (self.0[2] >> 4) as usize;
        let n = if idx == 0 {
            free
        } else if self.one() {
            144000
                * [
                    0, 32, 40, 48, 56, 64, 80, 96, 112, 128, 160, 192, 224, 256, 320,
                ][idx]
                / hz
        } else {
            72000 * [0, 8, 16, 24, 32, 40, 48, 56, 64, 80, 96, 112, 128, 144, 160][idx] / hz
        };
        let size = n + self.pad();
        (size >= self.start() + self.side()).then_some(size)
    }
    pub fn borrow(self, frame: &[u8]) -> usize {
        let p = self.start();
        if self.one() {
            frame[p] as usize * 2 + (frame[p + 1] >> 7) as usize
        } else {
            frame[p] as usize
        }
    }
    pub fn crc(self, frame: &[u8]) -> u16 {
        let mut v = 0xffffu16;
        for &b in self.0[2..].iter().chain(&frame[6..6 + self.side()]) {
            v ^= (b as u16) << 8;
            for _ in 0..8 {
                v = (v << 1) ^ if v & 0x8000 != 0 { 0x8005 } else { 0 };
            }
        }
        v
    }
    pub fn valid(self, frame: &[u8]) -> bool {
        !self.protected() || self.crc(frame).to_be_bytes() == frame[4..6]
    }
}

pub(super) fn bounds(d: &[u8]) -> (usize, usize) {
    let (mut p, mut e) = (0, d.len());
    while e - p >= 10 && d[p..].starts_with(b"ID3") {
        let b = &d[p..p + 10];
        if b[6..].iter().any(|&x| x >= 128) {
            break;
        }
        let len = b[6..].iter().fold(0usize, |v, &x| v * 128 + x as usize);
        let next = p + 10 + len + if b[3] == 4 && b[5] & 16 != 0 { 10 } else { 0 };
        if next > e {
            break;
        }
        p = next
    }
    loop {
        if e - p >= 128 && d[e - 128..e].starts_with(b"TAG") {
            e -= 128;
        } else if e - p >= 32 && d[e - 32..e].starts_with(b"APETAGEX") {
            let n = u32::from_le_bytes(d[e - 20..e - 16].try_into().unwrap()) as usize;
            if n < 32 || n > e - p {
                break;
            }
            e -= n;
            if e - p >= 32 && d[e - 32..e].starts_with(b"APETAGEX") {
                e -= 32
            }
        } else {
            break;
        }
    }
    (p, e)
}

pub(super) struct Stream {
    pub first: usize,
    pub free: usize,
    pub header: Header,
}

impl Stream {
    pub fn frame(&self, d: &[u8], p: usize) -> Option<(Header, usize)> {
        let h = Header::read(d, p)?;
        if !self.header.same(h) || h.free() != self.header.free() {
            return None;
        }
        let end = p + h.size(self.free)?;
        (end <= d.len()).then_some((h, end))
    }

    pub fn anchor(&self, d: &[u8], p: usize) -> bool {
        self.frame(d, p)
            .is_some_and(|(_, end)| end == d.len() || self.frame(d, end).is_some())
    }

    pub fn find(d: &[u8], from: usize) -> Option<Self> {
        let mut budget = 4_000_000usize;
        let mut first = None;
        for p in from..d.len().saturating_sub(3) {
            if d[p] != 255 {
                continue;
            }
            let Some(h) = Header::read(d, p) else {
                continue;
            };
            let mut s = Self {
                first: p,
                free: 0,
                header: h,
            };
            if h.free() {
                for q in p + 4..d.len().min(p + 8192) {
                    budget = budget.checked_sub(1)?;
                    if d[q] != 255 || !Header::read(d, q).is_some_and(|k| k.free() && k.same(h)) {
                        continue;
                    }
                    s.free = q - p - h.pad();
                    if s.frame(d, p).is_some() && s.anchor(d, q) {
                        return Some(s);
                    }
                }
            } else if let Some((_, end)) = s.frame(d, p) {
                if p == from {
                    first = Some(Self { ..s })
                }
                if end == d.len() && p == from
                    || s.frame(d, end).is_some()
                    || Header::read(d, end).is_some_and(|k| h.same(k))
                {
                    if let Some(a) = first {
                        if p > from && p <= from + 4096 && h.same(a.header) {
                            return Some(a);
                        }
                    }
                    return Some(s);
                }
            }
        }
        None
    }

    pub fn clean(&self, d: &[u8]) -> bool {
        let mut p = self.first;
        while p < d.len() {
            let Some((h, end)) = self.frame(d, p) else {
                return false;
            };
            if !h.valid(&d[p..end]) {
                return false;
            }
            p = end;
        }
        true
    }
}
