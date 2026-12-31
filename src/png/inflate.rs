#[derive(Debug, Clone, PartialEq, Eq)]
pub enum InflateError {
    Header,
    Truncated,
    BadBlockType,
    StoredLength,
    BadTable,
    BadCode,
    BadDistance,
    TooLong,
    Adler,
}

pub struct Inflated {
    pub data: Vec<u8>,
    pub consumed: usize,
}

pub(crate) struct Bits<'a> {
    pub(super) src: &'a [u8],
    pub(crate) pos: usize,
    pub(super) buf: u64,
    pub(crate) cnt: u32,
}

impl<'a> Bits<'a> {
    pub(crate) fn new(src: &'a [u8], pos: usize) -> Self {
        Bits { src, pos, buf: 0, cnt: 0 }
    }
    #[inline(always)]
    fn refill(&mut self) {
        if let Some(next) = self.src.get(self.pos..).and_then(|s| s.first_chunk::<8>()) {
            let n = (63 - self.cnt) / 8;
            self.buf |= (u64::from_le_bytes(*next) & ((1u64 << (8 * n)) - 1)) << self.cnt;
            self.pos += n as usize;
            self.cnt += 8 * n;
            return;
        }
        while self.cnt <= 56 {
            let b = if self.pos < self.src.len() { self.src[self.pos] } else { 0 };
            self.buf |= (b as u64) << self.cnt;
            self.pos += 1;
            self.cnt += 8;
        }
    }
    #[inline(always)]
    fn need(&mut self, n: u32) {
        if self.cnt < n {
            self.refill();
        }
    }
    #[inline(always)]
    pub(crate) fn bits(&mut self, n: u32) -> u32 {
        if n == 0 {
            return 0;
        }
        self.need(n);
        let v = (self.buf & ((1u64 << n) - 1)) as u32;
        self.buf >>= n;
        self.cnt -= n;
        v
    }
    fn align(&mut self) -> usize {
        let drop = self.cnt % 8;
        self.buf >>= drop;
        self.cnt -= drop;
        self.pos - (self.cnt / 8) as usize
    }
    fn consumed_bytes(&self) -> usize {
        self.pos - (self.cnt / 8) as usize
    }
    pub(crate) fn overrun(&self) -> bool {
        let used_bits = self.pos as i64 * 8 - self.cnt as i64;
        used_bits > self.src.len() as i64 * 8
    }
}

pub(crate) struct Huff<const FAST: u32 = 10> {
    fast: Vec<u16>,
    counts: [u16; 16],
    symbols: Vec<u16>,
}

impl<const FAST: u32> Huff<FAST> {
    pub(crate) fn new(lengths: &[u8], allow_incomplete: bool) -> Result<Self, InflateError> {
        let mut counts = [0u16; 16];
        for &l in lengths {
            counts[l as usize] += 1;
        }
        counts[0] = 0;
        let mut left: i32 = 1;
        for len in 1..16 {
            left <<= 1;
            left -= counts[len] as i32;
            if left < 0 {
                return Err(InflateError::BadTable);
            }
        }
        let used: u32 = counts[1..].iter().map(|&c| c as u32).sum();
        if left > 0 && !(allow_incomplete && used <= 1) {
            return Err(InflateError::BadTable);
        }
        let mut offs = [0u16; 16];
        for len in 1..15 {
            offs[len + 1] = offs[len] + counts[len];
        }
        let mut symbols = vec![0u16; used as usize];
        for (sym, &l) in lengths.iter().enumerate() {
            if l != 0 {
                symbols[offs[l as usize] as usize] = sym as u16;
                offs[l as usize] += 1;
            }
        }
        let mut h = Self { fast: vec![0; 1 << FAST], counts, symbols };
        let mut code: u32 = 0;
        let mut idx = 0usize;
        for len in 1..=15u32 {
            for _ in 0..h.counts[len as usize] {
                if len <= FAST {
                    let rev = reverse(code, len);
                    let mut i = rev;
                    while i < (1 << FAST) {
                        h.fast[i as usize] = ((len as u16) << 12) | h.symbols[idx];
                        i += 1 << len;
                    }
                }
                idx += 1;
                code += 1;
            }
            code <<= 1;
        }
        Ok(h)
    }

    #[inline(always)]
    pub(crate) fn decode(&self, br: &mut Bits) -> Result<u16, InflateError> {
        br.need(15);
        let e = self.fast[(br.buf & ((1 << FAST) - 1)) as usize];
        if e != 0 {
            let len = (e >> 12) as u32;
            br.buf >>= len;
            br.cnt -= len;
            return Ok(e & 0x0FFF);
        }
        let mut code: i32 = 0;
        let mut first: i32 = 0;
        let mut index: i32 = 0;
        for len in 1..16 {
            code |= (br.buf & 1) as i32;
            br.buf >>= 1;
            br.cnt -= 1;
            let count = self.counts[len] as i32;
            if code - count < first {
                return Ok(self.symbols[(index + (code - first)) as usize]);
            }
            index += count;
            first += count;
            first <<= 1;
            code <<= 1;
        }
        Err(InflateError::BadCode)
    }
}

fn reverse(mut code: u32, len: u32) -> u32 {
    let mut r = 0;
    for _ in 0..len {
        r = (r << 1) | (code & 1);
        code >>= 1;
    }
    r
}

pub(crate) const LBASE: [u16; 29] =
    [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258];
pub(crate) const LEXT: [u8; 29] = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0];
pub(crate) const DBASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145,
    8193, 12289, 16385, 24577,
];
pub(crate) const DEXT: [u8; 30] = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13];

pub fn adler32(data: &[u8]) -> u32 {
    let (mut a, mut b) = (1u32, 0u32);
    for chunk in data.chunks(5552) {
        for &x in chunk {
            a += x as u32;
            b += a;
        }
        a %= 65521;
        b %= 65521;
    }
    (b << 16) | a
}

pub fn zlib_decompress(src: &[u8], limit: usize) -> Result<Inflated, InflateError> {
    let mut data = Vec::new();
    let consumed = inflate_into::<false>(src, limit, &mut data, None)?;
    Ok(Inflated { data, consumed })
}

pub(super) fn zlib_prefix(src: &[u8], limit: usize) -> Vec<u8> {
    let mut data = Vec::new();
    let _ = inflate_into::<true>(src, limit, &mut data, None);
    data
}

struct FirstBlock {
    prefix: Vec<u8>,
    buf: u64,
    cnt: u32,
    tables: (Huff, Huff),
}

#[derive(Default)]
pub(super) struct Scratch {
    raw: Vec<u8>,
    first: Option<FirstBlock>,
}
impl Scratch {
    pub(super) fn produced(&self) -> usize {
        self.raw.len()
    }
    pub(super) fn exact(&mut self, src: &[u8], limit: usize) -> Option<&[u8]> {
        self.raw.clear();
        let end = inflate_into::<false>(src, limit, &mut self.raw, Some(&mut self.first)).ok()?;
        (end == src.len() && self.raw.len() == limit).then_some(self.raw.as_slice())
    }
}

fn inflate_into<const PREVIEW: bool>(
    src: &[u8],
    limit: usize,
    out: &mut Vec<u8>,
    mut cache: Option<&mut Option<FirstBlock>>,
) -> Result<usize, InflateError> {
    if src.len() < 2 {
        return Err(InflateError::Header);
    }
    let (cmf, flg) = (src[0], src[1]);
    if cmf & 15 != 8 || cmf >> 4 > 7 || ((cmf as u16) << 8 | flg as u16) % 31 != 0 || flg & 0x20 != 0 {
        return Err(InflateError::Header);
    }
    let window = 1usize << ((cmf >> 4) + 8);
    out.reserve(limit.min(1 << 24));
    let mut br = Bits::new(src, 2);
    let mut blocks = 0;
    loop {
        if PREVIEW {
            if blocks >= 131072 || out.len() == limit {
                return Err(InflateError::TooLong);
            }
            blocks += 1;
        }
        let first = br.pos == 2 && br.cnt == 0;
        let last = br.bits(1);
        let btype = br.bits(2);
        match btype {
            0 => {
                let p = br.align();
                if p + 4 > src.len() {
                    return Err(InflateError::Truncated);
                }
                let len = u16::from_le_bytes([src[p], src[p + 1]]) as usize;
                let nlen = u16::from_le_bytes([src[p + 2], src[p + 3]]) as usize;
                if len != (!nlen & 0xFFFF) {
                    return Err(InflateError::StoredLength);
                }
                let s = p + 4;
                if s + len > src.len() {
                    if PREVIEW {
                        let available = (src.len() - s).min(limit - out.len());
                        out.extend_from_slice(&src[s..s + available]);
                    }
                    return Err(InflateError::Truncated);
                }
                if out.len() + len > limit {
                    return Err(InflateError::TooLong);
                }
                out.extend_from_slice(&src[s..s + len]);
                br = Bits::new(src, s + len);
            }
            1 | 2 => {
                static FIXED: std::sync::OnceLock<(Huff, Huff)> = std::sync::OnceLock::new();
                let dynamic;
                let (lit, dist) = if btype == 1 {
                    FIXED.get_or_init(|| {
                        let mut l = [0u8; 288];
                        l[..144].fill(8);
                        l[144..256].fill(9);
                        l[256..280].fill(7);
                        l[280..].fill(8);
                        (
                            Huff::new(&l, false).expect("fixed literal codes"),
                            Huff::new(&[5u8; 32], false).expect("fixed distance codes"),
                        )
                    })
                } else if let Some(slot) = cache.as_deref_mut().filter(|_| first) {
                    if let Some(hit) = slot.as_ref().filter(|c| src.starts_with(&c.prefix)) {
                        br.pos = hit.prefix.len();
                        br.buf = hit.buf;
                        br.cnt = hit.cnt;
                        &hit.tables
                    } else {
                        dynamic = dynamic_tables(&mut br)?;
                        if br.pos <= src.len() {
                            &slot.insert(FirstBlock {
                                prefix: src[..br.pos].to_vec(),
                                buf: br.buf,
                                cnt: br.cnt,
                                tables: dynamic,
                            }).tables
                        } else {
                            &dynamic
                        }
                    }
                } else {
                    dynamic = dynamic_tables(&mut br)?;
                    &dynamic
                };
                loop {
                    let sym = lit.decode(&mut br)? as usize;
                    if PREVIEW && br.overrun() {
                        return Err(InflateError::Truncated);
                    }
                    if sym < 256 {
                        if out.len() >= limit {
                            return Err(InflateError::TooLong);
                        }
                        out.push(sym as u8);
                    } else if sym == 256 {
                        break;
                    } else {
                        let li = sym - 257;
                        if li >= 29 {
                            return Err(InflateError::BadCode);
                        }
                        let len = LBASE[li] as usize + br.bits(LEXT[li] as u32) as usize;
                        let ds = dist.decode(&mut br)? as usize;
                        if ds >= 30 {
                            return Err(InflateError::BadCode);
                        }
                        let d = DBASE[ds] as usize + br.bits(DEXT[ds] as u32) as usize;
                        if PREVIEW && br.overrun() {
                            return Err(InflateError::Truncated);
                        }
                        if d > out.len() || d > window {
                            return Err(InflateError::BadDistance);
                        }
                        if out.len() + len > limit {
                            return Err(InflateError::TooLong);
                        }
                        let start = out.len() - d;
                        let mut left = len;
                        while left > 0 {
                            let n = left.min(out.len() - start);
                            out.extend_from_within(start..start + n);
                            left -= n;
                        }
                    }
                    if br.overrun() {
                        return Err(InflateError::Truncated);
                    }
                }
            }
            _ => return Err(InflateError::BadBlockType),
        }
        if br.overrun() {
            return Err(InflateError::Truncated);
        }
        if last == 1 {
            break;
        }
    }
    let p = br.align();
    let _ = br.consumed_bytes();
    if p + 4 > src.len() {
        return Err(InflateError::Truncated);
    }
    let want = u32::from_be_bytes([src[p], src[p + 1], src[p + 2], src[p + 3]]);
    if adler32(out) != want {
        return Err(InflateError::Adler);
    }
    Ok(p + 4)
}

pub(crate) fn dynamic_tables(br: &mut Bits) -> Result<(Huff, Huff), InflateError> {
    const ORDER: [usize; 19] = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];
    let hlit = br.bits(5) as usize + 257;
    let hdist = br.bits(5) as usize + 1;
    let hclen = br.bits(4) as usize + 4;
    if hlit > 286 || hdist > 30 {
        return Err(InflateError::BadTable);
    }
    let mut cl = [0u8; 19];
    for &o in ORDER.iter().take(hclen) {
        cl[o] = br.bits(3) as u8;
    }
    let clh = Huff::<7>::new(&cl, false)?;
    let mut lengths = vec![0u8; hlit + hdist];
    let mut i = 0;
    while i < hlit + hdist {
        let sym = clh.decode(br)?;
        match sym {
            0..=15 => {
                lengths[i] = sym as u8;
                i += 1;
            }
            16 => {
                if i == 0 {
                    return Err(InflateError::BadTable);
                }
                let prev = lengths[i - 1];
                let n = 3 + br.bits(2) as usize;
                if i + n > lengths.len() {
                    return Err(InflateError::BadTable);
                }
                lengths[i..i + n].fill(prev);
                i += n;
            }
            17 | 18 => {
                let n = if sym == 17 { 3 + br.bits(3) as usize } else { 11 + br.bits(7) as usize };
                if i + n > lengths.len() {
                    return Err(InflateError::BadTable);
                }
                i += n;
            }
            _ => return Err(InflateError::BadTable),
        }
    }
    if lengths[256] == 0 {
        return Err(InflateError::BadTable);
    }
    let lit = Huff::new(&lengths[..hlit], false)?;
    let dist = Huff::new(&lengths[hlit..], true)?;
    Ok((lit, dist))
}
