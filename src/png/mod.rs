mod associated;
mod bursts;
mod copy_tail;
mod erasures;
mod extra_recovery;
mod five_bytes;
mod lengths;
mod lost_payload;
mod local_copy;
mod literal_gap;
mod literal_repair;
mod packed_fill;
mod paired_bytes;
mod paired_literals;
mod row_evidence;
mod sample_plane;
mod table_fill;
pub(crate) mod deep;
pub(crate) mod diagnose;
pub(crate) mod header_fill;
pub mod inflate;
pub(crate) mod salvage;
mod scattered;
pub(crate) mod structure;
mod token_index;
mod truncated;
pub(crate) mod byte_repair;
mod byte_scan;
use inflate::zlib_decompress;

pub const SIGNATURE: [u8; 8] = [0x89, b'P', b'N', b'G', 0x0D, 0x0A, 0x1A, 0x0A];

const PAIR_SEARCH_MAX: usize = 1 << 20;
const UNVALIDATED_PAIR_MAX_BITS: usize = 2900;
const MAX_PAIR_CANDIDATES: usize = 4096;
const INFLATE_LIMIT: usize = 1 << 31;

fn crc_tables() -> &'static [[u32; 256]; 8] {
    use std::sync::OnceLock;
    static T: OnceLock<[[u32; 256]; 8]> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = [[0u32; 256]; 8];
        for n in 0..256u32 {
            let mut c = n;
            for _ in 0..8 {
                c = if c & 1 != 0 { 0xEDB8_8320 ^ (c >> 1) } else { c >> 1 };
            }
            t[0][n as usize] = c;
        }
        for n in 0..256 {
            let mut c = t[0][n];
            for k in 1..8 {
                c = t[0][(c & 0xFF) as usize] ^ (c >> 8);
                t[k][n] = c;
            }
        }
        t
    })
}

pub(crate) fn crc_update(mut c: u32, data: &[u8]) -> u32 {
    let t = crc_tables();
    let mut chunks = data.chunks_exact(8);
    for ch in &mut chunks {
        let lo = c ^ u32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]);
        let hi = u32::from_le_bytes([ch[4], ch[5], ch[6], ch[7]]);
        c = t[7][(lo & 0xFF) as usize]
            ^ t[6][((lo >> 8) & 0xFF) as usize]
            ^ t[5][((lo >> 16) & 0xFF) as usize]
            ^ t[4][(lo >> 24) as usize]
            ^ t[3][(hi & 0xFF) as usize]
            ^ t[2][((hi >> 8) & 0xFF) as usize]
            ^ t[1][((hi >> 16) & 0xFF) as usize]
            ^ t[0][(hi >> 24) as usize];
    }
    for &b in chunks.remainder() {
        c = t[0][((c ^ b as u32) & 0xFF) as usize] ^ (c >> 8);
    }
    c
}

pub fn crc32(data: &[u8]) -> u32 {
    crc_update(0xFFFF_FFFF, data) ^ 0xFFFF_FFFF
}

#[inline(always)]
fn zero_byte(r: u32) -> u32 {
    crc_tables()[0][(r & 0xFF) as usize] ^ (r >> 8)
}

fn for_each_syndrome(len: usize, mut f: impl FnMut(usize, u32)) {
    let t = crc_tables();
    for k in 0..32 {
        f(len * 8 + k, 1u32 << (31 - k));
    }
    let mut regs: [u32; 8] = std::array::from_fn(|b| t[0][(0x80u32 >> b) as usize]);
    for d in 0..len {
        let j = len - 1 - d;
        for (b, r) in regs.iter().enumerate() {
            f(j * 8 + b, *r);
        }
        for r in regs.iter_mut() {
            *r = zero_byte(*r);
        }
    }
}

#[derive(Clone, Debug)]
pub struct Chunk {
    pub offset: usize,
    pub length: usize,
    pub ctype: [u8; 4],
}

impl Chunk {
    pub fn data_range(&self) -> std::ops::Range<usize> {
        self.offset + 8..self.offset + 8 + self.length
    }
    pub fn crc_range(&self) -> std::ops::Range<usize> {
        self.offset + 4..self.offset + 8 + self.length
    }
    pub fn crc_offset(&self) -> usize {
        self.offset + 8 + self.length
    }
    pub fn end(&self) -> usize {
        self.offset + 12 + self.length
    }
    pub fn name(&self) -> String {
        self.ctype.iter().map(|&b| if b.is_ascii_graphic() { b as char } else { '?' }).collect()
    }
}

fn be32(d: &[u8], o: usize) -> u32 {
    u32::from_be_bytes([d[o], d[o + 1], d[o + 2], d[o + 3]])
}

fn type_ok(t: &[u8]) -> bool {
    t.iter().all(|b| b.is_ascii_alphabetic()) && t[2].is_ascii_uppercase()
}

fn crc_ok(d: &[u8], c: &Chunk) -> bool {
    crc32(&d[c.crc_range()]) == be32(d, c.crc_offset())
}

fn header_loose(d: &[u8], o: usize) -> bool {
    o + 12 <= d.len() && {
        let len = be32(d, o) as usize;
        len <= 0x7FFF_FFFF && o + 12 + len <= d.len()
    }
}

fn header_plausible(d: &[u8], o: usize) -> bool {
    if o + 12 > d.len() {
        return false;
    }
    let len = be32(d, o) as usize;
    len <= 0x7FFF_FFFF && o + 12 + len <= d.len() && type_ok(&d[o + 4..o + 8])
}

#[derive(Clone, Debug)]
pub struct Fix {
    pub chunk: String,
    pub offset: usize,
    pub flips: Vec<(usize, u8)>,
    pub how: String,
}

#[derive(Clone, Debug, Default)]
pub struct PngReport {
    pub fixes: Vec<Fix>,
    pub problems: Vec<String>,
    pub valid: bool,
    pub was_valid: bool,
}

#[derive(Clone, Copy, Debug)]
struct Ihdr {
    width: u32,
    height: u32,
    depth: u8,
    color: u8,
    interlace: u8,
}

fn parse_ihdr(d: &[u8]) -> Option<Ihdr> {
    if d.len() != 13 {
        return None;
    }
    let (width, height) = (be32(d, 0), be32(d, 4));
    let (depth, color, comp, filter, interlace) = (d[8], d[9], d[10], d[11], d[12]);
    let depth_ok = match color {
        0 => matches!(depth, 1 | 2 | 4 | 8 | 16),
        3 => matches!(depth, 1 | 2 | 4 | 8),
        2 | 4 | 6 => matches!(depth, 8 | 16),
        _ => false,
    };
    if width == 0 || height == 0 || width > 0x7FFF_FFFF || height > 0x7FFF_FFFF || !depth_ok || comp != 0 || filter != 0 || interlace > 1 {
        return None;
    }
    Some(Ihdr { width, height, depth, color, interlace })
}

impl Ihdr {
    fn channels(&self) -> u64 {
        match self.color {
            0 | 3 => 1,
            2 => 3,
            4 => 2,
            _ => 4,
        }
    }
    fn bits_pp(&self) -> u64 {
        self.channels() * self.depth as u64
    }
    fn passes(&self) -> Vec<(u64, u64)> {
        let (w, h) = (self.width as u64, self.height as u64);
        if self.interlace == 0 {
            return vec![(w, h)];
        }
        const P: [(u64, u64, u64, u64); 7] = [(0, 0, 8, 8), (4, 0, 8, 8), (0, 4, 4, 8), (2, 0, 4, 4), (0, 2, 2, 4), (1, 0, 2, 2), (0, 1, 1, 2)];
        P.iter()
            .map(|&(x0, y0, dx, dy)| ((w + dx - 1 - x0) / dx, (h + dy - 1 - y0) / dy))
            .filter(|&(pw, ph)| pw > 0 && ph > 0)
            .collect()
    }
    fn raw_size(&self) -> u64 {
        let b = self.bits_pp();
        self.passes().iter().map(|&(pw, ph)| ph * (1 + (pw * b).div_ceil(8))).sum()
    }
    fn check_raw(&self, raw: &[u8]) -> bool {
        if raw.len() as u64 != self.raw_size() {
            return false;
        }
        let b = self.bits_pp();
        let mut o = 0usize;
        for (pw, ph) in self.passes() {
            let row = 1 + (pw * b).div_ceil(8) as usize;
            for _ in 0..ph {
                if raw[o] > 4 {
                    return false;
                }
                o += row;
            }
        }
        true
    }
}

pub struct PngRepairer {
    pub data: Vec<u8>,
    pub verbose: bool,
    report: PngReport,
}

impl PngRepairer {
    pub fn new(data: Vec<u8>, verbose: bool) -> Self {
        PngRepairer { data, verbose, report: PngReport::default() }
    }

    fn log(&self, msg: impl FnOnce() -> String) {
        if self.verbose {
            eprintln!("{}", msg());
        }
    }

    fn flip(&mut self, (rb, bit): (usize, u8)) {
        self.data[rb] ^= 0x80 >> bit;
    }

    fn walk(&mut self) -> (Vec<Chunk>, bool) {
        let mut chunks = Vec::new();
        let mut o = 8usize;
        loop {
            if o == self.data.len() {
                return (chunks, false);
            }
            if o + 12 > self.data.len() {
                self.report.problems.push(format!("truncated chunk header at {o}"));
                return (chunks, false);
            }
            let len = be32(&self.data, o) as usize;
            let mut c = Chunk { offset: o, length: len, ctype: self.data[o + 4..o + 8].try_into().unwrap() };
            let fits = len <= 0x7FFF_FFFF && o + 12 + len <= self.data.len();
            let at_end = |c: &Chunk, d: &[u8]| c.ctype == *b"IEND" || d.len() == c.end();
            if !(fits && crc_ok(&self.data, &c)) {
                let next_strict = fits && (at_end(&c, &self.data) || header_plausible(&self.data, c.end()));
                if fits && next_strict && self.syndrome_fixable(&c) {
                } else if let Some(fixed) = self.repair_length(o) {
                    c = fixed;
                } else if fits && (at_end(&c, &self.data) || header_loose(&self.data, c.end())) {
                } else {
                    let why = if fits { "is not followed by a valid chunk" } else { "runs past the end of the file" };
                    self.report.problems.push(format!("chunk at {o} {why}"));
                    return (chunks, false);
                }
            }
            o = c.end();
            let iend = c.ctype == *b"IEND";
            chunks.push(c);
            if iend {
                return (chunks, true);
            }
        }
    }

    fn syndrome_fixable(&self, c: &Chunk) -> bool {
        self.single_flip(c).is_some()
    }

    fn single_flip(&self, c: &Chunk) -> Option<(usize, u8)> {
        let msg = &self.data[c.crc_range()];
        let s = crc32(msg) ^ be32(&self.data, c.crc_offset());
        if s == 0 {
            return None;
        }
        let mut found = None;
        for_each_syndrome(msg.len(), |p, syn| {
            if syn == s && found.is_none() {
                found = Some(p);
            }
        });
        found.map(|p| (c.offset + 4 + p / 8, (p % 8) as u8))
    }

    fn repair_length(&mut self, o: usize) -> Option<Chunk> {
        let old = be32(&self.data, o) as usize;
        let ctype: [u8; 4] = self.data[o + 4..o + 8].try_into().unwrap();
        let mut exact = Vec::new();
        let mut with_flip = Vec::new();
        for k in 0..32 {
            let len = old ^ (1usize << k);
            if len > 0x7FFF_FFFF || o + 12 + len > self.data.len() {
                continue;
            }
            let c = Chunk { offset: o, length: len, ctype };
            let after = c.end();
            if !(ctype == *b"IEND" && len == 0 || after == self.data.len() || header_plausible(&self.data, after)) {
                continue;
            }
            if crc_ok(&self.data, &c) {
                exact.push((k, c));
            } else if let Some(f) = self.single_flip(&c) {
                with_flip.push((k, c, f));
            }
        }
        let byte_bit = |k: usize| (o + 3 - k / 8, (7 - k % 8) as u8);
        if exact.len() == 1 {
            let (k, c) = exact.pop().unwrap();
            let f = byte_bit(k);
            self.flip(f);
            self.log(|| format!("{}: length field bit restored ({} -> {})", c.name(), old, c.length));
            self.report.fixes.push(Fix { chunk: c.name(), offset: o, flips: vec![f], how: "length field (CRC match)".into() });
            return Some(c);
        }
        if exact.is_empty() && with_flip.len() == 1 {
            let (k, c, g) = with_flip.pop().unwrap();
            let f = byte_bit(k);
            self.flip(f);
            self.log(|| format!("{}: length field bit restored ({} -> {}), data bit pending", c.name(), old, c.length));
            self.report.fixes.push(Fix { chunk: c.name(), offset: o, flips: vec![f], how: "length field (CRC after one more fix)".into() });
            let _ = g;
            return Some(c);
        }
        None
    }

    fn ty(&self, c: &Chunk) -> [u8; 4] {
        self.data[c.offset + 4..c.offset + 8].try_into().unwrap()
    }

    fn name(&self, c: &Chunk) -> String {
        Chunk { ctype: self.ty(c), ..c.clone() }.name()
    }

    fn idat_stream(&self, chunks: &[Chunk]) -> Vec<u8> {
        let mut z = Vec::new();
        for c in chunks.iter().filter(|c| self.ty(c) == *b"IDAT") {
            z.extend_from_slice(&self.data[c.data_range()]);
        }
        z
    }

    fn ihdr(&self, chunks: &[Chunk]) -> Option<Ihdr> {
        let c = chunks.first().filter(|c| self.ty(c) == *b"IHDR")?;
        parse_ihdr(&self.data[c.data_range()])
    }

    fn image_ok(&self, chunks: &[Chunk]) -> bool {
        let Some(h) = self.ihdr(chunks) else { return false };
        let z = self.idat_stream(chunks);
        let limit = h.raw_size().min(INFLATE_LIMIT as u64) as usize;
        match zlib_decompress(&z, limit) {
            Ok(r) => r.consumed == z.len() && h.check_raw(&r.data),
            Err(_) => false,
        }
    }

    fn content_ok(&self, chunks: &[Chunk], idx: usize) -> Option<bool> {
        let c = &chunks[idx];
        let d = &self.data[c.data_range()];
        let ty = self.ty(c);
        if !type_ok(&ty) {
            return Some(false);
        }
        match &ty {
            b"IHDR" => Some(idx == 0 && parse_ihdr(d).is_some() && self.image_ok(chunks)),
            b"IDAT" => Some(self.image_ok(chunks)),
            b"IEND" => Some(d.is_empty()),
            b"PLTE" => Some(!d.is_empty() && d.len() % 3 == 0 && d.len() <= 768),
            b"zTXt" | b"iCCP" => {
                let Some(z) = d.iter().position(|&b| b == 0) else { return Some(false) };
                if !(1..=79).contains(&z) || z + 2 > d.len() || d[z + 1] != 0 {
                    return Some(false);
                }
                Some(zlib_decompress(&d[z + 2..], 64 << 20).is_ok_and(|r| r.consumed == d.len() - z - 2))
            }
            b"tEXt" => {
                let Some(z) = d.iter().position(|&b| b == 0) else { return Some(false) };
                Some((1..=79).contains(&z) && latin1_ok(&d[..z], true) && latin1_ok(&d[z + 1..], false))
            }
            b"iTXt" => {
                let Some(z) = d.iter().position(|&b| b == 0) else { return Some(false) };
                if !(1..=79).contains(&z) || z + 3 > d.len() {
                    return Some(false);
                }
                let (flag, method) = (d[z + 1], d[z + 2]);
                if flag > 1 || method != 0 {
                    return Some(false);
                }
                let rest = &d[z + 3..];
                let Some(a) = rest.iter().position(|&b| b == 0) else { return Some(false) };
                let Some(b) = rest[a + 1..].iter().position(|&b| b == 0) else { return Some(false) };
                let text = &rest[a + 1 + b + 1..];
                if flag == 1 {
                    Some(zlib_decompress(text, 64 << 20).is_ok_and(|r| r.consumed == text.len() && std::str::from_utf8(&r.data).is_ok()))
                } else {
                    Some(std::str::from_utf8(text).is_ok())
                }
            }
            b"gAMA" => Some(d.len() == 4),
            b"cHRM" => Some(d.len() == 32),
            b"sRGB" => Some(d.len() == 1 && d[0] <= 3),
            b"pHYs" => Some(d.len() == 9 && d[8] <= 1),
            b"tIME" => Some(
                d.len() == 7 && (1..=12).contains(&d[2]) && (1..=31).contains(&d[3]) && d[4] <= 23 && d[5] <= 59 && d[6] <= 60,
            ),
            b"bKGD" => Some(matches!(d.len(), 1 | 2 | 6)),
            _ => None,
        }
    }

    fn pair_candidates(&self, c: &Chunk) -> Option<Vec<[(usize, u8); 2]>> {
        let msg = &self.data[c.crc_range()];
        if msg.len() > PAIR_SEARCH_MAX {
            return None;
        }
        let s = crc32(msg) ^ be32(&self.data, c.crc_offset());
        let mut syn: Vec<(u32, u32)> = Vec::with_capacity(msg.len() * 8 + 32);
        for_each_syndrome(msg.len(), |p, x| syn.push((x, p as u32)));
        syn.sort_unstable();
        let mut out = Vec::new();
        for &(x, p) in &syn {
            let t = x ^ s;
            let lo = syn.partition_point(|e| e.0 < t);
            for &(y, q) in &syn[lo..] {
                if y != t {
                    break;
                }
                if q > p {
                    let raw = |p: u32| (c.offset + 4 + p as usize / 8, (p % 8) as u8);
                    out.push([raw(p), raw(q)]);
                    if out.len() > MAX_PAIR_CANDIDATES {
                        return None;
                    }
                }
            }
        }
        out.sort_unstable();
        Some(out)
    }

    pub fn repair(&mut self) -> (Vec<u8>, PngReport) {
        let original = self.data.clone();
        if self.data.len() >= 8 {
            let flips: Vec<(usize, u8)> =
                (0..64).filter(|&i| (self.data[i / 8] ^ SIGNATURE[i / 8]) & (0x80 >> (i % 8)) != 0).map(|i| (i / 8, (i % 8) as u8)).collect();
            if !flips.is_empty() && flips.len() <= 2 {
                for &f in &flips {
                    self.flip(f);
                }
                self.report.fixes.push(Fix { chunk: "signature".into(), offset: 0, flips, how: "fixed signature".into() });
            }
        }
        {
            let probe = PngRepairer::new(self.data.clone(), false);
            let mut p = probe;
            let (chunks, complete) = p.walk_readonly();
            self.report.was_valid = self.report.fixes.is_empty()
                && complete
                && chunks.iter().all(|c| crc_ok(&p.data, c))
                && p.image_ok(&chunks);
        }
        if self.report.was_valid {
            self.report.valid = true;
            return (self.data.clone(), std::mem::take(&mut self.report));
        }
        let (chunks, complete) = self.walk();
        if !complete {
            self.report.problems.push("chunk walk did not reach IEND".into());
        }
        let mut failing: Vec<usize> = Vec::new();
        let mut tentative: Vec<(usize, (usize, u8))> = Vec::new();
        for (i, c) in chunks.iter().enumerate() {
            if crc_ok(&self.data, c) {
                continue;
            }
            let Some(f) = self.single_flip(c) else {
                failing.push(i);
                continue;
            };
            self.flip(f);
            if is_image(&self.ty(c)) {
                tentative.push((i, f));
            } else if self.content_ok(&chunks, i) == Some(false) {
                self.flip(f);
                failing.push(i);
            } else {
                self.log(|| format!("{} at {}: 1-bit flip at byte {} bit {}", self.name(c), c.offset, f.0, f.1));
                let fix = Fix { chunk: self.name(c), offset: c.offset, flips: vec![f], how: "1-bit (CRC syndrome)".into() };
                self.report.fixes.push(fix);
            }
        }
        let image_failing = failing.iter().any(|&i| is_image(&self.ty(&chunks[i])));
        if !tentative.is_empty() {
            let verified = !image_failing && self.image_ok(&chunks);
            if verified || image_failing {
                let how = if verified { "1-bit (CRC syndrome + inflate)" } else { "1-bit (CRC syndrome)" };
                for &(i, f) in &tentative {
                    let c = &chunks[i];
                    self.log(|| format!("{} at {}: 1-bit flip at byte {} bit {}", self.name(c), c.offset, f.0, f.1));
                    self.report.fixes.push(Fix { chunk: self.name(c), offset: c.offset, flips: vec![f], how: how.into() });
                }
            } else {
                for &(i, f) in &tentative {
                    self.flip(f);
                    failing.push(i);
                }
                failing.sort_unstable();
            }
        }
        let image_failing_count = failing.iter().filter(|&&i| is_image(&self.ty(&chunks[i]))).count();
        for i in failing {
            let c = chunks[i].clone();
            if is_image(&self.ty(&c)) && image_failing_count > 1 {
                self.report.problems.push(format!(
                    "{} at {}: several image chunks are damaged beyond one flip; image data cannot be validated",
                    self.name(&c),
                    c.offset
                ));
                continue;
            }
            let Some(cands) = self.pair_candidates(&c) else {
                self.report.problems.push(format!("{} at {}: too large or too ambiguous for a two-flip search", c.name(), c.offset));
                continue;
            };
            let bits = (c.length + 4) * 8 + 32;
            let mut survivors: Vec<[(usize, u8); 2]> = Vec::new();
            let mut unvalidated = false;
            for pair in cands {
                self.flip(pair[0]);
                self.flip(pair[1]);
                let ok = match self.content_ok(&chunks, i) {
                    Some(v) => v,
                    None => {
                        unvalidated = true;
                        bits <= UNVALIDATED_PAIR_MAX_BITS
                    }
                };
                self.flip(pair[0]);
                self.flip(pair[1]);
                if ok {
                    survivors.push(pair);
                    if survivors.len() > 1 {
                        break;
                    }
                }
            }
            if survivors.len() == 1 {
                let pair = survivors[0];
                self.flip(pair[0]);
                self.flip(pair[1]);
                let how = if unvalidated { "2-bit (CRC, short chunk)" } else { "2-bit (CRC + content validation)" };
                self.log(|| format!("{} at {}: 2-bit flip at {:?}", self.name(&c), c.offset, pair));
                self.report.fixes.push(Fix { chunk: self.name(&c), offset: c.offset, flips: pair.to_vec(), how: how.into() });
            } else if survivors.len() > 1 {
                self.report.problems.push(format!("{} at {}: several two-flip repairs validate; left unchanged", self.name(&c), c.offset));
            } else {
                self.report.problems.push(format!("{} at {}: CRC mismatch not explained by one or two flips", self.name(&c), c.offset));
            }
        }
        let (chunks, complete) = self.walk_readonly();
        self.report.valid = complete && chunks.iter().all(|c| crc_ok(&self.data, c)) && self.image_ok(&chunks);
        if self.report.fixes.is_empty() {
            self.data = original;
        }
        (self.data.clone(), std::mem::take(&mut self.report))
    }

    fn walk_readonly(&mut self) -> (Vec<Chunk>, bool) {
        let mut chunks = Vec::new();
        let mut o = 8usize;
        if self.data.len() < 8 || self.data[..8] != SIGNATURE {
            return (chunks, false);
        }
        while o + 12 <= self.data.len() {
            let len = be32(&self.data, o) as usize;
            if len > 0x7FFF_FFFF || o + 12 + len > self.data.len() {
                return (chunks, false);
            }
            let c = Chunk { offset: o, length: len, ctype: self.data[o + 4..o + 8].try_into().unwrap() };
            o = c.end();
            let iend = c.ctype == *b"IEND";
            chunks.push(c);
            if iend {
                return (chunks, true);
            }
        }
        (chunks, false)
    }
}

fn is_image(t: &[u8; 4]) -> bool {
    t == b"IDAT" || t == b"IHDR"
}

fn latin1_ok(s: &[u8], keyword: bool) -> bool {
    if keyword {
        s.iter().all(|&b| (32..=126).contains(&b) || b >= 161) && s.first() != Some(&b' ') && s.last() != Some(&b' ')
    } else {
        s.iter().all(|&b| b == b'\n' || (32..=126).contains(&b) || b >= 160)
    }
}

pub(crate) fn reseal(data: &[u8]) -> Option<(Vec<u8>, String)> {
    let mut r = PngRepairer::new(data.to_vec(), false);
    let (chunks, complete) = r.walk_readonly();
    if !complete || !r.image_ok(&chunks) {
        return None;
    }
    let mut names = Vec::new();
    for (i, c) in chunks.iter().enumerate().filter(|(_, c)| !crc_ok(data, c)) {
        if c.ctype[0] & 32 == 0 || r.content_ok(&chunks, i) == Some(false) {
            return None;
        }
        let sum = crc32(&r.data[c.offset + 4..c.crc_offset()]);
        let at = c.crc_offset();
        r.data[at..at + 4].copy_from_slice(&sum.to_be_bytes());
        names.push(c.name());
    }
    (!names.is_empty()).then(|| (r.data, names.join(", ")))
}

pub fn repair_bytes(data: &[u8], verbose: bool) -> (Vec<u8>, PngReport) {
    PngRepairer::new(data.to_vec(), verbose).repair()
}

pub fn signature_distance(data: &[u8]) -> u32 {
    if data.len() < 8 {
        return 64;
    }
    (0..8).map(|i| (data[i] ^ SIGNATURE[i]).count_ones()).sum()
}
