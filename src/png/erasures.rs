use super::{
    be32, byte_repair, crc_ok, crc_tables, crc_update, header_loose, inflate, parse_ihdr, Chunk,
    Ihdr, SIGNATURE,
};
use std::ops::Range;

const MAX_STREAM: usize = 8 << 20;
const MAX_RAW: usize = 32 << 20;
const MAX_FILE: usize = 32 << 20;
const MAX_RUNS: usize = 6;
const MAX_WORK: usize = 512 << 20;

pub(super) struct Checksum {
    prefix: u32,
    required: u32,
    undo: [u32; 256],
}

impl Checksum {
    pub(super) fn new(data: &[u8], chunk: &Chunk, hole: &Range<usize>) -> Self {
        let mut undo = [0; 256];
        for (i, &v) in crc_tables()[0].iter().enumerate() {
            undo[(v >> 24) as usize] = (v << 8) | i as u32;
        }
        let mut required = !be32(data, chunk.crc_offset());
        for &b in data[hole.end..chunk.crc_offset()].iter().rev() {
            required = (required << 8) ^ undo[(required >> 24) as usize] ^ u32::from(b);
        }
        let prefix = crc_update(u32::MAX, &data[chunk.crc_range().start..hole.start]);
        Self {
            prefix,
            required,
            undo,
        }
    }

    fn rewind(&self, mut state: u32, bytes: &[u8]) -> u32 {
        for &b in bytes.iter().rev() {
            state = (state << 8) ^ self.undo[(state >> 24) as usize] ^ u32::from(b);
        }
        state
    }

    pub(super) fn fill(&self, bytes: &mut [u8], i: usize) {
        let before = crc_update(self.prefix, &bytes[..i]);
        let after = self.rewind(self.required, &bytes[i + 4..]);
        bytes[i..i + 4].copy_from_slice(&(before ^ self.rewind(after, &[0; 4])).to_le_bytes());
    }
}

struct Stored {
    delta_a: i64,
    delta_b: i64,
}
impl Stored {
    fn new(stream: &[u8], hole: &Range<usize>) -> Option<Self> {
        if hole.start < 7 || stream.len() < 11 || hole.end > stream.len() - 4 || stream[2] & 7 != 1
        {
            return None;
        }
        let n = stream.len() - 11;
        if n > 65535
            || u16::from_le_bytes([stream[3], stream[4]]) as usize != n
            || u16::from_le_bytes([stream[5], stream[6]]) != !(n as u16)
        {
            return None;
        }
        let observed = inflate::adler32(&stream[7..7 + n]);
        let expected = be32(stream, 7 + n);
        let mut a = i64::from((observed & 65535) as u16) - i64::from((expected & 65535) as u16);
        let mut b = i64::from(observed >> 16) - i64::from(expected >> 16);
        for i in hole.clone() {
            a -= i64::from(stream[i]);
            b -= (n + 7 - i) as i64 * i64::from(stream[i]);
        }
        b -= (n + 7 - hole.end) as i64 * a;
        Some(Self {
            delta_a: a,
            delta_b: b,
        })
    }

    fn fits(&self, patch: &[u8]) -> bool {
        let mut a = self.delta_a;
        let mut b = self.delta_b;
        for (i, &v) in patch.iter().enumerate() {
            a += i64::from(v);
            b += (patch.len() - i) as i64 * i64::from(v);
        }
        a % 65521 == 0 && b % 65521 == 0
    }
}

fn literal(value: u8) -> (u64, usize) {
    let (code, bits) = if value < 144 {
        (48 + u64::from(value), 8)
    } else {
        (256 + u64::from(value), 9)
    };
    (code.reverse_bits() >> (64 - bits), bits)
}

struct Search<'a> {
    data: &'a [u8],
    z: Vec<u8>,
    image: Ihdr,
    raw: usize,
    work: usize,
    winner: Option<Vec<u8>>,
    veto: &'a mut Option<&'static str>,
}
struct Gap {
    crc: Checksum,
    stored: Option<Stored>,
    range: Range<usize>,
    file: Range<usize>,
}
impl Search<'_> {
    fn charge(&mut self, cost: usize) -> Option<()> {
        self.work = self.work.checked_sub(cost)?;
        Some(())
    }
    fn consider(&mut self, gap: &Gap, patch: &[u8]) -> Option<()> {
        if self
            .winner
            .as_ref()
            .is_some_and(|w| &w[gap.file.clone()] == patch)
        {
            return Some(());
        }
        if gap.stored.as_ref().is_some_and(|s| !s.fits(patch)) {
            return Some(());
        }
        if self.charge(self.raw + self.z.len() + 1024).is_none() {
            if gap.stored.is_some() {
                *self.veto = Some("PNG erasure search stopped before validating a checksum match");
            }
            return None;
        }
        self.z[gap.range.clone()].copy_from_slice(patch);
        let Ok(inflated) = inflate::zlib_decompress(&self.z, self.raw) else {
            return Some(());
        };
        if inflated.consumed != self.z.len() || !self.image.check_raw(&inflated.data) {
            return Some(());
        }
        if self.charge(self.data.len() + self.raw).is_none() {
            *self.veto = Some("PNG erasure search stopped before validating a matching stream");
            return None;
        }
        let mut file = self.data.to_vec();
        file[gap.file.clone()].copy_from_slice(patch);
        if byte_repair::valid(&file) {
            if self.winner.replace(file).is_some() {
                *self.veto = Some("multiple PNG erasure repairs validated");
                return None;
            }
            *self.veto = Some("PNG erasure search stopped before uniqueness was established");
        }
        Some(())
    }

    fn paired(&mut self, gap: &Gap) -> Option<()> {
        let n = gap.range.len();
        let free = 8 * (n - 4);
        let prior = self.z[gap.range.start - 1];
        let following = self.z[gap.range.end];
        for phase in 0..16 {
            let mut fixed = 0u32;
            let mut bits = [0u32; 16];
            let mut count = 0;
            let mut check = 0u64;
            let mut exterior = 0u64;
            for j in 0..8 * n {
                if (phase + j) % 16 < 8 {
                    check |= 1 << j;
                    if j + 8 >= 8 * n {
                        exterior |= u64::from(following & (1 << (j + 8 - 8 * n))) << (8 * n - 8);
                    }
                    if j < free {
                        bits[count] = 1u32 << j;
                        if j + 8 < free {
                            bits[count] |= 1u32 << (j + 8);
                        }
                        count += 1;
                    }
                } else if j < 8 {
                    fixed |= u32::from(prior & (1 << j));
                }
            }
            let complete = |prefix: u32| {
                let mut bytes = [0u8; 8];
                bytes[..4].copy_from_slice(&prefix.to_le_bytes());
                gap.crc.fill(&mut bytes[..n], n - 4);
                u64::from_le_bytes(bytes)
            };
            let base = complete(fixed);
            let deltas = bits.map(|mask| complete(fixed ^ mask) ^ base);
            let mut word = base;
            for i in 0..1u32 << count {
                if i != 0 {
                    word ^= deltas[i.trailing_zeros() as usize];
                }
                if (word ^ (word >> 8) ^ exterior) & check == 0 {
                    self.consider(gap, &word.to_le_bytes()[..n])?;
                }
            }
        }
        Some(())
    }

    fn stored(&mut self, gap: &Gap) -> Option<()> {
        let n = gap.range.len();
        let mut candidate = [0; 8];
        let patch = &mut candidate[..n];
        for i in 7..=self.z.len() - n {
            if i < gap.range.end && i + n - 4 > gap.range.start {
                continue;
            }
            patch[..n - 4].copy_from_slice(&self.z[i..i + n - 4]);
            gap.crc.fill(patch, n - 4);
            self.consider(gap, patch)?;
            patch[4..].copy_from_slice(&self.z[i..i + n - 4]);
            gap.crc.fill(patch, 0);
            self.consider(gap, patch)?;
        }
        Some(())
    }

    fn ramps(&mut self, gap: &Gap) -> Option<()> {
        if self.z[2] & 7 != 3 || self.z.len() > 4096 || self.raw > 8192 || gap.range.start <= 2 {
            return Some(());
        }
        let n = gap.range.len();
        let width = 8 * (n - 4);
        let prefix = inflate::zlib_prefix(&self.z[..gap.range.start], self.raw);
        let Some(&last) = prefix.last() else {
            return Some(());
        };
        let mut patch = [0u8; 8];
        let patch = &mut patch[..n];
        let before = self.z[gap.range.start - 1];
        for delta in 0..=255u8 {
            let mut code = 0u64;
            let mut len = 0;
            let mut v = last;
            while len < width + 8 {
                v = v.wrapping_add(delta);
                let (word, bits) = literal(v);
                code |= word << len;
                len += bits;
            }
            for skip in 0..=8 {
                if skip != 0 && code & ((1 << skip) - 1) != u64::from(before) >> (8 - skip) {
                    continue;
                }
                patch[..n - 4].copy_from_slice(&(code >> skip).to_le_bytes()[..n - 4]);
                gap.crc.fill(patch, n - 4);
                self.consider(gap, patch)?;
            }
        }
        let mut slopes = [0usize; 256];
        for group in prefix.windows(4) {
            let step = group[1].wrapping_sub(group[0]);
            if step != 0 && group.windows(2).all(|p| p[1].wrapping_sub(p[0]) == step) {
                slopes[step as usize] += 1;
            }
        }
        let following =
            u64::from(self.z[gap.range.end]) | (u64::from(self.z[gap.range.end + 1]) << 8);
        let mut tails = vec![(0, 0u64)];
        for v in 0..=255u8 {
            let (word, bits) = literal(v);
            for k in 1..=3 {
                if (following & ((1 << (bits - k)) - 1)) == word >> k {
                    tails.push((k, word & ((1 << k) - 1)));
                }
            }
        }
        let mut steps: Vec<_> = (1..256).filter(|&d| slopes[d] > 0).collect();
        steps.sort_by_key(|&d| std::cmp::Reverse(slopes[d]));
        for &step in steps.iter().take(3) {
            for end in 0..=255u8 {
                let mut sequence = 0u64;
                let mut bits = 0;
                let mut value = end;
                while bits < width {
                    let (word, len) = literal(value);
                    sequence = (sequence << len) | word;
                    bits += len;
                    value = value.wrapping_sub(step as u8);
                }
                for &(k, tail) in &tails {
                    let suffix = (sequence >> (bits - width + k)) | (tail << (width - k));
                    patch[4..].copy_from_slice(&suffix.to_le_bytes()[..n - 4]);
                    gap.crc.fill(patch, 0);
                    self.consider(gap, patch)?;
                }
            }
        }
        Some(())
    }

    fn gap(&mut self, gap: &Gap) -> Option<()> {
        let n = gap.range.len();
        let exhaustive = n <= 6
            && (gap.stored.is_some()
                || self.work / (self.raw + self.z.len() + 1024) >= 1 << (8 * (n - 4)));
        if exhaustive {
            let mut patch = [0u8; 6];
            for prefix in 0..(1u32 << (8 * (n - 4))) {
                patch[..n - 4].copy_from_slice(&prefix.to_le_bytes()[..n - 4]);
                gap.crc.fill(&mut patch[..n], n - 4);
                self.consider(gap, &patch[..n])?;
            }
        } else {
            self.paired(gap)?;
            if gap.stored.is_some() {
                self.stored(gap)?;
            } else {
                self.ramps(gap)?;
            }
        }
        self.z[gap.range.clone()].copy_from_slice(&self.data[gap.file.clone()]);
        Some(())
    }
}

fn search(data: &[u8], veto: &mut Option<&'static str>) -> Option<Vec<u8>> {
    if data.len() > MAX_FILE || !data.starts_with(&SIGNATURE) || data.get(12..16) != Some(b"IHDR") {
        return None;
    }
    let image = parse_ihdr(data.get(16..29)?)?;
    if u64::from(image.height) * u64::from(image.width) > MAX_RAW as u64 * 8
        || image.raw_size() > MAX_RAW as u64
    {
        return None;
    }
    let raw = image.raw_size() as usize;
    let mut bad = None;
    let mut pos = 8;
    let mut z = Vec::new();
    let mut records = 0;
    while pos < data.len() {
        records += 1;
        if records > 131072 || !header_loose(data, pos) {
            return None;
        }
        let c = Chunk {
            offset: pos,
            length: be32(data, pos) as usize,
            ctype: data[pos + 4..pos + 8].try_into().ok()?,
        };
        if !crc_ok(data, &c) {
            if &c.ctype != b"IDAT" || bad.is_some() {
                return None;
            }
            bad = Some((c.clone(), z.len()));
        }
        if &c.ctype == b"IDAT" {
            if z.len() + c.length > MAX_STREAM {
                return None;
            }
            z.extend_from_slice(&data[c.data_range()]);
        }
        pos = c.end();
    }
    let (chunk, offset) = bad?;
    if z.len() < 8 {
        return None;
    }
    let body = chunk.data_range();
    let mut holes = Vec::new();
    let mut i = body.start;
    while i < body.end {
        let from = i;
        let value = data[i];
        i += 1;
        if !matches!(value, 0 | 255) {
            continue;
        }
        while i < body.end && data[i] == value {
            i += 1;
        }
        if !(5..=8).contains(&(i - from)) {
            continue;
        }
        let start = offset + from - body.start;
        let end = start + i - from;
        if start < 2 || end > z.len() - 4 {
            continue;
        }
        if holes.len() == MAX_RUNS {
            return None;
        }
        holes.push((from..i, start..end));
    }
    if holes.is_empty() {
        return None;
    }
    if inflate::zlib_decompress(&z, raw)
        .is_ok_and(|r| r.consumed == z.len() && image.check_raw(&r.data))
    {
        return None;
    }
    let mut probe = Search {
        data,
        z,
        image,
        raw,
        work: MAX_WORK,
        winner: None,
        veto,
    };
    for (file, range) in holes {
        let stored = Stored::new(&probe.z, &range);
        let crc = Checksum::new(data, &chunk, &file);
        probe.gap(&Gap {
            crc,
            stored,
            range,
            file,
        })?;
    }
    *probe.veto = None;
    probe.winner
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    let mut veto = None;
    let winner = search(data, &mut veto);
    veto.map_or(Ok(winner), Err)
}
