use super::{
    be32, byte_repair,
    copy_tail::{alphabet, Code},
    crc_update,
    inflate::{self, Bits, Huff},
    lost_payload::{self, Missing},
    parse_ihdr,
};
use std::ops::Range;

const MOD: i64 = 65521;
const LIMIT: &str = "PNG literal gap search exceeded its work limit";
const CONFLICT: &str = "multiple PNG literal gap repairs validated";
type ResultOf<T> = Result<T, &'static str>;

fn position(b: &Bits<'_>) -> usize {
    b.pos * 8 - b.cnt as usize
}

fn prefix(z: &[u8], raw: usize) -> Option<(Huff, Vec<u8>, usize)> {
    if z.len() < 4
        || z[2] != 5
        || z[0] & 15 != 8
        || z[0] >> 4 > 7
        || z[1] & 32 != 0
        || u16::from_be_bytes([z[0], z[1]]) % 31 != 0
    {
        return None;
    }
    let mut bits = Bits::new(z, 2);
    bits.bits(3);
    let (h, _) = inflate::dynamic_tables(&mut bits).ok()?;
    let mut out = Vec::new();
    while !bits.overrun() && out.len() < raw {
        let p = position(&bits);
        let sym = h.decode(&mut bits);
        if bits.overrun() {
            return Some((h, out, 8 * z.len() - p));
        }
        out.push(u8::try_from(sym.ok()?).ok()?);
    }
    None
}

fn suffix(h: &Huff, z: &[u8], skip: usize, limit: usize) -> Option<Vec<u8>> {
    let mut bits = Bits::new(z, 0);
    bits.bits(skip as u32);
    let mut out = Vec::new();
    while out.len() < limit {
        let sym = h.decode(&mut bits).ok()?;
        if bits.overrun() {
            return None;
        }
        if sym == 256 {
            return (position(&bits).div_ceil(8) == z.len()).then_some(out);
        }
        out.push(u8::try_from(sym).ok()?);
    }
    None
}

struct Rows {
    stride: usize,
    channels: usize,
    gap: Range<usize>,
}

impl Rows {
    fn predict(&self, raw: &[u8], pitch: usize) -> Option<Vec<u8>> {
        let row = |j: usize| &raw[j * self.stride..(j + 1) * self.stride];
        let mut strong = 0;
        let mut exceptions = 0;
        let mut filled = raw.to_vec();
        for phase in 0..pitch {
            let sites = (phase..raw.len() / self.stride).step_by(pitch);
            let intact = sites.clone().filter(|&j| {
                (j + 1) * self.stride <= self.gap.start || j * self.stride >= self.gap.end
            });
            let (mut vote, mut balance) = (0, 0);
            for j in intact.clone() {
                if balance == 0 {
                    vote = j;
                }
                if row(j) == row(vote) {
                    balance += 1;
                } else {
                    balance -= 1;
                }
            }
            let count = intact.clone().count();
            let agree = intact.filter(|&j| row(j) == row(vote)).count();
            if 2 * agree <= count {
                return None;
            }
            strong += usize::from(agree >= 2);
            exceptions += count - agree;
            for j in sites {
                let start = j * self.stride;
                if start >= self.gap.end || start + self.stride <= self.gap.start {
                    continue;
                }
                for (i, &v) in row(vote).iter().enumerate() {
                    if !self.gap.contains(&(start + i)) && raw[start + i] != v {
                        return None;
                    }
                    filled[start + i] = v;
                }
            }
        }
        (strong * 4 >= 3 * pitch && exceptions * 10 <= raw.len() / self.stride).then_some(filled)
    }

    fn pair(&self, raw: &[u8]) -> Option<(usize, usize)> {
        if self.channels != 4 {
            return Some((0, 0));
        }
        let mut pair = None;
        for a in 0..3 {
            for b in a + 1..4 {
                if raw
                    .chunks_exact(self.stride)
                    .all(|line| line[1..].chunks_exact(4).all(|p| p[a] == p[b]))
                    && pair.replace((a, b)).is_some()
                {
                    return None;
                }
            }
        }
        pair
    }
}

struct Baseline {
    offsets: Vec<usize>,
    bytes: Vec<u8>,
    states: Vec<u32>,
}

impl Baseline {
    fn new(samples: &[u8], codes: &[Code; 256], bytes: &[u8]) -> Self {
        let mut offsets = vec![0];
        let mut n = 0;
        for &v in samples {
            n += codes[v as usize].len;
            offsets.push(n);
        }
        let mut crc = crc_update(u32::MAX, b"IDAT");
        let mut states = vec![crc];
        for v in bytes {
            crc = crc_update(crc, std::slice::from_ref(v));
            states.push(crc);
        }
        Self {
            offsets,
            bytes: bytes.to_vec(),
            states,
        }
    }

    fn possible(
        &self,
        codes: &[Code; 256],
        left: usize,
        at: usize,
        samples: &[u8],
        stride: usize,
        w: usize,
        pixel: &[u8],
    ) -> bool {
        let Some(start) = self.offsets[at].checked_sub(left) else {
            return true;
        };
        let stop = self.offsets[at + samples.len()] - left;
        if stop > self.bytes.len() * 8 {
            return true;
        }
        let lo = start / 8;
        let hi = stop.div_ceil(8);
        let mut used = start % 8;
        let mut acc = u64::from(self.bytes[lo]) & ((1 << used) - 1);
        let mut patch = Vec::with_capacity(hi - lo);
        for (i, &v) in samples.iter().enumerate() {
            let x = i % stride;
            let value = if x < w * pixel.len() {
                pixel[x % pixel.len()]
            } else {
                v
            };
            let c = codes[value as usize];
            acc |= c.word << used;
            used += c.len;
            while used >= 8 {
                patch.push(acc as u8);
                acc >>= 8;
                used -= 8;
            }
        }
        if used != 0 {
            patch.push(acc as u8 | self.bytes[hi - 1] & (u8::MAX << used));
        }
        patch.len() != hi - lo || crc_update(self.states[lo], &patch) == self.states[hi]
    }
}

struct Search<'a> {
    file: &'a [u8],
    missing: Missing,
    codes: [Code; 256],
    left: usize,
    right: usize,
    after: &'a [u8],
    expected: u32,
    winner: Option<Vec<u8>>,
    remaining: usize,
}

impl Search<'_> {
    fn reserve(&mut self, n: usize) -> ResultOf<()> {
        self.remaining = self.remaining.checked_sub(n).ok_or(LIMIT)?;
        Ok(())
    }

    fn width(&self) -> usize {
        self.left + self.missing.width * 8 + self.right
    }

    fn check(&mut self, samples: &[u8], before: &[u8]) -> ResultOf<bool> {
        self.reserve(samples.len() * 16)?;
        let m = &self.missing;
        if self.codes[samples[0] as usize].len <= self.left
            || self.codes[*samples.last().unwrap() as usize].len <= self.right
        {
            return Ok(false);
        }
        let mut patch = vec![0u8; m.width];
        let mut p = 0;
        for &v in samples {
            let code = self.codes[v as usize];
            if code.len == 0 || p + code.len > self.width() {
                return Ok(false);
            }
            for j in 0..code.len {
                let bit = (code.word >> j) as u8 & 1;
                if p < self.left {
                    let k = 8 * before.len() - self.left + p;
                    if bit != before[k / 8] >> (k % 8) & 1 {
                        return Ok(false);
                    }
                } else if p < self.left + m.width * 8 {
                    let k = p - self.left;
                    patch[k / 8] |= bit << (k % 8);
                } else {
                    let k = p - self.left - m.width * 8;
                    if bit != self.after[k / 8] >> (k % 8) & 1 {
                        return Ok(false);
                    }
                }
                p += 1;
            }
        }
        let crc = !crc_update(crc_update(u32::MAX, b"IDAT"), &patch);
        if p != self.width() || crc != m.crc {
            return Ok(false);
        }
        let at = m.at;
        self.reserve(self.file.len() + 65536)?;
        let mut file = self.file.to_vec();
        file.splice(at..at, patch);
        if byte_repair::valid(&file) {
            if self.winner.as_ref().is_some_and(|old| old != &file) {
                return Err(CONFLICT);
            }
            self.winner = Some(file);
            return Ok(true);
        }
        Ok(false)
    }

    fn search(&mut self, rows: &Rows, raw: &[u8], before: &[u8]) -> ResultOf<()> {
        let gap = rows.gap.clone();
        let (n, stride) = (rows.channels, rows.stride);
        let Some(pair) = rows.pair(raw) else {
            return Ok(());
        };
        let observed = inflate::adler32(raw);
        let da = i64::from(self.expected & 65535) - i64::from(observed & 65535);
        let db = i64::from(self.expected >> 16) - i64::from(observed >> 16);
        let total: usize = raw[gap.clone()]
            .iter()
            .map(|&v| self.codes[v as usize].len)
            .sum();
        let baseline = if total == self.width()
            && self.expected == observed
            && self.check(&raw[gap.clone()], before)?
        {
            let at = self.missing.at;
            self.reserve(gap.len() + self.missing.width * 4)?;
            Some(Baseline::new(
                &raw[gap.clone()],
                &self.codes,
                &self.winner.as_ref().unwrap()[at..at + self.missing.width],
            ))
        } else {
            None
        };
        for start in gap.clone() {
            let col = start % stride;
            if col == 0 || (col - 1) % n != 0 {
                continue;
            }
            for w in 1..=16.min((stride - col) / n) {
                let (mut sum, mut weighted, mut weight, mut old_bits) = (0i64, 0i64, 0i64, 0usize);
                for h in 1..=16 / w {
                    let j = start + (h - 1) * stride;
                    if j + w * n > gap.end {
                        break;
                    }
                    self.reserve(w * n + 1)?;
                    for k in j..j + w * n {
                        let x = i64::from(raw[k]);
                        sum += x;
                        weighted += x * (raw.len() - k) as i64;
                        if (k - j) % n == 0 {
                            weight += (raw.len() - k) as i64;
                        }
                        old_bits += self.codes[raw[k] as usize].len;
                    }
                    let area = (w * h) as i64;
                    let q = (da + sum).rem_euclid(MOD);
                    if q % area != 0 || q > area * n as i64 * 255 {
                        continue;
                    }
                    let q = q / area;
                    let t = (weight * q - db - weighted).rem_euclid(MOD);
                    if t % area != 0 || t > area * (n * (n - 1) / 2) as i64 * 255 {
                        continue;
                    }
                    let t = t / area;
                    let Some(new_bits) = self.width().checked_sub(total - old_bits) else {
                        continue;
                    };
                    if new_bits % (w * h) != 0 {
                        continue;
                    }
                    self.reserve(256)?;
                    for free in 0..if n == 1 { 1 } else { 256 } {
                        let Some(color) = color(n, pair, q, t, free) else {
                            continue;
                        };
                        let pixel = &color[..n];
                        let bits: usize = pixel.iter().map(|&v| self.codes[v as usize].len).sum();
                        if bits * w * h != new_bits
                            || pixel.iter().any(|&v| self.codes[v as usize].len == 0)
                        {
                            continue;
                        }
                        let first = if start == gap.start {
                            pixel[0]
                        } else {
                            raw[gap.start]
                        };
                        let last = if j + w * n == gap.end {
                            pixel[n - 1]
                        } else {
                            raw[gap.end - 1]
                        };
                        if self.codes[first as usize].len <= self.left
                            || self.codes[last as usize].len <= self.right
                        {
                            continue;
                        }
                        if let Some(base) = &baseline {
                            let length = (h - 1) * stride + w * n;
                            self.reserve(4 * length)?;
                            if !base.possible(
                                &self.codes,
                                self.left,
                                start - gap.start,
                                &raw[start..start + length],
                                stride,
                                w,
                                pixel,
                            ) {
                                continue;
                            }
                        }
                        self.reserve(gap.len())?;
                        let mut samples = raw[gap.clone()].to_vec();
                        for y in 0..h {
                            let p = start - gap.start + y * stride;
                            for x in samples[p..p + w * n].chunks_exact_mut(n) {
                                x.copy_from_slice(pixel);
                            }
                        }
                        if samples != raw[gap.clone()] {
                            self.check(&samples, before)?;
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

fn color(n: usize, (a, b): (usize, usize), q: i64, t: i64, free: i64) -> Option<[u8; 4]> {
    if n == 1 {
        return Some([q.try_into().ok()?, 0, 0, 0]);
    }
    let mut p = [free as u8; 4];
    let mut rest = (0..n).filter(|&j| j != a && j != b);
    let u = rest.next()?;
    let v = rest.next()?;
    let sum = q - (n - 2) as i64 * free;
    let rhs = t - (a + b) as i64 * free - u as i64 * sum;
    let d = (v - u) as i64;
    if rhs % d != 0 {
        return None;
    }
    p[u] = (sum - rhs / d).try_into().ok()?;
    p[v] = (rhs / d).try_into().ok()?;
    Some(p)
}

pub(super) fn resolve(data: &[u8]) -> ResultOf<Option<Vec<u8>>> {
    let Some(h) = data.get(16..29).and_then(parse_ihdr) else {
        return Ok(None);
    };
    if data.len() > 1 << 20
        || h.depth != 8
        || h.interlace != 0
        || !matches!(h.color, 0 | 2 | 6)
        || h.width > 256
        || h.height > 256
        || h.raw_size() > 32768
    {
        return Ok(None);
    }
    let Some((missing, stream)) = lost_payload::locate(data) else {
        return Ok(None);
    };
    if !(8..=8192).contains(&missing.width)
        || stream.len() > 32768
        || missing.split + 8 > stream.len()
    {
        return Ok(None);
    }
    let raw = h.raw_size() as usize;
    let channels = h.channels() as usize;
    let stride = h.width as usize * channels + 1;
    let (before, tail) = stream.split_at(missing.split);
    let (after, trailer) = tail.split_at(tail.len() - 4);
    let Some((lit, head, left)) = prefix(before, raw) else {
        return Ok(None);
    };
    if head.len() < 2 * stride {
        return Ok(None);
    }
    let Some(codes) = alphabet(&lit) else {
        return Ok(None);
    };
    let longest = codes.iter().map(|code| code.len).max().unwrap_or(0);
    if left >= longest {
        return Ok(None);
    }
    let mut search = Search {
        file: data,
        missing,
        codes,
        left,
        right: 0,
        after,
        expected: be32(trailer, 0),
        winner: None,
        remaining: 64 << 20,
    };
    for skip in 0..longest {
        let Some(end) = suffix(&lit, after, skip, raw - head.len()) else {
            continue;
        };
        if end.len() < 2 * stride {
            continue;
        }
        let gap = head.len()..raw - end.len();
        let mut observed = vec![0u8; raw];
        observed[..gap.start].copy_from_slice(&head);
        observed[gap.end..].copy_from_slice(&end);
        if observed.iter().step_by(stride).any(|&v| v != 0) {
            continue;
        }
        search.right = skip;
        let rows = Rows {
            stride,
            channels,
            gap,
        };
        let mut tried = Vec::new();
        for pitch in 1..=32.min(h.height as usize / 3) {
            search.reserve(4 * raw)?;
            let Some(baseline) = rows.predict(&observed, pitch) else {
                continue;
            };
            if tried.contains(&baseline) {
                continue;
            }
            search.search(&rows, &baseline, before)?;
            tried.push(baseline);
        }
    }
    Ok(search.winner)
}
