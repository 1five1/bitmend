use super::{
    be32, byte_repair, crc_ok,
    erasures::Checksum,
    header_loose,
    inflate::{self, Bits, DBASE, DEXT, LBASE, LEXT},
    parse_ihdr, salvage, Chunk, SIGNATURE,
};
use std::collections::BTreeSet;
use std::ops::Range;

const MAX_STREAM: usize = 8192;
const MAX_RAW: usize = 65536;
const MAX_PROBES: usize = 1 << 19;
const MAX_WORK: usize = 64 << 20;
const INVALID: usize = usize::MAX;

fn position(b: &Bits<'_>) -> usize {
    8 * b.pos - b.cnt as usize
}

fn reader(data: &[u8], bit: usize) -> Bits<'_> {
    let mut b = Bits::new(data, bit / 8);
    b.bits((bit % 8) as u32);
    b
}

pub(super) fn symbol(b: &mut Bits<'_>) -> usize {
    let code = (b.bits(7).reverse_bits() >> 25) as usize;
    if code < 24 {
        return 256 + code;
    }
    let code = 2 * code + b.bits(1) as usize;
    match code {
        48..=191 => code - 48,
        192..=199 => code + 88,
        _ => 2 * code + b.bits(1) as usize - 256,
    }
}

pub(super) fn length(b: &mut Bits<'_>, sym: usize) -> Option<usize> {
    let i = sym.checked_sub(257)?;
    Some(*LBASE.get(i)? as usize + b.bits(LEXT[i] as u32) as usize)
}

pub(super) fn distance(b: &mut Bits<'_>) -> Option<usize> {
    let i = (b.bits(5).reverse_bits() >> 27) as usize;
    Some(*DBASE.get(i)? as usize + b.bits(DEXT[i] as u32) as usize)
}

fn literal(v: u8) -> (u64, usize) {
    let (code, n) = if v < 144 {
        (48 + u64::from(v), 8)
    } else {
        (256 + u64::from(v), 9)
    };
    (code.reverse_bits() >> (64 - n), n)
}

struct History {
    decoded: Vec<u8>,
    len: usize,
    known: usize,
    low: u64,
    distances: BTreeSet<usize>,
    copies: BTreeSet<(u64, usize)>,
}

fn history(body: &[u8], bit: usize, raw: usize, window: usize) -> Option<History> {
    let mut b = reader(body, 19);
    let mut decoded = Vec::with_capacity(raw);
    let mut distances = BTreeSet::new();
    let mut copies = BTreeSet::new();
    while position(&b) < bit && decoded.len() < raw {
        let start = position(&b);
        let sym = symbol(&mut b);
        if sym < 256 {
            decoded.push(sym as u8);
            continue;
        }
        let len = length(&mut b, sym)?;
        let split = position(&b);
        if split > bit || decoded.len() + len > raw {
            return None;
        }
        let d = distance(&mut b);
        if position(&b) > bit {
            let known = bit - split;
            let low = reader(body, split).bits(known as u32) as u64;
            return Some(History {
                decoded,
                len,
                known,
                low,
                distances,
                copies,
            });
        }
        let d = d?;
        if d > window || d > decoded.len() {
            return None;
        }
        let size = position(&b) - start;
        distances.insert(d);
        copies.insert((reader(body, start).bits(size as u32) as u64, size));
        for _ in 0..len {
            decoded.push(decoded[decoded.len() - d]);
        }
    }
    None
}

struct Rows {
    prev: Vec<u8>,
    current: Vec<u8>,
    allowed: [bool; 256],
}

impl Rows {
    fn new(row: usize, depth: u8, entries: usize) -> Self {
        let sample_mask = (1usize << depth) - 1;
        let allowed = std::array::from_fn(|v| {
            (0..8)
                .step_by(depth as usize)
                .all(|shift| ((v >> shift) & sample_mask) < entries)
        });
        Self {
            prev: Vec::with_capacity(row - 1),
            current: Vec::with_capacity(row - 1),
            allowed,
        }
    }

    fn unpack(&mut self, raw: &[u8], row: usize, mask: u8) -> Option<()> {
        self.prev.clear();
        for line in raw.chunks_exact(row) {
            self.current.clear();
            self.current.extend_from_slice(&line[1..]);
            if !salvage::unfilter(&mut self.current, &self.prev, 1, line[0])
                || self.current.last()? & mask != 0
                || self.current.iter().any(|&b| !self.allowed[b as usize])
            {
                return None;
            }
            std::mem::swap(&mut self.prev, &mut self.current);
        }
        Some(())
    }
}

fn suffix(body: &[u8], stop: usize, raw: usize, row: usize, window: usize) -> Vec<usize> {
    let mut need = vec![INVALID; 8 * body.len() + 1];
    for p in (stop..8 * body.len()).rev() {
        let mut b = reader(body, p);
        let sym = symbol(&mut b);
        if sym == 256 {
            if !b.overrun() && position(&b).div_ceil(8) == body.len() {
                need[p] = raw;
            }
            continue;
        }
        let (n, d) = if sym < 256 {
            (1, 0)
        } else {
            let Some(n) = length(&mut b, sym) else {
                continue;
            };
            let Some(d) = distance(&mut b) else { continue };
            (n, d)
        };
        if b.overrun() || d > window {
            continue;
        }
        let next = need[position(&b)];
        if next != INVALID && next >= n + d {
            let at = next - n;
            if d != 0 || sym <= 4 || at % row != 0 {
                need[p] = at;
            }
        }
    }
    need
}

fn starts(bits: usize, history: &History) -> Vec<u64> {
    let mask = (1u64 << bits) - 1;
    let mut words = Vec::new();
    if bits <= 11 {
        for code in 1..=29u64 {
            let (value, len) = if code < 24 {
                (code, 7)
            } else {
                (code + 168, 8)
            };
            let first = value.reverse_bits() >> (64 - len);
            for extra in 0..1u64 << bits.saturating_sub(len) {
                words.push((first | extra << len) & mask);
            }
        }
    } else {
        for &(word, len) in &history.copies {
            if len + 3 >= bits {
                for extra in 0..1u64 << bits.saturating_sub(len) {
                    words.push((word | extra << len) & mask);
                }
            }
        }
    }
    words.sort_unstable();
    words.dedup();
    words
}

enum Stop {
    Conflict,
    Limit,
}

struct Search<'a> {
    data: &'a [u8],
    file: Range<usize>,
    z: Vec<u8>,
    at: usize,
    crc: Checksum,
    need: Vec<usize>,
    row: usize,
    rows: Rows,
    mask: u8,
    window: usize,
    raw: usize,
    out: usize,
    scratch: inflate::Scratch,
    winner: Option<Vec<u8>>,
    probes: usize,
    work: usize,
}

impl Search<'_> {
    fn possible(&self, offset: usize) -> bool {
        let mut b = reader(&self.z[..self.z.len() - 4], self.at * 8 + offset);
        let mut out = self.out;
        while position(&b) < 8 * (self.at + self.file.len()) {
            let sym = symbol(&mut b);
            if sym < 256 {
                if out == self.out || out % self.row == 0 && sym > 4 {
                    return false;
                }
                out += 1;
            } else {
                let Some(n) = length(&mut b, sym) else {
                    return false;
                };
                let Some(d) = distance(&mut b) else {
                    return false;
                };
                if d > out || d > self.window {
                    return false;
                }
                out += n;
            }
            if b.overrun() || out > self.raw {
                return false;
            }
        }
        self.need[position(&b)] == out
    }

    fn check(&mut self, word: u64, bits: usize) -> Result<(), Stop> {
        self.probes = self.probes.checked_sub(1).ok_or(Stop::Limit)?;
        let n = self.file.len();
        let mut bytes = [0u8; 9];
        bytes[..n - 4].copy_from_slice(&word.to_le_bytes()[..n - 4]);
        self.crc.fill(&mut bytes[..n], n - 4);
        let actual = u64::from_le_bytes(std::array::from_fn(|i| bytes[i]));
        if (actual ^ word) & ((1u64 << bits) - 1) != 0 {
            return Ok(());
        }
        self.z[self.at..self.at + n].copy_from_slice(&bytes[..n]);
        if !self.possible(bits) {
            return Ok(());
        }
        self.work = self
            .work
            .checked_sub(self.raw + self.z.len() + 1024)
            .ok_or(Stop::Limit)?;
        let Some(decoded) = self.scratch.exact(&self.z, self.raw) else {
            return Ok(());
        };
        self.work = self
            .work
            .checked_sub(self.data.len() + 2 * self.raw)
            .ok_or(Stop::Limit)?;
        if self.rows.unpack(decoded, self.row, self.mask).is_none() {
            return Ok(());
        }
        let mut candidate = self.data.to_vec();
        candidate[self.file.clone()].copy_from_slice(&bytes[..n]);
        if byte_repair::valid(&candidate) {
            if self.winner.as_ref().is_some_and(|w| w != &candidate) {
                return Err(Stop::Conflict);
            }
            self.winner = Some(candidate);
        }
        Ok(())
    }

    fn run(&mut self, history: &History, above: &[u8]) -> Result<(), Stop> {
        let free = 8 * (self.file.len() - 4);
        let row_start = history.decoded.len() / self.row * self.row;
        let filter = history.decoded[row_start];
        let mut words: Vec<Option<Vec<u64>>> = vec![None; free + 1];
        let available = history.decoded.len().min(self.window);
        let long = history
            .distances
            .range(33..)
            .copied()
            .take_while(|&d| d <= available);
        let mut partial = Vec::with_capacity(self.row - 2);
        for d in (1..=available.min(32)).chain(long) {
            let i = DBASE.partition_point(|&n| n as usize <= d) - 1;
            let len = 5 + DEXT[i] as usize;
            let code = ((i as u64).reverse_bits() >> 59) | ((d - DBASE[i] as usize) as u64) << 5;
            if len <= history.known || code & ((1 << history.known) - 1) != history.low {
                continue;
            }
            let len = len - history.known;
            let code = code >> history.known;
            self.work = self.work.checked_sub(self.row).ok_or(Stop::Limit)?;
            partial.clear();
            partial.extend_from_slice(&history.decoded[row_start + 1..]);
            for j in 0..history.len {
                let v = if j < d {
                    history.decoded[history.decoded.len() + j - d]
                } else {
                    partial[partial.len() - d]
                };
                partial.push(v);
            }
            if !salvage::unfilter(&mut partial, above, 1, filter)
                || partial.iter().any(|&b| !self.rows.allowed[b as usize])
            {
                continue;
            }
            let predicted = salvage::predictor(
                filter,
                partial[self.row - 3],
                above[above.len() - 1],
                above[above.len() - 2],
            );
            for padded in (0..=255u8).step_by(usize::from(self.mask) + 1) {
                if !self.rows.allowed[padded as usize] {
                    continue;
                }
                let (value, n) = literal(padded.wrapping_sub(predicted));
                for next in 0..=4 {
                    let (f, k) = literal(next);
                    let bits = len + n + k;
                    let word = code | (value << len) | (f << (len + n));
                    let missing = free.saturating_sub(bits);
                    let choices = words[missing].get_or_insert_with(|| starts(missing, history));
                    for &more in choices.iter() {
                        self.check(word | (more << bits), bits)?;
                    }
                }
            }
        }
        Ok(())
    }

    fn resolve(mut self, history: &History, above: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
        match self.run(history, above) {
            Ok(()) => Ok(self.winner),
            Err(Stop::Conflict) => Err("multiple packed PNG repairs validated"),
            Err(Stop::Limit) if self.winner.is_some() => {
                Err("packed PNG search limit prevented a uniqueness check")
            }
            Err(Stop::Limit) => Ok(None),
        }
    }
}

fn prepare(data: &[u8]) -> Option<(Search<'_>, History, Vec<u8>)> {
    if data.len() > 1 << 20
        || !data.starts_with(&SIGNATURE)
        || data.get(12..16) != Some(b"IHDR")
        || be32(data, 8) != 13
    {
        return None;
    }
    let h = parse_ihdr(data.get(16..29)?)?;
    if h.interlace != 0
        || h.depth >= 8
        || u64::from(h.width) * u64::from(h.height) > (MAX_RAW * 8) as u64
        || h.raw_size() > MAX_RAW as u64
    {
        return None;
    }
    let bits = h.width as usize * h.depth as usize;
    let row = 1 + bits.div_ceil(8);
    if row < 4 || bits % 8 == 0 {
        return None;
    }
    let mask = (1u8 << (8 - bits % 8)) - 1;
    let raw = h.raw_size() as usize;
    let mut z = Vec::new();
    let mut pos = 8;
    let mut bad = None;
    let mut palette = None;
    let mut complete = false;
    for _ in 0..4096 {
        if !header_loose(data, pos) {
            return None;
        }
        let c = Chunk {
            offset: pos,
            length: be32(data, pos) as usize,
            ctype: data[pos + 4..pos + 8].try_into().ok()?,
        };
        if !crc_ok(data, &c) {
            if bad.is_some() || &c.ctype != b"IDAT" {
                return None;
            }
            bad = Some((c.clone(), z.len()));
        }
        if &c.ctype == b"PLTE" {
            if h.color != 3
                || palette.is_some()
                || !z.is_empty()
                || c.length == 0
                || c.length % 3 != 0
                || c.length / 3 > 1usize << h.depth
            {
                return None;
            }
            palette = Some(c.length / 3);
        }
        if &c.ctype == b"IDAT" {
            if z.len() + c.length > MAX_STREAM {
                return None;
            }
            z.extend_from_slice(&data[c.data_range()]);
        }
        pos = c.end();
        if &c.ctype == b"IEND" {
            complete = c.length == 0;
            break;
        }
    }
    let (chunk, base) = bad?;
    if !complete
        || pos != data.len()
        || z.len() < 16
        || z[2] & 7 != 3
        || z[0] >> 4 > 7
        || z[0] & 15 != 8
        || z[1] & 32 != 0
        || u16::from_be_bytes([z[0], z[1]]) % 31 != 0
    {
        return None;
    }
    let body = chunk.data_range();
    let mut i = body.start;
    let mut mark = None;
    while i < body.end {
        let from = i;
        i += 1;
        if !matches!(data[from], 0 | 255) {
            continue;
        }
        while i < body.end && data[i] == data[from] {
            i += 1;
        }
        if (7..=9).contains(&(i - from)) && mark.replace(from..i).is_some() {
            return None;
        }
    }
    let file = mark?;
    let at = base + (file.start - body.start);
    let stop = at + file.len();
    if at < 3
        || stop >= z.len() - 4
        || inflate::zlib_decompress(&z, raw)
            .is_ok_and(|v| v.consumed == z.len() && h.check_raw(&v.data))
    {
        return None;
    }
    let window = 1usize << (8 + (z[0] >> 4));
    let deflate = &z[..z.len() - 4];
    let known = history(deflate, 8 * at, raw, window)?;
    let col = known.decoded.len() % row;
    let out = known.decoded.len() + known.len + 2;
    if col == 0 || col + known.len != row - 1 || known.decoded.len() / row < 4 || out >= raw {
        return None;
    }
    let entries = if h.color == 3 {
        palette?
    } else {
        1usize << h.depth
    };
    let mut rows = Rows::new(row, h.depth, entries);
    rows.unpack(&known.decoded, row, mask)?;
    let above = rows.prev.clone();
    let need = suffix(deflate, 8 * stop, raw, row, window);
    if !need[8 * stop..]
        .iter()
        .take(31)
        .any(|&n| n != INVALID && n >= out + 3)
    {
        return None;
    }
    let crc = Checksum::new(data, &chunk, &file);
    let s = Search {
        data,
        file,
        z,
        at,
        crc,
        need,
        row,
        rows,
        mask,
        window,
        raw,
        out,
        scratch: inflate::Scratch::default(),
        winner: None,
        probes: MAX_PROBES,
        work: MAX_WORK,
    };
    Some((s, known, above))
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    let Some((s, known, above)) = prepare(data) else {
        return Ok(None);
    };
    s.resolve(&known, &above)
}
