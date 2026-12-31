use super::{
    be32, byte_repair, crc_ok,
    erasures::Checksum,
    header_loose,
    inflate::{self, Bits, Huff, DBASE, DEXT, LBASE, LEXT},
    packed_fill::{distance, length, symbol},
    parse_ihdr,
    token_index::{Index, Tables, Window},
    Chunk, Ihdr, SIGNATURE,
};
use std::collections::BTreeSet;
use std::ops::Range;

const MAX_RAW: usize = 64 << 10;
const MAX_STREAM: usize = 8192;
const MAX_PROBES: usize = 1 << 18;
const MAX_WORK: usize = 96 << 20;

fn position(b: &Bits<'_>) -> usize {
    8 * b.pos - b.cnt as usize
}

fn reader(z: &[u8], bit: usize) -> Bits<'_> {
    let mut b = Bits::new(z, bit / 8);
    b.bits((bit % 8) as u32);
    b
}

#[derive(Clone, Copy, Default)]
pub(super) struct Code {
    pub(super) word: u64,
    pub(super) len: usize,
}

impl Code {
    fn canonical(value: usize, len: usize) -> Self {
        Self {
            word: (value as u64).reverse_bits() >> (64 - len),
            len,
        }
    }

    fn then(self, next: Self) -> Self {
        Self {
            word: self.word | next.word << self.len,
            len: self.len + next.len,
        }
    }

    fn after(self, left: Self) -> Option<Self> {
        if self.len <= left.len || self.word & ((1 << left.len) - 1) != left.word {
            return None;
        }
        Some(Self {
            word: self.word >> left.len,
            len: self.len - left.len,
        })
    }
}

fn partial(z: &[u8], start: usize, edge: usize, max: usize) -> Option<Code> {
    let len = edge.checked_sub(start)?;
    if len >= max {
        return None;
    }
    Some(Code {
        word: u64::from(reader(&z[..z.len() - 4], start).bits(len as u32)),
        len,
    })
}

fn copies(n: usize, d: usize) -> impl Iterator<Item = Code> + Clone {
    let last = LBASE.partition_point(|&v| v as usize <= n) - 1;
    let first = last - usize::from(n == 258);
    let j = DBASE.partition_point(|&v| v as usize <= d) - 1;
    let distance = Code::canonical(j, 5).then(Code {
        word: (d - DBASE[j] as usize) as u64,
        len: DEXT[j] as usize,
    });
    (first..=last).rev().map(move |i| {
        let len = if i < 23 {
            Code::canonical(i + 1, 7)
        } else {
            Code::canonical(i + 169, 8)
        };
        len.then(Code {
            word: (n - LBASE[i] as usize) as u64,
            len: LEXT[i] as usize,
        })
        .then(distance)
    })
}

struct Plan {
    limited: bool,
    codes: Vec<Code>,
    count: usize,
    free: usize,
}

impl Plan {
    fn add(&mut self, code: Code) -> Option<()> {
        let open = self.free.saturating_sub(code.len);
        if open > 15 {
            self.limited = true;
            return None;
        }
        self.count += 1usize << open;
        if self.count > MAX_PROBES || self.codes.len() == 8192 {
            self.limited = true;
            return None;
        }
        self.codes.push(code);
        Some(())
    }
}

fn fixed(z: &[u8], edge: usize, row: usize, raw: usize, plan: &mut Plan) -> Option<()> {
    let mut b = reader(&z[..z.len() - 4], 19);
    let mut out = 0;
    let mut repeated = 0;
    let mut counts = BTreeSet::new();
    let mut offsets = BTreeSet::new();
    let left = loop {
        let p = position(&b);
        if p == edge {
            break Code::default();
        }
        let sym = symbol(&mut b);
        if position(&b) > edge {
            break partial(z, p, edge, 9)?;
        }
        if sym < 256 {
            out += 1;
        } else {
            let n = length(&mut b, sym)?;
            let d = distance(&mut b)?;
            if position(&b) > edge || d > out || d > 1usize << (8 + (z[0] >> 4)) {
                return None;
            }
            if d == 1 {
                repeated += 1;
            }
            if d % row == 0 {
                counts.insert(n);
                offsets.insert(d);
            }
            out += n;
        }
        if out >= raw {
            return None;
        }
    };
    let run = row - out % row - 1;
    if repeated < 2
        || counts.is_empty()
        || out / row < 2
        || out % row == 0
        || !(3..=258).contains(&run)
    {
        return None;
    }
    let next = out + run + 1;
    let repeats = copies(run, 1);
    if counts.len() * offsets.len() > 1024 {
        plan.limited = true;
        return None;
    }
    for v in 0..256 {
        let literal = if v < 144 {
            Code::canonical(48 + v, 8)
        } else {
            Code::canonical(256 + v, 9)
        };
        let Some(start) = literal.after(left) else {
            continue;
        };
        for &n in &counts {
            if n + next > raw {
                continue;
            }
            for &d in &offsets {
                for suffix in copies(n, d) {
                    for repeat in repeats.clone() {
                        plan.add(start.then(repeat).then(suffix))?;
                    }
                }
            }
        }
    }
    Some(())
}

fn association(
    bytes: &[u8],
    row: usize,
    channels: usize,
    lane: usize,
) -> Option<[Option<u8>; 256]> {
    let mut pairs = [None; 256];
    let mut seen = [false; 256];
    let mut samples = 0;
    let mut keys = 0;
    for line in bytes.chunks(row) {
        if line[0] != 0 {
            return None;
        }
        for pixel in line[1..].chunks_exact(channels) {
            let a = pixel[lane] as usize;
            let b = pixel[lane + 1];
            if let Some(previous) = pairs[a] {
                if previous != b {
                    return None;
                }
            } else {
                pairs[a] = Some(b);
                keys += 1;
            }
            samples += 1;
            seen[b as usize] = true;
        }
    }
    (samples >= 128
        && keys >= 16
        && samples >= keys + 16
        && seen.iter().filter(|&&v| v).count() >= 8)
        .then_some(pairs)
}

pub(super) fn alphabet(lit: &Huff) -> Option<[Code; 256]> {
    let mut codes = [Code::default(); 256];
    let mut p = 0;
    while p < 1 << 15 {
        let mut code = Code::canonical(p, 15);
        let bytes = code.word.to_le_bytes();
        let mut b = Bits::new(&bytes, 0);
        let s = lit.decode(&mut b).ok()? as usize;
        code.len = position(&b);
        if s < 256 {
            codes[s] = code;
        }
        p += 1 << (15 - code.len);
    }
    Some(codes)
}

fn dynamic(
    z: &[u8],
    edge: usize,
    row: usize,
    channels: usize,
    raw: usize,
    plan: &mut Plan,
) -> Option<usize> {
    let mut b = reader(&z[..z.len() - 4], 19);
    let tables = Tables {
        codes: inflate::dynamic_tables(&mut b).ok()?,
        window: 1usize << (8 + (z[0] >> 4)),
    };
    let mut decoded = Vec::new();
    let left = loop {
        let p = position(&b);
        if p > edge {
            return None;
        }
        if p == edge {
            break Code::default();
        }
        let token = tables.token(&mut b);
        if position(&b) > edge {
            break partial(z, p, edge, 15)?;
        }
        let (n, d, v) = token?;
        if n == 0 || d as usize > decoded.len() || decoded.len() + n as usize >= raw {
            return None;
        }
        for _ in 0..n {
            let value = if d == 0 {
                v
            } else {
                decoded[decoded.len() - d as usize]
            };
            decoded.push(value);
        }
    };
    let lane = (decoded.len() % row).checked_sub(1)? % channels;
    if lane + 1 >= channels {
        return None;
    }
    let pairs = association(&decoded, row, channels, lane)?;
    let values: Vec<_> = pairs.iter().flatten().copied().collect();
    let monotone =
        values.windows(2).all(|w| w[0] <= w[1]) || values.windows(2).all(|w| w[0] >= w[1]);
    let codes = alphabet(&tables.codes.0)?;
    for (a, code) in codes.iter().enumerate() {
        let Some(first) = code.after(left) else {
            continue;
        };
        let (lo, hi) = if let Some(v) = pairs[a] {
            (v, v)
        } else if monotone {
            let Some(&l) = pairs[..a].iter().rev().flatten().next() else {
                continue;
            };
            let Some(&r) = pairs[a + 1..].iter().flatten().next() else {
                continue;
            };
            if l.abs_diff(r) > 8 {
                continue;
            }
            (l.min(r), l.max(r))
        } else {
            continue;
        };
        for v in lo..=hi {
            let second = codes[v as usize];
            if second.len != 0 {
                plan.add(first.then(second))?;
            }
        }
    }
    Some(lane)
}

struct Search<'a> {
    data: &'a [u8],
    image: Ihdr,
    file: Range<usize>,
    at: usize,
    z: Vec<u8>,
    crc: Checksum,
    channel: Option<(Index, usize)>,
    plan: Plan,
}

fn prepare<'a>(data: &'a [u8], limited: &mut bool) -> Option<Search<'a>> {
    if data.len() > 1 << 20
        || !data.starts_with(&SIGNATURE)
        || data.get(12..16) != Some(b"IHDR")
        || be32(data, 8) != 13
    {
        return None;
    }
    let image = parse_ihdr(data.get(16..29)?)?;
    if image.depth != 8
        || image.color == 3
        || image.interlace != 0
        || u64::from(image.width) * u64::from(image.height) > MAX_RAW as u64
        || image.raw_size() > MAX_RAW as u64
    {
        return None;
    }
    let mut pos = 8;
    let mut complete = false;
    let mut bad = None;
    let mut z = Vec::new();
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
        || z.len() < 15
        || z[0] & 15 != 8
        || z[0] >> 4 > 7
        || z[1] & 32 != 0
        || u16::from_be_bytes([z[0], z[1]]) % 31 != 0
    {
        return None;
    }
    let body = chunk.data_range();
    let mut mark = None;
    let mut i = body.start;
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
    let at = base + file.start - body.start;
    let stop = at + file.len();
    let raw = image.raw_size() as usize;
    if at < 3
        || stop > z.len() - 4
        || inflate::zlib_decompress(&z, raw)
            .is_ok_and(|out| out.consumed == z.len() && image.check_raw(&out.data))
    {
        return None;
    }
    let row = raw / image.height as usize;
    let mut plan = Plan {
        limited: false,
        codes: Vec::new(),
        count: 0,
        free: 8 * (file.len() - 4),
    };
    let channel = match z[2] & 7 {
        3 => {
            if fixed(&z, at * 8, row, raw, &mut plan).is_none() {
                *limited = plan.limited;
                return None;
            }
            None
        }
        5 if image.channels() >= 2 && file.len() == 7 => {
            let Some(lane) = dynamic(&z, at * 8, row, image.channels() as usize, raw, &mut plan)
            else {
                *limited = plan.limited;
                return None;
            };
            let index = Index::new(&z, image)?;
            if !index.placement(at, stop) {
                return None;
            }
            Some((index, lane))
        }
        _ => return None,
    };
    if plan.codes.is_empty() {
        return None;
    }
    let crc = Checksum::new(data, &chunk, &file);
    Some(Search {
        data,
        image,
        file,
        at,
        z,
        crc,
        channel,
        plan,
    })
}

impl Search<'_> {
    fn run(mut self, mut remaining: usize) -> Result<Option<Vec<u8>>, &'static str> {
        let mut winner: Option<Vec<u8>> = None;
        let mut scratch = inflate::Scratch::default();
        let raw = self.image.raw_size() as usize;
        let row = raw / self.image.height as usize;
        let channels = self.image.channels() as usize;
        let width = self.file.len();
        let stop = self.at + width;
        let Some(budget) = remaining.checked_sub(160 * self.plan.count) else {
            return Err("PNG copy search exceeded the token budget");
        };
        remaining = budget;
        let available = (self.z.len() - 4 - self.at) * 8;
        for code in self.plan.codes {
            if code.len > available {
                continue;
            }
            for extra in 0..1u64 << self.plan.free.saturating_sub(code.len) {
                let mut patch = [0u8; 9];
                let word = code.word | extra << code.len;
                patch[..width - 4].copy_from_slice(&word.to_le_bytes()[..width - 4]);
                self.crc.fill(&mut patch[..width], width - 4);
                if code.len > width * 8 {
                    patch[7] = self.z[stop];
                }
                let observed = u64::from_le_bytes(std::array::from_fn(|i| patch[i]));
                if (observed ^ code.word) & ((1u64 << code.len) - 1) != 0 {
                    continue;
                }
                let patch = &patch[..width];
                if winner
                    .as_ref()
                    .is_some_and(|v| &v[self.file.clone()] == patch)
                {
                    continue;
                }
                self.z[self.at..stop].copy_from_slice(patch);
                if let Some((index, _)) = &self.channel {
                    if !index.possible(&self.z, self.at, stop, Window::Full) {
                        continue;
                    }
                }
                let cost = self.z.len() + raw + if self.channel.is_some() { 6656 } else { 512 };
                let Some(budget) = remaining.checked_sub(cost) else {
                    return Err("PNG copy search stopped before uniqueness was established");
                };
                remaining = budget;
                let Some(decoded) = scratch.exact(&self.z, raw) else {
                    continue;
                };
                let Some(budget) = remaining.checked_sub(self.data.len() + 2 * raw + 6656) else {
                    return Err("PNG copy search stopped before uniqueness was established");
                };
                remaining = budget;
                if let Some((_, lane)) = &self.channel {
                    if association(decoded, row, channels, *lane).is_none() {
                        continue;
                    }
                }
                let mut file = self.data.to_vec();
                file[self.file.clone()].copy_from_slice(patch);
                if byte_repair::valid(&file) && winner.replace(file).is_some() {
                    return Err("multiple PNG copy repairs validated");
                }
            }
        }
        Ok(winner)
    }
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    let mut limited = false;
    let Some(search) = prepare(data, &mut limited) else {
        if limited {
            return Err("PNG copy search exceeded its candidate budget");
        }
        return Ok(None);
    };
    search.run(MAX_WORK)
}
