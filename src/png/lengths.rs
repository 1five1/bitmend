use super::{
    byte_repair,
    erasures::Checksum,
    inflate::{self, Bits, Huff},
    table_fill,
    token_index::{Index, Tables, Window},
    Ihdr,
};
use std::ops::Range;

const MAX_LITERALS: usize = 24;
const MAX_WIDTH: usize = 10;
const MAX_BRANCHES: usize = 1 << 19;
const MAX_PATCHES: usize = 1 << 16;
const MAX_WORK: usize = 64 << 20;

#[derive(Clone, Copy)]
enum Slot {
    Filter,
    High,
    Low,
}

fn paired(slots: &[Slot], bytes: &[u8]) -> bool {
    slots.len() == bytes.len()
        && slots
            .iter()
            .zip(bytes)
            .enumerate()
            .all(|(i, (slot, &v))| match slot {
                Slot::Filter => v <= 4,
                Slot::High => true,
                Slot::Low => i > 0 && v == bytes[i - 1],
            })
}

fn slots(h: Ihdr, prefix: &[u8]) -> Option<Vec<Slot>> {
    if h.depth != 16 || prefix.len() >= h.raw_size() as usize {
        return None;
    }
    let mut positions = Vec::with_capacity(h.raw_size() as usize);
    for (w, rows) in h.passes() {
        for _ in 0..rows {
            positions.push(Slot::Filter);
            for _ in 0..w * h.channels() {
                positions.extend([Slot::High, Slot::Low]);
            }
        }
    }
    if !paired(&positions[..prefix.len()], prefix) {
        return None;
    }
    let mut pairs = 0;
    let mut seen = [false; 256];
    for (i, &v) in prefix.iter().enumerate() {
        if matches!(positions[i], Slot::Low) {
            pairs += 1;
            seen[v as usize] = true;
        }
    }
    (pairs >= 16 && seen.iter().filter(|&&v| v).count() >= 2).then_some(positions)
}

fn position(b: &Bits<'_>) -> usize {
    b.pos * 8 - b.cnt as usize
}

#[derive(Clone, Copy)]
struct Literal {
    value: u8,
    word: u64,
    len: usize,
}

fn literals(h: &Huff) -> Option<Vec<Literal>> {
    let mut codes = Vec::new();
    let mut next = 0usize;
    while next < 1 << 15 {
        let word = (next as u16).reverse_bits() >> 1;
        let bytes = word.to_le_bytes();
        let mut b = Bits::new(&bytes, 0);
        let symbol = h.decode(&mut b).ok()?;
        let len = position(&b);
        if symbol < 256 {
            if codes.len() == MAX_LITERALS {
                return None;
            }
            codes.push(Literal {
                value: symbol as u8,
                word: u64::from(word),
                len,
            });
        }
        next += 1 << (15 - len);
    }
    Some(codes)
}

fn prefix(mut b: Bits<'_>, tables: &Tables, stop: usize, raw: usize) -> Option<(Vec<u8>, usize)> {
    let mut out = Vec::with_capacity(raw);
    while position(&b) < stop {
        let start = position(&b);
        let token = tables.token(&mut b);
        if position(&b) > stop {
            return Some((out, stop - start));
        }
        let (n, d, v) = token?;
        if n == 0 || d as usize > out.len() || out.len() + n as usize > raw {
            return None;
        }
        for _ in 0..n {
            let byte = if d == 0 {
                v
            } else {
                out[out.len() - d as usize]
            };
            out.push(byte);
        }
    }
    Some((out, 0))
}

struct Search<'a> {
    data: &'a [u8],
    file: Range<usize>,
    z: Vec<u8>,
    at: usize,
    crc: Checksum,
    index: Index,
    scratch: inflate::Scratch,
    slots: Vec<Slot>,
    codes: Vec<Literal>,
    winner: Option<Vec<u8>>,
    branches: usize,
    patches: usize,
    work: usize,
}

impl Search<'_> {
    fn check(&mut self, word: u64, used: usize) -> Option<()> {
        let n = self.file.len();
        let free = n - 4;
        let mut bytes = [0; MAX_WIDTH];
        bytes[..free].copy_from_slice(&word.to_le_bytes()[..free]);
        self.crc.fill(&mut bytes[..n], free);
        let overlap = used - 8 * free;
        let tail = u64::from(u16::from_le_bytes([bytes[free], bytes[free + 1]]));
        if tail & ((1 << overlap) - 1) != word >> (8 * free) {
            return Some(());
        }
        self.patches = self.patches.checked_sub(1)?;
        self.z[self.at..self.at + n].copy_from_slice(&bytes[..n]);
        if !self
            .index
            .possible(&self.z, self.at, self.at + n, Window::Full)
        {
            return Some(());
        }
        let raw = self.slots.len();
        self.work = self.work.checked_sub(raw + self.z.len() + 6656)?;
        let Some(decoded) = self.scratch.exact(&self.z, raw) else {
            return Some(());
        };
        self.work = self.work.checked_sub(raw)?;
        if !paired(&self.slots, decoded) {
            return Some(());
        }
        self.work = self.work.checked_sub(self.data.len() + raw + 6144)?;
        let mut candidate = self.data.to_vec();
        candidate[self.file.clone()].copy_from_slice(&bytes[..n]);
        if byte_repair::valid(&candidate) {
            if self.winner.as_ref().is_some_and(|v| v != &candidate) {
                return None;
            }
            self.winner = Some(candidate);
        }
        Some(())
    }

    fn walk(
        &mut self,
        slot: usize,
        prev: u8,
        word: u64,
        used: usize,
        skip: usize,
        prior: u64,
    ) -> Option<()> {
        if used >= 8 * (self.file.len() - 4) {
            return self.check(word, used);
        }
        let Some(&kind) = self.slots.get(slot) else {
            return Some(());
        };
        self.branches = self.branches.checked_sub(self.codes.len())?;
        for i in 0..self.codes.len() {
            let code = self.codes[i];
            if matches!(kind, Slot::Filter) && code.value > 4
                || matches!(kind, Slot::Low) && code.value != prev
                || skip >= code.len
                || code.word & ((1 << skip) - 1) != prior
            {
                continue;
            }
            let bits = word | ((code.word >> skip) << used);
            self.walk(slot + 1, code.value, bits, used + code.len - skip, 0, 0)?;
        }
        Some(())
    }
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    let Some((mut s, slot, prev, skip, prior)) = prepare(data) else {
        return Ok(None);
    };
    if s.walk(slot, prev, 0, 0, skip, prior).is_none() && s.winner.is_some() {
        return Err("inconclusive PNG 16-bit sample repair");
    }
    Ok(s.winner)
}

fn prepare(data: &[u8]) -> Option<(Search<'_>, usize, u8, usize, u64)> {
    let (image, z, chunk, base) = table_fill::layout(data)?;
    if image.depth != 16 {
        return None;
    }
    let mut gap = None;
    let body = chunk.data_range();
    let mut i = body.start;
    while i < body.end {
        let start = i;
        i += 1;
        if !matches!(data[start], 0 | 255) {
            continue;
        }
        while i < body.end && data[i] == data[start] {
            i += 1;
        }
        if (7..=MAX_WIDTH).contains(&(i - start)) && gap.replace(start..i).is_some() {
            return None;
        }
    }
    let file = gap?;
    let at = base + file.start - body.start;
    let end = z.len() - 4;
    let raw = image.raw_size() as usize;
    if at < 3
        || at + file.len() > end
        || inflate::zlib_decompress(&z, raw)
            .is_ok_and(|v| v.consumed == z.len() && image.check_raw(&v.data))
    {
        return None;
    }
    let mut b = Bits::new(&z[..end], 2);
    if b.bits(3) != 5 || z[0] >> 4 > 7 {
        return None;
    }
    let tables = Tables {
        codes: inflate::dynamic_tables(&mut b).ok()?,
        window: 1usize << (8 + (z[0] >> 4)),
    };
    if position(&b) > at * 8 {
        return None;
    }
    let codes = literals(&tables.codes.0)?;
    let (known, skip) = prefix(b, &tables, at * 8, raw)?;
    if skip >= 15 {
        return None;
    }
    let mut prior = Bits::new(&z, at - skip.div_ceil(8));
    prior.bits(((8 - skip % 8) % 8) as u32);
    let prior = u64::from(prior.bits(skip as u32));
    let slots = slots(image, &known)?;
    let index = Index::new(&z, image)?;
    if !index.placement(at, at + file.len()) {
        return None;
    }
    let crc = Checksum::new(data, &chunk, &file);
    let s = Search {
        data,
        file,
        z,
        at,
        crc,
        index,
        slots,
        codes,
        scratch: inflate::Scratch::default(),
        winner: None,
        branches: MAX_BRANCHES,
        patches: MAX_PATCHES,
        work: MAX_WORK,
    };
    Some((s, known.len(), *known.last()?, skip, prior))
}
