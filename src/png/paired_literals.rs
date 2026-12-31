use super::{
    be32, byte_repair, crc_ok, crc_update,
    erasures::Checksum,
    inflate::{self, Bits, Huff},
    table_fill,
    token_index::Tables,
    Chunk, Ihdr,
};
use std::ops::Range;

const MOD: i64 = 65521;
const MAX_LITERALS: usize = 24;
const FIRST: usize = 256;
const MAX_WORK: usize = 128 << 20;

fn position(b: &Bits<'_>) -> usize {
    b.pos * 8 - b.cnt as usize
}

fn reader(z: &[u8], bit: usize) -> Bits<'_> {
    let mut b = Bits::new(z, bit / 8);
    b.bits((bit % 8) as u32);
    b
}

#[derive(Default, Clone, Copy)]
struct Code {
    bits: u16,
    len: usize,
}

fn alphabet(h: &Huff) -> Option<[Code; 256]> {
    let mut codes = [Code::default(); 256];
    let mut next = 0;
    while next < 1 << 15 {
        let word = (next as u16).reverse_bits() >> 1;
        let bytes = word.to_le_bytes();
        let mut b = Bits::new(&bytes, 0);
        let symbol = h.decode(&mut b).ok()? as usize;
        let len = position(&b);
        if symbol < 256 {
            codes[symbol] = Code { bits: word, len };
        }
        next += 1 << (15 - len);
    }
    Some(codes)
}

fn prefix(
    tables: &Tables,
    mut b: Bits<'_>,
    start: usize,
    raw: usize,
) -> Option<(usize, Vec<usize>)> {
    let mut out = Vec::with_capacity(raw);
    while position(&b) < start {
        let bit = position(&b);
        let token = tables.token(&mut b);
        if position(&b) > start {
            return Some((bit, out));
        }
        let (n, d, v) = token?;
        if n == 0 || d as usize > out.len() || out.len() + n as usize > raw {
            return None;
        }
        for _ in 0..n {
            out.push(if d == 0 {
                v as usize
            } else {
                out[out.len() - d as usize]
            });
        }
    }
    Some((start, out))
}

fn sources(
    tables: &Tables,
    mut b: Bits<'_>,
    prefix: &[usize],
    raw: usize,
) -> Option<(Vec<usize>, usize)> {
    let mut tokens = Vec::new();
    let mut count = raw.checked_sub(prefix.len())?;
    loop {
        let (n, d, v) = tables.token(&mut b)?;
        if n == 0 {
            break;
        }
        count = count.checked_sub(n as usize)?;
        tokens.push((n, d, v));
    }
    if position(&b).div_ceil(8) != b.src.len() || count == 0 {
        return None;
    }
    let mut out = Vec::with_capacity(raw);
    out.extend_from_slice(prefix);
    out.extend(FIRST..FIRST + count);
    for (n, d, v) in tokens {
        if d as usize > out.len() {
            return None;
        }
        for _ in 0..n {
            out.push(if d == 0 {
                v as usize
            } else {
                out[out.len() - d as usize]
            });
        }
    }
    Some((out, count))
}

fn bind(ids: &mut [usize], a: usize, b: usize) -> Option<()> {
    let (a, b) = (ids[a], ids[b]);
    if a != b {
        let from = a.max(b);
        if from < FIRST {
            return None;
        }
        for id in &mut ids[FIRST..] {
            if *id == from {
                *id = a.min(b);
            }
        }
    }
    Some(())
}

fn channels(image: Ihdr, out: &[usize], count: usize) -> Vec<Vec<usize>> {
    let step = image.channels() as usize;
    let stride = 1 + image.width as usize * step;
    let pixels = || {
        out.chunks_exact(stride)
            .flat_map(|row| row[1..].chunks_exact(step))
    };
    let mut alternatives = Vec::new();
    for a in 0..step {
        'pair: for b in a + 1..step {
            let mut values = [false; 256];
            let mut witnesses = 0;
            for p in pixels() {
                if p[a] < FIRST && p[b] < FIRST {
                    if p[a] != p[b] {
                        continue 'pair;
                    }
                    values[p[a]] = true;
                    witnesses += 1;
                }
            }
            if witnesses < 256 || values.iter().filter(|&&v| v).count() < 8 {
                continue;
            }
            let mut ids: Vec<_> = (0..FIRST + count).collect();
            for p in pixels() {
                if bind(&mut ids, p[a], p[b]).is_none() {
                    continue 'pair;
                }
            }
            if !alternatives.contains(&ids) {
                alternatives.push(ids);
            }
        }
    }
    alternatives
}

#[derive(Default, Clone, Copy)]
struct Shape {
    len: usize,
    fixed: u16,
    varying: u16,
}

#[derive(Default)]
struct Symbol {
    source: usize,
    copies: usize,
    a: i64,
    b: i64,
    filter: bool,
    shapes: Vec<Shape>,
}

struct Model {
    slots: Vec<usize>,
    symbols: Vec<Symbol>,
    target: (i64, i64),
}

impl Model {
    fn new(image: Ihdr, out: &[usize], ids: &[usize], adler: u32) -> Option<Self> {
        let mut symbols: Vec<Symbol> = Vec::new();
        let mut slots = Vec::new();
        for &source in &ids[FIRST..] {
            let index = symbols
                .iter()
                .position(|s| s.source == source)
                .unwrap_or_else(|| {
                    symbols.push(Symbol {
                        source,
                        ..Symbol::default()
                    });
                    symbols.len() - 1
                });
            symbols[index].copies += 1;
            slots.push(index);
        }
        let stride = 1 + image.width as usize * image.channels() as usize;
        let mut a = i64::from(adler & 65535) - 1;
        let mut b = i64::from(adler >> 16) - out.len() as i64;
        for (i, &source) in out.iter().enumerate() {
            let id = ids[source];
            let weight = (out.len() - i) as i64;
            if id < FIRST {
                if i % stride == 0 && id > 4 {
                    return None;
                }
                a -= id as i64;
                b -= weight * id as i64;
            } else {
                let s = &mut symbols[slots[id - FIRST]];
                s.a += 1;
                s.b += weight;
                s.filter |= i % stride == 0;
            }
        }
        Some(Self {
            slots,
            symbols,
            target: (a.rem_euclid(MOD), b.rem_euclid(MOD)),
        })
    }

    fn restrict(&mut self, codes: &[Code; 256], before: Code, after: Code) -> bool {
        for (i, s) in self.symbols.iter_mut().enumerate() {
            let mut shapes = [Shape::default(); 16];
            for (v, &Code { bits, len }) in codes.iter().enumerate() {
                if len == 0 || (s.source < FIRST && s.source != v) || (s.filter && v > 4) {
                    continue;
                }
                if i == self.slots[0]
                    && (len <= before.len || bits & ((1 << before.len) - 1) != before.bits)
                {
                    continue;
                }
                if Some(&i) == self.slots.last()
                    && (len <= after.len || bits >> (len - after.len) != after.bits)
                {
                    continue;
                }
                let shape = &mut shapes[len];
                if shape.len == 0 {
                    *shape = Shape {
                        len,
                        fixed: bits,
                        varying: 0,
                    };
                } else {
                    shape.varying |= shape.fixed ^ bits;
                    shape.fixed &= bits;
                }
            }
            s.shapes.extend(shapes.into_iter().filter(|s| s.len != 0));
            if s.shapes.is_empty() {
                return false;
            }
        }
        true
    }
}

#[derive(Default)]
struct Equations {
    rows: [(u32, u128); 32],
    free: Vec<u128>,
}

impl Equations {
    fn add(&mut self, mut crc: u32, mut mask: u128) {
        while crc != 0 {
            let i = crc.trailing_zeros() as usize;
            let row = self.rows[i];
            if row.0 == 0 {
                self.rows[i] = (crc, mask);
                return;
            }
            crc ^= row.0;
            mask ^= row.1;
        }
        self.free.push(mask);
    }

    fn solve(&self, mut crc: u32, mut bits: u128) -> Option<u128> {
        while crc != 0 {
            let row = self.rows[crc.trailing_zeros() as usize];
            if row.0 == 0 {
                return None;
            }
            crc ^= row.0;
            bits ^= row.1;
        }
        Some(bits)
    }
}

struct Search<'a> {
    data: &'a [u8],
    chunk: &'a Chunk,
    gap: Range<usize>,
    left: usize,
    required: u32,
    decode: Vec<u16>,
    work: usize,
    winner: Option<Vec<u8>>,
    veto: &'a mut Option<&'static str>,
}

impl Search<'_> {
    fn charge(&mut self, cost: usize) -> Option<()> {
        self.work = self.work.checked_sub(cost)?;
        Some(())
    }

    fn consider(&mut self, bits: u128) -> Option<()> {
        let bytes = (bits >> self.left).to_le_bytes();
        let patch = &bytes[..self.gap.len()];
        if self
            .winner
            .as_ref()
            .is_some_and(|old| &old[self.gap.clone()] == patch)
        {
            return Some(());
        }
        if self.charge(2 * self.data.len() + (128 << 10)).is_none() {
            *self.veto = Some("PNG literal search stopped before validating a checksum match");
            return None;
        }
        let mut file = self.data.to_vec();
        file[self.gap.clone()].copy_from_slice(patch);
        if crc_ok(&file, self.chunk) && byte_repair::valid(&file) {
            if self.winner.replace(file).is_some() {
                *self.veto = Some("multiple PNG literal repairs validated");
                return None;
            }
            *self.veto = Some("PNG literal search stopped before uniqueness was established");
        }
        Some(())
    }

    fn pattern(&mut self, model: &Model, chosen: &[Shape]) -> Option<()> {
        if model.slots.len() > MAX_LITERALS {
            return None;
        }
        self.charge(4096)?;
        let mut starts = [0u128; MAX_LITERALS];
        let (mut fixed, mut pos) = (0u128, 0);
        for &i in &model.slots {
            starts[i] |= 1 << pos;
            fixed |= u128::from(chosen[i].fixed) << pos;
            pos += chosen[i].len;
        }
        let contribution =
            |word: u128| crc_update(0, &(word >> self.left).to_le_bytes()[..self.gap.len()]);
        let mut equations = Equations::default();
        for (i, shape) in chosen.iter().enumerate() {
            let mut varying = shape.varying;
            while varying != 0 {
                let mask = starts[i] << varying.trailing_zeros();
                equations.add(contribution(mask), mask);
                varying &= varying - 1;
            }
        }
        let Some(mut word) = equations.solve(self.required ^ contribution(fixed), fixed) else {
            return Some(());
        };
        let trials = 1usize.checked_shl(equations.free.len() as u32)?;
        self.charge(trials.checked_mul(chosen.len() + 1)?)?;
        'candidate: for order in 0..trials {
            if order != 0 {
                word ^= equations.free[order.trailing_zeros() as usize];
            }
            let (mut a, mut b) = (0, 0);
            for (i, s) in model.symbols.iter().enumerate() {
                if s.source < FIRST {
                    continue;
                }
                let n = chosen[i].len;
                let code = (word >> starts[i].trailing_zeros()) as usize & ((1 << n) - 1);
                let entry = self.decode[code];
                let v = i64::from(entry & 255);
                if (entry >> 8) as usize != n || (s.filter && v > 4) {
                    continue 'candidate;
                }
                a += s.a * v;
                b += s.b * v;
            }
            if (a % MOD, b % MOD) == model.target {
                self.consider(word)?;
            }
        }
        Some(())
    }

    fn lengths(&mut self, model: &Model, left: usize, chosen: &mut Vec<Shape>) -> Option<()> {
        let rest = &model.symbols[chosen.len()..];
        let Some(next) = rest.first() else {
            if left == 0 {
                self.pattern(model, chosen)?;
            }
            return Some(());
        };
        self.charge(32 + rest.len())?;
        let mut min = 0;
        let mut max = 0;
        for s in &rest[1..] {
            min += s.shapes.first()?.len * s.copies;
            max += s.shapes.last()?.len * s.copies;
        }
        for &shape in &next.shapes {
            let width = shape.len * next.copies;
            if (min + width..=max + width).contains(&left) {
                chosen.push(shape);
                self.lengths(model, left - width, chosen)?;
                chosen.pop();
            }
        }
        Some(())
    }
}

fn locate(data: &[u8], chunk: &Chunk) -> Option<Range<usize>> {
    let body = chunk.data_range();
    let mut mark = None;
    let mut at = body.start;
    while at < body.end {
        let from = at;
        at += 1;
        if !matches!(data[from], 0 | 255) {
            continue;
        }
        while at < body.end && data[at] == data[from] {
            at += 1;
        }
        if (7..=12).contains(&(at - from)) && mark.replace(from..at).is_some() {
            return None;
        }
    }
    mark
}

fn search(data: &[u8], veto: &mut Option<&'static str>) -> Option<Vec<u8>> {
    let (image, z, chunk, base) = table_fill::layout(data)?;
    if image.depth != 8 || image.channels() < 2 || image.interlace != 0 {
        return None;
    }
    let gap = locate(data, &chunk)?;
    let start = base + gap.start - chunk.data_range().start;
    let stop = start + gap.len();
    let raw = image.raw_size() as usize;
    let body = &z[..z.len() - 4];
    let adler = be32(&z, body.len());
    if start < 3
        || stop >= body.len()
        || z[0] >> 4 > 7
        || z[0] & 15 != 8
        || z[1] & 32 != 0
        || u16::from_be_bytes([z[0], z[1]]) % 31 != 0
        || i64::from(adler & 65535) >= MOD
        || i64::from(adler >> 16) >= MOD
        || inflate::zlib_decompress(&z, raw)
            .is_ok_and(|v| v.consumed == z.len() && image.check_raw(&v.data))
    {
        return None;
    }
    let mut b = reader(body, 19);
    let tables = Tables {
        codes: inflate::dynamic_tables(&mut b).ok()?,
        window: 1usize << ((z[0] >> 4) + 8),
    };
    if position(&b) > start * 8 {
        return None;
    }
    let (first, prefix) = prefix(&tables, b, start * 8, raw)?;
    let left = start * 8 - first;
    if left >= 15 {
        return None;
    }
    let before = Code {
        bits: reader(body, first).bits(left as u32) as u16,
        len: left,
    };
    let codes = alphabet(&tables.codes.0)?;
    let lengths = codes.iter().map(|c| c.len).filter(|&n| n != 0);
    let min_len = lengths.clone().min()?;
    let max_len = lengths.max()?;
    let mut decode = vec![0u16; 1 << 15];
    for (v, c) in codes.iter().enumerate() {
        if c.len != 0 {
            decode[c.bits as usize] = ((c.len as u16) << 8) | v as u16;
        }
    }
    let mut template = vec![0; gap.len()];
    Checksum::new(data, &chunk, &gap).fill(&mut template, 0);
    let mut search = Search {
        data,
        chunk: &chunk,
        gap,
        left,
        required: crc_update(0, &template),
        decode,
        work: MAX_WORK,
        winner: None,
        veto,
    };
    for right in 0..15 {
        let join = stop * 8 + right;
        if join >= body.len() * 8 {
            break;
        }
        search.charge(raw + body.len())?;
        let Some((out, count)) = sources(&tables, reader(body, join), &prefix, raw) else {
            continue;
        };
        let span = join - first;
        if !(count * min_len..=count * max_len).contains(&span) {
            continue;
        }
        let after = Code {
            bits: reader(body, stop * 8).bits(right as u32) as u16,
            len: right,
        };
        search.charge(6 * raw)?;
        for ids in channels(image, &out, count) {
            search.charge(raw + count * FIRST)?;
            let Some(mut model) = Model::new(image, &out, &ids, adler) else {
                continue;
            };
            if model.restrict(&codes, before, after) {
                search.lengths(&model, span, &mut Vec::new())?;
            }
        }
    }
    *search.veto = None;
    search.winner
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    let mut veto = None;
    let winner = search(data, &mut veto);
    veto.map_or(Ok(winner), Err)
}
