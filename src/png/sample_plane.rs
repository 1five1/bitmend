use super::{
    byte_repair,
    copy_tail::{alphabet, Code},
    erasures::Checksum,
    inflate::{self, Bits, Huff, DBASE, DEXT, LBASE, LEXT},
    salvage::{self, ADAM7},
    table_fill,
    token_index::{Index, Tables, Window},
    Ihdr,
};
use std::ops::Range;

mod indexed;
pub(super) use indexed::palette;

const MAX_STREAM: usize = 8192;
const MAX_RAW: usize = 65536;
const MAX_BRANCHES: usize = 1 << 21;
const MAX_COPY_STEPS: usize = 1 << 22;
const MAX_PROBES: usize = 1 << 18;
const MAX_WORK: usize = 128 << 20;
const LIMIT: &str = "PNG sample prediction exceeded its search limits";

#[derive(Clone, Copy)]
struct Row {
    start: usize,
    end: usize,
    prev: Option<usize>,
    x: usize,
    step: usize,
    y: usize,
}

struct Grid {
    rows: Vec<Row>,
    channels: usize,
    raw: usize,
}

impl Grid {
    fn new(h: Ihdr) -> Option<Self> {
        if h.depth != 8
            || !matches!(h.color, 2 | 3 | 6)
            || u64::from(h.width) * u64::from(h.height) > MAX_RAW as u64
            || h.raw_size() > MAX_RAW as u64
        {
            return None;
        }
        let (w, hgt) = (h.width as usize, h.height as usize);
        let channels = h.channels() as usize;
        let passes: &[_] = if h.interlace == 0 {
            &[(0, 0, 1, 1)]
        } else {
            &ADAM7
        };
        let mut rows = Vec::new();
        let mut start = 0;
        for &(x, y0, step, dy) in passes {
            if x >= w {
                continue;
            }
            let stride = 1 + channels * (w - x).div_ceil(step);
            let mut prev = None;
            for y in (y0..hgt).step_by(dy) {
                let end = start + stride;
                rows.push(Row {
                    start,
                    end,
                    prev,
                    x,
                    step,
                    y,
                });
                prev = Some(start);
                start = end;
            }
        }
        (start == h.raw_size() as usize).then_some(Self {
            rows,
            channels,
            raw: start,
        })
    }

    fn unfilter(&self, bytes: &mut [u8]) -> Option<()> {
        for row in &self.rows {
            if row.start >= bytes.len() {
                break;
            }
            let end = bytes.len().min(row.end);
            let (prior, line) = bytes[..end].split_at_mut(row.start);
            let above = row.prev.map_or(&[][..], |p| &prior[p + 1..]);
            let code = line[0];
            if !salvage::unfilter(&mut line[1..], above, self.channels, code) {
                return None;
            }
        }
        Some(())
    }

    fn fit(&self, pixels: &[u8]) -> Option<Model> {
        let mut observations = Vec::new();
        let mut levels = [false; 256];
        for row in &self.rows {
            if row.start >= pixels.len() {
                break;
            }
            let part = &pixels[row.start + 1..row.end.min(pixels.len())];
            for (i, p) in part.chunks_exact(self.channels).enumerate() {
                observations.push((row.x + i * row.step, row.y, p));
                levels[p[0] as usize] = true;
            }
        }
        if observations.len() < 128 || levels.iter().filter(|&&v| v).count() < 16 {
            return None;
        }
        let &(0, 0, origin) = observations.first()? else {
            return None;
        };
        let &(sx, _, h) = observations
            .iter()
            .filter(|&&(x, y, _)| x > 0 && y == 0)
            .min_by_key(|v| v.0)?;
        let &(_, sy, v) = observations
            .iter()
            .filter(|&&(x, y, _)| y > 0 && x == 0)
            .min_by_key(|v| v.1)?;
        let mut planes = [Plane::default(); 3];
        for channel in 1..self.channels {
            let mut fit = None;
            for (mul, shift) in (-4i8..=4).map(|m| (m, 0)).chain([(-1, 1), (1, 1)]) {
                let value =
                    |p: &[u8]| p[channel].wrapping_sub((p[0] >> shift).wrapping_mul(mul as u8));
                let bias = value(origin);
                let line = Plane {
                    bias,
                    dx: value(h).wrapping_sub(bias),
                    dy: value(v).wrapping_sub(bias),
                    mul: mul as u8,
                    shift,
                };
                if observations.iter().all(|&(x, y, p)| {
                    x % sx == 0 && y % sy == 0 && p[channel] == line.at(x / sx, y / sy, p[0])
                }) && fit.replace(line).is_some()
                {
                    return None;
                }
            }
            planes[channel - 1] = fit?;
        }
        Some(Model { sx, sy, planes })
    }
}

#[derive(Clone, Copy, Default)]
struct Plane {
    bias: u8,
    dx: u8,
    dy: u8,
    mul: u8,
    shift: u32,
}
impl Plane {
    fn at(self, x: usize, y: usize, first: u8) -> u8 {
        self.bias
            .wrapping_add(self.dx.wrapping_mul(x as u8))
            .wrapping_add(self.dy.wrapping_mul(y as u8))
            .wrapping_add(self.mul.wrapping_mul(first >> self.shift))
    }
}

struct Model {
    sx: usize,
    sy: usize,
    planes: [Plane; 3],
}

enum Pattern {
    Channels(Model),
    Indexed([u8; 2]),
}

fn position(b: &Bits<'_>) -> usize {
    b.pos * 8 - b.cnt as usize
}

struct Copies {
    lengths: Vec<Vec<Code>>,
    distances: Vec<Code>,
}
impl Copies {
    fn symbols(
        h: &Huff,
        first: usize,
        base: &[u16],
        extra: &[u8],
        limit: usize,
        mut visit: impl FnMut(usize, Code),
    ) -> Option<()> {
        let mut p = 0u16;
        while p < 1 << 15 {
            let word = p.reverse_bits() >> 1;
            let bytes = word.to_le_bytes();
            let mut b = Bits::new(&bytes, 0);
            let sym = match h.decode(&mut b) {
                Ok(s) => s as usize,
                Err(inflate::InflateError::BadCode) if first == 0 && p != 0 => break,
                Err(_) => return None,
            };
            let width = position(&b);
            if sym >= first && sym - first < base.len() {
                let j = sym - first;
                let lo = base[j] as usize;
                for n in lo..(lo + (1 << extra[j])).min(limit + 1) {
                    visit(
                        n,
                        Code {
                            word: u64::from(word) | (((n - lo) as u64) << width),
                            len: width + extra[j] as usize,
                        },
                    );
                }
            }
            p += 1 << (15 - width);
        }
        Some(())
    }
    fn new(t: &Tables, prefix: usize) -> Option<Self> {
        let mut lengths = vec![Vec::new(); 259];
        Self::symbols(&t.codes.0, 257, &LBASE, &LEXT, 258, |n, c| {
            lengths[n].push(c)
        })?;
        let max = t.window.min(prefix + 258);
        let mut distances = vec![Code::default(); max + 1];
        Self::symbols(&t.codes.1, 0, &DBASE, &DEXT, max, |n, c| distances[n] = c)?;
        Some(Self { lengths, distances })
    }
}

fn prefix(z: &[u8], stop: usize, raw: usize) -> Option<(Vec<u8>, Tables, Code, usize)> {
    let mut b = Bits::new(&z[..z.len() - 4], 2);
    if b.bits(3) != 5 || z[0] >> 4 > 7 {
        return None;
    }
    let tables = Tables {
        codes: inflate::dynamic_tables(&mut b).ok()?,
        window: 1 << (8 + (z[0] >> 4)),
    };
    if position(&b) > stop {
        return None;
    }
    let mut out = Vec::with_capacity(raw);
    let mut copies = 0;
    let mut retained = Code::default();
    while position(&b) < stop {
        let p = position(&b);
        let t = tables.token(&mut b);
        if position(&b) > stop {
            let len = stop - p;
            if len >= 15 {
                return None;
            }
            let mut head = Bits::new(z, p / 8);
            head.bits((p % 8) as u32);
            retained = Code {
                word: head.bits(len as u32) as u64,
                len,
            };
            break;
        }
        let (n, d, l) = t?;
        copies += usize::from(d > 0);
        if n == 0 || d as usize > out.len() || out.len() + n as usize >= raw {
            return None;
        }
        for _ in 0..n {
            out.push(if d == 0 {
                l
            } else {
                out[out.len() - d as usize]
            });
        }
    }
    Some((out, tables, retained, copies))
}

struct Search<'a> {
    data: &'a [u8],
    file: Range<usize>,
    z: Vec<u8>,
    at: usize,
    crc: Checksum,
    index: Index,
    scratch: inflate::Scratch,
    grid: Grid,
    model: Pattern,
    codes: [Code; 256],
    copies: Option<(Copies, Vec<u8>)>,
    pixels: Vec<u8>,
    winner: Option<Vec<u8>>,
    branches: usize,
    probes: usize,
    work: usize,
    refinement: bool,
}

impl Search<'_> {
    fn check(&mut self, bits: u128, used: usize) -> Result<(), &'static str> {
        let n = self.file.len();
        let free = n - 4;
        let mut patch = [0u8; 16];
        patch[..free].copy_from_slice(&bits.to_le_bytes()[..free]);
        self.crc.fill(&mut patch[..n], free);
        let end = used.div_ceil(8);
        if end > n {
            if self.at + end > self.z.len() - 4 {
                return Ok(());
            }
            patch[n..end].copy_from_slice(&self.z[self.at + n..self.at + end]);
        }
        if (u128::from_le_bytes(patch) ^ bits) & ((1u128 << used) - 1) != 0 {
            return Ok(());
        }
        self.probes = self.probes.checked_sub(1).ok_or(LIMIT)?;
        self.z[self.at..self.at + n].copy_from_slice(&patch[..n]);
        if !self
            .index
            .possible(&self.z, self.at, self.at + n, Window::Full)
        {
            return Ok(());
        }
        let raw = self.grid.raw;
        self.work = self
            .work
            .checked_sub(raw + self.z.len() + 6656)
            .ok_or(LIMIT)?;
        let Some(decoded) = self.scratch.exact(&self.z, raw) else {
            return Ok(());
        };
        self.work = self
            .work
            .checked_sub(24 * raw + self.data.len() + 6656)
            .ok_or(LIMIT)?;
        let mut values = decoded.to_vec();
        if self.grid.unfilter(&mut values).is_none() {
            return Ok(());
        }
        let supported = match &self.model {
            Pattern::Channels(_) => self.grid.fit(&values).is_some(),
            Pattern::Indexed(levels) => self.grid.levels(&values) == Some(*levels),
        };
        if !supported {
            return Ok(());
        }
        let mut file = self.data.to_vec();
        file[self.file.clone()].copy_from_slice(&patch[..n]);
        if byte_repair::valid(&file) {
            if self.winner.as_ref().is_some_and(|v| v != &file) {
                return Err("different PNG channel repairs validated");
            }
            self.winner = Some(file);
        }
        Ok(())
    }

    fn prediction(&self, row: Row, i: usize) -> Option<(u8, u8, u8)> {
        let n = self.grid.channels;
        Some(if i == row.start {
            (0, 4, 0)
        } else {
            let j = i - row.start - 1;
            let left = if j >= n { self.pixels[i - n] } else { 0 };
            let above = row.prev.map_or(0, |p| self.pixels[p + 1 + j]);
            let corner = row
                .prev
                .filter(|_| j >= n)
                .map_or(0, |p| self.pixels[p + 1 + j - n]);
            let a = salvage::predictor(self.pixels[row.start], left, above, corner);
            if j % n == 0 {
                (0, 255, a)
            } else {
                let x = row.x + (j / n) * row.step;
                let Pattern::Channels(model) = &self.model else {
                    return None;
                };
                if x % model.sx != 0 || row.y % model.sy != 0 {
                    return None;
                }
                let p = model.planes[j % n - 1];
                let v = p
                    .at(x / model.sx, row.y / model.sy, self.pixels[i - j % n])
                    .wrapping_sub(a);
                (v, v, a)
            }
        })
    }

    fn copy_run(
        &mut self,
        row: Row,
        book: &Copies,
        raw: &mut Vec<u8>,
        first: Option<Code>,
        steps: &mut usize,
    ) -> Result<(), &'static str> {
        let start = raw.len();
        let max = (row.end - start).min(258);
        if max < 3 {
            return Ok(());
        }
        let width = 8 * (self.file.len() - 4);
        let last = start.min(book.distances.len() - 1);
        *steps = steps.checked_sub(last).ok_or(LIMIT)?;
        for d in 1..=last {
            let dist = book.distances[d];
            if dist.len == 0 {
                continue;
            }
            for n in 1..=max {
                *steps = steps.checked_sub(1).ok_or(LIMIT)?;
                let i = raw.len();
                let byte = raw[i - d];
                let Some((lo, hi, adjust)) = self.prediction(row, i) else {
                    self.refinement = true;
                    break;
                };
                if !(lo..=hi).contains(&byte) {
                    break;
                }
                self.pixels[i] = byte.wrapping_add(adjust);
                raw.push(byte);
                for len in &book.lengths[n] {
                    let code = Code {
                        word: len.word | (dist.word << len.len),
                        len: len.len + dist.len,
                    };
                    if let Some(prefix) = first {
                        if prefix.len + code.len >= width {
                            let word =
                                u128::from(prefix.word) | (u128::from(code.word) << prefix.len);
                            self.check(word, prefix.len + code.len)?;
                        }
                    } else if code.len >= width {
                        self.check(u128::from(code.word), code.len)?;
                    } else if n % self.grid.channels == 0 {
                        self.copy_run(row, book, raw, Some(code), steps)?;
                    }
                }
            }
            raw.truncate(start);
        }
        Ok(())
    }

    fn walk(
        &mut self,
        mut line: usize,
        i: usize,
        bits: u64,
        used: usize,
        prior: Code,
    ) -> Result<(), &'static str> {
        if used >= (self.file.len() - 4) * 8 {
            return self.check(u128::from(bits), used);
        }
        if i >= self.grid.raw {
            return Ok(());
        }
        if i == self.grid.rows[line].end {
            line += 1;
        }
        let row = self.grid.rows[line];
        let Some((from, to, adjust)) = self.prediction(row, i) else {
            self.refinement = true;
            return Ok(());
        };
        self.branches = self
            .branches
            .checked_sub(1 + (to - from) as usize)
            .ok_or(LIMIT)?;
        for v in from..=to {
            let code = self.codes[v as usize];
            if code.len <= prior.len || code.word & ((1 << prior.len) - 1) != prior.word {
                continue;
            }
            self.pixels[i] = v.wrapping_add(adjust);
            self.walk(
                line,
                i + 1,
                bits | ((code.word >> prior.len) << used),
                used + code.len - prior.len,
                Code::default(),
            )?;
        }
        Ok(())
    }
}

fn prepare(data: &[u8]) -> Option<(Search<'_>, usize, usize, Code)> {
    let (h, z, c, base) = table_fill::layout(data)?;
    if z.len() > MAX_STREAM {
        return None;
    }
    let grid = Grid::new(h)?;
    let mut file = None;
    let body = c.data_range();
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
        if (7..=9).contains(&(i - start)) && file.replace(start..i).is_some() {
            return None;
        }
    }
    let file = file?;
    let at = base + file.start - body.start;
    if at < 3
        || at + file.len() > z.len() - 4
        || inflate::zlib_decompress(&z, grid.raw)
            .is_ok_and(|f| f.consumed == z.len() && h.check_raw(&f.data))
    {
        return None;
    }
    let (mut pixels, tables, prior, observed) = prefix(&z, at * 8, grid.raw)?;
    let start = pixels.len();
    let line = grid.rows.partition_point(|r| r.end <= start);
    let row = *grid.rows.get(line)?;
    let use_copies = prior.len == 0
        && observed >= 4
        && start > row.start
        && (start - row.start - 1) % grid.channels == 0
        && row.end - start >= grid.channels + 3;
    let indexed = h.color == 3;
    if indexed && (observed < 3 || prior.len == 0 || start > 1024) {
        return None;
    }
    let history = (indexed || use_copies).then(|| pixels.clone());
    grid.unfilter(&mut pixels)?;
    let model = if indexed {
        let levels = grid.levels(&pixels)?;
        if usize::from(levels[1]) >= indexed::entries(data)? {
            return None;
        }
        Pattern::Indexed(levels)
    } else {
        Pattern::Channels(grid.fit(&pixels)?)
    };
    let codes = alphabet(&tables.codes.0)?;
    let copies = if let Some(raw) = history {
        let extent = if indexed { grid.raw } else { start };
        Some((Copies::new(&tables, extent)?, raw))
    } else {
        None
    };
    pixels.resize(grid.raw, 0);
    let index = Index::new(&z, h)?;
    if !index.placement(at, at + file.len()) {
        return None;
    }
    let crc = Checksum::new(data, &c, &file);
    Some((
        Search {
            data,
            file,
            z,
            at,
            crc,
            index,
            scratch: inflate::Scratch::default(),
            grid,
            model,
            codes,
            copies,
            pixels,
            winner: None,
            branches: MAX_BRANCHES,
            probes: MAX_PROBES,
            work: MAX_WORK,
            refinement: false,
        },
        line,
        start,
        prior,
    ))
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    if data.get(25) == Some(&3) {
        return Ok(None);
    }
    let Some((mut s, line, start, prior)) = prepare(data) else {
        return Ok(None);
    };
    s.walk(line, start, 0, 0, prior)?;
    if let Some((book, mut raw)) = s.copies.take() {
        let mut steps = MAX_COPY_STEPS;
        s.copy_run(s.grid.rows[line], &book, &mut raw, None, &mut steps)?;
    }
    s.finish()
}

impl Search<'_> {
    fn finish(self) -> Result<Option<Vec<u8>>, &'static str> {
        if self.refinement && self.winner.is_some() {
            return Err("PNG sample prediction cannot rule out finer Adam7 coordinates");
        }
        Ok(self.winner)
    }
}
