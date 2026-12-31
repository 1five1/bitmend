use super::*;
use crate::jpeg::scan::{ext, HuffTable};
use std::collections::BTreeMap;

type Mask = [u16; 2];
const NONE: u16 = u16::MAX;

#[derive(Clone, Copy)]
struct Cursor {
    pos: u16,
    ones: bool,
    used: u8,
    mask: Mask,
}

impl Cursor {
    fn read(mut self, raw: &[u8], bit: u8) -> Option<Self> {
        let i = self.pos as usize / 8;
        if (raw.get(i)? >> (7 - self.pos % 8)) & 1 != bit {
            *self.mask.get_mut(self.used as usize)? = self.pos;
            self.used += 1;
        }
        self.pos += 1;
        self.ones &= bit != 0;
        if self.pos % 8 == 0 {
            if self.ones {
                let byte = *raw.get(i + 1)?;
                for j in 0..8 {
                    if byte & (128 >> j) != 0 {
                        *self.mask.get_mut(self.used as usize)? = self.pos + j;
                        self.used += 1;
                    }
                }
                self.pos += 8;
            }
            self.ones = true;
        }
        Some(self)
    }
}

struct Reader<'a> {
    raw: &'a [u8],
    tables: [&'a HuffTable; 2],
    work: usize,
    options: Vec<(Cursor, u8, i64)>,
}

impl Reader<'_> {
    fn magnitude(&mut self, c: Cursor, code: u8, width: u8, left: u8, value: i64) -> Option<()> {
        self.work = self.work.checked_sub(1)?;
        if left == 0 {
            self.options.push((
                c,
                code,
                if width == 0 {
                    0
                } else {
                    ext(value, width.into())
                },
            ));
        } else {
            for b in 0..=1 {
                if let Some(next) = c.read(self.raw, b) {
                    self.magnitude(next, code, width, left - 1, 2 * value + i64::from(b))?;
                }
            }
        }
        Some(())
    }
    fn symbol(
        &mut self,
        c: Cursor,
        ac: bool,
        depth: usize,
        skip: usize,
        prefix: usize,
    ) -> Option<()> {
        self.work = self.work.checked_sub(1)?;
        let t = self.tables[usize::from(ac)];
        let n = usize::from(t.bits[depth]);
        for b in 0..=1 {
            let Some(next) = c.read(self.raw, b) else {
                continue;
            };
            let index = 2 * prefix + usize::from(b);
            if index < n {
                let code = *t.vals.get(skip + index)?;
                let width = if ac { code & 15 } else { code };
                if (ac && (width > 10 || (width == 0 && !matches!(code, 0 | 240)))) || width > 11 {
                    continue;
                }
                self.magnitude(next, code, width, width, 0)?;
            } else if depth < 15 && skip + n < t.vals.len() {
                self.symbol(next, ac, depth + 1, skip + n, index - n)?;
            }
        }
        Some(())
    }
}

type Bounds = [(i16, i16); 8];
const OPEN: Bounds = [(i16::MIN, i16::MAX); 8];

fn possible(bounds: &mut Bounds, q: &Block, k: usize, end: usize, value: i64) -> bool {
    for j in k..end {
        let i = ZIGZAG[j];
        if i < 8 {
            continue;
        }
        let step = f64::from(q[i]);
        let scale = 64. / ((i / 8) as f64 * std::f64::consts::PI / 16.).cos();
        let centre = if j + 1 == end {
            value as f64 * step
        } else {
            0.
        };
        let radius = 0.5 * step + 0.375;
        let (low, high) = &mut bounds[i % 8];
        *low = (*low).max(((centre - radius) * scale).floor() as i16);
        *high = (*high).min(((centre + radius) * scale).ceil() as i16);
        if *low > *high {
            return false;
        }
    }
    true
}

fn enumerate(
    mut reader: Reader<'_>,
    q: &Block,
    count: usize,
    edge: usize,
    tries: &mut i64,
    limit: i64,
) -> Option<[Mask; 2]> {
    type Layer = BTreeMap<(u16, bool, u8, Bounds), Vec<Mask>>;
    let mut layers = vec![Layer::new(); 64 * count + 1];
    layers[0].insert((0, true, 0, OPEN), vec![[NONE; 2]]);
    let mut states = 16384usize;
    for layer in 0..64 * count {
        let k = layer % 64;
        for ((pos, ones, used, bounds), paths) in std::mem::take(&mut layers[layer]) {
            if *tries >= limit {
                return None;
            }
            *tries += 1;
            reader.options.clear();
            reader.symbol(
                Cursor {
                    pos,
                    ones,
                    used,
                    mask: [NONE; 2],
                },
                k != 0,
                0,
                0,
                0,
            )?;
            for &(cursor, code, value) in &reader.options {
                let end = if k == 0 {
                    1
                } else if code == 0 {
                    64
                } else {
                    k + 1 + usize::from(code >> 4)
                };
                let mut state = bounds;
                if end > 64
                    || (layer / 64 >= edge && k != 0 && !possible(&mut state, q, k, end, value))
                {
                    continue;
                }
                if end == 64 {
                    state = OPEN;
                }
                let key = (cursor.pos, cursor.ones, cursor.used, state);
                let bucket = layers[layer + end - k].entry(key).or_default();
                if bucket.is_empty() {
                    states = states.checked_sub(1)?;
                }
                for prior in &paths {
                    if bucket.len() == 3 {
                        break;
                    }
                    let mut path = cursor.mask;
                    path[..used as usize].copy_from_slice(&prior[..used as usize]);
                    bucket.push(path);
                }
            }
        }
    }
    let mut answers = Vec::new();
    for ((pos, ones, used, _), paths) in layers.pop()? {
        for mask in paths {
            let mut c = Cursor {
                pos,
                ones,
                used,
                mask,
            };
            for _ in 0..8 {
                if c.pos as usize == 8 * reader.raw.len() {
                    if c.used != 2 || answers.len() == 2 {
                        return None;
                    }
                    answers.push(c.mask);
                    break;
                }
                let Some(next) = c.read(reader.raw, 1) else {
                    break;
                };
                c = next;
            }
        }
    }
    answers.try_into().ok()
}

pub(super) fn repair(
    r: &Repairer,
    checks: &Checks,
    first: usize,
    last: usize,
    tries: &mut i64,
) -> Option<Correction> {
    let geo = r.geo();
    let hdr = r.d.hdr();
    if r.ns != 1
        || geo.ncomp != 1
        || geo.x % 8 != 0
        || geo.y % 8 != 2
        || last <= first + 1
        || !(1..=16).contains(&hdr.ri)
        || r.d.iv.len() < 2
        || r.d.n > 512
        || checks.edge.len() < 8
        || !byte_repair::complete(r)
    {
        return None;
    }
    let iv = r.d.iv.last()?;
    let begin = usize::try_from(iv.m0).ok()?;
    let edge = r.d.n.checked_sub(geo.mcux)?;
    if begin > edge || first < edge || last >= r.d.n || r.d.n - begin > 16 {
        return None;
    }
    let side = checks.sides[0].iter().find(|s| s.vertical)?;
    let mut peers = 0;
    for &g in &checks.edge {
        let b = r.d.coef_block(g);
        if g == first || g == last {
            if side.excess(&b) < 8. {
                return None;
            }
            let mut columns = 0u8;
            for test in &side.tests {
                if test.excess(&b) > 1e-5 {
                    columns |= 1 << test.row;
                }
            }
            if (g == first && columns.count_ones() < 3) || (g == last && columns.count_ones() != 1)
            {
                return None;
            }
        } else {
            if side.excess(&b) > 1e-5 {
                return None;
            }
            peers += usize::from(b[8..].iter().any(|&v| v != 0.));
        }
    }
    if peers < 5 || edit_vote::consistency(r) != Some(true) || r.first_conflict().is_some() {
        return None;
    }
    let start = r.d.start + *r.raw_index().get(usize::try_from(iv.ub).ok()?)?;
    let raw = r.data.get(start..r.d.eoi?)?;
    if !(1..=256).contains(&raw.len()) {
        return None;
    }
    let scan = hdr.scan.first()?;
    let reader = Reader {
        raw,
        tables: [
            hdr.dc[scan.td as usize].as_ref()?,
            hdr.ac[scan.ta as usize].as_ref()?,
        ],
        work: 750000,
        options: Vec::new(),
    };
    let masks = enumerate(
        reader,
        &r.qt[0],
        r.d.n - begin,
        edge - begin,
        tries,
        r.max_tries,
    )?;
    let &p = masks[0].iter().find(|p| masks[1].contains(p))?;
    let address = |i: u16| (start + usize::from(i) / 8, (i % 8) as u8);
    let (offset, bit) = address(p);
    if containing_block(r, offset, bit) != Some(first)
        || bit_consensus::amplitudes(r, offset)? & (128 >> bit) != 0
        || tries.checked_add(3)? > r.max_tries
    {
        return None;
    }
    let original = r.d.coef_array();
    let mut fixed = None;
    let mut tails = [0usize; 2];
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    for i in 0..=2 {
        let mut trial = bytes.clone();
        if i < 2 {
            let &other = masks[i].iter().find(|&&q| q != p)?;
            let (at, k) = address(other);
            if containing_block(r, at, k) != Some(last)
                || bit_consensus::amplitudes(r, at)? & (128 >> k) == 0
            {
                return None;
            }
            trial[at] ^= 128 >> k;
        }
        *tries += 1;
        let image = byte_repair::decode(&trial).ok()??;
        if !byte_repair::complete(&image)
            || image.d.dc != r.d.dc
            || image.d.blk_pos != r.d.blk_pos
            || image.first_conflict().is_some()
            || edit_vote::consistency(&image) != Some(true)
        {
            return None;
        }
        let blocks = image.d.coef_array();
        if motifs::encode(&image, &blocks)? != trial
            || side.excess(&blocks[first]) > 1e-5
            || blocks
                .iter()
                .enumerate()
                .any(|(g, b)| g != first && (i == 2 || g != last) && b != &original[g])
            || (1..64)
                .filter(|&k| original[first][k] != blocks[first][k])
                .count()
                < 4
            || fixed
                .replace(blocks[first])
                .is_some_and(|prior| prior != blocks[first])
        {
            return None;
        }
        if i < 2 {
            let mut changed = (0..64).filter(|&k| original[last][k] != blocks[last][k]);
            let k = changed.next()?;
            if k < 8
                || changed.next().is_some()
                || blocks[last][k] != -original[last][k]
                || side.excess(&blocks[last]) > 1e-5
            {
                return None;
            }
            tails[i] = k;
        }
    }
    if tails[0] == tails[1] || tails[0] % 8 != tails[1] % 8 {
        return None;
    }
    Some(Correction { offset, bit, bytes })
}
