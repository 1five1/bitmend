use super::{byte_evidence, byte_repair, byte_restarts, motifs, scan::Block, Repairer};
use std::ops::Range;

const FLANK: usize = 8;
const MAX_PERIOD: usize = 12;

fn bounds(r: &Repairer, failed: usize) -> Option<Range<usize>> {
    let mut start = r.d.start;
    let mut index = 0;
    let mut result = None;
    for (j, p) in r.data[start..].windows(2).enumerate() {
        if p[0] != 255 || !(208..=215).contains(&p[1]) {
            continue;
        }
        if p[1] != 208 + (index % 8) as u8 {
            return None;
        }
        let stop = r.d.start + j;
        if index == failed {
            result = Some(start..stop);
        }
        start = stop + 2;
        index += 1;
    }
    if index + 1 != r.d.iv.len() {
        return None;
    }
    if index == failed {
        result = Some(start..r.d.eoi?);
    }
    result
}

fn localized(old: &[u8], new: &[u8], before: usize, after: usize) -> bool {
    if old == new || old.len().min(new.len()) < before + after || old.len() > new.len() {
        return false;
    }
    let left = old.iter().zip(new).take_while(|(a, b)| a == b).count();
    let right = old
        .iter()
        .rev()
        .zip(new.iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    if left < before || right < after {
        return false;
    }
    if old.len() < new.len() {
        return new.len() - old.len() <= 16 && left + right >= old.len();
    }
    let delta = &old[left..old.len() - right];
    delta.len() == 1
        || (delta.len() <= 16
            && matches!(delta[0], 0 | 255)
            && delta.iter().all(|&v| v == delta[0]))
}

struct Field<'a> {
    r: &'a Repairer,
    blocks: Vec<Block>,
    width: usize,
    height: usize,
}

impl Field<'_> {
    fn mcu(&self, m: usize) -> &[Block] {
        &self.blocks[m * self.r.ns..(m + 1) * self.r.ns]
    }

    fn agrees(&self, m: usize, period: usize, vertical: bool) -> bool {
        let stride = self.r.geo().mcux;
        let (x, y) = (m % stride, m / stride);
        if x >= self.width || y >= self.height {
            return false;
        }
        let (pos, limit, step) = if vertical {
            (y, self.height, period * stride)
        } else {
            (x, self.width, period)
        };
        if pos < period || pos + period >= limit {
            return false;
        }
        let valid = |i: usize| self.r.d.iv[i / self.r.d.hdr().ri].valid;
        let witness = self.mcu(m - step);
        let matches = |i| valid(i) && self.mcu(i) == witness;
        if !valid(m - step) || !matches(m + step) {
            return false;
        }
        let lower = pos >= 2 * period;
        let upper = pos + 2 * period < limit;
        (lower || upper) && (!lower || matches(m - 2 * step)) && (!upper || matches(m + 2 * step))
    }
}

fn raw_at(r: &Repairer, m: usize) -> Option<usize> {
    let bit = usize::try_from(r.d.blk_pos[m * r.ns]).ok()?;
    Some(r.d.start + *r.raw_index().get(bit / 8)?)
}

pub(super) fn repair(r: &Repairer) -> Option<Vec<u8>> {
    let d = &r.d;
    let ri = d.hdr().ri;
    if d.valid
        || ri < 3
        || d.iv.len() < 4
        || d.iv.len() != d.intervals.len()
        || r.data.len() > 2 << 20
        || r.pix.len() > 16384
        || d.eoi != r.data.len().checked_sub(2)
        || byte_restarts::valid_with_fill(&r.data, &r.sh)
    {
        return None;
    }
    let mut broken = d.iv.iter().filter(|iv| !iv.valid);
    let iv = broken.next()?;
    if broken.next().is_some() {
        return None;
    }
    let (lo, hi) = (iv.m0 as usize, iv.m1 as usize);
    if hi - lo < 3 || hi - lo > 256 {
        return None;
    }
    let span = bounds(r, iv.k)?;
    let old = &r.data[span.clone()];
    if old.len() < 2 * FLANK {
        return None;
    }
    let geo = r.geo();
    let (h, v) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let mut field = Field {
        r,
        blocks: d.coef_array(),
        width: geo.x / (8 * h),
        height: geo.y / (8 * v),
    };
    let range = lo * r.ns..hi * r.ns;
    let saved = field.blocks[range.clone()].to_vec();
    let mut winner: Option<(Vec<u8>, usize)> = None;
    let mut budget = 24.min(196608 / r.pix.len()).min((16 << 20) / r.data.len());

    for vertical in [false, true] {
        for period in 1..=MAX_PERIOD {
            let step = if vertical { period * geo.mcux } else { period };
            if step < ri {
                continue;
            }
            let mut first = hi;
            while first > lo && field.agrees(first - 1, period, vertical) {
                first -= 1;
            }
            if hi - first < 3 {
                continue;
            }
            let mut matching = false;
            for start in first..hi - 2 {
                let matches = d.known[start * r.ns..(start + 1) * r.ns].iter().all(|&v| v)
                    && field.mcu(start) == field.mcu(start - step);
                let new_run = matches && !matching;
                matching = matches;
                if !new_run {
                    continue;
                }
                let left = raw_at(r, start)?.checked_sub(span.start)? + FLANK;
                if old.len() < left + FLANK {
                    continue;
                }
                let src = (start - step) * r.ns..(hi - step) * r.ns;
                if !field.blocks[src.clone()]
                    .iter()
                    .any(|b| b[1..].iter().any(|&x| x != 0.))
                {
                    continue;
                }
                budget = budget.checked_sub(1)?;
                field.blocks.copy_within(src, start * r.ns);
                let trial = motifs::encode(r, &field.blocks);
                field.blocks[range.clone()].copy_from_slice(&saved);
                let Some(bytes) = trial else { continue };
                if !bytes.starts_with(&r.data[..span.start])
                    || !bytes.ends_with(&r.data[span.end..])
                {
                    continue;
                }
                let end = bytes.len().checked_sub(r.data.len() - span.end)?;
                let Some(new) = bytes.get(span.start..end) else {
                    continue;
                };
                if !localized(old, new, left, FLANK) {
                    continue;
                }
                if let Some((prior, m)) = &mut winner {
                    if *prior != bytes {
                        return None;
                    }
                    *m = (*m).min(start);
                } else {
                    winner = Some((bytes, start));
                }
            }
        }
    }

    let (bytes, start) = winner?;
    let fixed = Repairer::new(bytes, false).ok()?;
    if !byte_repair::complete(&fixed) {
        return None;
    }
    let new_span = bounds(&fixed, iv.k)?;
    let new = &fixed.data[new_span.clone()];
    let bit = fixed.d.blk_pos[(start + 1) * r.ns];
    if bit < 0 || fixed.d.blk_pos[start * r.ns] != d.blk_pos[start * r.ns] {
        return None;
    }
    let left = raw_at(&fixed, start + 1)? + usize::from(bit % 8 != 0);
    let before = left
        .max(raw_at(&fixed, start)? + FLANK)
        .checked_sub(new_span.start)?;
    let after = new_span
        .end
        .checked_sub(raw_at(&fixed, hi - 1)?)?
        .max(FLANK);
    if !localized(old, new, before, after) {
        return None;
    }
    byte_evidence::score(&fixed)?;
    Some(fixed.data.as_ref().clone())
}
