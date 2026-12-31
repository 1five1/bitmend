use super::*;
use crate::jpeg::edge_extension::Side;

#[derive(Clone, Copy, Default)]
struct Measure {
    error: [f64; 2],
    gradient: f64,
    bend: f64,
    tail: f64,
}

impl Measure {
    fn new(p: &Block, w: usize, models: [Palette; 2]) -> Self {
        let mut out = Self::default();
        for row in 0..8 {
            let start = 8 * row;
            let tail = &p[start + w..start + 8];
            let mean = tail.iter().map(|&v| f64::from(v)).sum::<f64>() / tail.len() as f64;
            out.tail += tail
                .iter()
                .map(|&v| (f64::from(v) - mean).powi(2))
                .sum::<f64>();
            for x in 0..w {
                let i = start + x;
                let z = f64::from(p[i]);
                for j in 0..2 {
                    out.error[j] += models[j].loss(z);
                }
                for (at, step) in [(x, 1), (row, 8)] {
                    if at > 0 {
                        out.gradient += (z - f64::from(p[i - step])).powi(2);
                    }
                    if at > 1 {
                        out.bend +=
                            (z - 2. * f64::from(p[i - step]) + f64::from(p[i - 2 * step])).powi(2);
                    }
                }
            }
        }
        out
    }

    fn ahead(self, other: Self) -> bool {
        self.gradient * 1.2 < other.gradient
            && self.bend * 1.2 < other.bend
            && self.tail * 1.2 < other.tail
            && (0..2).all(|i| 1.1 * self.error[i] < other.error[i])
    }
}

fn level(p: &Block, w: usize, models: [Palette; 2]) -> Option<bool> {
    let high = f64::from(p[0]) > 0.5 * (models[0].low + models[0].high);
    for row in p.chunks_exact(8) {
        for &v in &row[..w] {
            if models
                .iter()
                .any(|f| (f64::from(v) > 0.5 * (f.low + f.high)) != high)
            {
                return None;
            }
        }
    }
    Some(high)
}

fn continuation(
    before: &Block,
    after: &Block,
    w: usize,
    models: [Palette; 2],
    high: bool,
    neighbors: [(&Block, bool); 3],
) -> bool {
    let gap = (models[0].high - models[0].low).min(models[1].high - models[1].low);
    let mut support = 0;
    let mut independent = false;
    for ((peer, outside), (n, start, other, step)) in
        neighbors
            .into_iter()
            .zip([(8, 0, 7, 8), (w, 0, 56, 1), (w, 56, 0, 1)])
    {
        let mut old = 0.;
        let mut new = 0.;
        let mut matches = 0;
        for i in 0..n {
            let p = f64::from(peer[other + i * step]);
            let j = start + i * step;
            old += (f64::from(before[j]) - p).powi(2);
            new += (f64::from(after[j]) - p).powi(2);
            matches += usize::from(models.iter().all(|f| (p > 0.5 * (f.low + f.high)) == high));
        }
        let rms = |v: f64| (v / n as f64).sqrt();
        if rms(new) > rms(old) + gap / 6. {
            return false;
        }
        if 4 * matches >= 3 * n {
            support += 1;
            independent |= outside;
        }
    }
    support >= 2 && independent
}

fn locate(r: &Repairer, side: &Side, w: usize) -> Option<(usize, Measure)> {
    let pilot = Palette::fit(r, sites(r, &[], None))?;
    let geo = r.geo();
    let rows = geo.y / (8 * geo.vmax);
    let mut references = Vec::new();
    for y in 0..rows {
        let m = (y + 1) * geo.mcux - 1;
        let g = (m + 1) * r.ns - 1;
        if !side.covers(r, g) || side.excess(&r.d.coef_block(g)) > 1e-5 {
            return None;
        }
        let p = &r.pix[g];
        if level(p, w, [pilot; 2]).is_none() {
            continue;
        }
        let a = Measure::new(p, w, [pilot; 2]);
        if a.gradient > 0. && a.tail > 0. {
            references.push((m, a));
        }
    }
    let ri = r.d.hdr().ri;
    let &(m, a) = references
        .iter()
        .max_by(|a, b| a.1.tail.total_cmp(&b.1.tail))?;
    let mut last = None;
    let mut support = 0;
    let mut before = false;
    let mut after = false;
    let mut limit = Measure::default();
    for (other, v) in references {
        if m == other {
            continue;
        }
        if a.tail <= v.tail
            || a.gradient <= v.gradient
            || a.tail * a.gradient <= 3. * v.tail * v.gradient
        {
            return None;
        }
        if other / ri == m / ri {
            continue;
        }
        if last.replace(other / ri) != Some(other / ri) {
            support += 1;
        }
        before |= other < m;
        after |= other > m;
        limit.tail = limit.tail.max(v.tail);
        limit.gradient = limit.gradient.max(v.gradient);
        limit.bend = limit.bend.max(v.bend);
    }
    (support >= 3 && before && after).then_some((m, limit))
}

pub(in crate::jpeg) fn repair(r: &mut Repairer, tries: &mut i64) -> Option<Correction> {
    if !eligible(r, *tries) || r.qt.iter().flatten().any(|q| !(1.0..=255.).contains(q)) {
        return None;
    }
    let geo = r.geo();
    let w = geo.x.div_ceil(geo.hmax) % 8;
    if !(2..=5).contains(&w) || geo.y / (8 * geo.vmax) < 4 {
        return None;
    }
    let side = Side::new(geo.x, geo.hmax, false, &r.qt[2])?;
    let (m, limit) = locate(r, &side, w)?;
    let stride = geo.mcux;
    if m % stride == 0 || m < stride || (m / stride + 1) >= geo.y / (8 * geo.vmax) {
        return None;
    }
    let g = (m + 1) * r.ns - 1;
    let fits = models(r, &[m / r.d.hdr().ri])?;
    let original_level = level(&r.pix[g], w, fits)?;
    let before = Measure::new(&r.pix[g], w, fits);
    let count = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
    if !(1..=512).contains(&count) || tries.checked_add(count + 1)? > r.max_tries {
        return None;
    }
    r.blkpos_init();
    let (bits, options, cost) = r.aligned_ac_options(g, r.raw_index());
    *tries += cost;
    if *tries >= r.max_tries || bits.len() != options.len() {
        return None;
    }
    let mut choices = Vec::new();
    for (flip, b) in bits.into_iter().zip(options) {
        if side.excess(&b) > 1e-5 {
            continue;
        }
        let p = idct_block(&b, &r.qt[2]);
        choices.push((flip, b, Measure::new(&p, w, fits)));
    }
    let &((offset, bit), b, pick) = choices
        .iter()
        .min_by(|a, b| a.2.error[0].total_cmp(&b.2.error[0]))?;
    let pixels = idct_block(&b, &r.qt[2]);
    let step = r.d.hdr().ri;
    let neighbors =
        [m - 1, m - stride, m + stride].map(|j| (&r.pix[(j + 1) * r.ns - 1], j / step != m / step));
    if pick.tail * 1.8 >= before.tail
        || pick.gradient * 2. >= before.gradient
        || pick.bend * 2. >= before.bend
        || pick.gradient >= limit.gradient
        || pick.tail >= limit.tail
        || pick.bend >= limit.bend
        || (0..2).any(|i| pick.error[i] * 1.35 >= before.error[i])
        || choices
            .iter()
            .any(|(flip, _, score)| *flip != (offset, bit) && !pick.ahead(*score))
        || level(&pixels, w, fits)? != original_level
        || !continuation(&r.pix[g], &pixels, w, fits, original_level, neighbors)
    {
        return None;
    }
    let mask = 128 >> bit;
    if r.data[offset] == 255
        || r.data[offset] ^ mask == 255
        || containing_block(r, offset, bit) != Some(g)
        || bit_consensus::amplitudes(r, offset)? & mask != 0
    {
        return None;
    }
    let mut expected = r.d.coef_array();
    if expected[g][0] != b[0]
        || (1..64).filter(|&k| expected[g][k] != b[k]).count() < 4
        || motifs::encode(r, &expected)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    expected[g] = b;
    *tries += 1;
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= mask;
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !verified(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.coef_array() != expected
        || bit_consensus::amplitudes(&fixed, offset)? & mask != 0
    {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}
