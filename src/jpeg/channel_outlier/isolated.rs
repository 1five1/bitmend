use super::*;
use crate::jpeg::{
    edit_review::{self, Change},
    scan::idct_block,
};

struct Estimate {
    plane: Model,
    scale: [f64; 64],
}

impl Estimate {
    fn new(plane: Model) -> Self {
        let scale = plane
            .weights
            .map(|w| 1. / (0.35 + w.iter().map(|v| v * v).sum::<f64>() / 12.).sqrt());
        Self { plane, scale }
    }
    fn error(&self, tile: &[Block], k: usize) -> f64 {
        let value = (0..3)
            .map(|s| tile[s][k] as f64 * self.plane.weights[k][s])
            .sum::<f64>();
        (value - self.plane.bias[k]).abs() * self.scale[k]
    }
    fn peak(&self, tile: &[Block]) -> (usize, f64) {
        (1..64)
            .map(|k| (k, self.error(tile, k)))
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap()
    }
    fn locate(
        &self,
        blocks: &[Block],
        sites: impl Iterator<Item = usize>,
    ) -> Option<(usize, usize)> {
        let mut answer = None;
        for m in sites {
            let (k, z) = self.peak(&blocks[3 * m..3 * m + 3]);
            if z >= 4.5 && answer.replace((m, k)).is_some() {
                return None;
            }
        }
        answer
    }
}

#[derive(Default)]
struct Edges {
    jump: f64,
    bend: f64,
    sides: usize,
}

impl Edges {
    fn measure(r: &Repairer, g: usize, p: &Block, skip: Option<usize>) -> Option<Self> {
        let m = g / 3;
        let geo = r.geo();
        let (x, y) = (m % geo.mcux, m / geo.mcux);
        let mut out = Self::default();
        for (ok, adj, start, step) in [
            (x > 0, g.saturating_sub(3), 0, 1isize),
            (x + 1 < geo.x / 8, g + 3, 7, -1),
            (y > 0, g.saturating_sub(3 * geo.mcux), 0, 8),
            (y + 1 < geo.y / 8, g + 3 * geo.mcux, 56, -8),
        ] {
            if !ok {
                continue;
            }
            if Some(adj / 3 / r.d.hdr().ri) == skip {
                return None;
            }
            let q = &r.pix[adj];
            out.sides += 1;
            for i in 0..8 {
                let a = start + i * (8 / step.abs());
                let b = a + 7 * step;
                let jump = f64::from(p[a as usize] - q[b as usize]);
                let slope = f64::from(
                    p[(a + step) as usize] - p[a as usize] + q[b as usize] - q[(b - step) as usize],
                ) * 0.5;
                out.jump += jump * jump;
                out.bend += (jump - slope).powi(2);
            }
        }
        (out.sides >= 3).then_some(out)
    }

    fn clear(&self, old: &Self, first: bool) -> bool {
        if first {
            self.jump * 1.25 < old.jump && self.bend * 2. < old.bend
        } else {
            self.jump * 1.05 < old.jump && self.bend * 1.05 < old.bend
        }
    }
    fn worse(&self, old: &Self) -> bool {
        self.jump > 1.2 * old.jump && self.bend > 1.2 * old.bend
    }
}

pub(in crate::jpeg) fn repair(
    r: &mut Repairer,
    prior: Option<(usize, u8)>,
    tries: &mut i64,
) -> Option<Correction> {
    if !eligible(r, *tries) || r.qt.iter().any(|q| q[0] > 8. || q[63] > 32.) {
        return None;
    }
    let step = r.d.hdr().ri;
    let skip = match prior {
        Some((p, k)) => Some(containing_block(r, p, k)? / 3 / step),
        None => None,
    };
    let geo = r.geo();
    let blocks = r.d.coef_array();
    let full = (0..r.d.n).filter(|&m| {
        m % geo.mcux < geo.x / 8 && m / geo.mcux < geo.y / 8 && Some(m / step) != skip
    });
    let pilot = Estimate::new(Model::fit(&blocks, &r.qt, full.clone())?);
    let (m, k) = pilot.locate(&blocks, full.clone())?;
    let tile = &blocks[m * 3..m * 3 + 3];
    let fit = |side| {
        let train = full
            .clone()
            .filter(|&j| j / step != m / step && j / step % 2 == side);
        let f = Estimate::new(Model::fit(&blocks, &r.qt, train)?);
        (f.locate(&blocks, full.clone()) == Some((m, k))).then_some(f)
    };
    let estimates = [fit(0)?, fit(1)?];
    for s in 1..3 {
        let [a, b] = estimates.each_ref().map(|f| f.plane.weights[k][s]);
        if (a - b).abs() > 0.125 * a.abs().min(b.abs()) {
            return None;
        }
    }
    let mut pick = None;
    let mut rejected = [false; 3];
    r.blkpos_init();
    for s in 0..3 {
        let g = m * 3 + s;
        let n = r.ac_block_stop(g) - r.d.blk_pos[g];
        if !(1..=768).contains(&n) || tries.checked_add(n)? > r.max_tries {
            return None;
        }
        let (bits, options, used) = r.aligned_ac_options(g, r.raw_index());
        *tries += used;
        if *tries >= r.max_tries || bits.len() != options.len() {
            return None;
        }
        let before = Edges::measure(r, g, &r.pix[g], skip)?;
        let mut trial = [tile[0], tile[1], tile[2]];
        for (site, block) in bits.into_iter().zip(options) {
            trial[s] = block;
            if !estimates
                .iter()
                .all(|f| f.peak(&trial).1 <= 3. && f.error(&trial, k) <= 2.)
            {
                continue;
            }
            let after = Edges::measure(r, g, &idct_block(&block, &r.qt[s]), skip)?;
            if after.worse(&before) {
                let (at, bit) = site;
                if prior.is_some()
                    && block[k] != tile[s][k]
                    && (0..64).all(|j| j == k || block[j] == tile[s][j])
                    && r.data[at] != 255
                    && r.data[at] ^ (128 >> bit) != 255
                    && crate::jpeg::bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0
                {
                    rejected[s] = true;
                }
                continue;
            }
            if block[k] == tile[s][k]
                || (0..64).any(|j| j != k && block[j] != tile[s][j])
                || !after.clear(&before, prior.is_none())
                || pick.is_some()
            {
                return None;
            }
            pick = Some((
                site,
                Change {
                    g,
                    k,
                    value: block[k],
                },
            ));
        }
    }
    let (site, change) = pick?;
    if prior.is_some() && !(0..3).any(|s| s != change.g % 3 && rejected[s]) {
        return None;
    }
    if prior.is_none() && (change.value - blocks[change.g][k]).abs() < 3. {
        return None;
    }
    let correction = edit_review::replay(r, blocks, change, true, tries)?;
    (site == (correction.offset, correction.bit)).then_some(correction)
}
