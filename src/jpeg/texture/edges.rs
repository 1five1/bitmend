use super::super::color::rgb_conflicts;
use super::*;

fn two_line_gap(p: &Block, q: &Block, level: f32, transposed: bool, reverse: bool) -> f64 {
    let a = dct_basis();
    let input = from_fn(|i| {
        let (x, y) = (if reverse { 7 - i % 8 } else { i % 8 }, i / 8);
        p[if transposed { x * 8 + y } else { i / 8 * 8 + x }] - level
    });
    let terms = fdct(&input);
    let ratio: [f64; 8] = from_fn(|k| f64::from(a[8 + k]) / f64::from(a[k]));
    let mut result = f64::NEG_INFINITY;
    for row in 0..8 {
        let mut low = f64::NEG_INFINITY;
        let mut high = f64::INFINITY;
        let bounds: [(f64, f64); 8] = from_fn(|k| {
            let step = q[if transposed { k * 8 + row } else { row * 8 + k }];
            let width = f64::from(step) * 0.5 + 0.5;
            let center = f64::from(terms[row * 8 + k]);
            (
                (center - width) / f64::from(a[k]),
                (center + width) / f64::from(a[k]),
            )
        });
        for i in 0..8 {
            for j in i + 1..8 {
                let slope = ratio[i] - ratio[j];
                low = low.max((bounds[i].0 - bounds[j].1) / slope);
                high = high.min((bounds[i].1 - bounds[j].0) / slope);
            }
        }
        result = result.max(low - high);
    }
    result
}

fn fits_margin(pair: [&Block; 2], reference: &[f32; 8], side: usize, q: &Block) -> bool {
    let limit = if side < 2 { *q } else { transpose(q) }.map(|x| x / 2. + 0.25);
    let initial = pair.map(|p| {
        let b = if side < 2 { *p } else { transpose(p) };
        from_fn::<_, 64, _>(|j| b[j] - reference[j % 8])
    });
    let mut offset = [[0.; 64]; 2];
    let mut separated = false;
    for _ in 0..64 {
        for j in 0..2 {
            let projection = spatial(&offset[j]);
            let residual = from_fn(|k| {
                if (side % 2 == 0 && k < 24) || (side % 2 == 1 && k >= 40) {
                    initial[j][k] - projection[k]
                } else {
                    0.
                }
            });
            let direction = fdct(&residual);
            if j == 0 {
                let gap = sum_by(64, |k| initial[0][k] * residual[k])
                    - sum_by(64, |k| direction[k].abs() * limit[k]);
                separated |= gap > 4. * norm(&direction);
            } else if separated && norm(&residual) < 0.1 {
                return true;
            }
            offset[j] = from_fn(|k| (offset[j][k] + direction[k]).clamp(-limit[k], limit[k]));
        }
    }
    false
}

impl Repairer {
    pub(crate) fn thin_edge(&self) -> Choice {
        let geo = self.geo();
        let d = &self.d;
        let q = &self.qt[0];
        let (h, v) = if geo.ncomp == 1 {
            (geo.hmax, geo.vmax)
        } else {
            geo.hv[0]
        };
        let grid = Grid::luma(self);
        let width = grid.w.min(geo.x * h / (8 * geo.hmax));
        let height = grid.h.min(geo.y * v / (8 * geo.vmax));
        if width.min(height) < 5 || min(q) <= 0. {
            return (None, 0);
        }
        if geo.ncomp != 1
            && (geo.ncomp != 3
                || !d.hdr().allow_ycbcr
                || geo.hv[1..] != [(1, 1), (1, 1)]
                || !matches!((h, v), (1, 1) | (2, 1) | (2, 2))
                || !d.hdr().scan.iter().map(|c| c.id).eq([1, 2, 3]))
        {
            return (None, 0);
        }
        let mut flat = vec![true; self.pix.len()];
        for &item in &d.ac {
            flat[(item >> 17) as usize] = false;
        }
        let mean = |g: usize| d.dc[g] as f32 * self.qdc[0];
        let slack = (q[0] * 0.5 + 0.25) / 8.;
        let mut edges = BTreeMap::new();
        for tx in [false, true] {
            let (w0, h0) = if tx { (height, width) } else { (width, height) };
            for rev in [false, true] {
                for up in [false, true] {
                    let at = |y: usize, x: usize| {
                        let x = if rev { w0 - 1 - x } else { x };
                        let y = if up { h0 - 1 - y } else { y };
                        grid.ids[if tx { x * grid.w + y } else { y * grid.w + x }]
                    };
                    let mut count = 0;
                    for y in 1..h0 - 2 {
                        for x in 1..w0 - 1 {
                            let [g, a, b] = [0, 1, 2].map(|j| at(y + j, x));
                            let [u, v1, w] = [0, 1, 2].map(|j| at(y + j, x + 1));
                            if !flat[u]
                                || !flat[v1]
                                || !flat[w]
                                || flat[g]
                                || flat[a]
                                || flat[b]
                                || d.dc[u] != d.dc[v1]
                                || d.dc[u] != d.dc[w]
                                || d.dc[a] != d.dc[b]
                                || d.dc[g] == d.dc[a]
                                || (mean(g) - mean(u)).abs() > 8.
                            {
                                continue;
                            }
                            count += 1;
                            if count > 256 {
                                return (None, 0);
                            }
                            let level = (mean(u) - slack).ceil();
                            if level != (mean(u) + slack).floor()
                                || !(-128.0..=127.).contains(&level)
                                || self.pix[a] != self.pix[b]
                            {
                                continue;
                            }
                            if two_line_gap(&self.pix[g], q, level, tx, rev) >= 8.
                                && two_line_gap(&self.pix[a], q, level, tx, rev) <= 0.
                            {
                                let support = (level, tx, rev);
                                if edges.insert(g, support).is_some_and(|old| old != support)
                                    || edges.len() > 32
                                {
                                    return (None, 0);
                                }
                            }
                        }
                    }
                }
            }
        }
        if edges.is_empty() {
            return (None, 0);
        }
        let raw = self.raw_index();
        let mut best = None;
        let mut tries = 0;
        for (g, (level, tx, rev)) in edges {
            let m = g / self.ns;
            if g + 1 >= self.iv_end_block(g) || self.profile_recurs(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, &raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let blocks = self.texture_pixels(g, &coef);
            let gap: Vec<_> = blocks
                .iter()
                .map(|p| two_line_gap(p, q, level, tx, rev))
                .collect();
            let order = argsort64(&gap);
            let i = order[0];
            if i == 0 || gap[i] > 0. || gap[order[1]] < 4. {
                continue;
            }
            let old = quantize(&blocks[0], q);
            let new = &coef[i - 1];
            let mut modes = (0..64).filter(|&k| old[k] != new[k]);
            let Some(k) = modes.next() else {
                continue;
            };
            if modes.next().is_some()
                || (if tx { k % 8 } else { k / 8 }) != 0
                || old[k] * new[k] <= 0.
                || old[k].abs() <= new[k].abs()
            {
                continue;
            }
            let fit: Vec<_> = blocks
                .iter()
                .map(|p| sum_by(64, |k| (p[k] - level).abs()))
                .collect();
            let tv: Vec<_> = blocks.iter().map(block_variation).collect();
            let (_, seam, joint) = self.local_costs(g, &blocks[1..]);
            if close_competitor(&fit, i, 16., 8.)
                || close_competitor(&tv, i, 16., 8.)
                || close_competitor(&seam, i, 2., 1.)
                || close_competitor(&joint, i, 2., 1.)
                || self.texture_conflict(&blocks[i])
            {
                continue;
            }
            if geo.ncomp == 3 {
                let mut tile = self.pix[m * self.ns..(m + 1) * self.ns].to_vec();
                tile[g % self.ns] = blocks[i];
                let tables: Vec<_> = geo.slot_comp.iter().map(|&k| self.qt[k]).collect();
                if rgb_conflicts(&tile, &tables, h, v) {
                    continue;
                }
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i - 1],
                joint[0] - joint[i],
                "restores a thin edge beside repeated background blocks",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        (best, tries)
    }

    pub(crate) fn stroke_base(&self, suspects: &[Suspect]) -> Choice {
        let mut tries = 0;
        let mut best = None;
        let raw = self.raw_index();
        for s in suspects {
            let g = s.g;
            if self.geo().blk_comp[g] != 0 {
                continue;
            }
            let spans = s.r.map(|r| span(&r));
            let side = argmin(&spans);
            if spans[side] > 4. || second(&spans) < 32. || g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, &raw);
            tries += n;
            if tries > 16384 {
                return (None, tries);
            }
            if pool.len() < 2 {
                continue;
            }
            let p = self.texture_pixels(g, &coef);
            let tv: Vec<_> = p.iter().map(block_variation).collect();
            let i = argmin(&tv);
            if i == 0 || tv[0] - tv[i] < 384. {
                continue;
            }
            let act = activity(&p);
            if i != argmin(&act) || act[0] - act[i] < 3. {
                continue;
            }
            let edge = borders(&p[i]);
            let gain: [f32; 4] = from_fn(|j| {
                s.err[j]
                    - sum_by(8, |k| {
                        log1pf((edge[j][k] - s.r[j][k]).abs() / s.noise[j][k])
                    })
            });
            if min(&gain) <= 0. || sum32(&gain) < 4. {
                continue;
            }
            let along: Vec<_> = p
                .iter()
                .map(|b| {
                    sum_by(56, |k| {
                        let (i, step) = if side < 2 {
                            (k / 7 * 8 + k % 7, 1)
                        } else {
                            (k, 8)
                        };
                        (b[i] - b[i + step]).abs()
                    })
                })
                .collect();
            if second(&along) - along[i] < 32.
                || !fits_margin([&p[0], &p[i]], &s.r[side], side, &self.qt[0])
                || self.texture_conflict(&p[i])
            {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i - 1],
                sum32(&gain),
                "restores the quiet margin of a detailed pattern",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        (best, tries)
    }
}
