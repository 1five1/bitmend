use super::local::{activity, log1pf, Edges};
use super::repair::{borders, Cand, Repairer, Status};
use super::scan::*;
use crate::numpy::*;
use std::array::from_fn;

fn best_other(v: &[f32], i: usize) -> f32 {
    v.iter()
        .enumerate()
        .filter(|&(k, _)| k != i)
        .map(|(_, x)| *x)
        .fold(f32::INFINITY, f32::min)
}
fn power(k: usize) -> f32 {
    ((k % 8).pow(2) + (k / 8).pow(2)) as f32
}
pub(super) fn cos_diff(a: &Edges, b: &Edges) -> Edges {
    let basis = dct_basis();
    from_fn(|s| {
        from_fn(|k| {
            (0..8)
                .fold(0f32, |x, j| {
                    (a[s][j] - b[s][j]).mul_add(basis[j * 8 + k], x)
                })
                .abs()
        })
    })
}
pub(super) fn harmonic_cost(p: &Block, reference: &Edges, noise: &Edges) -> ([f32; 4], f32) {
    let edge = borders(p);
    let inner = from_fn(|s| from_fn(|i| p[[8 + i, 48 + i, 8 * i + 1, 8 * i + 6][s]]));
    let jump = cos_diff(reference, &edge);
    let grad = cos_diff(&edge, &inner);
    let a = from_fn(|s| sum_by(8, |k| log1pf(jump[s][k] / (noise[s][k] + grad[s][k]))));
    let b: [f32; 4] = from_fn(|s| sum_by(8, |k| log1pf(jump[s][k] / noise[s][k])));
    (a, strength(&b))
}
fn strength(x: &[f32; 4]) -> f32 {
    x.iter().product::<f32>().sqrt().sqrt()
}

impl Repairer {
    pub(crate) fn perimeter_slip(&self, raw: &[usize]) -> (Option<Cand>, i64) {
        let geo = self.geo();
        let (w, h) = (geo.bw[0], geo.bh[0]);
        if geo.ncomp < 2 || w.min(h) < 3 || self.periodic() {
            return (None, 0);
        }
        let ids: Vec<_> = (0..self.pix.len())
            .filter(|&g| {
                let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
                geo.blk_comp[g] == 0
                    && ((x == 0 || x == w - 1) ^ (y == 0 || y == h - 1))
                    && (x + 1) * 8 <= geo.x
                    && (y + 1) * 8 <= geo.y
            })
            .collect();
        if ids.is_empty() {
            return (None, 0);
        }
        let g = ids[argmax32(&activity(
            &ids.iter().map(|&i| self.pix[i]).collect::<Vec<_>>(),
        ))];
        if g + 1 >= self.pix.len() || geo.blk_comp[g + 1] == 0 {
            return (None, 0);
        }
        let flat = [self.d.dc[g] as f32 * self.qdc[0]; 64];
        let (_, seam, _) = self.local_costs(g, &[flat]);
        if seam[0] <= seam[1] {
            return (None, 0);
        }
        let prev = self.pending_blocks.replace(4);
        let (pick, n) = self.short_slip(g, raw, false, None, false);
        self.pending_blocks.set(prev);
        let Some(mut c) = pick else { return (None, n) };
        let Some(ds) = c.delta.as_ref() else {
            return (None, n);
        };
        if c.g0() != g as i64 || c.nrec() != 2 || ds[0] != 0 || ds[geo.blk_comp[g + 1]] == 0 {
            return (None, n);
        }
        let count = |ac: &[i64], b: usize| ac.iter().filter(|&&x| x >> 17 == b as i64).count();
        if count(&c.rec.ra, g) > count(&self.d.ac, g)
            || count(&c.rec.ra, g + 1) >= count(&self.d.ac, g + 1)
        {
            return (None, n);
        }
        let m = (g / self.ns) as i64;
        let win = self.make_window(None, m, m + 1);
        let (ids, pix) = self.changed_blocks(&c, &win);
        if ids.len() < 2
            || activity(&pix[..2])
                .iter()
                .zip(activity(&[self.pix[ids[0]], self.pix[ids[1]]]))
                .any(|(&a, b)| a >= b)
        {
            return (None, n);
        }
        c.why = "short slip from a perimeter block into color".into();
        (Some(c), n)
    }

    pub(crate) fn detail_pick(
        &self,
        g: usize,
        edit: (usize, u8),
        gain: f32,
        why: &str,
    ) -> Option<Cand> {
        let m = (g / self.ns) as i64;
        let mut c = self.eval_flip(edit.0, edit.1, (m, m + 1));
        if c.status != Status::Valid
            || c.g_sync != Some(g as i64 + 1)
            || c.shift != 0
            || c.any_delta()
        {
            return None;
        }
        c.score = Some(-f64::from(gain));
        c.why = why.into();
        Some(c)
    }

    pub(crate) fn curvature_edit(&self) -> (Option<Cand>, i64) {
        let (w, h, grid) = self.comp_grid(0);
        if w.min(h) < 4 {
            return (None, 0);
        }
        let mut energy = vec![0f32; self.pix.len()];
        let mut peak = energy.clone();
        let q = &self.qt[0];
        for &a in &self.d.ac {
            let g = (a >> 17) as usize;
            let k = ZIGZAG[((a >> 11) & 63) as usize];
            let value = (((a & 2047) - 1024) as f32 * (power(k) * q[k])).powi(2);
            energy[g] += value;
            peak[g] = peak[g].max(value);
        }
        let mean = sum_by(grid.len(), |j| energy[grid[j]]) / grid.len() as f32;
        let mut best = (0f32, 0usize);
        let mut runner = 0f32;
        for y in 1..h - 1 {
            for x in 1..w - 1 {
                let j = y * w + x;
                let g = grid[j];
                let near = [j - w, j + w, j - 1, j + 1]
                    .map(|k| energy[grid[k]])
                    .iter()
                    .sum::<f32>()
                    / 4.;
                let score = peak[g] / (energy[g] - peak[g] + 0.25 * (near + mean)).max(1.);
                if score > best.0 {
                    runner = best.0;
                    best = (score, j);
                } else {
                    runner = runner.max(score);
                }
            }
        }
        let j = best.1;
        let g = grid[j];
        if best.0 < 2. || best.0 < 1.05 * runner || g + 1 >= self.iv_end_block(g) {
            return (None, 0);
        }
        let (pool, coefs, n) = self.local_options(g, &self.raw_index());
        if pool.len() < 2 {
            return (None, n);
        }
        let blocks: Vec<_> = coefs.iter().map(|c| idct_block(c, q)).collect();
        let (r, _) = self.neighbour_edges(grid[j - w], grid[j + w], grid[j - 1], grid[j + 1]);
        let jump: Vec<_> = std::iter::once(&self.pix[g])
            .chain(&blocks)
            .map(|b| {
                let edges = borders(b);
                sum_by(32, |k| (edges[k / 8][k % 8] - r[k / 8][k % 8]).powi(2)).sqrt()
            })
            .collect();
        let i = argsort32(&jump)[0];
        if i == 0 || jump[0] - jump[i] < 20. || best_other(&jump, i) - jump[i] < 1. {
            return (None, n);
        }
        let block = &blocks[i - 1];
        let (sides, _, _) = self.local_costs(g, std::slice::from_ref(block));
        let gains: [f32; 4] = from_fn(|k| sides[0][k] - sides[1][k]);
        let total = gains.iter().sum::<f32>();
        if total < 6.
            || gains.iter().any(|&x| x < 0.5)
            || block_variation(&self.pix[g]) - block_variation(block) < 450.
            || (0..64).any(|k| (coefs[i - 1][k] * (power(k) * q[k])).powi(2) > peak[g] / 4.)
            || sample_conflicts(std::slice::from_ref(block), q)[0]
        {
            return (None, n);
        }
        (
            self.detail_pick(
                g,
                pool[i - 1],
                total,
                "isolated frequency with improved edges on all four sides",
            ),
            n,
        )
    }

    pub(crate) fn harmonic_edit(&self) -> (Option<Cand>, i64) {
        let mut high = vec![0u8; self.pix.len()];
        for &a in &self.d.ac {
            let k = ZIGZAG[((a >> 11) & 63) as usize];
            high[(a >> 17) as usize] |= u8::from(k % 8 >= 6) + 2 * u8::from(k / 8 >= 6);
        }
        let mut best = None;
        let mut tries = 0;
        for si in 0..self.qt.len() {
            let (w, h, grid) = self.comp_grid(si);
            if w.min(h) < 3 {
                continue;
            }
            let mut target = None;
            let mut top = 0.;
            let floor = self.noise_base(si);
            for y in 1..h - 1 {
                for x in 1..w - 1 {
                    let j = y * w + x;
                    let g = grid[j];
                    if high[g] != 3
                        || (high[grid[j - w]] | high[grid[j + w]]) & 1 != 0
                        || (high[grid[j - 1]] | high[grid[j + 1]]) & 2 != 0
                    {
                        continue;
                    }
                    let (r, near) =
                        self.neighbour_edges(grid[j - w], grid[j + w], grid[j - 1], grid[j + 1]);
                    let noise = cos_diff(&r, &near).map(|row| row.map(|v| v + floor));
                    let (before, outer) = harmonic_cost(&self.pix[g], &r, &noise);
                    let score = strength(&before);
                    if score > top {
                        top = score;
                        target = Some((g, r, noise, before, outer));
                    }
                }
            }
            let Some((g, r, noise, before, outer)) = target else {
                continue;
            };
            if top < 5. || g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, &self.raw_index());
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let q = &self.qt[si];
            let blocks: Vec<_> = coef.iter().map(|a| idct_block(a, q)).collect();
            let (inside, other): (Vec<_>, Vec<_>) =
                blocks.iter().map(|b| harmonic_cost(b, &r, &noise)).unzip();
            let cost: Vec<_> = inside.iter().map(strength).collect();
            let i = argsort32(&cost)[0];
            let gain = top - cost[i];
            if gain < 2.
                || best_other(&cost, i) - cost[i] < 0.1 * gain
                || (0..4).any(|k| before[k] - inside[i][k] < 1.)
                || outer - other[i] < 2.
                || best_other(&other, i) - other[i] < 0.2
                || (0..64).any(|k| (k / 8 >= 6 || k % 8 >= 6) && coef[i][k] != 0.)
                || sample_conflicts(&blocks[i..i + 1], q)[0]
            {
                continue;
            }
            let (_, _, joint) = self.local_costs(g, &blocks[i..i + 1]);
            if joint[1] >= joint[0] {
                continue;
            }
            if let Some(c) = self.detail_pick(
                g,
                pool[i],
                gain,
                "restores cosine continuity across all four edges",
            ) {
                if best.is_some() {
                    return (None, tries);
                }
                best = Some((c, g, blocks[i]));
            }
        }
        let best = best.and_then(|(candidate, g, block)| {
            (!super::channel_outlier::saturation::cosine_guard::veto(self, g, &block))
                .then_some(candidate)
        });
        (best, tries)
    }
}
