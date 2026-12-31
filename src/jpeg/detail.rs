use super::alternatives::{cos_diff, harmonic_cost};
use super::local::{activity, Edges};
use super::repair::*;
use super::scan::*;
use crate::numpy::*;
use std::array::from_fn;

fn min_idx(v: &[f32]) -> usize {
    (0..v.len()).min_by(|&i, &j| v[i].total_cmp(&v[j])).unwrap()
}
fn second(v: &[f32]) -> f32 {
    v[argsort32(v)[1]]
}
fn min4(v: &[f32; 4]) -> f32 {
    v.iter().copied().fold(f32::INFINITY, f32::min)
}
fn norm(v: &Block) -> f32 {
    sum_by(64, |i| v[i] * v[i]).sqrt()
}
fn var(b: &[f32]) -> f32 {
    let m = mean32(b);
    sum_by(b.len(), |k| (b[k] - m).powi(2)) / b.len() as f32
}
fn overflow(b: &Block) -> f32 {
    norm(&b.map(|v| v - v.clamp(-128., 127.)))
}

fn nuclear_norm(coef: &Block) -> f32 {
    let mut x = coef.map(f64::from);
    for _ in 0..32 {
        let mut changed = false;
        for a in 0..8 {
            for b in a + 1..8 {
                let dot = |j, k| {
                    (0..8)
                        .map(|i: usize| x[8 * i + j] * x[8 * i + k])
                        .sum::<f64>()
                };
                let (u, v, r) = (dot(a, a), dot(b, b), dot(a, b));
                if r.abs() <= 1e-12 * (u * v).sqrt() {
                    continue;
                }
                let z = (v - u) / (2. * r);
                let t = z.signum() / (z.abs() + z.hypot(1.));
                let cos = 1. / t.hypot(1.);
                let sin = t * cos;
                for row in x.chunks_exact_mut(8) {
                    (row[a], row[b]) = (cos * row[a] - sin * row[b], sin * row[a] + cos * row[b]);
                }
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    sum_by(8, |j| sum_by(8, |i| x[8 * i + j].powi(2)).sqrt() as f32)
}

fn detail_stats(b: &Block) -> [f64; 5] {
    let mut v = b.map(f64::from);
    for term in 0..6 {
        let a: [f64; 64] = from_fn(|i| {
            let (x, y) = ((i % 8) as f64 - 3.5, (i / 8) as f64 - 3.5);
            [1., x, y, x * x - 5.25, y * y - 5.25, x * y][term]
        });
        let scale = sum_by(64, |k| v[k] * a[k]) / sum_by(64, |k| a[k] * a[k]);
        for k in 0..64 {
            v[k] -= scale * a[k];
        }
    }
    from_fn(|j| {
        let order = (j + 1) / 2;
        let len = 64 - 8 * order;
        let diff = |k: usize| {
            let i = if j % 2 == 1 {
                k
            } else {
                k / (8 - order) * 8 + k % (8 - order)
            };
            let d = if j % 2 == 1 { 8 } else { 1 };
            match order {
                0 => v[i],
                1 => v[i + d] - v[i],
                _ => v[i + 2 * d] - 2. * v[i + d] + v[i],
            }
        };
        let mean = sum_by(len, diff) / len as f64;
        (sum_by(len, |k| (diff(k) - mean).powi(2)) / len as f64).sqrt()
    })
}

fn texture_match(blocks: &[Block], neighbours: &[Block]) -> Option<usize> {
    let stats: Vec<_> = neighbours.iter().map(detail_stats).collect();
    let trial: Vec<_> = blocks.iter().map(detail_stats).collect();
    let mut winner = None;
    for radius in [1, 2] {
        let ring: Vec<_> = (0usize..25)
            .filter(|i| (i / 5).abs_diff(2).max((i % 5).abs_diff(2)) == radius)
            .collect();
        let mid: [f64; 5] =
            from_fn(|k| median64(&ring.iter().map(|&i| stats[i][k]).collect::<Vec<_>>()));
        let mad: [f64; 5] = from_fn(|k| {
            median64(
                &ring
                    .iter()
                    .map(|&i| (stats[i][k] - mid[k]).abs())
                    .collect::<Vec<_>>(),
            )
        });
        if mid[0] < 2. || mad[0] > mid[0] * 0.25 || trial[0][0] < 2. * mid[0] {
            return None;
        }
        let scores: Vec<_> = trial
            .iter()
            .map(|t| sum_by(5, |k| (t[k] - mid[k]).abs() / mad[k].max(0.5)) / 5.)
            .collect();
        let order = argsort64(&scores);
        let i = order[0];
        if i == 0
            || scores[i] > 1.
            || scores[order[1]] <= 1.15 * scores[i]
            || winner.is_some_and(|j| j != i)
        {
            return None;
        }
        winner = Some(i);
    }
    winner
}

impl Repairer {
    pub(crate) fn compact_edit(&self, contrast: &[f32], replicated: bool) -> (Option<Cand>, i64) {
        if replicated || !contrast.iter().any(|&v| v > 0.) || self.qt[0].iter().any(|&v| v <= 0.) {
            return (None, 0);
        }
        let (w, h, grid) = self.comp_grid(0);
        let mut suspect: Vec<_> = contrast
            .iter()
            .enumerate()
            .filter(|(_, c)| **c > 0.)
            .map(|(j, c)| {
                let k = (j / (w - 2) + 1) * w + j % (w - 2) + 1;
                let g = grid[k];
                let p = &self.pix[g];
                let lo = p.iter().copied().fold(f32::INFINITY, f32::min);
                let hi = p.iter().copied().fold(f32::NEG_INFINITY, f32::max);
                let priority = c * activity(&self.pix[g..g + 1])[0] / (hi - lo + 16.);
                (priority, k)
            })
            .collect();
        suspect.sort_by(|a, b| b.0.total_cmp(&a.0));
        let raw = self.raw_index();
        let q = &self.qt[0];
        let mut winner = None;
        let mut tries = 0;
        for &(_, pos) in suspect.iter().take(160) {
            let (y, x) = (pos / w, pos % w);
            let g = grid[pos];
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, count) = self.local_options(g, &raw);
            tries += count;
            if pool.len() < 2 {
                continue;
            }
            let (r, prev) =
                self.neighbour_edges(grid[pos - w], grid[pos + w], grid[pos - 1], grid[pos + 1]);
            let mut blocks = vec![self.pix[g]];
            blocks.extend(coef.iter().map(|c| idct_block(c, q)));
            let (cost, _, _) = self.local_costs(g, &blocks[1..]);
            let sides: Vec<[f32; 4]> = cost[1..]
                .iter()
                .map(|t| from_fn(|j| cost[0][j] - t[j]))
                .collect();
            let gain: Vec<f32> = sides.iter().map(|s| s.iter().sum()).collect();
            let i = argmax32(&gain);
            let j = i + 1;
            let margin = gain[i] - second_largest32(&gain);
            if gain[i] < 7.5
                || margin < 0.1
                || min4(&sides[i]) < -0.75
                || sides[i].iter().filter(|&&v| v > 0.5).count() < 3
            {
                continue;
            }
            let distance: Vec<f32> = blocks
                .iter()
                .map(|b| {
                    let e = borders(b);
                    sum_by(32, |k| (e[k / 8][k % 8] - r[k / 8][k % 8]).abs())
                })
                .collect();
            if min_idx(&distance) != j {
                continue;
            }
            let mut values = vec![self.d.coef_block(g)];
            values.extend(coef);
            for b in &mut values {
                b[0] = 0.;
                for k in 1..64 {
                    b[k] *= q[k];
                }
            }
            let power: Vec<_> = values.iter().map(norm).collect();
            if min_idx(&power) != j {
                continue;
            }
            let nuclear: Vec<_> = values.iter().map(nuclear_norm).collect();
            let relief = nuclear[0] - nuclear[j];
            let lead = second(&nuclear) - nuclear[j];
            if relief < 2f32.max(0.08 * nuclear[0]) || lead < 0.5 {
                continue;
            }
            let bend: Vec<f32> = blocks
                .iter()
                .map(|b| {
                    let e = borders(b);
                    sum_by(32, |k| {
                        let (s, t) = (k / 8, k % 8);
                        let inner = b[[8 + t, 48 + t, t * 8 + 1, t * 8 + 6][s]];
                        (e[s][t] - r[s][t] - 0.5 * ((r[s][t] - prev[s][t]) + (inner - e[s][t])))
                            .abs()
                    })
                })
                .collect();
            if bend[j] >= bend[0] {
                continue;
            }
            let (a, b) = (&blocks[0], &blocks[j]);
            let (tv0, tv1) = (block_variation(a), block_variation(b));
            let act = activity(&[*a, *b]);
            let diff = act[0] - act[1];
            let strong = power[0] <= 64.
                && min4(&sides[i]) > 1.
                && relief > 24.
                && lead >= 2.
                && tv0 - tv1 >= 192.
                && diff >= 3.;
            let clipped = min_idx(&bend) == j
                && overflow(a) - overflow(b) > 3.
                && margin > 2.
                && lead > 2.
                && tv0 - tv1 >= 64.
                && diff >= 1.5;
            let mut pick = j;
            if !(strong || clipped) {
                if power[0] <= 64.
                    || min4(&sides[i]) <= 1.
                    || lead < 2.
                    || relief < 24.
                    || diff < 3.
                    || tv1 > 0.6 * tv0
                    || outside8(a)
                    || outside8(b)
                    || y < 2
                    || x < 2
                    || y + 2 >= h
                    || x + 2 >= w
                {
                    continue;
                }
                let patch: Vec<_> = (0..25)
                    .map(|k| self.pix[grid[(y + k / 5 - 2) * w + x + k % 5 - 2]])
                    .collect();
                let Some(k) = texture_match(&blocks, &patch) else {
                    continue;
                };
                let changed = |s: usize| (0..64).filter(|&z| values[0][z] != values[s][z]).count();
                if k != j {
                    let shared = (0..64)
                        .filter(|&z| values[j][z] == values[k][z] && values[j][z] != values[0][z])
                        .count();
                    if 2 * shared <= changed(k).max(changed(j))
                        || gain[i] - gain[k - 1] > 2.
                        || gain.iter().filter(|&&v| v > gain[k - 1]).count() != 1
                    {
                        continue;
                    }
                }
                let noise = cos_diff(&r, &prev).map(|row| row.map(|x| x + self.noise_base(0)));
                let (sym, outer): (Vec<f32>, Vec<f32>) = blocks
                    .iter()
                    .map(|b| {
                        let (s, o) = harmonic_cost(b, &r, &noise);
                        (s.iter().product::<f32>(), o)
                    })
                    .unzip();
                if [&distance, &bend, &sym, &outer].iter().any(|c| {
                    min_idx(c) != j || (k != j && c.iter().filter(|&&v| v < c[k]).count() != 1)
                }) {
                    continue;
                }
                if gain[k - 1] < 0.8 * gain[i]
                    || min4(&sides[k - 1]) <= 1.
                    || power[k] > 0.65 * power[0]
                    || nuclear[0] - nuclear[k] < 24.
                    || bend[k] > 0.6 * bend[0]
                    || distance[k] > 0.6 * distance[0]
                    || changed(k) < 3
                    || outside8(&blocks[k])
                    || block_variation(&blocks[k]) > 0.6 * tv0
                    || activity(&blocks[k..k + 1])[0] > act[0] - 3.
                {
                    continue;
                }
                pick = k;
            }
            if sample_conflicts(&blocks[pick..pick + 1], q)[0] {
                continue;
            }
            let why = if strong || clipped {
                "coefficient structure and neighboring edges agree"
            } else {
                "nearby texture resolves competing AC repairs"
            };
            if let Some(c) = self.detail_pick(g, pool[pick - 1], gain[pick - 1], why) {
                if c.g0() != g as i64 || c.delta.is_none() {
                    continue;
                }
                if winner.is_some() {
                    return (None, tries);
                }
                winner = Some(c);
            }
        }
        if winner.is_none() {
            let (c, n) = self.edge_texture_slip(&grid, w, h, &raw);
            tries += n;
            winner = c;
        }
        (winner, tries)
    }
}

const FEATURES: usize = 127;
type Observation = [f64; FEATURES];

fn observations(p: &Block, r: &Edges, near: &Edges) -> Observation {
    let mean = mean32(p);
    let a = dct_basis();
    let ac = mm8(&mm8(a, true, p, false), false, a, false);
    from_fn(|j| {
        f64::from(match j {
            0..32 => r[j / 8][j % 8] - mean,
            32..64 => r[j / 8 - 4][j % 8] - near[j / 8 - 4][j % 8],
            _ => ac[j - 63],
        })
    })
}

fn prediction_errors(
    data: &[Observation],
    query: &[Observation],
    scaled: bool,
) -> Option<Vec<f64>> {
    let mut cov = vec![[0f64; FEATURES]; FEATURES];
    for row in data {
        let scale = if scaled {
            1. + (sum_by(FEATURES, |k| row[k] * row[k]) / FEATURES as f64).sqrt()
        } else {
            1.
        };
        let x = row.map(|v| v / scale);
        for j in 0..FEATURES {
            let line = &mut cov[j];
            for i in 0..=j {
                line[i] += x[i] * x[j];
            }
        }
    }
    let ridge = 0.01 * sum_by(FEATURES, |k| cov[k][k]) / FEATURES as f64;
    for j in 0..FEATURES {
        cov[j][j] += ridge;
        for i in 0..=j {
            let val = cov[j][i] / data.len() as f64 - sum_by(i, |k| cov[i][k] * cov[j][k]);
            if i == j && val <= 0. {
                return None;
            }
            cov[j][i] = if i == j { val.sqrt() } else { val / cov[i][i] };
        }
    }
    let mut scores = Vec::new();
    for row in query {
        let mut z = *row;
        for i in 0..FEATURES {
            z[i] = (z[i] - sum_by(i, |k| z[k] * cov[i][k])) / cov[i][i];
        }
        let score = sum_by(63, |k| z[64 + k].powi(2));
        if !score.is_finite() {
            return None;
        }
        scores.push(score);
    }
    Some(scores)
}

impl Repairer {
    fn edge_innovations(
        &self,
        grid: &[usize],
        w: usize,
        h: usize,
        target: usize,
        blocks: &[Block],
        choice: usize,
    ) -> bool {
        let neighbours =
            |k: usize| self.neighbour_edges(grid[k - w], grid[k + w], grid[k - 1], grid[k + 1]);
        let mut eligible = Vec::new();
        for y in 1..h - 1 {
            for x in 1..w - 1 {
                let k = y * w + x;
                if k != target {
                    eligible.push(k);
                }
            }
        }
        let n = eligible.len().min(8192);
        if n < 1024 {
            return false;
        }
        let data: Vec<_> = (0..n)
            .map(|i| {
                let k = eligible[i * (eligible.len() - 1) / (n - 1)];
                let (r, near) = neighbours(k);
                observations(&self.pix[grid[k]], &r, &near)
            })
            .collect();
        let (r, near) = neighbours(target);
        let query: Vec<_> = blocks.iter().map(|p| observations(p, &r, &near)).collect();
        for scale in [false, true] {
            let Some(scores) = prediction_errors(&data, &query, scale) else {
                return false;
            };
            let gain = scores[0] - scores[choice];
            let order = argsort64(&scores);
            if order[0] != choice
                || gain < 0.25 * scores[0]
                || scores[order[1]] - scores[choice] < 0.4 * gain
            {
                return false;
            }
        }
        true
    }

    fn edge_texture_slip(
        &self,
        grid: &[usize],
        w: usize,
        h: usize,
        raw: &[usize],
    ) -> (Option<Cand>, i64) {
        let basis = dct_basis();
        let mut suspects = Vec::new();
        for y in 1..h - 1 {
            for x in 1..w - 1 {
                let k = y * w + x;
                let p = &self.pix[grid[k]];
                let energy = var(p);
                if energy < 256. {
                    continue;
                }
                let trend = |vertical: bool| {
                    let mean: [f32; 8] = from_fn(|i| {
                        sum_by(8, |j| if vertical { p[8 * j + i] } else { p[8 * i + j] }) / 8.
                    });
                    let proj =
                        |m: usize| (0..8).fold(0f32, |a, i| mean[i].mul_add(basis[8 * i + m], a));
                    (proj(1).powi(2) + proj(2).powi(2)) / 8.
                };
                let mode = trend(true).max(trend(false));
                if mode < 0.8 * energy || energy - mode <= 4. {
                    continue;
                }
                let (r, prev) =
                    self.neighbour_edges(grid[k - w], grid[k + w], grid[k - 1], grid[k + 1]);
                let diff: [f32; 32] = from_fn(|i| r[i / 8][i % 8] - prev[i / 8][i % 8]);
                if var(&diff) >= 0.25 * energy && var(r.as_flattened()) > energy {
                    suspects.push(k);
                    if suspects.len() > 512 {
                        return (None, 0);
                    }
                }
            }
        }
        let mut winner = None;
        let mut tries = 0;
        for pos in suspects {
            let g = grid[pos];
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coeff, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let mut trial = vec![self.pix[g]];
            trial.extend(coeff.iter().map(|c| idct_block(c, &self.qt[0])));
            let tv: Vec<_> = trial[1..].iter().map(block_variation).collect();
            let i = min_idx(&tv);
            if second(&tv) - tv[i] < 24. || block_variation(&trial[0]) - tv[i] < 64. {
                continue;
            }
            let old = self.d.coef_block(g);
            let sd = var(&trial[0]).sqrt();
            if (0..64).filter(|&k| old[k] != coeff[i][k]).count() < 3
                || [1, 2, 8, 16].iter().any(|&k| old[k] != coeff[i][k])
                || (var(&trial[i + 1]).sqrt() - sd).abs() > 0.05 * sd
                || outside8(&trial[0])
                || outside8(&trial[i + 1])
            {
                continue;
            }
            let act = activity(&trial[1..]);
            if min_idx(&act) != i
                || second(&act) - act[i] < 1.
                || activity(&trial[..1])[0] - act[i] < 1.5
            {
                continue;
            }
            let (_, seam, joint) = self.local_costs(g, &trial[1..]);
            if min_idx(&joint) != i + 1
                || second(&joint) - joint[i + 1] < 0.5
                || seam[i + 1] - seam[0] > 1.
                || !self.edge_innovations(grid, w, h, pos, &trial, i + 1)
            {
                continue;
            }
            if let Some(c) = self.detail_pick(
                g,
                pool[i],
                joint[0] - joint[i + 1],
                "local texture and learned edge statistics agree",
            ) {
                if c.g0() != g as i64 {
                    continue;
                }
                if winner.is_some() {
                    return (None, tries);
                }
                winner = Some(c);
            }
        }
        (winner, tries)
    }
}
