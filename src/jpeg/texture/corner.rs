use super::*;

fn high_norm(c: &Block, order: usize) -> f32 {
    let mut values = [0f32; 64];
    let mut n = 0;
    for (k, &x) in c.iter().enumerate() {
        if k / 8 + k % 8 >= order {
            values[n] = x;
            n += 1;
        }
    }
    norm(&values[..n])
}

fn distance(i: usize, v: usize, h: usize) -> usize {
    (i / 8).abs_diff(7 * v).min((i % 8).abs_diff(7 * h))
}

fn strip_cost(p: &[Block], width: usize, y: usize, x: usize, level: f32) -> Vec<f32> {
    let mask: Vec<_> = (0..64).filter(|&k| distance(k, y, x) < width).collect();
    p.iter()
        .map(|b| sum_by(mask.len(), |i| sq(b[mask[i]] - level)).sqrt())
        .collect()
}

fn span_sides(r: &Edges) -> [f32; 4] {
    from_fn(|s| span(&r[s]))
}
fn two_gains(a: &[f32; 4], b: &[f32; 4]) -> [f32; 4] {
    from_fn(|s| a[s] - b[s])
}

fn signed_projection(
    p: &Block,
    level: f32,
    sign: f32,
    mask: &[bool; 64],
    slack: &Block,
) -> (f32, bool) {
    let initial = p.map(|x| (x - level) * sign);
    let mut z = initial;
    let mut separated = false;
    let mut residual = [0.; 64];
    for _ in 0..64 {
        let clipped: Block = from_fn(|i| if mask[i] { 0. } else { z[i].max(0.) });
        residual = from_fn(|i| z[i] - clipped[i]);
        let normal = fdct(&residual);
        let gap = sum_by(64, |i| {
            (initial[i] - clipped[i]) * residual[i] - normal[i].abs() * slack[i]
        });
        separated |= gap > norm(&normal);
        let diff = fdct(&from_fn(|i| initial[i] - clipped[i]));
        let shift = spatial(&from_fn(|i| diff[i].clamp(-slack[i], slack[i])));
        z = from_fn(|i| initial[i] - shift[i]);
    }
    (norm(&residual), separated)
}

fn corner_fit(p: &Block, new: &Block, y: usize, x: usize, level: f32, slack: &Block) -> bool {
    let mask: Vec<_> = (0..64).filter(|&k| distance(k, y, x) < 3).collect();
    let initial = [p, new].map(|b| b.map(|v| v - level));
    let mut offset = [[0.; 64]; 2];
    let mut separated = false;
    for _ in 0..64 {
        for j in 0..2 {
            let shift = spatial(&offset[j]);
            let mut residual = [0.; 64];
            for &k in &mask {
                residual[k] = initial[j][k] - shift[k];
            }
            if j == 0 {
                let center = sum_by(mask.len(), |t| residual[mask[t]]) / mask.len() as f32;
                for &k in &mask {
                    residual[k] -= center;
                }
            }
            let direction = fdct(&residual);
            if j == 0 {
                let gap = sum_by(64, |k| initial[j][k] * residual[k])
                    - sum_by(64, |k| direction[k].abs() * slack[k]);
                separated |= gap > 2. * norm(&direction);
            } else if separated && norm(&residual) < 0.1 {
                return true;
            }
            offset[j] = from_fn(|k| (offset[j][k] + direction[k]).clamp(-slack[k], slack[k]));
        }
    }
    false
}

fn triangle_fit(p: &[Block], pick: usize, v: usize, h: usize, level: f32, slack: &Block) -> bool {
    let initial: Vec<_> = p.iter().map(|b| b.map(|x| x - level)).collect();
    let mut offsets = vec![[0.; 64]; p.len()];
    for _ in 0..64 {
        let mut solved = true;
        for (i, offset) in offsets.iter_mut().enumerate() {
            let shift = spatial(offset);
            let residual = from_fn(|k| {
                if (k / 8).abs_diff(v) + (k % 8).abs_diff(h) >= 4 {
                    initial[i][k] - shift[k]
                } else {
                    0.
                }
            });
            let direction = fdct(&residual);
            if i == pick {
                solved &= norm(&residual) < 0.1;
            } else {
                let gap = sum_by(64, |k| initial[i][k] * residual[k])
                    - sum_by(64, |k| direction[k].abs() * slack[k])
                    - sum32(&residual).abs() * slack[0] / 8.;
                solved &= gap > 2. * norm(&direction);
            }
            *offset = from_fn(|k| (offset[k] + direction[k]).clamp(-slack[k], slack[k]));
        }
        if solved {
            return true;
        }
    }
    false
}

impl Repairer {
    pub(super) fn corner_edit(&self, grid: &Grid, raw: &[usize], clipping: &[f32]) -> Choice {
        if self.periodic() {
            return (None, 0);
        }
        let mut tries = 0;
        let mut best = None;
        let mut candidates: Vec<_> = (0..grid.ids.len())
            .filter(|&j| clipping[j] >= 5.)
            .map(|j| {
                let g = grid.ids[j];
                let power = high_norm(&fdct(&self.pix[g]), 10);
                (power * (1. + clipping[j]), g, power, j)
            })
            .collect();
        candidates.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for &(_, g, power, j) in candidates.iter().rev().take(16) {
            if power < 64. || !grid.inside(j) || g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let p = self.texture_pixels(g, &coef);
            let before = block_variation(&p[0]);
            let gain: Vec<_> = p[1..].iter().map(|b| before - block_variation(b)).collect();
            let i = argmax32(&gain);
            if gain[i] < 400. || gain[i] - second_largest32(&gain) < 50. {
                continue;
            }
            let corner = high_norm(&from_fn(|k| coef[i][k] * self.qt[0][k]), 10);
            if power - corner < 25. {
                continue;
            }
            let act = activity(&p);
            let change: Vec<_> = act[1..].iter().map(|a| 8. * (act[0] - a)).collect();
            if change[i] < 16.
                || change[i] - second_largest32(&change) < 2.
                || clip(&p[0]) - clip(&p[i + 1]) < 5.
            {
                continue;
            }
            let r = grid.outer(self, j, 0);
            let prev = grid.outer(self, j, 1);
            let edge: Vec<_> = p.iter().map(|b| jump(b, &r, &prev, 2.)).collect();
            let cost: Vec<_> = (0..p.len())
                .map(|k| edge[k] + act[k] + clip(&p[k]))
                .collect();
            if edge[0] - edge[i + 1] < 1.
                || cost[0] - cost[i + 1] < 10.
                || second(&cost[1..]) - cost[i + 1] < 2.
                || self.texture_conflict(&p[i + 1])
            {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i],
                cost[0] - cost[i + 1],
                "reduces high-frequency energy, clipping and seam error",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        (best, tries)
    }

    pub(super) fn flat_corner_edit(&self, grid: &Grid, raw: &[usize]) -> Choice {
        let mut best = None;
        let mut tries = 0;
        let flat = untextured(&self.d);
        let mut candidates = Vec::new();
        for j in grid.inner() {
            let g = grid.ids[j];
            if flat[g] {
                continue;
            }
            let nb = grid.neighbors(j).map(|k| grid.ids[k]);
            if (0..2).any(|i| {
                flat[nb[i]] && (2..4).any(|k| flat[nb[k]] && self.d.dc[nb[k]] == self.d.dc[nb[i]])
            }) {
                let power = high_norm(&fdct(&self.pix[g]), 8);
                if power >= 50. {
                    candidates.push((power, j));
                }
            }
        }
        candidates.sort_by(|a, b| a.0.total_cmp(&b.0));
        for &(power, j) in candidates.iter().rev().take(96) {
            let g = grid.ids[j];
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let p = self.texture_pixels(g, &coef);
            let r = grid.outer(self, j, 0);
            let prev = grid.outer(self, j, 1);
            let cost: Vec<_> = p.iter().map(|b| jump(b, &r, &prev, 2.)).collect();
            let i = argmin(&cost);
            if i == 0 || close_competitor(&cost, i, 7., 2.) {
                continue;
            }
            if high_norm(&from_fn(|k| coef[i - 1][k] * self.qt[0][k]), 8) > power - 16. {
                continue;
            }
            let outer = residuals(&r, &prev);
            let other: Vec<[f32; 3]> = p
                .iter()
                .map(|b| {
                    let edge = borders(b);
                    let inner: [[_; 8]; 4] = [
                        line(b, true, 1),
                        line(b, true, 6),
                        line(b, false, 1),
                        line(b, false, 6),
                    ];
                    let diff = residuals(&edge, &r);
                    let jump = sum_by(32, |k| diff[k / 8][k % 8].abs());
                    let grad = sum_by(32, |j| {
                        let (s, k) = (j / 8, j % 8);
                        let err = diff[s][k] - 0.5 * (outer[s][k] + inner[s][k] - edge[s][k]);
                        log1pf(err.abs() / (2. + outer[s][k].abs()))
                    });
                    let freq = sum_by(32, |j| {
                        let (s, k) = (j / 8, j % 8);
                        log1pf(project(&diff[s], k).abs() / (2. + project(&outer[s], k).abs()))
                    });
                    [jump, grad, freq]
                })
                .collect();
            if (0..3).any(|k| {
                other[0][k] - other[i][k] < [100., 6., 6.][k]
                    || argmin(&other.iter().map(|v| v[k]).collect::<Vec<_>>()) != i
            }) {
                continue;
            }
            let act = activity(&p);
            let total: Vec<_> = (0..p.len()).map(|k| act[k] + cost[k]).collect();
            if block_variation(&p[0]) - block_variation(&p[i]) < 300.
                || act[0] - act[i] < 2.
                || second(&total) - cost[i] - act[i] < 1.
                || self.texture_conflict(&p[i])
            {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i - 1],
                cost[0] - cost[i],
                "restores the edge at a corner of a flat background",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        (best, tries)
    }

    pub(super) fn one_sided_corner(&self, grid: &Grid, raw: &[usize]) -> Choice {
        let q = &self.qt[0];
        if min(q) <= 0. {
            return (None, 0);
        }
        let slack = q.map(|v| v / 2. + 0.25);
        let flat = untextured(&self.d);
        let mut choices = Vec::new();
        for j in grid.full_inner(self) {
            let g = grid.ids[j];
            if flat[g] {
                continue;
            }
            let nb = grid.neighbors(j).map(|k| grid.ids[k]);
            if nb.iter().all(|&k| !flat[k]) {
                continue;
            }
            let r = grid.outer(self, j, 0);
            let spans = span_sides(&r);
            if spans
                .chunks_exact(2)
                .any(|pair| min(pair) >= 1. || max(pair) < 24.)
            {
                continue;
            }
            let (y, x) = (argmin(&spans[..2]), argmin(&spans[2..]));
            let Some(a) = [nb[y], nb[2 + x]].into_iter().find(|&k| flat[k]) else {
                continue;
            };
            let mean = self.d.dc[a] as f32 * self.qdc[0];
            let level = (mean - slack[0] / 8.).ceil();
            if level != (mean + slack[0] / 8.).floor()
                || !(-128.0..=127.).contains(&level)
                || [y, 2 + x]
                    .iter()
                    .any(|&s| r[s].iter().any(|&v| (v - level).abs() >= 1.))
            {
                continue;
            }
            let shift = self.d.dc[g] as f32 * self.qdc[0] - level;
            if shift.abs() < 24. || min(&self.pix[g].map(|v| (v - level) * shift.signum())) > -8. {
                continue;
            }
            choices.push((g, y, x, level, shift.signum()));
            if choices.len() > 64 {
                return (None, 0);
            }
        }
        let mut best = None;
        let mut tries = 0;
        for (g, y, x, level, sign) in choices {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let p = self.texture_pixels(g, &coef);
            let strip = strip_cost(&p, 1, y, x, level);
            let i = argmin(&strip);
            if i == 0
                || close_competitor(&strip, i, 8., 2.)
                || !reversed_sign(&quantize(&p[0], q), &coef[i - 1])
            {
                continue;
            }
            let (sides, _, _) = self.local_costs(g, &p[i..i + 1]);
            let gain = two_gains(&sides[0], &sides[1]);
            if gain[y] <= 0.
                || gain[2 + x] <= 0.
                || gain.iter().filter(|&&w| w > 0.).count() < 3
                || min(&gain) < -0.5
                || sum32(&gain) < 1.
                || self.texture_conflict(&p[i])
            {
                continue;
            }
            let mask = from_fn(|k| distance(k, y, x) < 1);
            let fits: Vec<_> = p
                .iter()
                .map(|b| signed_projection(b, level, sign, &mask, &slack))
                .collect();
            if !fits[0].1 || fits[i].0 > 0.1 || fits.iter().filter(|v| v.0 < 1.).count() != 1 {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i - 1],
                strip[0] - strip[i],
                "single sign correction restores two one-sided edges",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        (best, tries)
    }

    pub(super) fn corner_projection(&self, grid: &Grid, raw: &[usize]) -> Choice {
        let q = &self.qt[0];
        if min(q) <= 0. {
            return (None, 0);
        }
        let slack = q.map(|v| v / 2. + 0.25);
        let mut best = None;
        let mut tries = 0;
        for j in grid.full_inner(self) {
            let g = grid.ids[j];
            let r = grid.outer(self, j, 0);
            let spans = span_sides(&r);
            if spans
                .chunks_exact(2)
                .any(|pair| min(pair) >= 4. || max(pair) <= 24.)
            {
                continue;
            }
            let (y, x) = (argmin(&spans[..2]), argmin(&spans[2..]));
            let flat: [f32; 16] = from_fn(|k| r[if k >= 8 { x + 2 } else { y }][k % 8]);
            if span(&flat) >= 4. || g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let level = mean32(&flat);
            let (pool, coef, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let p = self.texture_pixels(g, &coef);
            let (sides, _, joint) = self.local_costs(g, &p[1..]);
            let seam: Vec<_> = sides.iter().map(|v| sum32(v)).collect();
            let i = argmin(&seam);
            if i == 0 || close_competitor(&seam, i, 4., 1.5) || second(&joint) - joint[i] < 2. {
                continue;
            }
            let gains = two_gains(&sides[0], &sides[i]);
            if min(&gains) < -1.
                || gains.iter().filter(|&&w| w > 0.).count() < 3
                || gains[y] <= 0.
                || gains[2 + x] <= 0.
            {
                continue;
            }
            if [2, 3]
                .into_iter()
                .any(|w| close_competitor(&strip_cost(&p, w, y, x, level), i, 6., 3.))
            {
                continue;
            }
            if !corner_fit(&p[0], &p[i], y, x, level, &slack) || self.texture_conflict(&p[i]) {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i - 1],
                joint[0] - joint[i],
                "restores a flat corner across two adjacent borders",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        (best, tries)
    }

    pub(super) fn corner_mark(&self, grid: &Grid, raw: &[usize]) -> Choice {
        let q = &self.qt[0];
        let slack = q.map(|v| v / 2. + 0.25);
        let flat = untextured(&self.d);
        let mut best = None;
        let mut tries = 0;
        for j in grid.full_inner(self) {
            let g = grid.ids[j];
            if flat[g] || g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let nb = grid.neighbors(j).map(|k| grid.ids[k]);
            if nb.iter().all(|&k| !flat[k]) {
                continue;
            }
            let old = &self.pix[g];
            let mean = self.d.dc[g] as f32 * self.qdc[0];
            let d = old.map(|v| (v - mean).abs());
            let peak = argmax32(&d);
            if !matches!(peak, 0 | 7 | 56 | 63) || d[peak] < 48.0f32.max(4. * var(old).sqrt()) {
                continue;
            }
            let (y, x) = (peak / 8, peak % 8);
            let opposite = [usize::from(y == 0), 2 + usize::from(x == 0)];
            let Some(flat_side) = opposite.into_iter().find(|&i| flat[nb[i]]) else {
                continue;
            };
            let r = grid.outer(self, j, 0);
            let level = r[flat_side][0];
            if opposite
                .into_iter()
                .any(|i| (mean32(&r[i]) - level).abs() > 4.)
            {
                continue;
            }
            let sign = (old[peak] - level).signum();
            if [r[usize::from(y != 0)][x], r[2 + usize::from(x != 0)][y]]
                .into_iter()
                .any(|v| (v - level) * sign < 32.)
            {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, raw);
            tries += n;
            if tries > 32768 {
                return (None, tries);
            }
            if !(2..=256).contains(&pool.len()) {
                continue;
            }
            let p = self.texture_pixels(g, &coef);
            let (_, seam, joint) = self.local_costs(g, &p[1..]);
            let i = argmin(&joint);
            let tv: Vec<_> = p.iter().map(block_variation).collect();
            if i == 0
                || argmin(&seam) != i
                || seam[0] - seam[i] < 3.
                || second(&joint) - joint[i] < 4.
                || tv[i] > 0.8 * tv[0]
                || second(&tv) - tv[i] < 128.
            {
                continue;
            }
            if !triangle_fit(&p, i, y, x, level, &slack) || self.texture_conflict(&p[i]) {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i - 1],
                joint[0] - joint[i],
                "restores a uniform background around a diagonal mark",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        (best, tries)
    }
}
