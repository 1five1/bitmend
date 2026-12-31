use super::*;

const STANDARD: [usize; 64] = [
    16, 11, 10, 16, 24, 40, 51, 61, 12, 12, 14, 19, 26, 58, 60, 55, 14, 13, 16, 24, 40, 57, 69, 56,
    14, 17, 22, 29, 51, 87, 80, 62, 18, 22, 37, 56, 68, 109, 103, 77, 24, 35, 55, 64, 81, 104, 113,
    92, 49, 64, 78, 87, 103, 121, 120, 101, 72, 92, 95, 98, 112, 100, 103, 99,
];

fn table(level: usize) -> Block {
    let scale = if level < 50 {
        5000 / level
    } else {
        200 - 2 * level
    };
    STANDARD.map(|v| ((v * scale + 50) / 100).clamp(1, 255) as f32)
}
fn source(c: &Block, q: &Block, prior: &Block) -> Block {
    from_fn(|k| (c[k] * q[k] / prior[k]).round_ties_even() * prior[k])
}
fn margin(c: &Block, q: &Block, prior: &Block) -> Block {
    let s = source(c, q, prior);
    from_fn(|k| (c[k] * q[k] - s[k]).abs() - q[k] / 2.)
}
fn mixed(k: usize) -> bool {
    k >= 8 && k % 8 != 0
}
fn saturated(p: &Block, bound: f32) -> bool {
    p.iter().any(|v| v.abs() >= bound)
}
fn neutral(p: &[Block]) -> bool {
    p.iter()
        .all(|b| b.iter().all(|v| v.abs() <= 8.) && span(b) <= 1.)
}
fn improves_edges(grid: &Grid, r: &Repairer, g: usize, new: &Block) -> bool {
    let j = grid.index(r, g);
    let metrics = [&r.pix[g], new].map(|b| {
        let mut diff = [[[0.; 8]; 4]; 3];
        for (d, edges) in diff.iter_mut().enumerate() {
            let reference = grid.outer(r, j, d);
            let row = [
                line(b, true, d),
                line(b, true, 7 - d),
                line(b, false, d),
                line(b, false, 7 - d),
            ];
            *edges = residuals(&row, &reference);
        }
        from_fn::<_, 3, _>(|n| {
            sum_by(32, |k| {
                let [a, b, c] = diff.map(|x| x[k / 8][k % 8]);
                sq(match n {
                    0 => a,
                    1 => 3. * a - b,
                    _ => 10. * a - 5. * b + c,
                })
            })
        })
    });
    (0..3).all(|k| metrics[1][k] < metrics[0][k])
}

impl Repairer {
    fn prior_quantizer(&self, ids: &[usize]) -> Option<(Block, bool)> {
        let q = &self.qt[0];
        if min(q) <= 0. || ids.is_empty() {
            return None;
        }
        let mut hist = [[0.0f64; 26]; 64];
        let n = ids.len().min(8192);
        let step = (ids.len() - 1) as f64 / (n - 1).max(1) as f64;
        for i in 0..n {
            let j = if i + 1 == n {
                ids.len() - 1
            } else {
                (i as f64 * step) as usize
            };
            let c = quantize(&self.pix[ids[j]], q);
            for k in 1..64 {
                hist[k][(c[k].abs() as usize).min(25)] += 1.;
            }
        }
        let mut options = Vec::new();
        for level in 1..100 {
            let t = table(level);
            if t == *q || (0..64).any(|k| t[k] < q[k]) {
                continue;
            }
            let (mut observed, mut expected) = (0., 0.);
            for k in 1..64 {
                for j in 1..24 {
                    let center = f64::from(q[k]) * j as f64;
                    let step = f64::from(t[k]);
                    let weight = ((center - step * (center / step).round_ties_even()).abs()
                        - f64::from(q[k]) / 2.)
                        .clamp(0., 1.);
                    observed += weight * hist[k][j];
                    expected += weight * (hist[k][j - 1] * hist[k][j + 1]).sqrt();
                }
            }
            let score = (expected - observed) / (expected + observed + 1.).sqrt();
            options.push((score, observed, expected, t));
        }
        if options.len() < 2 {
            return None;
        }
        options.sort_by(|a, b| b.0.total_cmp(&a.0));
        let (score, observed, expected, t) = options[0];
        if score < 30. || observed > 0.2 * expected || score - options[1].0 < 5. {
            return None;
        }
        Some((t, observed <= 0.1 * expected))
    }

    fn magnitude_supported(
        &self,
        row: &[usize],
        x: usize,
        k: usize,
        old: f32,
        values: &[f32],
        i: usize,
    ) -> bool {
        if values[i] * old <= 0. || row.len() * 8 < 12 {
            return false;
        }
        let z = ZIGZAG.iter().position(|&v| v == k).unwrap();
        let mut counts = [0usize; 1025];
        for &a in &self.d.ac {
            if ((a >> 11) & 63) as usize == z && self.geo().blk_comp[(a >> 17) as usize] == 0 {
                counts[((a & 2047) - 1024).unsigned_abs() as usize] += 1;
            }
        }
        let mag = values[i].abs() as usize;
        let other = values
            .iter()
            .map(|v| v.abs() as usize)
            .filter(|&v| v != mag)
            .map(|j| counts[j])
            .max()
            .unwrap_or(0);
        if counts[mag] < 16.max(6 * counts[old.abs() as usize]).max(6 * other) {
            return false;
        }
        let (u, v) = (k / 8, k % 8);
        let basis = dct_basis();
        let columns: Vec<_> = row
            .iter()
            .flat_map(|&g| (0..8).map(move |j| line(&self.pix[g], false, j)))
            .map(|b| {
                let amplitude = project(&b, u);
                let residual = from_fn::<_, 8, _>(|j| b[j] - amplitude * basis[8 * j + u]);
                (amplitude, residual)
            })
            .collect();
        let mean = from_fn(|i| {
            let p = &columns[8 * x + i].1;
            let distances: Vec<_> = columns
                .iter()
                .enumerate()
                .map(|(j, (_, b))| {
                    if j / 8 == x {
                        f32::NEG_INFINITY
                    } else {
                        -sum_by(8, |t| sq(p[t] - b[t]))
                    }
                })
                .collect();
            let partners = shortlist(&distances, 12);
            sum_by(12, |j| columns[partners[j]].0) / 12.
        });
        let estimate = project(&mean, v);
        let q = self.qt[0][k];
        let errors: Vec<_> = values.iter().map(|v| (v * q - estimate).abs()).collect();
        argmin(&errors) == i && errors[i] <= 1.5 * q && second(&errors) - errors[i] >= q / 2.
    }

    pub(super) fn requantized_edit(&self, grid: &Grid, raw: &[usize]) -> Choice {
        let Some((prior, strong)) = self.prior_quantizer(&grid.ids) else {
            return (None, 0);
        };
        if !strong {
            return self.recompression_edit(grid, raw, &prior);
        }
        let q = &self.qt[0];
        let mut best = None;
        let mut tries = 0;
        let mut suspects = 0;
        let (w, h) = self.geo().hv[0];
        for (j, &g) in grid.ids.iter().enumerate() {
            let c = quantize(&self.pix[g], q);
            let gap = margin(&c, q, &prior);
            let k = argmax32(&gap);
            if gap[k] < 1.5
                || gap.iter().filter(|&&v| v > 0.).count() != 1
                || !mixed(k)
                || c[k].abs() < 2.
                || (9..64).filter(|&i| mixed(i) && c[i] != 0.).count() < 3
                || g + 1 >= self.iv_end_block(g)
            {
                continue;
            }
            let m = g / self.ns;
            if self.pix[g].iter().any(|v| v.abs() > 112.)
                || !neutral(&self.pix[m * self.ns + w * h..(m + 1) * self.ns])
                || !grid.inside(j)
            {
                continue;
            }
            suspects += 1;
            if suspects > 8 {
                return (None, tries);
            }
            let (pool, coef, count) = self.local_options(g, raw);
            tries += count;
            let ids: Vec<_> = (0..pool.len())
                .filter(|&i| {
                    coef[i][k] != c[k]
                        && group_count(&coef[i], &c) == 1
                        && max(&margin(&coef[i], q, &prior)) <= 0.
                })
                .collect();
            if ids.len() < 2 {
                continue;
            }
            let p = self.texture_pixels(g, &ids.iter().map(|&i| coef[i]).collect::<Vec<_>>());
            let r = grid.outer(self, j, 0);
            let near = grid.outer(self, j, 1);
            let edge: Vec<_> = p.iter().map(|b| jump(b, &r, &near, 2.)).collect();
            let act = activity(&p);
            let cost: Vec<_> = (0..p.len()).map(|i| edge[i] + act[i]).collect();
            let i = argmin(&cost[1..]);
            if cost[i + 1] > cost[0] + 2.5
                || edge[i + 1] > edge[0] + 2.5
                || i != argmin(&act[1..])
                || i != argmin(&edge[1..])
                || second(&cost[1..]) - cost[i + 1] < 2.
                || p[i + 1].iter().any(|v| v.abs() > 112.)
            {
                continue;
            }
            let start = j / grid.w * grid.w;
            let values: Vec<_> = ids.iter().map(|&z| coef[z][k]).collect();
            if !self.magnitude_supported(
                &grid.ids[start..start + grid.w],
                j % grid.w,
                k,
                c[k],
                &values,
                i,
            ) {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[ids[i]],
                gap[k],
                "restores an inferred prior quantization interval",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        if best.is_none() {
            let (c, n) = self.recompression_edit(grid, raw, &prior);
            tries += n;
            best = c;
        }
        if best.is_none() {
            let (c, n) = self.recompressed_edge(grid, raw, &prior);
            tries += n;
            best = c;
        }
        (best, tries)
    }

    fn recompression_edit(&self, grid: &Grid, raw: &[usize], prior: &Block) -> Choice {
        let geo = self.geo();
        let q = &self.qt[0];
        if geo.ncomp != 1
            && (geo.ncomp != 3
                || !self.d.hdr().allow_ycbcr
                || !self.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
                || geo.hv[1..] != [(1, 1), (1, 1)])
        {
            return (None, 0);
        }
        let ids: Vec<_> = grid
            .inner()
            .filter(|&j| {
                j / grid.w < geo.y.saturating_sub(2) / 8 && j % grid.w < geo.x.saturating_sub(2) / 8
            })
            .map(|j| grid.ids[j])
            .filter(|&g| {
                let end = (g / self.ns + 1) * self.ns;
                geo.ncomp == 1 || !self.pix[end - 2..end].iter().any(|b| saturated(b, 1.))
            })
            .collect();
        if ids.len() < 2048 {
            return (None, 0);
        }
        let mut axes = Vec::new();
        let mut suspect = None;
        let (mut tested, mut errors) = (0, 0);
        for &g in &ids {
            if saturated(&self.pix[g], 124.) {
                continue;
            }
            let received = self.d.coef_block(g);
            let src = source(&received, q, prior);
            let delta: Block = from_fn(|k| received[k] * q[k] - src[k]);
            let ties: Vec<_> = (0..64)
                .filter(|&k| 2. * delta[k].abs() >= prior[k] - 1.)
                .collect();
            if ties.len() > 2 {
                continue;
            }
            tested += 1;
            let mut wrong = [true; 64];
            let mut failed = true;
            for mask in 0..1usize << ties.len() {
                let mut option = src;
                for (i, &k) in ties.iter().enumerate() {
                    if mask & (1 << i) != 0 && delta[k] != 0. {
                        option[k] += prior[k] * delta[k].signum();
                    }
                }
                let again = jpeg_cycle(&option, q, false);
                if again == received {
                    failed = false;
                    wrong = [false; 64];
                    break;
                }
                for k in 0..64 {
                    wrong[k] &= again[k] != received[k];
                }
            }
            if !failed {
                continue;
            }
            errors += 1;
            if (9..64).any(|k| mixed(k) && wrong[k]) {
                if suspect.replace((g, wrong)).is_some() {
                    return (None, 0);
                }
            } else if suspect.is_none()
                && axes.len() < 2
                && !wrong[0]
                && wrong.iter().filter(|&&v| v).count() == 1
                && (9..64).filter(|&k| mixed(k) && received[k] != 0.).count() >= 3
            {
                let k = wrong.iter().position(|&v| v).unwrap();
                if delta[k].abs() > q[k] / 2. && received[k] != 0. {
                    axes.push((g, wrong));
                }
            }
        }
        let axis_only = suspect.is_none();
        if axis_only && axes.len() == 1 {
            suspect = axes.pop();
        }
        let Some((g, wrong)) = suspect else {
            return (None, 0);
        };
        if tested < 2048 || 100 * errors > tested || g + 1 >= self.iv_end_block(g) {
            return (None, 0);
        }
        let (pool, coef, count) = self.local_options(g, raw);
        let old = self.d.coef_block(g);
        let exact_fit = |i: usize| jpeg_cycle(&source(&coef[i], q, prior), q, false) == coef[i];
        let mut exact: Vec<_> = (0..pool.len())
            .filter(|&i| {
                let changed = if axis_only {
                    let k = wrong.iter().position(|&v| v).unwrap();
                    let power = (old[k].abs() as usize).ilog2();
                    let expected = old[k] - old[k].signum() * ((3usize << power) - 1) as f32;
                    group_count(&old, &coef[i]) == 1 && coef[i][k] == expected
                } else {
                    (9..64).any(|k| mixed(k) && wrong[k] && coef[i][k] != old[k])
                };
                changed && exact_fit(i)
            })
            .collect();
        if exact.is_empty() {
            return (None, count);
        }
        let mut trial: Vec<_> = exact.iter().map(|&i| idct_block(&coef[i], q)).collect();
        let (_, mut seam, mut texture) = self.local_costs(g, &trial);
        let mut j = argmin(&texture[1..]);
        let indirect =
            !axis_only && min(&seam[1..]) > seam[0] + 1. && min(&texture[1..]) > texture[0] + 1.;
        if indirect {
            let gaps = margin(&old, q, prior);
            let k = argmax32(&gaps);
            if k == 0 || wrong[k] || gaps.iter().filter(|&&v| v > 0.).count() != 1 {
                return (None, count);
            }
            exact = (0..pool.len())
                .filter(|&i| {
                    coef[i][k] != old[k] && group_count(&old, &coef[i]) == 1 && exact_fit(i)
                })
                .collect();
            if exact.len() != 1 {
                return (None, count);
            }
            trial = vec![idct_block(&coef[exact[0]], q)];
            (_, seam, texture) = self.local_costs(g, &trial);
            if seam[1] >= seam[0] || texture[1] >= texture[0] {
                return (None, count);
            }
            j = 0;
        }
        if axis_only || indirect {
            if exact.len() != 1
                || (geo.blk_bx[g] + 1) * 8 + 3 > geo.x
                || (geo.blk_by[g] + 1) * 8 + 3 > geo.y
                || !improves_edges(grid, self, g, &trial[j])
            {
                return (None, count);
            }
        } else if seam[j + 1] > seam[0] + 1. || texture[j + 1] > texture[0] + 1. {
            return (None, count);
        }
        if saturated(&trial[j], 124.)
            || self.texture_conflict(&trial[j])
            || (exact.len() > 1
                && (seam[0] - seam[j + 1] < 6. || second(&texture[1..]) - texture[j + 1] < 4.))
        {
            return (None, count);
        }
        let gain = wrong.iter().filter(|&&v| v).count() as f32;
        (
            self.texture_cand(
                g,
                pool[exact[j]],
                gain,
                "restores the inferred integer JPEG recompression",
            ),
            count,
        )
    }

    fn recompressed_edge(&self, grid: &Grid, raw: &[usize], prior: &Block) -> Choice {
        let geo = self.geo();
        let q = &self.qt[0];
        if !matches!(geo.ncomp, 1 | 3)
            || !self.d.hdr().allow_ycbcr
            || (geo.ncomp == 3
                && (geo.hv[1..] != [(1, 1), (1, 1)]
                    || !self.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])))
            || min(q) <= 0.
            || min(prior) <= 0.
        {
            return (None, 0);
        }
        let mut candidates = Vec::new();
        let flat = untextured(&self.d);
        let radius = (q[0] / 2. + 0.25) / 8.;
        for j in grid.full_inner(self) {
            let g = grid.ids[j];
            if flat[g] {
                continue;
            }
            let nbs = grid.neighbors(j).map(|k| grid.ids[k]);
            let mut fits = (0..4).filter(|&s| flat[nbs[s]]);
            let Some(side) = fits.next() else {
                continue;
            };
            if fits.next().is_some() {
                continue;
            }
            let reference = self.d.dc[nbs[side]] as f32 * self.qdc[0];
            let level = (reference - radius).ceil();
            let p = &self.pix[g];
            if level != (reference + radius).floor()
                || level.abs() > 120.
                || span(p) < 80.
                || saturated(p, 126.)
            {
                continue;
            }
            let shift = self.d.dc[g] as f32 * self.qdc[0] - level;
            if shift == 0. {
                continue;
            }
            let sign = shift.signum();
            let delta = p.map(|v| (v - level) * sign);
            if min(&delta) >= -16. || mean32(&delta) <= 24. {
                continue;
            }
            let c = quantize(p, q);
            if group_count(&jpeg_cycle(&source(&c, q, prior), q, false), &c) < 2 {
                continue;
            }
            let end = (g / self.ns + 1) * self.ns;
            if geo.ncomp == 3 && !neutral(&self.pix[end - 2..end]) {
                continue;
            }
            candidates.push((g, side, level, sign));
            if candidates.len() > 128 {
                return (None, 0);
            }
        }
        let mut best = None;
        let mut tries = 0;
        for (g, side, level, sign) in candidates {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let cost = |b: &Block| {
                sum_by(64, |k| {
                    let value = (b[k] - level) * sign;
                    let edge = if side < 2 {
                        k / 8 == 7 * side
                    } else {
                        k % 8 == 7 * (side - 2)
                    };
                    sq(if edge { value } else { value.min(0.) })
                })
                .sqrt()
            };
            let p = self.texture_pixels(g, &coef);
            let errors: Vec<_> = p.iter().map(cost).collect();
            let i = argmin(&errors);
            if i == 0 || close_competitor(&errors, i, 8., 4.) {
                continue;
            }
            let old = quantize(&p[0], q);
            if !reversed_sign(&old, &coef[i - 1]) {
                continue;
            }
            let act = activity(&[p[0], p[i]]);
            if block_variation(&p[0]) - block_variation(&p[i]) < 32.
                || act[0] <= act[1]
                || self.texture_conflict(&p[i])
            {
                continue;
            }
            let previous: Vec<_> = std::iter::once(&old)
                .chain(&coef)
                .map(|c| source(c, q, prior))
                .collect();
            let costs: Vec<_> = previous.iter().map(|s| cost(&spatial(s))).collect();
            if close_competitor(&costs, i, 10., 6.)
                || group_count(&jpeg_cycle(&previous[0], q, false), &old) < 2
                || jpeg_cycle(&previous[i], q, false) != coef[i - 1]
            {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i - 1],
                costs[0] - costs[i],
                "restores a flat boundary under both compression tables",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        (best, tries)
    }
}
