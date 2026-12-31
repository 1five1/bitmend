use super::*;

fn delta(x: f32) -> f32 {
    let category = (x.abs() as usize).ilog2();
    -x.signum() * ((3usize << category) - 1) as f32
}

fn error(a: [f32; 8], b: [f32; 8]) -> [f32; 8] {
    from_fn(|k| a[k] - b[k])
}

impl Repairer {
    pub(super) fn axis_sign_edit(&self, grid: &Grid, raw: &[usize]) -> Choice {
        let q = &self.qt[0];
        let mut tries = 0;
        let mut winner = None;
        for tx in [false, true] {
            let mut candidates = Vec::new();
            let stride = if tx { 1 } else { 8 };
            let axis = if tx { 0 } else { 2 };
            for j in grid.inner() {
                let g = grid.ids[j];
                let edges = borders(&self.pix[g]);
                let r = grid.outer(self, j, 0);
                let [a, b] = [axis, axis + 1].map(|side| error(edges[side], r[side]));
                let aa = sum_by(8, |i| sq(a[i]));
                let bb = sum_by(8, |i| sq(b[i]));
                if aa < 1024. || bb < 1024. {
                    continue;
                }
                for mode in 2..8 {
                    let ca = project(&a, mode);
                    let cb = project(&b, mode);
                    if (9. * sq(ca) > 8. * aa || 9. * sq(cb) > 8. * bb)
                        && ca * cb > 0.
                        && ca.abs().min(cb.abs()) > 32.
                    {
                        candidates.push((j, mode, [ca, cb]));
                    }
                }
            }
            if candidates.len() > 128 {
                return (None, tries);
            }
            if tx {
                candidates.sort_by_key(|&(j, m, _)| (j % grid.w, j / grid.w, m));
            }
            for (j, mode, proj) in candidates {
                let g = grid.ids[j];
                if g + 1 >= self.iv_end_block(g) {
                    continue;
                }
                let k = mode * stride;
                let mut target = self.d.coef_block(g);
                let value = target[k];
                if value == 0. {
                    continue;
                }
                let change = delta(value);
                let size = change.abs() * q[k];
                let amplitude = change * q[k] / 8f32.sqrt();
                if size < 128.
                    || proj
                        .iter()
                        .any(|v| (v + amplitude).abs() > amplitude.abs() / 4.)
                {
                    continue;
                }
                let energy = sum_by(63, |i| sq(target[i + 1] * q[i + 1]));
                if 2. * sq(value * q[k]) >= energy {
                    continue;
                }
                let sides = [axis, axis + 1];
                let adjacent = sides.map(|s| {
                    let b = &self.pix[grid.ids[grid.neighbors(j)[s]]];
                    if tx {
                        transpose(b)
                    } else {
                        *b
                    }
                });
                let (err, power) = tone_fit(&adjacent);
                if (0..2).any(|i| power[i] > 6. && err[i] < 0.35 * power[i]) {
                    continue;
                }
                let basis = dct_basis();
                let shift: [f32; 8] = from_fn(|i| amplitude * basis[8 * i + mode]);
                let borders = borders(&self.pix[g]);
                let reference = grid.outer(self, j, 0);
                let near = grid.outer(self, j, 1);
                let mut deep = false;
                let mut closer = true;
                for s in sides {
                    let old = error(borders[s], reference[s]);
                    let next = error(borders[s], near[s]);
                    let before = norm(&old);
                    let after = norm(&from_fn::<_, 8, _>(|k| old[k] + shift[k]));
                    closer &= after < before;
                    deep |= 3. * after < before
                        && 2. * norm(&from_fn::<_, 8, _>(|k| next[k] + shift[k])) < norm(&next);
                }
                if !closer || !deep {
                    continue;
                }
                let old = if tx {
                    transpose(&self.pix[g])
                } else {
                    self.pix[g]
                };
                let alt = from_fn(|i| old[i] + shift[i / 8]);
                if block_variation(&old) - block_variation(&alt) < 1.5 * size {
                    continue;
                }
                let act = activity(&[old, alt]);
                if 8. * (act[0] - act[1]) < size / 10. {
                    continue;
                }
                let (pool, coef, count) = self.local_options(g, raw);
                tries += count;
                target[k] += change;
                let Some(i) = unique_hit(&coef, &target) else {
                    continue;
                };
                if self.texture_conflict(&idct_block(&target, q)) {
                    continue;
                }
                if let Some(c) = self.texture_cand(
                    g,
                    pool[i],
                    size,
                    "both opposite seams predict the same AC sign reversal",
                ) {
                    if winner.replace(c).is_some() {
                        return (None, tries);
                    }
                }
            }
        }
        (winner, tries)
    }

    pub(super) fn profile_sign_edit(&self, grid: &Grid, raw: &[usize]) -> Choice {
        let q = &self.qt[0];
        let mut tries = 0;
        let mut winner = None;
        let mut modes = vec![0i16; self.pix.len()];
        for axis in 0..2 {
            let (w, h) = if axis == 0 {
                (grid.w, grid.h)
            } else {
                (grid.h, grid.w)
            };
            let at = |y: usize, x: usize| {
                grid.ids[if axis == 0 {
                    y * grid.w + x
                } else {
                    x * grid.w + y
                }]
            };
            for k in 5..8 {
                let mode = if axis == 0 { k } else { 8 * k };
                let step = q[mode];
                if step < 12. {
                    continue;
                }
                modes.fill(0);
                let z = ZIGZAG.iter().position(|&v| v == mode).unwrap();
                for &a in &self.d.ac {
                    if ((a >> 11) & 63) as usize == z {
                        modes[(a >> 17) as usize] = (a & 2047) as i16 - 1024;
                    }
                }
                let mut hits = Vec::new();
                for y in 1..h - 1 {
                    for x in 1..w - 1 {
                        let c = modes[at(y, x)];
                        if c.abs() == 1 && modes[at(y - 1, x)] == -c && modes[at(y + 1, x)] == -c {
                            hits.push((y, x));
                        }
                    }
                }
                if hits.len() > 512 {
                    return (None, tries);
                }
                for (y, x) in hits {
                    let g = at(y, x);
                    if g + 1 >= self.iv_end_block(g) {
                        continue;
                    }
                    let amp = modes[g];
                    let nearby =
                        (y.saturating_sub(4)..(y + 5).min(h)).map(|j| modes[at(j, x)] * amp);
                    if nearby.clone().filter(|&v| v < 0).count() < 3
                        || nearby.filter(|&v| v > 0).count() > 2
                    {
                        continue;
                    }
                    let blocks = [y - 1, y, y + 1].map(|i| &self.pix[at(i, x)]);
                    let profiles = blocks.map(|p| profile(p, axis == 1));
                    let power = blocks.map(|p| var(p));
                    let energy = profiles.map(|p| var(&p));
                    if min(&power) < 100.
                        || energy[1] < 0.9 * power[1]
                        || (0..3).any(|i| energy[i] < 0.75 * power[i])
                        || power[1] - energy[1] < 1.
                    {
                        continue;
                    }
                    let centered = profiles.map(|p| {
                        let m = mean32(&p);
                        p.map(|v| v - m)
                    });
                    let size = centered.map(|p| norm(&p));
                    if [0, 2].iter().any(|&i| {
                        sum_by(8, |j| centered[i][j] * centered[1][j]) < 0.9 * size[1] * size[i]
                    }) {
                        continue;
                    }
                    let basis = dct_basis();
                    let change: [f32; 8] =
                        from_fn(|i| -2. * f32::from(amp) * step / 8f32.sqrt() * basis[8 * i + k]);
                    if [0, 2].iter().any(|&i| {
                        let diff = error(profiles[i], profiles[1]);
                        norm(&diff) - norm(&error(diff, change)) < 0.25 * norm(&change)
                    }) {
                        continue;
                    }
                    let (pool, coef, n) = self.local_options(g, raw);
                    tries += n;
                    if pool.len() < 2 {
                        continue;
                    }
                    let mut target = self.d.coef_block(g);
                    target[mode] *= -1.;
                    let Some(j) = unique_hit(&coef, &target) else {
                        continue;
                    };
                    let p = self.texture_pixels(g, &coef);
                    let i = j + 1;
                    let tv: Vec<_> = p.iter().map(block_variation).collect();
                    let act = activity(&p);
                    let (sides, _, joint) = self.local_costs(g, &p[1..]);
                    if close_competitor(&tv, i, tv[0] / 8., 20.)
                        || close_competitor(&act, i, 1., 0.5)
                        || second(&joint) - joint[i] < 1.
                        || (2 * axis..2 * axis + 2).any(|s| sides[i][s] >= sides[0][s])
                        || self.texture_conflict(&p[i])
                    {
                        continue;
                    }
                    if let Some(c) = self.texture_cand(
                        g,
                        pool[j],
                        joint[0] - joint[i],
                        "restores the polarity of a repeated edge profile",
                    ) {
                        if winner.replace(c).is_some() {
                            return (None, tries);
                        }
                    }
                }
            }
        }
        (winner, tries)
    }

    pub(super) fn diagonal_edit(&self, grid: &Grid, raw: &[usize]) -> Choice {
        let q = &self.qt[0];
        if min(q) <= 0. {
            return (None, 0);
        }
        let a = dct_basis();
        let mut best = None;
        let mut tries = 0;
        for j in grid.inner() {
            let g = grid.ids[j];
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let p = &self.pix[g];
            let refp = grid.outer(self, j, 0);
            let err = residuals(&borders(p), &refp);
            let energy = err.map(|v| sum_by(8, |k| sq(v[k])));
            let flat: [bool; 4] = from_fn(|s| span(&refp[s]) < 1. && energy[s] > 225.);
            let clipped = outside8(p);
            if !clipped && !flat.contains(&true) && max(&energy) <= 3600. {
                continue;
            }
            let proj: Edges = err.map(|v| from_fn(|i| project(&v, i)));
            let strong: [bool; 4] = from_fn(|s| {
                energy[s] > 3600. && proj[s][1..].iter().any(|&v| sq(v) > 0.85 * energy[s])
            });
            if !clipped && !flat.contains(&true) && !strong.contains(&true) {
                continue;
            }
            let coef = quantize(p, q);
            for k in 9..64 {
                let (u, v) = (k / 8, k % 8);
                if v == 0 || coef[k].abs() < 2. {
                    continue;
                }
                let change = delta(coef[k]) * q[k];
                if change.abs() < 40. {
                    continue;
                }
                let projected = [proj[0][v], proj[1][v], proj[2][u], proj[3][u]];
                let shift = [a[u], a[56 + u], a[v], a[56 + v]].map(|s| change * s);
                let ratio: [f32; 4] = from_fn(|s| (projected[s] + shift[s]).abs() / shift[s].abs());
                let count = ratio.iter().filter(|&&v| v < 1. / 3.).count();
                let aligned: [bool; 4] = from_fn(|s| ratio[s] < 1. / 3. && flat[s]);
                let n = aligned.iter().filter(|&&v| v).count();
                let line = n > 0 && count + n >= 4;
                let tone = (0..4).any(|s| strong[s] && ratio[s] < 0.1);
                let four = clipped
                    && (0..4).all(|s| {
                        ratio[s] < 0.7 && projected[s].abs() - (projected[s] + shift[s]).abs() > 8.
                    });
                if !line && !tone && !four {
                    continue;
                }
                let offset = from_fn(|i| change * (a[i / 8 * 8 + u] * a[i % 8 * 8 + v]));
                let alt = from_fn(|i| p[i] + offset[i]);
                let near = grid.outer(self, j, 1);
                let delta = borders(&offset);
                let after: Edges = from_fn(|s| from_fn(|i| err[s][i] + delta[s][i]));
                let support: [f32; 4] = from_fn(|s| {
                    sum_by(8, |i| {
                        let scale = 2. + (refp[s][i] - near[s][i]).abs();
                        log1pf(err[s][i].abs() / scale) - log1pf(after[s][i].abs() / scale)
                    })
                });
                if sum32(&support) < 6.
                    || (support.iter().filter(|&&x| x > 0.).count() < 3 && min(&support) < -0.5)
                {
                    continue;
                }
                let act = activity(&[*p, alt]);
                let smoother = 8. * (act[0] - act[1]) > 4.;
                let relief = clip(p) - clip(&alt);
                if relief < 0. {
                    continue;
                }
                let line = line
                    && smoother
                    && (0..4)
                        .any(|s| aligned[s] && var(&after[s]).sqrt() < 0.6 * var(&err[s]).sqrt());
                let four =
                    four && smoother && relief > 3. && clip(&alt) == 0. && min(&support) > 0.;
                let tone = tone
                    && (0..4).any(|s| {
                        let deeper = |r: &[f32; 8]| {
                            norm(&from_fn::<_, 8, _>(|i| r[i] + refp[s][i] - near[s][i]))
                        };
                        norm(&err[s]) > 60.
                            && 3. * norm(&after[s]) < norm(&err[s])
                            && 3. * deeper(&after[s]) < deeper(&err[s])
                            && var(&refp[s]).sqrt() > 32.
                    });
                if !line && !tone && !four {
                    continue;
                }
                let (pool, choices, n) = self.local_options(g, raw);
                tries += n;
                if pool.len() < 2 {
                    continue;
                }
                let trial: Vec<_> = choices.iter().map(|c| idct_block(c, q)).collect();
                let mut hits = (0..trial.len())
                    .filter(|&i| (0..64).all(|k| (trial[i][k] - alt[k]).abs() < 0.001));
                let Some(i) = hits.next() else {
                    continue;
                };
                if hits.next().is_some() {
                    continue;
                }
                let jumps: Vec<_> = trial.iter().map(|b| jump(b, &refp, &near, 2.)).collect();
                let acts = activity(&trial);
                let joint: Vec<_> = (0..trial.len())
                    .map(|k| jumps[k] + acts[k] + clip(&trial[k]))
                    .collect();
                if second(&jumps) - jumps[i] < 1.5
                    || second(&joint) - joint[i] < 2.
                    || self.texture_conflict(&trial[i])
                {
                    continue;
                }
                if let Some(c) = self.texture_cand(
                    g,
                    pool[i],
                    sum32(&support),
                    "predicted AC sign reversal across multiple boundaries",
                ) {
                    if best.replace(c).is_some() {
                        return (None, tries);
                    }
                }
            }
        }
        (best, tries)
    }
}
