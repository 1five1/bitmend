use super::*;

fn side_gains(sides: &[[f32; 4]]) -> Vec<[f32; 4]> {
    sides[1..]
        .iter()
        .map(|e| from_fn(|k| sides[0][k] - e[k]))
        .collect()
}

impl Repairer {
    pub(crate) fn spectral_edit(&self, extra_ids: &[usize], strength: &[f32]) -> Choice {
        let grid = Grid::luma(self);
        if grid.w.min(grid.h) < 3 {
            return (None, 0);
        }
        let raw = self.raw_index();
        let mut tv = Vec::with_capacity(grid.ids.len());
        let mut clipping = Vec::with_capacity(grid.ids.len());
        let mut energy = Vec::with_capacity(grid.ids.len());
        let mut rough = Vec::with_capacity(grid.ids.len());
        for &g in &grid.ids {
            let p = &self.pix[g];
            let variation = block_variation(p);
            let dc = self.d.dc[g] as f64 * f64::from(self.qdc[0]);
            let ac = (f64::from(sum_by(64, |k| sq(p[k]))) - 64. * dc * dc)
                .max(0.)
                .sqrt();
            tv.push(variation);
            clipping.push(clip(p));
            energy.push(ac as f32);
            rough.push(f64::from(variation) / (ac + 50.));
        }
        let shortlist: BTreeSet<usize> = shortlist(&tv, 12)
            .into_iter()
            .chain(shortlist(&rough, 12))
            .map(|j| grid.ids[j])
            .chain(extra_ids.iter().copied())
            .collect();
        let mut tries = 0;
        let mut best = None;
        let mut strongest = 0.0;
        for g in shortlist {
            let j = grid.index(self, g);
            if !grid.inside(j) || tv[j] < 900. || g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, &raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let p = self.texture_pixels(g, &coef);
            let gain: Vec<_> = p[1..].iter().map(|b| tv[j] - block_variation(b)).collect();
            let i = argmax32(&gain);
            if gain[i] < 900. || gain[i] - second_largest32(&gain) < 150. {
                continue;
            }
            let act = activity(&p);
            let change: Vec<_> = act[1..].iter().map(|a| (act[0] - a) * 8.).collect();
            let lead = change[i] - second_largest32(&change);
            if change[i] < f32::max(strongest, 30.)
                || argmax32(&change) != i
                || lead < 8.
                || self.texture_conflict(&p[i + 1])
            {
                continue;
            }
            let (sides, seam, _) = self.local_costs(g, &p[1..]);
            let edge: [f32; 4] = from_fn(|s| sides[0][s] - sides[i + 1][s]);
            if sum32(&edge) < 0.5
                || min(&edge) < -3.
                || edge.iter().filter(|&&e| e > 0.).count() < 2
            {
                continue;
            }
            if change[i] < 60. || lead < 10. {
                let spill: Vec<_> = p.iter().map(clip).collect();
                if spill[0] - spill[i + 1] < 16. && !(change[i] >= 60. && min(&edge) > 0.) {
                    continue;
                }
                let joint: Vec<_> = (0..pool.len())
                    .map(|k| {
                        sum32(&sides[0]) - seam[k + 1] + change[k] / 8. + spill[0] - spill[k + 1]
                    })
                    .collect();
                if argmax32(&joint) != i
                    || joint[i] < 10.
                    || joint[i] - second_largest32(&joint) < 3.
                {
                    continue;
                }
            }
            if crate::jpeg::grain::disputed(self, g, &coef, i) {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i],
                change[i],
                "anomalous AC variation across an isolated block",
            ) {
                best = Some(c);
                strongest = change[i];
            }
        }
        if best.is_some() {
            return (best, tries);
        }
        let peaks: Vec<_> = grid
            .inner()
            .enumerate()
            .filter(|(_, j)| grid.neighbors(*j).into_iter().all(|k| rough[*j] > rough[k]))
            .collect();
        let priority: Vec<_> = peaks
            .iter()
            .map(|&(i, j)| rough[j] * f64::from(strength[i] + clipping[j] * 0.5))
            .collect();
        let suspects: Vec<_> = super::shortlist(&priority, 128)
            .into_iter()
            .map(|i| grid.ids[peaks[i].1])
            .collect();
        macro_rules! attempt {
            ($method:expr) => {{
                let (candidate, n) = $method;
                tries += n;
                if candidate.is_some() {
                    return (candidate, tries);
                }
            }};
        }
        attempt!(self.consensus_edit(&suspects, &raw));
        attempt!(self.axis_sign_edit(&grid, &raw));
        attempt!(self.profile_sign_edit(&grid, &raw));
        attempt!(self.diagonal_edit(&grid, &raw));
        attempt!(self.requantized_edit(&grid, &raw));
        attempt!(self.stroke_edit(&grid, &raw));
        attempt!(self.corner_edit(&grid, &raw, &clipping));
        attempt!(self.flat_corner_edit(&grid, &raw));
        attempt!(self.corner_projection(&grid, &raw));
        attempt!(self.corner_mark(&grid, &raw));
        attempt!(self.bridge_profile(&grid, &raw));
        if min(&self.qt[0]) > 0. {
            attempt!(self.slope_edit(&grid, &raw, &tv, &energy));
        }
        attempt!(self.one_sided_corner(&grid, &raw));
        (None, tries)
    }

    fn consensus_edit(&self, suspects: &[usize], raw: &[usize]) -> Choice {
        let mut tries = 0;
        let mut best: Option<Cand> = None;
        for &g in suspects {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let p = self.texture_pixels(g, &coef);
            let old = block_variation(&p[0]);
            let gain: Vec<_> = p[1..].iter().map(|b| old - block_variation(b)).collect();
            if max(&gain) < 450. {
                continue;
            }
            let act = activity(&p);
            let change: Vec<_> = act[1..].iter().map(|a| (act[0] - a) * 8.).collect();
            if max(&change) < 30. {
                continue;
            }
            let (sides, _, _) = self.local_costs(g, &p[1..]);
            let edges = side_gains(&sides);
            let seam: Vec<_> = edges.iter().map(|r| sum32(r)).collect();
            let texture: Vec<_> = (0..pool.len()).map(|k| seam[k] + change[k] / 8.).collect();
            let i = argmax32(&texture);
            if gain[i] < 450.0f32.max(0.9 * max(&gain))
                || change[i] < 30.0f32.max(0.9 * max(&change))
                || seam[i] < 0.5
                || min(&edges[i]) < -3.
            {
                continue;
            }
            let spill = clip(&p[0]);
            let relief: Vec<_> = p[1..].iter().map(|b| spill - clip(b)).collect();
            let joint: Vec<_> = (0..pool.len()).map(|k| texture[k] + relief[k]).collect();
            if argmax32(&joint) != i
                || joint[i] < 12.
                || joint[i] - second_largest32(&joint) < 2.
                || self.texture_conflict(&p[0])
                || self.texture_conflict(&p[i + 1])
            {
                continue;
            }
            if relief[i] < 20.
                && (seam[i] < 6.
                    || seam[i] - second_largest32(&seam) < 4.
                    || gain[i] - second_largest32(&gain) < 150.
                    || change[i] - second_largest32(&change) < 10.)
            {
                continue;
            }
            if best.as_ref().is_none_or(|w| joint[i] as f64 > -w.sc()) {
                if let Some(c) = self.texture_cand(
                    g,
                    pool[i],
                    joint[i],
                    "consistent AC improvement with and without clipping cost",
                ) {
                    best = Some(c);
                }
            }
        }
        (best, tries)
    }

    pub(super) fn slope_edit(
        &self,
        grid: &Grid,
        raw: &[usize],
        tv: &[f32],
        energy: &[f32],
    ) -> Choice {
        let floor = self.noise_base(0);
        if 3 * grid.ids.iter().filter(|&&g| outside8(&self.pix[g])).count() > 2 * grid.ids.len() {
            return (None, 0);
        }
        let count = grid.ids.len() as f64;
        let mean = sum_by(grid.ids.len(), |j| self.d.dc[grid.ids[j]] as f64) / count;
        let sd = (sum_by(grid.ids.len(), |j| {
            (self.d.dc[grid.ids[j]] as f64 - mean).powi(2)
        }) / count)
            .sqrt();
        if sd * f64::from(self.qdc[0]) < 4. {
            return (None, 0);
        }
        let mut ranks: [Vec<f32>; 5] = from_fn(|_| Vec::new());
        let inner: Vec<_> = grid.inner().collect();
        let high: Vec<_> = (0..64).filter(|k| k / 8 + k % 8 >= 6).collect();
        let low: Vec<_> = (1..64).filter(|k| k / 8 + k % 8 < 6).collect();
        let active = grid
            .ids
            .chunks(2048)
            .flat_map(|ids| activity(&ids.iter().map(|&g| self.pix[g]).collect::<Vec<_>>()))
            .collect::<Vec<_>>();
        for &j in &inner {
            let g = grid.ids[j];
            let p = &self.pix[g];
            let around = sum32(&grid.neighbors(j).map(|k| tv[k])) / 4.;
            let scale = energy[j] + 12. * floor;
            let coeff = fdct(p).map(f32::abs);
            let large = sum_by(high.len(), |k| coeff[high[k]]);
            let small = sum_by(low.len(), |k| coeff[low[k]]);
            let peak = (0..64)
                .filter(|k| k / 8 + k % 8 >= 5)
                .map(|k| coeff[k])
                .fold(0., f32::max);
            let refp = grid.outer(self, j, 0);
            let near = grid.outer(self, j, 1);
            let far = grid.outer(self, j, 2);
            let gap = bend(p, &refp);
            let fifth = fifth(p, &refp, &near, &far);
            let noise = (sum_by(32, |i| sq(refp[i / 8][i % 8] - near[i / 8][i % 8])) / 32.).sqrt();
            let high = fifth.map(|row| sum_by(8, |k| project(&row, k).abs()));
            for (v, row) in [
                active[j] / (around + 200.),
                peak / scale,
                large / (small + 12. * floor),
                sum_by(32, |i| gap[i / 8][i % 8].abs()) / scale,
                min(&high) / (energy[j] / 8. + noise + 4.),
            ]
            .into_iter()
            .zip(&mut ranks)
            {
                row.push(v);
            }
        }
        let mut chosen = vec![(false, false); inner.len()];
        for (row, k) in ranks.iter().zip([160, 64, 192, 24]) {
            for i in shortlist(row, k) {
                chosen[i].0 = true;
            }
        }
        for i in shortlist(&ranks[4], 64) {
            chosen[i].1 = true;
        }
        let mut tries = 0;
        let mut best = None;
        let mut signed = Vec::new();
        for (j, (original, sign)) in inner.into_iter().zip(chosen) {
            if !original && !sign {
                continue;
            }
            let g = grid.ids[j];
            if !(3..=32).contains(&self.texture_ac(g).len()) || g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coef, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let p = self.texture_pixels(g, &coef);
            let (sides, _, _) = self.local_costs(g, &p[1..]);
            let sides = side_gains(&sides);
            let seam: Vec<_> = sides.iter().map(|row| sum32(row)).collect();
            if max(&seam) < 3. {
                continue;
            }
            let refp = grid.outer(self, j, 0);
            let near = grid.outer(self, j, 1);
            let outer = residuals(&refp, &near);
            let bend: Vec<_> = p.iter().map(|b| bend(b, &refp)).collect();
            let slope: Vec<Edges> = p
                .iter()
                .zip(&bend)
                .map(|(b, e)| {
                    let borders = borders(b);
                    from_fn(|s| from_fn(|k| e[s][k] + borders[s][k] - refp[s][k] - outer[s][k]))
                })
                .collect();
            let old = quantize(&p[0], &self.qt[0]);
            if sign && max(&seam) >= 6. {
                let far = grid.outer(self, j, 2);
                let high: Vec<_> = p.iter().map(|b| fifth(b, &refp, &near, &far)).collect();
                let k = argmin(&high.iter().map(abs_sum).collect::<Vec<_>>());
                if k > 0
                    && seam[k - 1] >= 6.
                    && derivative_fit(&slope, k)
                    && derivative_fit(&high, k)
                    && group_count(&old, &coef[k - 1]) == 1
                    && [1, 8].iter().any(|&i| old[i] * coef[k - 1][i] < -1.)
                    && min(&sides[k - 1]) > 0.
                    && !outside8(&p[0])
                    && !outside8(&p[k])
                {
                    if let Some(c) = self.texture_cand(
                        g,
                        pool[k - 1],
                        seam[k - 1],
                        "restores boundary derivatives after an AC sign reversal",
                    ) {
                        signed.push(c);
                    }
                }
            }
            if !original {
                continue;
            }
            let vote = |rows: &[Edges], cosine: bool| -> Vec<f32> {
                let scale = outer.map(|row| {
                    from_fn::<_, 8, _>(|k| {
                        floor + if cosine { project(&row, k) } else { row[k] }.abs()
                    })
                });
                let cost = |e: &Edges| {
                    sum_by(32, |j| {
                        let (s, k) = (j / 8, j % 8);
                        let residual = if cosine { project(&e[s], k) } else { e[s][k] };
                        log1pf(residual.abs() / scale[s][k])
                    })
                };
                let old = cost(&rows[0]);
                rows[1..].iter().map(|r| old - cost(r)).collect()
            };
            let votes = [
                seam,
                vote(&bend, false),
                vote(&slope, false),
                vote(&bend, true),
                vote(&slope, true),
            ];
            let i = argmax32(&votes[1]);
            let seam = &votes[0];
            if seam[i] < 3.
                || votes[1..].iter().any(|v| v[i] < 6.)
                || sides[i].iter().filter(|&&x| x > 0.).count() < 2
            {
                continue;
            }
            let lead: [f32; 5] =
                from_fn(|v| votes[v][i] - max(&votes[v][..i]).max(max(&votes[v][i + 1..])));
            if min(&lead) < -1. || sum32(&lead) < 2. {
                continue;
            }
            let act = activity(&p);
            let spill = clip(&p[0]);
            let relief = spill - clip(&p[i + 1]);
            let change = act[0] - act[i + 1];
            if change * 8. < 6. || relief < -1. || (min(&sides[i]) < -1.5 && relief < 8.) {
                continue;
            }
            let joint: Vec<_> = (0..pool.len())
                .map(|k| seam[k] + (act[0] - act[k + 1]) + (spill - clip(&p[k + 1])))
                .collect();
            if (seam[i] < 6. || change < 2. || tv[j] - block_variation(&p[i + 1]) < 150.)
                && joint[i] - second_largest32(&joint) < 6.
            {
                continue;
            }
            if group_count(&coef[i], &old) < 3
                || coef[i][1] != old[1]
                || coef[i][8] != old[8]
                || self.texture_conflict(&p[i + 1])
            {
                continue;
            }
            let total: Vec<f32> = (0..pool.len())
                .map(|k| votes.iter().map(|v| v[k]).sum())
                .collect();
            if (0..pool.len()).any(|k| {
                total[k] >= 0.8 * total[i]
                    && group_count(&coef[i], &coef[k]) > 2
                    && joint[k] > joint[i] - 2.
            }) {
                continue;
            }
            if let Some(c) = self.texture_cand(
                g,
                pool[i],
                total[i],
                "restores boundary slopes after an isolated AC slip",
            ) {
                if best.replace(c).is_some() {
                    return (None, tries);
                }
            }
        }
        if best.is_none() && signed.len() == 1 {
            best = signed.pop();
        }
        (best, tries)
    }
}

fn face(b: &Block, d: usize, s: usize, k: usize) -> f32 {
    b[match s {
        0 => 8 * d + k,
        1 => 56 - 8 * d + k,
        2 => 8 * k + d,
        _ => 8 * k + 7 - d,
    }]
}

fn bend(p: &Block, r: &Edges) -> Edges {
    from_fn(|s| from_fn(|k| 2. * face(p, 0, s, k) - face(p, 1, s, k) - r[s][k]))
}
fn fifth(p: &Block, r: &Edges, n: &Edges, far: &Edges) -> Edges {
    from_fn(|s| {
        from_fn(|k| {
            10. * (face(p, 0, s, k) - r[s][k]) - 5. * (face(p, 1, s, k) - n[s][k])
                + face(p, 2, s, k)
                - far[s][k]
        })
    })
}

fn abs_sum(edges: &Edges) -> f32 {
    sum_by(32, |j| edges[j / 8][j % 8].abs())
}

fn derivative_fit(rows: &[Edges], k: usize) -> bool {
    let side: Vec<_> = rows
        .iter()
        .map(|e| e.map(|r| sum_by(8, |i| sq(r[i]))))
        .collect();
    let power: Vec<_> = side.iter().map(|s| sum32(s)).collect();
    let absolute: Vec<_> = rows.iter().map(abs_sum).collect();
    1.5 * power[k] <= power[0]
        && (0..4).all(|j| side[k][j] < side[0][j])
        && k == argmin(&power)
        && k == argmin(&absolute)
        && second(&absolute) > 1.1 * absolute[k]
        && second(&power) > 1.2 * power[k]
}
