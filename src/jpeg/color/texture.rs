use super::*;

impl ColorScan<'_> {
    fn dark_patch(&self, g: usize, clipped: &[bool]) -> bool {
        let geo = self.geo();
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let mut values = Vec::new();
        let mut total = 0;
        for r in y.saturating_sub(4)..(y + 5).min(geo.bh[0]) {
            for c in x.saturating_sub(4)..(x + 5).min(geo.bw[0]) {
                let j = (r / self.v * geo.mcux + c / self.h) * self.ns
                    + (r % self.v) * self.h
                    + c % self.h;
                total += 1;
                if clipped[j] {
                    values.push(self.d.dc[j] as f64);
                }
            }
        }
        if values.len() * 2 <= total {
            return false;
        }
        let mean = mean64(&values);
        sum_by(values.len(), |i| (values[i] - mean).powi(2)) < 4. * values.len() as f64
    }

    fn clipped_slip(
        &self,
        g: usize,
        pool: &[Flip],
        coeff: &[Block],
        blocks: &[Block],
        variation: &[f32],
    ) -> Option<Cand> {
        let act = activity(blocks);
        let i = argmin(&act);
        if variation[i] < 150.
            || act[i] + 1. > second(&act)
            || act[i] + 2. > activity(&self.pix[g..g + 1])[0]
            || outside8(&blocks[i])
        {
            return None;
        }
        let old = self.d.coef_block(g);
        if (0..64).filter(|&k| old[k] != coeff[i][k]).count() < 2 {
            return None;
        }
        let (edges, _, joint) = self.local_costs(g, blocks);
        let side = gains(&edges, i + 1);
        let gain = joint[0] - joint[i + 1];
        if side.iter().filter(|&&x| x > 0.).count() < 3
            || side.iter().any(|&x| x < -0.5)
            || sum32(&side) < 3.
            || gain < 6.
            || second(&joint) - joint[i + 1] < 0.5
        {
            return None;
        }
        let frame = self.trial(g, &blocks[i]);
        let before = self.native_over(self.frame(g / self.ns));
        let after = self.native_over(&frame);
        if before - after < 16. || 4. * after > before || self.conflict(&frame) {
            return None;
        }
        self.eval_color(
            g,
            pool[i],
            gain,
            "restores a clipped texture and its color limits",
        )
        .filter(|c| c.g0 == Some(g as i64))
    }

    pub(super) fn color_texture(&self, excess: &[f32]) -> Edit {
        if self.periodic() {
            return (None, 0);
        }
        let luma = self.ns - 2;
        let clipped: Vec<_> = self
            .pix
            .iter()
            .enumerate()
            .map(|(g, b)| g % self.ns < luma && outside8(b))
            .collect();
        if clipped.iter().filter(|&&b| b).count() * 3 > self.d.n * luma * 2 {
            return (None, 0);
        }
        let mut features = Vec::new();
        for (g, &outside) in clipped.iter().enumerate() {
            if !outside || !interior(g / self.ns, self.geo()) {
                continue;
            }
            let b = &self.pix[g];
            let clip = clip_norm(b);
            if clip < 5. {
                continue;
            }
            let power = norm(&center(b));
            let mixed = sum_by(49, |p| {
                let i = p + p / 7;
                ((b[i + 9] - b[i + 1]) - (b[i + 8] - b[i])).abs()
            });
            let act = activity(std::slice::from_ref(b))[0];
            features.push((
                g,
                clip,
                [
                    excess[g / self.ns],
                    act,
                    act / (power + 50.),
                    act * clip / (mixed + 50.),
                ],
            ));
        }
        let mut shortlisted = Vec::new();
        for axis in 0..4 {
            let mut ids: Vec<_> = (0..features.len()).collect();
            largest(
                &mut ids,
                |i| features[i].2[axis],
                if axis == 0 { 128 } else { 64 },
            );
            shortlisted.extend(ids);
        }
        shortlisted.sort_unstable();
        shortlisted.dedup();
        let mut best = None;
        let mut backup = Vec::new();
        let mut tries = 0;
        for j in shortlisted {
            let (g, clip, _) = features[j];
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coeff) = self.options(g, &mut tries);
            if pool.len() < 2 {
                continue;
            }
            let blocks: Vec<_> = coeff.iter().map(|c| idct_block(c, &self.qt[0])).collect();
            let old = block_variation(&self.pix[g]);
            let tv: Vec<_> = blocks.iter().map(|b| old - block_variation(b)).collect();
            if clip >= 24. {
                if let Some(c) = self.clipped_slip(g, &pool, &coeff, &blocks, &tv) {
                    if !self.dark_patch(g, &clipped) && !self.profile_recurs(g) {
                        backup.push(c)
                    }
                }
            }
            let i = argmax32(&tv);
            if tv[i] < 150. || tv[i] - second_largest32(&tv) < 10. {
                continue;
            }
            let original = activity(&self.pix[g..g + 1])[0];
            let act: Vec<_> = activity(&blocks)
                .iter()
                .map(|&z| (original - z) * 8.)
                .collect();
            if act[i] < 30. || act[i] - second_largest32(&act) < 3. {
                continue;
            }
            let (sides, _, joint) = self.local_costs(g, &blocks);
            let edges = gains(&sides, i + 1);
            let gain: Vec<_> = joint[1..].iter().map(|&z| joint[0] - z).collect();
            if sum32(&edges) < 1.
                || edges.iter().any(|&x| x < -1.)
                || edges.iter().filter(|&&x| x > 0.).count() < 3
                || gain[i] - second_largest32(&gain) < 0.5
                || self.dark_patch(g, &clipped)
            {
                continue;
            }
            let luma: Vec<_> = blocks.iter().map(|b| clip - clip_norm(b)).collect();
            let before = self.native_over(self.frame(g / self.ns));
            let color: Vec<_> = self
                .clip_costs(g, &blocks, true)
                .iter()
                .map(|&x| before - x)
                .collect();
            if luma[i] < 5.
                || color[i] < 3.
                || [&luma, &color].iter().any(|bonus| {
                    let v: Vec<_> = (0..gain.len()).map(|j| gain[j] + bonus[j]).collect();
                    v[i] - second_largest32(&v) < 2.
                })
                || self.impossible_color(g, &blocks[i])
            {
                continue;
            }
            if let Some(c) = self.eval_color(
                g,
                pool[i],
                gain[i] + luma[i].min(color[i]),
                "joint texture and color clipping improvement",
            ) {
                if best.is_some() {
                    return (None, tries);
                }
                best = Some(c);
            }
        }
        if best.is_none() && (1..=2).contains(&backup.len()) {
            backup.sort_by(|a, b| a.sc().total_cmp(&b.sc()));
            if backup.len() == 2 {
                let w = self.geo().mcux;
                let a = backup[0].g0() as usize / self.ns;
                let b = backup[1].g0() as usize / self.ns;
                if (a / w).abs_diff(b / w).max((a % w).abs_diff(b % w)) <= 1 {
                    return (None, tries);
                }
            }
            best = Some(backup.remove(0));
        }
        (best, tries)
    }

    pub(super) fn color_projection(&self, excess: &[f32]) -> Edit {
        if self.qt.iter().flatten().any(|&x| x <= 0.) || !excess.iter().any(|&x| x >= 10.) {
            return (None, 0);
        }
        let (mut xx, mut xy, mut yy) = (0f64, 0f64, 0f64);
        let mut ids = Vec::new();
        for m in 0..self.d.n {
            let x = self.d.dc[m * 3 + 1] as f64 * self.qdc[1] as f64;
            let y = self.d.dc[m * 3 + 2] as f64 * self.qdc[2] as f64;
            xx += x * x;
            xy += x * y;
            yy += y * y;
            if excess[m] >= 10. && x * x + y * y >= 1024. {
                ids.push(m)
            }
        }
        if xx + yy <= 0.
            || xx * yy - xy * xy > 0.09 * (xx + yy).powi(2)
            || ids.is_empty()
            || ids.len() > 128
        {
            return (None, 0);
        }
        let high: Vec<usize> = (0..64).filter(|&k| k % 8 + k / 8 >= 4).collect();
        let q = &self.qt;
        let mut tries = 0;
        let mut best = None;
        for m in ids {
            let g = 3 * m;
            let old: Channels = from_fn(|j| {
                let c = fdct(&self.pix[g + j]);
                from_fn(|k| (c[k] / q[j][k]).round_ties_even())
            });
            let original: Channels = from_fn(|j| from_fn(|k| old[j][k] * q[j][k]));
            let y = &original[0];
            let power = sum_by(high.len(), |i| y[high[i]].powi(2));
            let k = high[argmax32(&high.iter().map(|&i| y[i].abs()).collect::<Vec<_>>())];
            if y[k].abs() < 40.
                || original[1..].iter().any(|c| {
                    c[k] != 0.
                        || high.iter().filter(|&&k| c[k] != 0.).count() < 3
                        || sum_by(high.len(), |i| y[high[i]] * c[high[i]]).abs()
                            < 0.4 * power.sqrt() * sum_by(high.len(), |i| c[high[i]].powi(2)).sqrt()
                })
            {
                continue;
            }
            let mut groups = vec![old];
            let mut luma = Vec::new();
            for slot in 0..3 {
                if g + slot + 1 >= self.iv_end_block(g) {
                    continue;
                }
                let (pool, coeff) = self.options(g + slot, &mut tries);
                if slot == 0 {
                    luma = pool;
                }
                for b in coeff {
                    let mut v = old;
                    v[slot] = b;
                    groups.push(v);
                }
            }
            if luma.is_empty() {
                continue;
            }
            let mut raw = Vec::new();
            let mut adjusted = Vec::new();
            for trial in &groups {
                let scaled: Channels = from_fn(|j| from_fn(|k| trial[j][k] * q[j][k]));
                let p = sum_by(high.len(), |i| scaled[0][high[i]].powi(2)).max(1e-6);
                let slope: [f32; 2] = from_fn(|j| {
                    sum_by(high.len(), |i| scaled[0][high[i]] * scaled[j + 1][high[i]]) / p
                });
                let score = |adjust: bool| {
                    sum_by(high.len() * 2, |i| {
                        let (j, k) = (i / high.len(), high[i % high.len()]);
                        let residual = (scaled[j + 1][k] - slope[j] * scaled[0][k]).abs();
                        let slack = if adjust {
                            (q[j + 1][k] + slope[j].abs() * q[0][k]) * 0.5
                        } else {
                            0.
                        };
                        (residual - slack).max(0.).powi(2)
                    })
                    .sqrt()
                };
                raw.push(score(false));
                adjusted.push(score(true));
            }
            let i = argmin(&adjusted);
            if i == 0
                || i > luma.len()
                || [&raw, &adjusted]
                    .iter()
                    .any(|s| s[0] - s[i] < 2. || second(s) - s[i] < 1.)
            {
                continue;
            }
            if (0..64).filter(|&k| groups[i][0][k] != old[0][k]).count() < 2
                || (groups[i][0][k] * q[0][k]).abs() > y[k].abs() * 0.5
            {
                continue;
            }
            let repaired: Channels = from_fn(|j| idct_block(&groups[i][j], &q[j]));
            let over = self.over(&repaired);
            if over > excess[m] / 2.
                || excess[m] - over < 8.
                || sample_conflicts(&repaired[..1], &q[0])[0]
                || self.conflict(&repaired)
            {
                continue;
            }
            if let Some(c) = self.eval_color(
                g,
                luma[i - 1],
                adjusted[0] - adjusted[i],
                "restores shared luminance and chroma detail",
            ) {
                if best.is_some() {
                    return (None, tries);
                }
                best = Some(c);
            }
        }
        (best, tries)
    }

    pub(super) fn saturated_sign(&self) -> Edit {
        if self.periodic() {
            return (None, 0);
        }
        let (h, v, geo) = (self.h, self.v, self.geo());
        let mut suspects = Vec::new();
        for m in 0..self.d.n {
            let frame = self.frame(m);
            for slot in 0..h * v {
                let g = m * self.ns + slot;
                let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
                if x == 0 || y == 0 || (x + 1) * 8 + 1 >= geo.x || (y + 1) * 8 + 1 >= geo.y {
                    continue;
                }
                let chroma = |j: usize, i: usize| {
                    frame[h * v + j][((slot / h * 8 + i / 8) / v) * 8 + (slot % h * 8 + i % 8) / h]
                };
                let strong = (0..2).all(|j| {
                    let mut min = f32::INFINITY;
                    let mut max = f32::NEG_INFINITY;
                    for row in (0..8).step_by(v) {
                        for col in (0..8).step_by(h) {
                            let z = chroma(j, 8 * row + col);
                            min = min.min(z);
                            max = max.max(z);
                        }
                    }
                    max - min >= 96.
                });
                if !strong {
                    continue;
                }
                let shift = to_rgb(&[
                    [0.; 64],
                    from_fn(|i| chroma(0, i)),
                    from_fn(|i| chroma(1, i)),
                ]);
                if clipping(&frame[slot], &shift) >= 32. {
                    suspects.push((g, shift));
                    if suspects.len() > 192 {
                        return (None, 0);
                    }
                }
            }
        }
        let mut best = None;
        let mut tries = 0;
        for (g, shift) in suspects {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coeff) = self.options(g, &mut tries);
            if pool.len() < 2 {
                continue;
            }
            let blocks = self.trials(g, &coeff);
            let tv: Vec<_> = blocks.iter().map(block_variation).collect();
            let i = argmin(&tv);
            if i == 0 || tv[0] - tv[i] < 128. || second(&tv) - tv[i] < 32. {
                continue;
            }
            let old = self.d.coef_block(g);
            let Some(k) = changed_mode(&old, &coeff[i - 1]) else {
                continue;
            };
            let (a, b) = (k / 8, k % 8);
            if a == 0 || b == 0 || a.max(b) < 4 || old[k] != -coeff[i - 1][k] {
                continue;
            }
            let act = activity(&blocks);
            let (_, seam, joint) = self.local_costs(g, &blocks[1..]);
            if act[0] - act[i] < 1.5
                || second(&act) - act[i] < 1.
                || seam[i] >= seam[0]
                || second(&joint) - joint[i] < 1.
            {
                continue;
            }
            let over: Vec<_> = blocks.iter().map(|b| clipping(b, &shift)).collect();
            if over[0] - over[i] < 24. || over[i] - over[argmin(&over)] > 2. {
                continue;
            }
            if [1, 2].iter().any(|&order| {
                let costs: Vec<_> = blocks
                    .iter()
                    .map(|t| {
                        let rgb: Channels = from_fn(|c| from_fn(|k| t[k] + shift[c][k]));
                        color_difference(&rgb, a > b, order, true)
                    })
                    .collect();
                costs[0] - costs[i] < 4. || second(&costs) - costs[i] < 2.
            }) {
                continue;
            }
            let jumps = self.jumps(g, &blocks);
            if jumps[0] - jumps[i] < 16.
                || second(&jumps) - jumps[i] < 2.
                || self.impossible_color(g, &blocks[i])
            {
                continue;
            }
            if let Some(c) = self.eval_color(
                g,
                pool[i - 1],
                joint[0] - joint[i],
                "color clipping and directional curvature agree on a sign",
            ) {
                if best.is_some() {
                    return (None, tries);
                }
                best = Some(c);
            }
        }
        (best, tries)
    }
}

fn clipping(b: &Block, shift: &Channels) -> f32 {
    sum_by(192, |p| {
        let z = b[p % 64] + shift[p / 64][p % 64];
        (z - z.clamp(-128., 127.)).abs()
    })
}
