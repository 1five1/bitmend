use super::*;

impl Repairer {
    pub(crate) fn chroma_tie(&self, best: &Cand) -> (Cand, i64) {
        let Some(color) = self.color_scan() else {
            return (best.clone(), 0);
        };
        let mut tries = 0;
        let pick = color.resolve_chroma_tie(best, &mut tries);
        (pick.unwrap_or_else(|| best.clone()), tries)
    }
}

impl ColorScan<'_> {
    fn resolve_chroma_tie(&self, best: &Cand, tries: &mut i64) -> Option<Cand> {
        let g = usize::try_from(best.g0?).ok()?;
        let (m, slot) = (g / self.ns, g % self.ns);
        let si = *self.geo().blk_comp.get(g)?;
        if best.shift != 0
            || !best.any_delta()
            || best.g_sync? != g as i64 + best.nrec() as i64
            || best.nrec() == 0
            || si == 0
            || slot + best.nrec() > self.ns
            || !sample_conflicts(&self.pix[g..g + 1], &self.qt[si])[0]
        {
            return None;
        }
        let mut choices = Vec::new();
        let raw = self.raw();
        for bit in self.d.blk_pos[g]..self.d.blk_pos[g + 1] {
            let c = self.eval_flip(
                self.d.start + raw[bit as usize / 8],
                (bit % 8) as u8,
                (m as i64, m as i64 + 1),
            );
            *tries += 1;
            if c.status == Status::Valid
                && c.shift == 0
                && c.g0 == best.g0
                && c.g_sync == best.g_sync
                && c.delta == best.delta
                && c.rec.rp == best.rec.rp
                && c.rec.rd == best.rec.rd
            {
                choices.push(c);
                if choices.len() > 64 {
                    return None;
                }
            }
        }
        if choices.len() < 2 {
            return None;
        }
        let prior = choices
            .iter()
            .position(|c| (c.rb, c.bit) == (best.rb, best.bit))?;
        let mut over = Vec::new();
        let mut native = Vec::new();
        let mut gradient = Vec::new();
        let mut centered = Vec::new();
        let mut frames = Vec::new();
        for c in &choices {
            let mut frame = self.frame(m).to_vec();
            frame[slot..slot + c.nrec()].copy_from_slice(&self.rec_pixels(c));
            let colors = sample_grid(&frame, self.h, self.v);
            let rgb = to_rgb(&colors);
            gradient.push(
                color_difference(&rgb, true, 1, false) + color_difference(&rgb, false, 1, false),
            );
            centered.push(colors.map(|b| center(&b)));
            over.push(self.over(&frame));
            native.push(self.native_over(&frame));
            frames.push(frame);
        }
        let i = argmin(&over);
        if i == prior
            || second(&over) - over[i] < 4.
            || second(&native) - native[i] < 4.
            || second(&gradient) - gradient[i] < 32.
        {
            return None;
        }
        for j in [0, 3 - si] {
            let mut residual = Vec::new();
            for p in &centered {
                let power = dot(&p[j], &p[j]);
                if power < 1. {
                    return None;
                }
                let scale = dot(&p[j], &p[si]) / power;
                residual.push(sum_by(64, |k| (p[si][k] - p[j][k] * scale).powi(2)).sqrt());
            }
            if residual[i] > norm(&centered[i][si]) / 3.
                || second(&residual) < 1.1 * residual[i] + 1.
            {
                return None;
            }
        }
        if sample_conflicts(&[frames[i][slot]], &self.qt[si])[0] || self.conflict(&frames[i]) {
            return None;
        }
        let win = self.make_window(
            None,
            m.saturating_sub(2) as i64,
            (m + 3).min(self.d.n) as i64,
        );
        let score = self.score(&mut choices[i], &win, false);
        let before = self.score(&mut choices[prior], &win, false);
        if before >= 0. || score > 0.95 * before {
            return None;
        }
        let mut winner = choices.swap_remove(i);
        winner.why = "matching predictors and both other channels select the chroma code".into();
        Some(winner)
    }
}

impl ColorScan<'_> {
    pub(super) fn chroma_sign(&self) -> Edit {
        if self.qt[1..].iter().flatten().any(|&q| q <= 0.) {
            return (None, 0);
        }
        let mut winner = None;
        let (mut tries, mut suspects) = (0, 0);
        let counts = self.counts();
        let offset = self.ns - 2;
        let q = &self.qt;
        for m in 0..self.d.n {
            let start = m * self.ns + offset;
            if counts[start].min(counts[start + 1]) < 4 {
                continue;
            }
            let c = [fdct(&self.pix[start]), fdct(&self.pix[start + 1])];
            let quant: [Block; 2] = from_fn(|j| {
                from_fn(|k| {
                    if k == 0 {
                        0.
                    } else {
                        (c[j][k] / q[j + 1][k]).round_ties_even()
                    }
                })
            });
            let common = |k: usize| quant[0][k] != 0. && quant[1][k] != 0.;
            let positive = |k: usize| quant[0][k] * quant[1][k] > 0.;
            let total = (1..64).filter(|&k| common(k)).count();
            if total < 4 {
                continue;
            }
            let same = (1..64).filter(|&k| positive(k)).count();
            if same != 1 && same != total - 1 {
                continue;
            }
            let Some(k) = (1..64).find(|&k| common(k) && positive(k) == (same == 1)) else {
                continue;
            };
            let luma = fdct(&sample_grid(self.frame(m), self.h, self.v)[0]);
            if luma[k].abs() <= 2. {
                continue;
            }
            for j in 0..2 {
                let old = quant[j][k] as i32;
                let unit = old.abs() == 1;
                let active: Vec<_> = (1..64)
                    .filter(|&a| {
                        a != k && common(a) && luma[a].abs() > 2. && quant[j][a].abs() >= 2.
                    })
                    .collect();
                if active.len() < 3 || (unit && (active.len() < 5 || total < 8)) {
                    continue;
                }
                let si = j + 1;
                let new = flip_sign(old) as f32;
                let change = new * q[si][k];
                let strength = sum_by(active.len(), |a| c[j][active[a]].powi(2)).sqrt();
                if strength < 20. {
                    continue;
                }
                if ![&c[1 - j], &luma].iter().all(|values| {
                    let slope = sum_by(active.len(), |a| values[active[a]] * c[j][active[a]])
                        / sum_by(active.len(), |a| values[active[a]].powi(2));
                    active.iter().all(|&a| values[a] * c[j][a] * slope > 0.)
                        && sum_by(active.len(), |a| {
                            (slope * values[active[a]] - c[j][active[a]]).powi(2)
                        })
                        .sqrt()
                            <= 0.3 * strength
                        && (values[k] * slope - change).abs()
                            <= (if unit { 0.6 } else { 0.5 }) * change.abs()
                }) {
                    continue;
                }

                suspects += 1;
                if suspects > 32 {
                    return (None, tries);
                }
                let g = start + j;
                if !interior(m, self.geo()) || g + 1 >= self.iv_end_block(g) {
                    continue;
                }
                let (pool, coefs) = self.options(g, &mut tries);
                if pool.len() < 2 {
                    continue;
                }
                let mut target = quant[j];
                target[0] = self.d.dc[g] as f32;
                target[k] = new;
                let Some(i) = unique_match(&coefs, &target) else {
                    continue;
                };
                let blocks = self.trials(g, &coefs);
                let (sides, _, _) = self.local_costs(g, &blocks[1..]);
                let gain = gains(&sides, i);
                let total: Vec<_> = sides.iter().map(|s| sum32(s)).collect();
                let margin = second(&total) - total[i];
                if unit {
                    if sum32(&gain) < 2. || margin < 1. || gain.iter().any(|&x| x < -2.) {
                        continue;
                    }
                    let tv: Vec<_> = blocks.iter().map(block_variation).collect();
                    if argmin(&activity(&blocks)) != i || argmin(&tv) != i {
                        continue;
                    }
                    let over = self.clip_costs(g, &blocks, false);
                    if over[0] - over[i] < 12. || argmin(&over) != i {
                        continue;
                    }
                } else {
                    if gain.iter().any(|&x| x <= 0.) || sum32(&gain) < 4. || margin < 0.5 {
                        continue;
                    }
                    let raw = self.jumps(g, &blocks);
                    if raw[0] - raw[i] < 48. || second(&raw) - raw[i] < 8. {
                        continue;
                    }
                }
                if self.impossible_color(g, &blocks[i]) {
                    continue;
                }
                if let Some(c) = self.eval_color(
                    g,
                    pool[i - 1],
                    sum32(&gain),
                    "both other components predict the same chroma sign",
                ) {
                    if winner.is_some() {
                        return (None, tries);
                    }
                    winner = Some(c);
                }
            }
        }
        (winner, tries)
    }

    pub(super) fn chroma_magnitude(&self, excess: &[f32]) -> Edit {
        if self.periodic() || self.qt.iter().flatten().any(|&q| q <= 0.) {
            return (None, 0);
        }
        let counts = self.counts();
        let ids: Vec<_> = (0..self.d.n)
            .filter(|&m| {
                let g = (m + 1) * self.ns - 2;
                excess[m] >= 16. && counts[g].min(counts[g + 1]) >= 8
            })
            .collect();
        if ids.len() > 4096 {
            return (None, 0);
        }
        let mut proposals = Vec::new();
        let mut shared_modes = 0;
        for m in ids {
            let coeff = sample_grid(self.frame(m), self.h, self.v).map(|b| {
                let mut c = fdct(&b);
                c[0] = 0.;
                c
            });
            let color: [Block; 2] =
                from_fn(|j| from_fn(|k| (coeff[j + 1][k] / self.qt[j + 1][k]).round_ties_even()));
            let shared: Vec<_> = (1..64)
                .filter(|&k| color[0][k] != 0. && color[1][k] != 0.)
                .collect();
            if shared.len() < 8 {
                continue;
            }
            let same = shared
                .iter()
                .filter(|&&k| color[0][k] * color[1][k] > 0.)
                .count();
            if same > 0 && same != shared.len() {
                continue;
            }
            for slot in 0..2 {
                let q = &self.qt[slot + 1];
                let target: [f64; 64] = from_fn(|k| color[slot][k] as f64 * q[k] as f64);
                'mode: for &k in &shared {
                    if color[slot][k].abs() < 4. {
                        continue;
                    }
                    shared_modes += 1;
                    if shared_modes > 4096 {
                        return (None, 0);
                    }
                    let new = flip_magnitude(color[slot][k] as i32);
                    let mut predictions = [[0f64; 64]; 2];
                    for (p, c) in predictions.iter_mut().zip([0, 2 - slot]) {
                        let other = &coeff[c];
                        let active = |j: usize| j != k && other[j].abs() >= 1. && target[j] != 0.;
                        if (1..64).filter(|&j| active(j)).count() < 7 {
                            continue 'mode;
                        }
                        let xy = sum_by(64, |j| {
                            if active(j) {
                                other[j] as f64 * target[j]
                            } else {
                                0.
                            }
                        });
                        let xx = sum_by(64, |j| if active(j) { other[j] * other[j] } else { 0. });
                        let slope = xy / (xx.max(1.) as f64);
                        *p = from_fn(|j| slope * other[j] as f64);
                        if (1..64).any(|j| active(j) && p[j] * target[j] <= 0.)
                            || (p[k] - new as f64 * q[k] as f64).abs() > q[k] as f64 / 2.
                        {
                            continue 'mode;
                        }
                        let residual = sum_by(64, |j| {
                            if active(j) {
                                (p[j] - target[j]).powi(2)
                            } else {
                                0.
                            }
                        });
                        let power = sum_by(64, |j| if active(j) { target[j].powi(2) } else { 0. });
                        if residual > 0.0625 * power {
                            continue 'mode;
                        }
                    }
                    proposals.push((m, slot, color[slot], k, new, predictions));
                    if proposals.len() > 32 {
                        return (None, 0);
                    }
                }
            }
        }

        let mut tries = 0;
        let mut winner = None;
        'proposal: for (m, slot, old, k, new, predictions) in proposals {
            let g = (m + 1) * self.ns - 2 + slot;
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coeff) = self.options(g, &mut tries);
            if pool.len() < 2 {
                continue;
            }
            let mut target = old;
            target[0] = self.d.dc[g] as f32;
            target[k] = new as f32;
            let Some(i) = unique_match(&coeff, &target) else {
                continue;
            };
            let q = &self.qt[slot + 1];
            for pred in predictions {
                for (raw, min_gain, min_margin) in [(false, 0.5, 0.1), (true, 2., 0.25)] {
                    let mut scores: Vec<_> = std::iter::once(&old)
                        .chain(&coeff)
                        .map(|b| {
                            sum_by(63, |a| {
                                let j = a + 1;
                                let size = q[j] as f64;
                                let delta = b[j] as f64 - pred[j] / size;
                                if raw {
                                    (delta * size).powi(2)
                                } else {
                                    delta.powi(2)
                                }
                            })
                            .sqrt()
                        })
                        .collect();
                    let gain = scores[0] - scores[i];
                    let score = scores[i];
                    let second = *scores.select_nth_unstable_by(1, f64::total_cmp).1;
                    if gain < min_gain || second - score < min_margin {
                        continue 'proposal;
                    }
                }
            }
            let blocks = self.trials(g, &coeff);
            let clip = self.clip_costs(g, &blocks, false);
            if clip[0] - clip[i] < 4.
                || second(&clip) - clip[i] < 0.5
                || self.impossible_color(g, &blocks[i])
            {
                continue;
            }
            if let Some(c) = self.eval_color(
                g,
                pool[i - 1],
                clip[0] - clip[i],
                "luma and chroma predict the same color amplitude correction",
            ) {
                if winner.is_some() {
                    return (None, tries);
                }
                winner = Some(c);
            }
        }
        (winner, tries)
    }

    pub(super) fn chroma_run(&self) -> Edit {
        let geo = self.geo();
        let w = geo.mcux;
        let counts = self.counts();
        let mut winner = None;
        let mut tries = 0;
        let corr = |a: &Block, b: &Block| dot(a, b) / (norm(a) * norm(b)).max(1.);
        for m in 0..self.d.n {
            let start = 3 * m + 1;
            if counts[start].min(counts[start + 1]) < 8 || !interior(m, geo) {
                continue;
            }
            let ac = [center(&self.pix[start]), center(&self.pix[start + 1])];
            if corr(&ac[0], &ac[1]).abs() >= 0.25 {
                continue;
            }
            for plane in 0..2 {
                let g = start + plane;
                if block_variation(&self.pix[g]) <= 11. * norm(&ac[plane])
                    || g + 1 >= self.iv_end_block(g)
                {
                    continue;
                }
                let (y, x) = (m / w, m % w);
                let mut strong = Vec::new();
                for yy in y.saturating_sub(3)..geo.mcuy.min(y + 4) {
                    for xx in x.saturating_sub(3)..w.min(x + 4) {
                        let j = yy * w + xx;
                        if j == m {
                            continue;
                        }
                        let c = corr(&center(&self.pix[3 * j + 1]), &center(&self.pix[3 * j + 2]));
                        if c.abs() > 0.8 {
                            strong.push(c)
                        }
                    }
                }
                let polarity = sum32(&strong);
                if polarity == 0. {
                    continue;
                }
                let polarity = polarity.signum();
                let positive = strong.iter().filter(|&&v| v * polarity > 0.).count();
                if positive < 8 || 4 * (strong.len() - positive) > strong.len() {
                    continue;
                }
                let (pool, coeff) = self.options(g, &mut tries);
                if pool.len() < 2 {
                    continue;
                }
                if tries > 16384 {
                    return (None, tries);
                }
                let blocks = self.trials(g, &coeff);
                let correlation: Vec<_> = blocks
                    .iter()
                    .map(|b| polarity * corr(&center(b), &ac[1 - plane]))
                    .collect();
                let i = argmax32(&correlation);
                if i == 0
                    || correlation[i] < 0.65
                    || correlation[i] - second_largest32(&correlation) < 0.15
                {
                    continue;
                }
                let tv: Vec<_> = blocks.iter().map(block_variation).collect();
                if tv[0] - tv[i] < 96. || second(&tv) - tv[i] < 16. {
                    continue;
                }
                let original = self.d.coef_block(g);
                let other = self.d.coef_block(start + 1 - plane);
                let mut prev = 0;
                let mut shared = 0;
                if (1..64).any(|k| {
                    let a = original[k] * other[k] * polarity;
                    let b = coeff[i - 1][k] * other[k] * polarity;
                    prev += usize::from(a != 0.);
                    shared += usize::from(b != 0.);
                    a < 0. || b < 0.
                }) || prev < 4
                    || shared < prev + 4
                {
                    continue;
                }
                let (_, seam, _) = self.local_costs(g, &blocks[1..]);
                if seam[0] - seam[i] < 1. || self.impossible_color(g, &blocks[i]) {
                    continue;
                }
                if let Some(c) = self.eval_color(
                    g,
                    pool[i - 1],
                    tv[0] - tv[i],
                    "restores the shared chroma spectrum of a colored edge",
                ) {
                    if winner.is_some() {
                        return (None, tries);
                    }
                    winner = Some(c);
                }
            }
        }
        (winner, tries)
    }
}
