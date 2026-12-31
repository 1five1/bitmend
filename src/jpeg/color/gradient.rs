use super::super::local::Suspect;
use super::*;

impl Repairer {
    pub(crate) fn mixed_chroma(&self, suspects: &[Suspect], winner: Option<&Cand>) -> Edit {
        let geo = self.geo();
        if !self.d.valid || geo.ncomp != 3 || geo.hv[1..] != [(1, 1), (1, 1)] || self.periodic() {
            return (None, 0);
        }
        let peaks: Vec<_> = if let Some(c) = winner {
            let Some(g) = c.g0.and_then(|g| usize::try_from(g).ok()) else {
                return (None, 0);
            };
            if !c.why.is_empty() || g >= self.pix.len() || geo.blk_comp[g] == 0 {
                return (None, 0);
            }
            vec![g]
        } else {
            suspects
                .iter()
                .filter(|s| s.plane_rank == 0 && s.strength >= 24. && geo.blk_comp[s.g] != 0)
                .map(|s| s.g)
                .collect()
        };
        if peaks.is_empty() {
            return (None, 0);
        }
        let mut ms: Vec<_> = peaks.iter().map(|&g| g / self.ns).collect();
        ms.sort_unstable();
        ms.dedup();
        let raw = self.raw_index();
        let mut tries = 0;
        let mut best = None;
        for m in ms {
            let (lo, hi) = self.d.iv_mcus[self.d.interval_of_mcu(m as i64)];
            let first = (m + 1) * self.ns - 2;
            let m = m as i64;
            if m + 1 >= hi {
                continue;
            }
            let mut candidates = Vec::new();
            for pos in self.d.blk_pos[first]..self.d.blk_pos[first + 2] {
                let c = self.eval_flip(
                    self.d.start + raw[pos as usize / 8],
                    (pos % 8) as u8,
                    (m, m + 2),
                );
                tries += 1;
                if c.status != Status::Valid
                    || c.shift != 0
                    || c.delta.is_none()
                    || !(1..=3).contains(&c.nrec())
                    || c.g_sync != Some(c.g0() + c.nrec() as i64)
                {
                    continue;
                }
                let start = c.g0() as usize;
                let end = start + c.nrec();
                if end > self.pix.len() || !peaks.iter().any(|g| (start..end).contains(g)) {
                    continue;
                }
                if (start..end).any(|g| geo.blk_comp[start..g].contains(&geo.blk_comp[g])) {
                    continue;
                }
                let trial = self.rec_pixels(&c);
                let mut gain = 0f64;
                for (g, b) in (start..end).zip(&trial) {
                    let (_, _, cost) = self.local_costs(g, std::slice::from_ref(b));
                    gain += f64::from(cost[0] - cost[1]);
                }
                candidates.push((gain, c, trial));
            }
            if candidates.is_empty() {
                continue;
            }
            candidates.sort_by(|a, b| b.0.total_cmp(&a.0));
            if candidates.len() > 1 && candidates[0].0 - candidates[1].0 < 4. {
                continue;
            }
            let (gain, mut c, trial) = candidates.swap_remove(0);
            if !c.any_delta() || gain < 16. || self.shift_outside(&c) {
                continue;
            }
            let start = c.g0() as usize;
            let old = &self.pix[start..start + trial.len()];
            let variation = |p: &[Block]| sum_by(p.len(), |i| block_variation(&p[i]));
            if sum32(&activity(old)) - sum32(&activity(&trial)) < 2.
                || variation(old) - variation(&trial) < 64.
                || trial.iter().enumerate().any(|(j, b)| {
                    sample_conflicts(std::slice::from_ref(b), &self.qt[geo.blk_comp[start + j]])[0]
                })
                || !self.shared_tones(&c, hi as usize * self.ns)
            {
                continue;
            }
            let win = self.make_window(None, lo.max(m - 2), hi.min(m + 3));
            if self.score(&mut c, &win, false) > -100. {
                continue;
            }
            if best.is_some() {
                return (None, tries);
            }
            c.why = "chroma slip restores block edges and shared predictor levels".into();
            best = Some(c);
        }
        (best, tries)
    }

    pub(crate) fn gradient_sign(&self, strength: &[f32]) -> Edit {
        self.color_scan()
            .map_or((None, 0), |color| color.gradient_search(strength))
    }
}

struct Boundary {
    jump: f32,
    slope: f32,
    cost: [f32; 4],
    error: Edges,
}

fn resolved(k: usize, h: usize, v: usize) -> bool {
    (k % 8) * h < 8 && (k / 8) * v < 8
}

fn boundary(b: &Block, reference: &Edges, prev: &Edges, floor: f32) -> Boundary {
    let outer = borders(b);
    let mut jump = [0f32; 32];
    let mut error = [[0f32; 8]; 4];
    let mut terms = [[0f32; 8]; 4];
    for s in 0..4 {
        for i in 0..8 {
            let inward = b[match s {
                0 => 8 + i,
                1 => 48 + i,
                2 => i * 8 + 1,
                _ => i * 8 + 6,
            }];
            let d = outer[s][i] - reference[s][i];
            let prior = reference[s][i] - prev[s][i];
            jump[s * 8 + i] = d.abs();
            error[s][i] = (d + 0.5 * ((outer[s][i] - inward) - prior)).abs();
            terms[s][i] = log1pf(d.abs() / (floor + prior.abs()));
        }
    }
    Boundary {
        jump: sum32(&jump),
        slope: sum_by(32, |k| error[k / 8][k % 8]),
        cost: terms.map(|s| sum32(&s)),
        error,
    }
}

impl ColorScan<'_> {
    fn gradients_supported(&self, g: usize, grid: &[usize]) -> bool {
        let geo = self.geo();
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let mut context = Vec::new();
        for r in y.saturating_sub(2)..(y + 3).min(geo.y / 8) {
            for c in x.saturating_sub(2)..(x + 3).min(geo.x / 8) {
                let j = grid[r * geo.bw[0] + c];
                if j != g {
                    context.push(&self.pix[j]);
                }
            }
        }
        if context.is_empty() {
            return false;
        }
        let pixels = context.len() * 64;
        let mean = sum_by(pixels, |i| context[i / 64][i % 64]) / pixels as f32;
        let baseline = sum_by(pixels, |i| (context[i / 64][i % 64] - mean).powi(2)) / pixels as f32;
        [true, false].iter().any(|&vertical| {
            let n = context.len() * 56;
            sum_by(n, |p| {
                let (i, stride) = diff_index(p % 56, vertical, 1);
                directional(context[p / 56], i, stride, 1).powi(2)
            }) / (n as f32)
                < baseline
        })
    }

    fn gradient_search(&self, strength: &[f32]) -> Edit {
        let geo = self.geo();
        if geo.bw[0].min(geo.bh[0]) < 3 || strength.len() != (geo.bw[0] - 2) * (geo.bh[0] - 2) {
            return (None, 0);
        }
        let mut ids: Vec<_> = (0..strength.len())
            .filter(|&i| strength[i] >= 16.)
            .collect();
        if ids.is_empty() {
            return (None, 0);
        }
        largest(&mut ids, |i| strength[i], 1024);
        let (w, _, grid) = self.comp_grid(0);
        let mut suspects = Vec::new();
        let noise = self.noise_base(0);
        for i in ids {
            let g = grid[(1 + i / (w - 2)) * w + i % (w - 2) + 1];
            if (geo.blk_bx[g] + 1) * 8 + 1 >= geo.x || (geo.blk_by[g] + 1) * 8 + 1 >= geo.y {
                continue;
            }
            let lo = self.d.ac.partition_point(|&a| (a >> 17) < g as i64);
            let old = &self.pix[g];
            let tv = block_variation(old);
            for &a in &self.d.ac[lo..] {
                if (a >> 17) as usize != g {
                    break;
                }
                let k = ZIGZAG[(a as usize >> 11) & 63];
                let val = (a & 2047) as i32 - 1024;
                if val == 0 {
                    continue;
                }
                let target = flip_sign(val);
                let shift = (target - val) as f32 * self.qt[0][k];
                if shift.abs() < 32. {
                    continue;
                }
                let trial = super::palette::shifted(old, k, shift);
                if tv - block_variation(&trial) < 64. {
                    continue;
                }
                let act = activity(&[*old, trial]);
                if act[0] - act[1] < 1. {
                    continue;
                }
                let (reference, prev) = self.neighbors(g);
                let before = boundary(old, &reference, &prev, noise);
                let after = boundary(&trial, &reference, &prev, noise);
                let gain = gains(&[before.cost, after.cost], 1);
                if before.jump - after.jump < 32.
                    || before.slope - after.slope < 32.
                    || sum32(&gain) < 2.
                    || gain.iter().any(|&z| z < -1.)
                    || gain.iter().filter(|&&z| z > 0.).count() < 3
                {
                    continue;
                }
                suspects.push((g, k, target as f32, reference, prev));
                if suspects.len() > 64 {
                    return (None, 0);
                }
            }
        }
        let mut tries = 0;
        let mut best = None;
        for (g, k, target, reference, prev) in suspects {
            if g + 1 >= self.iv_end_block(g) || self.profile_recurs(g) {
                continue;
            }
            if !resolved(k, self.h, self.v) && !self.impossible_blocks(&[g], &self.pix[g..=g]) {
                continue;
            }
            let (pool, coeff) = self.options(g, &mut tries);
            if pool.len() < 2 {
                continue;
            }
            let blocks = self.trials(g, &coeff);
            let tv: Vec<_> = blocks.iter().map(block_variation).collect();
            let i = argmin(&tv);
            if i == 0 || second(&tv) - tv[i] < 8. || coeff[i - 1][k] != target {
                continue;
            }
            let old = self.d.coef_block(g);
            if changed_mode(&old, &coeff[i - 1]) != Some(k) {
                continue;
            }
            let bounds: Vec<_> = blocks
                .iter()
                .map(|b| boundary(b, &reference, &prev, noise))
                .collect();
            let act = activity(&blocks);
            let joint: Vec<_> = bounds
                .iter()
                .zip(&act)
                .map(|(b, &a)| sum32(&b.cost) + a)
                .collect();
            let jump: Vec<_> = bounds.iter().map(|b| b.jump).collect();
            let slope: Vec<_> = bounds.iter().map(|b| b.slope).collect();
            let margin = |cost: &[f32]| second(cost) - cost[i];
            if margin(&act) < 0.25
                || margin(&joint) < 1.
                || margin(&jump) < 4.
                || margin(&slope) < 4.
            {
                continue;
            }
            if !(0..4).all(|s| (0..8).any(|j| bounds[i].error[s][j] < bounds[0].error[s][j])) {
                continue;
            }

            let (m, slot) = (g / self.ns, g % self.ns);
            let pixels = self.frame(m);
            let tint = |c: usize| {
                from_fn(|p| {
                    let r = (slot / self.h * 8 + p / 8) / self.v;
                    let s = (slot % self.h * 8 + p % 8) / self.h;
                    pixels[self.ns - 2 + c][r * 8 + s]
                })
            };
            let color = to_rgb(&[[0.; 64], tint(0), tint(1)]);
            let rough = |order: usize| -> Vec<f32> {
                blocks
                    .iter()
                    .map(|b| {
                        let rgb = from_fn(|c| from_fn(|p| b[p] + color[c][p]));
                        color_difference(&rgb, true, order, true)
                            + color_difference(&rgb, false, order, true)
                    })
                    .collect()
            };
            if margin(&rough(1)) < 2. {
                continue;
            }
            let curvature = rough(2);
            if curvature[i] >= curvature[0]
                || (target.abs() >= old[k].abs() && margin(&curvature) < 2.)
            {
                continue;
            }
            let before = clip_norm(&blocks[0]);
            let after = clip_norm(&blocks[i]);
            let frame = self.trial(g, &blocks[i]);
            if (after > before && self.over(&frame) > self.over(pixels))
                || (before - after < 1. && !self.gradients_supported(g, &grid))
                || after > before + 1.
                || self.native_over(&frame) > self.native_over(pixels) + 2.
                || self.impossible_color(g, &blocks[i])
            {
                continue;
            }
            if let Some(c) = self.eval_color(
                g,
                pool[i - 1],
                joint[0] - joint[i],
                "boundary extrapolation and color gradients agree on a luma sign",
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
