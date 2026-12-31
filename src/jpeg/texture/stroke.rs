use super::*;

fn shape(p: &Block) -> u64 {
    let threshold = (min(p) + max(p)) / 2.;
    p.iter().enumerate().fold(0, |word, (k, &v)| {
        word | ((v > threshold) as u64) << (k ^ 7)
    })
}

fn neighbor(grid: &Grid, r: &Repairer, g: usize, side: usize) -> Option<usize> {
    let j = grid.index(r, g);
    let i = match side {
        0 if j >= grid.w => j - grid.w,
        1 if j + grid.w < grid.ids.len() => j + grid.w,
        2 if j % grid.w > 0 => j - 1,
        3 if j % grid.w + 1 < grid.w => j + 1,
        _ => return None,
    };
    Some(grid.ids[i])
}

impl Repairer {
    fn binary_run(&self, grid: &Grid, g: usize, template: &Block) -> bool {
        if span(template) < 128. {
            return false;
        }
        for axis in [0, 1] {
            if profile_span(template, axis == 1) > 1e-4
                || profile_span(&self.pix[g], axis == 1) > 1e-4
            {
                continue;
            }
            let support = [2 * axis, 2 * axis + 1].into_iter().any(|side| {
                let mut pos = g;
                for _ in 0..4 {
                    let Some(next) = neighbor(grid, self, pos, side) else {
                        return false;
                    };
                    if self.pix[next] != *template {
                        return false;
                    }
                    pos = next;
                }
                true
            });
            if !support {
                continue;
            }
            let threshold = (min(template) + max(template)) / 2.;
            let levels = [false, true].map(|high| {
                mean32(
                    &template
                        .iter()
                        .copied()
                        .filter(|&v| (v > threshold) == high)
                        .collect::<Vec<_>>(),
                )
                .round_ties_even()
            });
            if levels[0] < -128. || levels[0] >= levels[1] || levels[1] > 127. {
                return false;
            }
            let ideal = template.map(|v| levels[usize::from(v > threshold)]);
            let [before, after] = [template, &self.pix[g]].map(|b| {
                let c = fdct(&from_fn(|k| b[k] - ideal[k]));
                (0..64)
                    .map(|k| c[k].abs() - self.qt[0][k] / 2.)
                    .fold(f32::NEG_INFINITY, f32::max)
            });
            if before <= 0.25 && after > 8. {
                return true;
            }
        }
        false
    }

    pub(super) fn stroke_edit(&self, grid: &Grid, raw: &[usize]) -> Choice {
        if grid.ids.len() < 65 {
            return (None, 0);
        }
        let mut groups: Vec<_> = grid
            .ids
            .iter()
            .copied()
            .filter(|&g| span(&self.pix[g]) >= 48.)
            .map(|g| (shape(&self.pix[g]), self.d.dc[g], g))
            .collect();
        groups.sort_by_key(|v| (v.0, v.1));
        let mut best = None;
        let mut tries = 0;
        let mut suspects = 0;
        for group in groups
            .chunk_by(|a, b| a.0 == b.0 && a.1 == b.1)
            .filter(|g| g.len() >= 65)
        {
            let template: Block = from_fn(|k| {
                let mut v: [f32; 5] = from_fn(|i| self.pix[group[i].2][k]);
                v.sort_by(f32::total_cmp);
                v[2]
            });
            let (same, other): (Vec<_>, Vec<_>) = group
                .iter()
                .map(|v| v.2)
                .partition(|&g| self.pix[g] == template);
            if !(1..=2).contains(&other.len()) {
                continue;
            }
            let ac = self.texture_ac(same[0]);
            if ac.len() < 4 {
                continue;
            }
            let bars = ac.len() < 8;
            let mut repairs = Vec::new();
            for g in other {
                let distance = sum_by(64, |k| sq(self.pix[g][k] - template[k])).sqrt();
                if bars {
                    if distance < 12. || !self.binary_run(grid, g, &template) {
                        continue;
                    }
                } else {
                    let sides: [Option<usize>; 4] = from_fn(|s| neighbor(grid, self, g, s));
                    if sides.iter().flatten().count() < 3 {
                        continue;
                    }
                    let support = same
                        .iter()
                        .filter(|&&peer| {
                            sides
                                .iter()
                                .enumerate()
                                .filter(|&(s, &pos)| {
                                    pos.is_some_and(|p| {
                                        neighbor(grid, self, peer, s)
                                            .is_some_and(|n| self.pix[n] == self.pix[p])
                                    })
                                })
                                .count()
                                >= 3
                        })
                        .take(32)
                        .count();
                    if support < 32 {
                        continue;
                    }
                }
                suspects += 1;
                if suspects > 8 {
                    return (None, tries);
                }
                let m = (g / self.ns) as i64;
                let d = &self.d;
                let iv = d.interval_of_mcu(m);
                let last = g + 1 == self.iv_end_block(g);
                let end = if last {
                    d.iv[iv].end_pos
                } else {
                    d.blk_pos[g + 1]
                };
                let mut found = None;
                for pos in d.blk_pos[g]..end {
                    let mut c = self.eval_flip(
                        d.start + raw[pos as usize / 8],
                        (pos % 8) as u8,
                        (m, m + 1),
                    );
                    tries += 1;
                    if c.status != Status::Valid
                        || c.g0 != Some(g as i64)
                        || c.shift != 0
                        || c.nrec() != 1
                        || c.rec.rd[0] != d.dc[g]
                        || c.any_delta()
                        || (c.g_sync != Some(g as i64 + 1) && !(last && c.g_sync.is_none()))
                    {
                        continue;
                    }
                    if !c
                        .rec
                        .ra
                        .iter()
                        .map(|v| v & 0x1ffff)
                        .eq(ac.iter().map(|v| v & 0x1ffff))
                    {
                        continue;
                    }
                    c.score = Some(-f64::from(distance));
                    c.why = "restores a repeated mark and its surrounding blocks".into();
                    if found.replace(c).is_some() {
                        return (None, tries);
                    }
                }
                repairs.extend(found);
            }
            if repairs.is_empty() || (!bars && repairs.iter().all(|c| c.sc() > -32.)) {
                continue;
            }
            if best.is_some() {
                return (None, tries);
            }
            best = repairs.into_iter().reduce(|a, b| {
                if if bars {
                    b.sc() < a.sc()
                } else {
                    b.sc() > a.sc()
                } {
                    b
                } else {
                    a
                }
            });
        }
        (best, tries)
    }

    pub(super) fn bridge_profile(&self, grid: &Grid, raw: &[usize]) -> Choice {
        let (w, h) = grid.unpadded(self);
        let mut best = None;
        let mut tries = 0;
        for tx in [false, true] {
            let (width, height) = if tx { (h, w) } else { (w, h) };
            for y in 1..height.saturating_sub(1) {
                for x in 1..width.saturating_sub(1) {
                    let [left, g, right] = [x - 1, x, x + 1]
                        .map(|i| grid.ids[if tx { i * grid.w + y } else { y * grid.w + i }]);
                    let a = line(&self.pix[left], tx, 7);
                    let b = line(&self.pix[right], tx, 0);
                    let [za, zb] = [a, b].map(|line| {
                        let avg = mean32(&line);
                        line.map(|v| v - avg)
                    });
                    let (na, nb) = (norm(&za), norm(&zb));
                    if na.min(nb) <= 24. || sum_by(8, |k| za[k] * zb[k]) <= 0.95 * na * nb {
                        continue;
                    }
                    if [(a, left, 6, 0), (b, right, 1, 7)].into_iter().any(
                        |(edge, adj, inner, col)| {
                            let diff = |i: usize, k| {
                                let l = line(&self.pix[i], tx, k);
                                sum_by(8, |t| sq(l[t] - edge[t])).sqrt()
                            };
                            diff(g, col) <= 2. * (diff(adj, inner) + 4.)
                        },
                    ) || g + 1 >= self.iv_end_block(g)
                    {
                        continue;
                    }
                    let error = |p: &Block| {
                        sum_by(64, |k| {
                            let alpha = (k % 8 + 1) as f64 / 9.;
                            let estimate =
                                f64::from(a[k / 8]) * (1. - alpha) + f64::from(b[k / 8]) * alpha;
                            (f64::from(p[if tx { k % 8 * 8 + k / 8 } else { k }]) - estimate)
                                .powi(2)
                        })
                        .sqrt()
                    };
                    let initial = error(&self.pix[g]);
                    if initial < 24. {
                        continue;
                    }
                    let (pool, coef, n) = self.local_options(g, raw);
                    tries += n;
                    if tries > 16384 {
                        return (None, tries);
                    }
                    if pool.len() < 2 {
                        continue;
                    }
                    let p = self.texture_pixels(g, &coef);
                    let (sides, _, joint) = self.local_costs(g, &p[1..]);
                    let seam: Vec<_> = sides.iter().map(|r| sum32(r)).collect();
                    let i = argmin(&seam);
                    let gain: [f32; 4] = from_fn(|k| sides[0][k] - sides[i][k]);
                    let axis = if tx { 0 } else { 2 };
                    if i == 0
                        || min(&gain) < -1.
                        || close_competitor(&seam, i, 8., 3.)
                        || second(&joint) - joint[i] < 5.
                        || min(&gain[axis..axis + 2]) < 3.
                    {
                        continue;
                    }
                    let bend = |p: &Block| {
                        sum_by(48, |k| {
                            let (start, s) = if tx {
                                (k / 6 + k % 6 * 8, 8)
                            } else {
                                (k / 6 * 8 + k % 6, 1)
                            };
                            ((p[start + 2 * s] - p[start + s]) - (p[start + s] - p[start])).abs()
                        })
                    };
                    let fit = error(&p[i]);
                    let slope = bend(&p[i]);
                    if fit > 0.5 * initial
                        || (1..p.len()).any(|j| {
                            i != j && (error(&p[j]) < 1.5 * fit || bend(&p[j]) < 1.25 * slope)
                        })
                        || self.texture_conflict(&p[i])
                    {
                        continue;
                    }
                    if let Some(c) = self.texture_cand(
                        g,
                        pool[i - 1],
                        joint[0] - joint[i],
                        "restores an edge profile between two matching neighbors",
                    ) {
                        if best.replace(c).is_some() {
                            return (None, tries);
                        }
                    }
                }
            }
        }
        (best, tries)
    }
}
