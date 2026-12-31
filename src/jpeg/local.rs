use super::repair::*;
use super::scan::*;
use crate::numpy::*;

pub(crate) use super::log::log1pf;

pub(crate) type Edges = [[f32; 8]; 4];

pub(crate) fn activity(blocks: &[Block]) -> Vec<f32> {
    activity_of(blocks.iter())
}

fn activity_of<'a>(blocks: impl Iterator<Item = &'a Block>) -> Vec<f32> {
    blocks
        .map(|b| {
            let a1: f32 = sum_by(56, |r| {
                let (y, x) = (r / 8, r % 8);
                log1pf((b[(y + 1) * 8 + x] - b[y * 8 + x]).abs() / 2.0)
            });
            let a2: f32 = sum_by(56, |r| {
                let (y, x) = (r / 7, r % 7);
                log1pf((b[y * 8 + x + 1] - b[y * 8 + x]).abs() / 2.0)
            });
            ((0.0f32 + a1) + a2) / 8.0
        })
        .collect()
}

fn log_err(b: &Edges, r: &Edges, noise: &Edges) -> [f32; 4] {
    std::array::from_fn(|s| sum_by(8, |i| log1pf((b[s][i] - r[s][i]).abs() / noise[s][i])))
}

fn sum4(v: &[f32; 4]) -> f32 {
    ((v[0] + v[1]) + v[2]) + v[3]
}

#[derive(Clone)]
pub(crate) struct Suspect {
    pub(crate) prominent: bool,
    pub(crate) strength: f64,
    pub(crate) g: usize,
    pub(crate) r: Edges,
    pub(crate) noise: Edges,
    pub(crate) err: [f32; 4],
    pub(crate) plane_rank: usize,
}

impl Repairer {
    pub(crate) fn local_costs(&self, g: usize, blocks: &[Block]) -> (Vec<[f32; 4]>, Vec<f32>, Vec<f32>) {
        let geo = self.geo();
        let si = geo.blk_comp[g];
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let (h, v) = geo.hv[si];
        let dx = self.ns - h + 1;
        let dy = geo.mcux * self.ns - (v - 1) * h;
        let present = [y > 0, y + 1 < geo.bh[si], x > 0, x + 1 < geo.bw[si]];
        let (r, prev) = self.neighbour_edges(
            if !present[0] {
                g
            } else {
                g - if y % v == 0 { dy } else { h }
            },
            if !present[1] {
                g
            } else {
                g + if y % v == v - 1 { dy } else { h }
            },
            if !present[2] {
                g
            } else {
                g - if x % h == 0 { dx } else { 1 }
            },
            if !present[3] {
                g
            } else {
                g + if x % h == h - 1 { dx } else { 1 }
            },
        );
        let floor = self.noise_base(si);
        let noise: Edges = std::array::from_fn(|s| std::array::from_fn(|i| floor + (r[s][i] - prev[s][i]).abs()));
        let trial = std::iter::once(&self.pix[g]).chain(blocks);
        let mut joint = activity_of(trial.clone());
        let mut sides = Vec::with_capacity(joint.len());
        let mut seam = Vec::with_capacity(joint.len());
        for (b, j) in trial.zip(&mut joint) {
            let edge = borders(b);
            let costs: [f32; 32] = std::array::from_fn(|k| {
                let (s, i) = (k / 8, k % 8);
                if !present[s] {
                    0.
                } else {
                    log1pf((edge[s][i] - r[s][i]).abs() / noise[s][i])
                }
            });
            sides.push(std::array::from_fn(|s| sum32(&costs[s * 8..s * 8 + 8])));
            let total = sum32(&costs);
            seam.push(total);
            *j += total;
        }
        (sides, seam, joint)
    }

    pub(crate) fn comp_grid(&self, si: usize) -> (usize, usize, Vec<usize>) {
        let geo = self.geo();
        let (w, h) = (geo.bw[si], geo.bh[si]);
        let mut grid = vec![0usize; w * h];
        for g in 0..self.pix.len() {
            if geo.blk_comp[g] == si {
                grid[geo.blk_by[g] * w + geo.blk_bx[g]] = g;
            }
        }
        (w, h, grid)
    }

    pub(crate) fn noise_base(&self, si: usize) -> f32 {
        let q = &self.qt[si];
        let mut cache = self.noise_cache.borrow_mut();
        if si >= cache.len() {
            cache.resize(self.qt.len(), ([f32::NAN; 64], 0.));
        }
        let entry = &mut cache[si];
        if entry.0 != *q {
            *entry = (*q, (1.5f64).max(median32(q) as f64 / 8.0) as f32);
        }
        entry.1
    }

    pub(crate) fn iv_end_block(&self, g: usize) -> usize {
        let m = (g / self.ns) as i64;
        self.d.iv_mcus[self.d.interval_of_mcu(m)].1 as usize * self.ns
    }

    pub(crate) fn neighbour_edges(&self, up: usize, down: usize, left: usize, right: usize) -> (Edges, Edges) {
        let p = &self.pix;
        let mut r = [[0.0f32; 8]; 4];
        let mut prev = [[0.0f32; 8]; 4];
        for i in 0..8 {
            r[0][i] = p[up][56 + i];
            r[1][i] = p[down][i];
            r[2][i] = p[left][i * 8 + 7];
            r[3][i] = p[right][i * 8];
            prev[0][i] = p[up][48 + i];
            prev[1][i] = p[down][8 + i];
            prev[2][i] = p[left][i * 8 + 6];
            prev[3][i] = p[right][i * 8 + 1];
        }
        (r, prev)
    }

    pub(crate) fn ac_outlier(&self) -> (Option<Cand>, i64) {
        let geo = self.geo();
        let norms = self.qt_norm();
        let limit: Vec<f32> = norms.iter().map(|n| (1024.0f32 + 0.5 * n) + 16.0).collect();
        let energy = self.ac_energy();
        let Some(g) = (0..energy.len()).find(|&g| {
            let l = limit[geo.blk_comp[g]];
            energy[g] > (l * l) as f64
        }) else {
            return (None, 0);
        };
        let ns = self.ns as i64;
        let m = g as i64 / ns;
        let (lo, hi) = self.d.iv_mcus[self.d.interval_of_mcu(m)];
        let begin = lo.max(m - 2);
        let Some(bounds) = self.raw_range(begin, m + 1) else {
            return (None, 0);
        };
        let win = self.make_window(None, begin, (m + 3).min(hi));
        let mut best: Option<Cand> = None;
        let pending = self.pending_blocks.replace(2 * ns);
        let (stripe, mut tries) = self.color_stripe_slip(&[m as usize]);
        self.pending_blocks.set(pending);
        if let Some(c) = stripe {
            let last = (g..energy.len())
                .rev()
                .find(|&i| energy[i] > limit[geo.blk_comp[i]].powi(2) as f64)
                .unwrap_or(g);
            if c.g0() <= g as i64 && c.g_sync.is_some_and(|x| x > last as i64) {
                return (Some(c), tries);
            }
        }
        let g = g as i64;
        for rb in bounds.0..bounds.1 {
            if self.d.u_of(rb) < 0 {
                continue;
            }
            for bit in 0..8u8 {
                let mut c = self.eval_flip(rb, bit, win.strip);
                tries += 1;
                if c.status != Status::Valid
                    || c.shift != 0
                    || c.g_sync.is_none()
                    || !(c.g0() <= g && g < c.g_sync.unwrap())
                {
                    continue;
                }
                let delta = c.delta.clone().unwrap();
                if c.any_delta()
                    && !self.restores_means(&c)
                    && !delta
                        .iter()
                        .enumerate()
                        .any(|(si, &d)| d != 0 && self.supports_offset(&c, si, false, true))
                {
                    continue;
                }
                let count = c.nrec();
                if c.g0() + count as i64 != c.g_sync.unwrap() {
                    continue;
                }
                let g0 = c.g0() as usize;
                let mut sums = vec![0.0f64; count];
                for &a in &c.rec.ra {
                    let idx = (a >> 17) as usize - g0;
                    let plane = geo.blk_comp[g0 + idx];
                    let v = ((a & 2047) - 1024) as f64 * self.qt[plane][ZIGZAG[((a >> 11) & 63) as usize]] as f64;
                    sums[idx] += v * v;
                }
                if (0..count).any(|i| {
                    let l = limit[geo.blk_comp[g0 + i]];
                    sums[i] > (l * l) as f64
                }) {
                    continue;
                }
                self.score(&mut c, &win, false);
                if c.sc() < 0.0 && best.as_ref().is_none_or(|b| c.rk() < b.rk()) {
                    let ids:Vec<_>=(g0..g0+count).collect();
                    if self.impossible_blocks(&ids,&self.rec_pixels(&c)) {
                        continue;
                    }
                    best = Some(c);
                }
            }
        }
        (best, tries)
    }

    pub(crate) fn restores_means(&self, c: &Cand) -> bool {
        let geo = self.geo();
        let start = c.g_sync.unwrap() as usize;
        let mut end = self.iv_end_block(c.g0() as usize);
        end = end.min(start + geo.mcux * self.ns);
        if start >= end {
            return false;
        }
        let delta = c.delta.as_ref().unwrap();
        let mut before_bad = 0;
        let mut after_bad = false;
        for g in start..end {
            let comp = geo.blk_comp[g];
            let s = self.qdc[comp];
            let before = self.d.dc[g] as f64 * s as f64;
            let after = before + delta[comp] as f64 * s as f64;
            let (lower, upper) = ((-128.0f32 - s / 2.0) as f64, (127.0f32 + s / 2.0) as f64);
            if before < lower || before > upper {
                before_bad += 1;
            }
            if after < lower || after > upper {
                after_bad = true;
            }
        }
        before_bad >= 2 && !after_bad
    }

    pub(crate) fn isolated_block(&mut self, structural: bool) -> (Option<Cand>, i64) {
        if !self.d.valid {
            return (None, 0);
        }
        self.blkpos_init();
        let old = self.pending_blocks.replace(1);
        let (first, tried, planes) = self.replicated_edit();
        self.pending_blocks.set(old);
        if first.is_some() {
            return (first, tried);
        }
        let (spot, count) = self.isolated_search(structural, planes.first() == Some(&true));
        let spot = spot.filter(|c| !self.replica_veto(c, &planes)).map(|mut c| {
            if c.why.is_empty() {
                c.why = if c.rank.is_some() {
                    "AC energy above the eight-bit limit"
                } else {
                    "isolated AC error across four edges"
                }
                .into();
            }
            c
        });
        (spot, tried + count)
    }

    fn isolated_search(&mut self, structural: bool, replicated: bool) -> (Option<Cand>, i64) {
        if !self.d.valid {
            return (None, 0);
        }
        if self.tops.is_none() {
            self.tops = Some(self.signed_features().into_iter().map(|(t, _)| t).collect());
        }
        let (outlier, mut attempted) = self.ac_outlier();
        if let Some(c) = outlier {
            let prev = self.pending_blocks.replace(4);
            let (winner, n) = self.recheck_stripe(c);
            self.pending_blocks.set(prev);
            return (Some(winner), attempted + n);
        }
        let mut profiles = Vec::new();
        let mut extra_ids = vec![];
        let mut luma_strength = vec![];
        let mut compact = None;
        let geo = self.geo();
        let mut suspects: Vec<Suspect> = Vec::new();
        let mut isolated: Vec<usize> = Vec::new();
        for si in 0..geo.bw.len() {
            let (w, h) = (geo.bw[si], geo.bh[si]);
            if w.min(h) < 3 {
                continue;
            }
            let (_, _, grid) = self.comp_grid(si);
            let nb = self.noise_base(si);
            let mut gs = Vec::new();
            let mut refs = Vec::new();
            let mut prevs = Vec::new();
            let mut noises = Vec::new();
            let mut errs: Vec<[f32; 4]> = Vec::new();
            for y in 1..h - 1 {
                for x in 1..w - 1 {
                    let g = grid[y * w + x];
                    let (r, prev) = self.neighbour_edges(
                        grid[(y - 1) * w + x],
                        grid[(y + 1) * w + x],
                        grid[y * w + x - 1],
                        grid[y * w + x + 1],
                    );
                    let noise: Edges = std::array::from_fn(|s| std::array::from_fn(|i| nb + (r[s][i] - prev[s][i]).abs()));
                    errs.push(log_err(&borders(&self.pix[g]), &r, &noise));
                    gs.push(g);
                    refs.push(r);
                    prevs.push(prev);
                    noises.push(noise);
                }
            }
            let strength: Vec<f32> = errs
                .iter()
                .map(|e| {
                    let p = ((e[0] * e[1]) * e[2]) * e[3];
                    ((p as f64).powf(0.25) as f32) * 3.0
                })
                .collect();
            let mut order = argsort32(&strength);
            order.reverse();
            for (rank, &j) in order.iter().take(128).enumerate() {
                let cutoff = if rank < 8 {
                    16.0
                } else if rank < 64 {
                    22.0
                } else {
                    26.0
                };
                if strength[j] <= cutoff {
                    break;
                }
                suspects.push(Suspect {
                    prominent: rank < 8,
                    strength: strength[j] as f64,
                    g: gs[j],
                    r: refs[j],
                    noise: noises[j],
                    err: errs[j],
                    plane_rank: rank,
                });
            }
            let qd = self.qdc[si];
            let contrast: Vec<f32> = (0..gs.len())
                .map(|j| {
                    let mean = self.d.dc[gs[j]] as f32 * qd;
                    let flat: f32 = sum_by(32, |t| {
                        let (s, i) = (t / 8, t % 8);
                        log1pf((mean - refs[j][s][i]).abs() / noises[j][s][i])
                    });
                    sum4(&errs[j]) - flat
                })
                .collect();
            if si == 0 {
                let score: Vec<_> = strength.iter().zip(&contrast).map(|(x, y)| x + y).collect();
                extra_ids = argsort32(&score).into_iter().rev().take(32).map(|i| gs[i]).collect();
                luma_strength = strength;
                compact = Some((contrast.clone(), replicated));
            }
            let k = gs.len().min(8);
            let mut top = argsort32(&contrast);
            let top: Vec<usize> = top.split_off(top.len() - k);
            for j in top {
                let flat_ref = (0..4).all(|s| (0..8).all(|i| refs[j][s][i] - prevs[j][s][i] == 0.0))
                    && (0..4).all(|s| refs[j][s].iter().all(|&v| v == refs[j][s][0]));
                if contrast[j] > 4.0 && flat_ref {
                    isolated.push(gs[j]);
                }
                if contrast[j] > 4. && geo.hv[si] == (1, 1) {
                    profiles.push(gs[j]);
                }
            }
        }
        let original_limit = self.pending_blocks.get();
        self.pending_blocks.set((2 * self.ns) as i64);
        let result = (|| {
            let mut starts: Vec<_> = suspects.iter().filter(|s| s.prominent).map(|s| s.g / self.ns).collect();
            starts.sort_unstable();
            starts.dedup();
            let (pick, n) = self.color_stripe_slip(&starts);
            attempted += n;
            if pick.is_some() {
                return (pick, attempted);
            }
            self.pending_blocks.set(4);
            let (pick, n, veto) = self.repeat_repair(structural);
            attempted += n;
            if veto || pick.is_some() {
                return (pick, attempted);
            }
            self.pending_blocks.set(1);
            if self.periodic() {
                let (tone, count) = self.tone_local();
                attempted += count;
                if tone.is_some() {
                    return (tone, attempted);
                }
            }
            let (mut winner, mut tries) = self.check_local(&suspects, attempted);
            if winner.is_none() {
                let (c, n) = self.stroke_base(&suspects);
                tries += n;
                winner = c;
            }
            self.pending_blocks.set(3);
            let (mixed, n) = self.mixed_chroma(&suspects, winner.as_ref());
            tries += n;
            self.pending_blocks.set(1);
            if mixed.is_some() {
                return (mixed, tries);
            }
            if winner
                .as_ref()
                .is_some_and(|c| c.why.is_empty() && self.unreliable_background(c))
            {
                return (None, tries);
            }
            if winner.is_none() && !isolated.is_empty() {
                self.pending_blocks.set(4);
                let raw = self.raw_index();
                for &g in &isolated {
                    let (cand, count) = self.short_slip(g, &raw, false, None, true);
                    tries += count;
                    if let Some(cand) = cand {
                        if winner.as_ref().is_none_or(|w| cand.sc() < w.sc()) {
                            winner = Some(cand);
                        }
                    }
                }
            }
            if let Some(w) = &winner {
                let g = w.g0() as usize;
                if self.periodic()
                    && w.g_sync == Some(w.g0() + 1)
                    && !w.any_delta()
                    && !sample_conflicts(&self.pix[g..g + 1], &self.qt[self.geo().blk_comp[g]])[0]
                {
                    let m = (g / self.ns) as i64;
                    let win = self.make_window(None, m, m + 1);
                    let (_, pixels) = self.changed_blocks(w, &win);
                    if !pixels.is_empty() {
                        let (e, p) = tone_fit(&[self.pix[g], pixels[0]]);
                        if p[0] > 6.0 && e[0] < 0.3 * p[0] && e[1] > 1.5 * e[0] {
                            return (None, tries);
                        }
                    }
                }
            }
            if winner.is_none() && !profiles.is_empty() && !self.dc_strength.is_empty() {
                self.pending_blocks.set(2);
                let (c, n) = self.profile_shift(&profiles);
                tries += n;
                winner = c;
            }
            if winner.is_none() && !self.periodic() {
                self.pending_blocks.set(1);
                macro_rules! attempt {
                    ($test:expr) => {
                        if winner.is_none() {
                            let (c, n) = $test;
                            tries += n;
                            winner = c;
                        }
                    };
                }
                attempt!(self.spectral_edit(&extra_ids, &luma_strength));
                if winner.as_ref().is_some_and(|c| self.unreliable_background(c)) {
                    return (None, tries);
                }
                attempt!(self.resize_edit());
                attempt!(self.sparse_edit());
                attempt!(self.curvature_edit());
                attempt!(self.harmonic_edit());
                if compact.is_some() && !replicated {
                    attempt!(self.gradient_sign(&luma_strength));
                    if structural {
                        attempt!(self.thin_edge());
                    }
                }
                attempt!(self.stripe_tail());
                if winner.is_none() {
                    self.compact_inputs = compact;
                }
            }
            (winner, tries)
        })();
        self.pending_blocks.set(original_limit);
        result
    }

    pub(crate) fn raw_index(&self) -> &[usize] {
        self.raw_offsets
            .get_or_init(|| (0..self.d.r2u.len()).filter(|&i| self.d.r2u[i] >= 0).collect())
    }

    pub(crate) fn tone_local(&self) -> (Option<Cand>, i64) {
        let geo = self.geo();
        let (h, w) = (geo.bh[0], geo.bw[0]);
        if h.min(w) < 3 {
            return (None, 0);
        }
        let raw = self.raw_index();
        let ids: Vec<usize> = (0..self.pix.len()).filter(|&g| geo.blk_comp[g] == 0).collect();
        let mut grid = vec![0usize; h * w];
        for (k, &g) in ids.iter().enumerate() {
            grid[geo.blk_by[g] * w + geo.blk_bx[g]] = k;
        }
        let pix: Vec<Block> = ids.iter().map(|&g| self.pix[g]).collect();
        let mut near: Vec<[usize; 4]> = Vec::new();
        let mut center: Vec<usize> = Vec::new();
        for y in 1..h - 1 {
            for x in 1..w - 1 {
                near.push([
                    grid[(y - 1) * w + x],
                    grid[(y + 1) * w + x],
                    grid[y * w + x - 1],
                    grid[y * w + x + 1],
                ]);
                center.push(grid[y * w + x]);
            }
        }
        let predicted: Vec<Edges> = near
            .iter()
            .map(|nb| {
                let up = transpose(&pix[nb[0]]);
                let dn = &pix[nb[1]];
                let down: Mat = std::array::from_fn(|i| std::array::from_fn(|j| dn[(7 - j) * 8 + i]));
                let left = as_mat(&pix[nb[2]]);
                let rt = &pix[nb[3]];
                let right: Mat = std::array::from_fn(|i| std::array::from_fn(|j| rt[i * 8 + 7 - j]));
                [
                    continuation(&up, Order::ColMajor),
                    continuation(&down, Order::ColMajor),
                    continuation(&left, Order::RowMajor),
                    continuation(&right, Order::RowMajor),
                ]
            })
            .collect();
        let mismatch = |b: &Block, e: &Edges| -> f64 {
            let bd = borders(b);
            let s: f32 = sum_by(32, |t| {
                let d = bd[t / 8][t % 8] - e[t / 8][t % 8];
                d * d
            });
            s.sqrt() as f64 / 32f64.sqrt()
        };
        let (err, power) = tone_fit(&pix);
        let regular: Vec<bool> = err.iter().zip(&power).map(|(&e, &p)| p > 6.0 && e < 0.35 * p).collect();
        let cost: Vec<f64> = (0..center.len())
            .map(|k| mismatch(&pix[center[k]], &predicted[k]) + err[center[k]] as f64)
            .collect();
        let noise: Vec<f32> = near
            .iter()
            .map(|nb| 1.0f32 + (((err[nb[0]] + err[nb[1]]) + err[nb[2]]) + err[nb[3]]) / 4.0)
            .collect();
        let suspicion: Vec<f64> = (0..cost.len()).map(|k| cost[k] / noise[k] as f64).collect();
        let order = argsort64(&suspicion);
        let mut best: Option<Cand> = None;
        let mut strongest = 0.0f64;
        let mut tries = 0i64;
        let take = order.len().min(36);
        for &k in order[order.len() - take..].iter().rev() {
            if suspicion[k] < 2.0 {
                break;
            }
            if near[k].iter().filter(|&&n| regular[n]).count() < 2 {
                continue;
            }
            let g = ids[center[k]];
            let m = (g / self.ns) as i64;
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coefs, count) = self.local_options(g, &raw);
            tries += count;
            if pool.is_empty() {
                continue;
            }
            let blocks: Vec<Block> = coefs.iter().map(|c| idct_block(c, &self.qt[0])).collect();
            let (error, pw) = tone_fit(&blocks);
            let after: Vec<f64> = (0..blocks.len())
                .map(|i| mismatch(&blocks[i], &predicted[k]) + error[i] as f64)
                .collect();
            let ord = argsort64(&after);
            let i = ord[0];
            if after[i] > 0.45 * cost[k]
                || error[i] > 0.3 * pw[i]
                || (ord.len() > 1 && after[ord[1]] < 1.15 * after[i] + 1.0)
                || after[i] > (3.0 * noise[k]) as f64
                || cost[k] - after[i] <= strongest
                || sample_conflicts(&blocks[i..i + 1], &self.qt[0])[0]
            {
                continue;
            }
            let mut c = self.eval_flip(pool[i].0, pool[i].1, (m, m + 1));
            if c.status == Status::Valid && c.g_sync == Some(g as i64 + 1) && c.shift == 0 && !c.any_delta() {
                strongest = cost[k] - after[i];
                c.score = Some(-strongest);
                c.why = "restores directional phase continuity".into();
                best = Some(c);
            }
        }
        (best, tries)
    }

    pub(crate) fn local_options(&self, g: usize, raw: &[usize]) -> (Vec<(usize, u8)>, Vec<Block>, i64) {
        self.ac_options_to(g, raw, self.d.blk_pos[g + 1])
    }

    pub(crate) fn ac_block_stop(&self, g: usize) -> i64 {
        let iv = &self.d.iv[self.d.interval_of_mcu((g / self.ns) as i64)];
        if g + 1 == iv.m1 as usize * self.ns {
            iv.starts[(iv.m1 - iv.m0) as usize]
        } else {
            self.d.blk_pos[g + 1]
        }
    }

    pub(crate) fn aligned_ac_options(&self, g: usize, raw: &[usize]) -> (Vec<(usize, u8)>, Vec<Block>, i64) {
        self.ac_options_to(g, raw, self.ac_block_stop(g))
    }

    fn ac_options_to(&self, g: usize, raw: &[usize], stop: i64) -> (Vec<(usize, u8)>, Vec<Block>, i64) {
        let d = &self.d;
        let ns = self.ns;
        let (m, slot) = (g / ns, g % ns);
        let start = d.blk_pos[g];
        let begin = (start / 8) as usize;
        let end = ((stop + 7) / 8) as usize;
        let rawb: Vec<usize> = raw[begin..end].iter().map(|&r| d.start + r).collect();
        let mut bytes = d.buf[begin..end].to_vec();
        bytes.extend_from_slice(&[0, 0, 0, 0]);
        let peek = |p: i64, flip: i64| -> usize {
            let i = (p >> 3) as usize;
            let v = ((bytes[i] as u32) << 16 | (bytes[i + 1] as u32) << 8 | bytes[i + 2] as u32) >> (8 - (p & 7));
            let mut v = v & 0xFFFF;
            if flip >= p && flip < p + 16 {
                v ^= 1 << (15 - (flip - p));
            }
            v as usize
        };
        let bits = |from: i64, len: u32, flip: i64| -> i64 {
            let v = peek(from, flip) >> (16 - len);
            v as i64
        };
        let dct = &self.sh.ctx.dcl[slot];
        let table = &self.sh.ctx.acl[slot];
        let s0 = start % 8;
        let dc = dct[peek(s0, -100)];
        let mut pos = s0 + dc.n as i64 + dc.t as i64;
        let last = stop - begin as i64 * 8;
        let mut pool: Vec<(usize, u8)> = Vec::new();
        let mut blocks: Vec<Block> = Vec::new();
        let mut tries = 0i64;
        let mut slow: Vec<(usize, u8)> = Vec::new();
        let mut prefix = [0.0f32; 64];
        prefix[0] = d.dc[g] as f32;
        let mut k = 1i64;
        let td = self.sh.hdr.scan[self.geo().slot_comp[slot]].td as usize;
        let cats = &self.sh.hdr.dc[td].as_ref().unwrap().vals;
        let mut seen = [false; 256];
        let unique = cats.iter().all(|&c| !std::mem::replace(&mut seen[c as usize], true));
        let data = &self.data;
        let stuffing = |rb: usize, shift: u8| data[rb] == 255 || data[rb] ^ (128 >> shift) == 255;
        for bit in s0..pos {
            let (rb, shift) = (rawb[(bit >> 3) as usize], (bit & 7) as u8);
            if !unique || stuffing(rb, shift) {
                slow.push((rb, shift));
            } else {
                tries += 1;
            }
        }
        let mut magnitudes: Vec<(usize, u8, usize, i64)> = Vec::new();
        while pos < last && k < 64 {
            let e = table[peek(pos, -100)];
            let (n, run, extra) = (e.n as i64, e.run as i64, e.t as u32);
            let nxt = pos + n + extra as i64;
            let width = if extra != 0 {
                extra as i64
            } else {
                super::detect::bit_length(e.val as i64)
            };
            for bit in pos..nxt {
                let (rb, shift) = (rawb[(bit >> 3) as usize], (bit & 7) as u8);
                if stuffing(rb, shift) {
                    slow.push((rb, shift));
                    continue;
                }
                tries += 1;
                if bit >= nxt - width {
                    let value = ext(bits(nxt - width, width as u32, bit), width as u32);
                    magnitudes.push((rb, shift, ZIGZAG[(k + run) as usize], value));
                    continue;
                }
                let (mut p, mut i) = (pos, k);
                let mut coeff = prefix;
                while p < last && i < 64 {
                    let en = table[peek(p, bit)];
                    if !en.some() {
                        break;
                    }
                    p += en.n as i64 + en.t as i64;
                    if p > last {
                        break;
                    }
                    if en.run < 0 {
                        i = 64;
                        break;
                    }
                    i += en.run as i64;
                    if i >= 64 {
                        i = 65;
                        break;
                    }
                    let mut value = en.val as i64;
                    if en.t != 0 {
                        value = ext(bits(p - en.t as i64, en.t as u32, bit), en.t as u32);
                    }
                    coeff[ZIGZAG[i as usize]] = value as f32;
                    i += 1;
                }
                if p == last && i == 64 {
                    pool.push((rb, shift));
                    blocks.push(coeff);
                }
            }
            if run < 0 {
                break;
            }
            k += run;
            let mut val = e.val as i64;
            if extra != 0 {
                val = ext(bits(nxt - extra as i64, extra, -100), extra);
            }
            prefix[ZIGZAG[k as usize]] = val as f32;
            k += 1;
            pos = nxt;
        }
        for (rb, shift, index, value) in magnitudes {
            let mut coeff = prefix;
            coeff[index] = value as f32;
            blocks.push(coeff);
            pool.push((rb, shift));
        }
        for (rb, bit) in slow {
            if data[rb] ^ (128 >> bit) == 255 && data[rb + 1] != 0 {
                continue;
            }
            tries += 1;
            let c = self.eval_flip(rb, bit, (m as i64, m as i64 + 1));
            if c.status == Status::Valid
                && c.g0 == Some(g as i64)
                && c.nrec() == 1
                && c.g_sync == Some(g as i64 + 1)
                && c.shift == 0
                && !c.any_delta()
            {
                let mut coeff = [0.0f32; 64];
                coeff[0] = d.dc[g] as f32;
                for &a in &c.rec.ra {
                    coeff[ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
                }
                blocks.push(coeff);
                pool.push((rb, bit));
            }
        }
        (pool, blocks, tries)
    }

    pub(crate) fn check_local(&self, suspects: &[Suspect], attempted: i64) -> (Option<Cand>, i64) {
        let geo = self.geo();
        let mut winner: Option<Cand> = None;
        let mut best_gain = 0.0f64;
        let mut tries = attempted;
        let raw = self.raw_index();
        let mut sorted: Vec<&Suspect> = suspects.iter().collect();
        sorted.sort_by(|a, b| {
            (b.prominent, b.strength, b.g)
                .partial_cmp(&(a.prominent, a.strength, a.g))
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        for (rank, s) in sorted.iter().take(144).enumerate() {
            let threshold = if rank >= 96 || s.plane_rank >= 64 { 20.0 } else { 12.0 };
            let g = s.g;
            let (h, v) = geo.hv[geo.blk_comp[g]];
            if geo.ncomp > 1
                && ((geo.blk_bx[g] + 1) * 8 * geo.hmax >= geo.x * h || (geo.blk_by[g] + 1) * 8 * geo.vmax >= geo.y * v)
            {
                continue;
            }
            let m = (g / self.ns) as i64;
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coefs, count) = self.local_options(g, &raw);
            tries += count;
            if pool.is_empty() {
                continue;
            }
            let q = &self.qt[geo.blk_comp[g]];
            let blocks: Vec<Block> = coefs.iter().map(|c| idct_block(c, q)).collect();
            let gains: Vec<[f32; 4]> = blocks
                .iter()
                .map(|b| {
                    let e = log_err(&borders(b), &s.r, &s.noise);
                    std::array::from_fn(|t| s.err[t] - e[t])
                })
                .collect();
            let totals: Vec<f32> = gains.iter().map(sum4).collect();
            let mut i = argmax32(&totals);
            let runner_up = if pool.len() > 1 { second_largest32(&totals) } else { 0.0 };
            if (totals[i] as f64) <= best_gain.max(threshold) {
                continue;
            }
            let weak = |gi: &[f32; 4]| {
                gi.iter().copied().fold(f32::INFINITY, f32::min) <= 0.0 || gi.iter().filter(|&&x| x > 3.0).count() < 2
            };
            let gain = gains[i];
            let axis = gain[0].min(gain[1]).max(gain[2].min(gain[3]));
            let directional = totals[i] > 15.
                && totals[i] > runner_up + 10.
                && axis > 4.
                && gain.iter().all(|&x| x > -3.)
                && !sample_conflicts(&blocks[i..i + 1], q)[0];
            if !directional && (totals[i] <= runner_up + 4.0 || weak(&gains[i])) {
                if totals[i] <= 16.0 {
                    continue;
                }
                let own = activity(&self.pix[g..g + 1])[0];
                let act = activity(&blocks);
                let combined: Vec<f32> = (0..totals.len()).map(|j| totals[j] + (own - act[j])).collect();
                i = argmax32(&combined);
                if combined[i] <= 24.0
                    || (totals[i] as f64) <= best_gain.max(16.0f64.max(threshold))
                    || (pool.len() > 1 && combined[i] <= second_largest32(&combined) + 4.0)
                    || weak(&gains[i])
                {
                    continue;
                }
            }
            let clip = |b: &Block| sum_by(64, |k| (b[k] - b[k].clamp(-128., 127.)).powi(2)).sqrt();
            if sample_conflicts(&blocks[i..i + 1], q)[0]
                || clip(&blocks[i]) > clip(&self.pix[g]) + 5.
                || (gains[i].iter().filter(|&&x| x > 1.).count() < 3
                    && activity(&blocks[i..i + 1])[0] > activity(&self.pix[g..g + 1])[0])
                || (self.profile_recurs(g) && !sample_conflicts(&self.pix[g..g + 1], q)[0])
            {
                continue;
            }
            let mut cand = self.eval_flip(pool[i].0, pool[i].1, (m, m + 1));
            if cand.status == Status::Valid && cand.g_sync == Some(g as i64 + 1) && cand.shift == 0 && !cand.any_delta() {
                best_gain = totals[i] as f64;
                cand.score = Some(-best_gain);
                winner = Some(cand);
            }
        }
        let Some(bad) = self.range_outliers() else {
            return (winner, tries);
        };
        if winner.is_none() {
            for &g in &bad {
                let (cand, count) = self.range_edit(g, &raw);
                tries += count;
                if let Some(cand) = cand {
                    if winner.as_ref().is_none_or(|w| cand.sc() < w.sc()) {
                        winner = Some(cand);
                    }
                }
            }
        }
        let mut anchors: Vec<usize> = bad.clone();
        if winner.is_none() && anchors.is_empty() {
            for s in suspects {
                if !s.prominent {
                    continue;
                }
                let mean = self.d.dc[s.g] as f64 * self.qdc[geo.blk_comp[s.g]] as f64;
                let flat: [f64; 4] = std::array::from_fn(|t| {
                    sum_by(8, |i| ((mean - s.r[t][i] as f64).abs() / s.noise[t][i] as f64).ln_1p())
                });
                let tot = (((s.err[0] as f64 - flat[0]) + (s.err[1] as f64 - flat[1])) + (s.err[2] as f64 - flat[2]))
                    + (s.err[3] as f64 - flat[3]);
                if tot > 16.0 {
                    anchors.push(s.g);
                }
            }
        }
        if !anchors.is_empty() {
            let single = winner.clone();
            let single_id = single.as_ref().map(|c| c.id);
            let previous = self.pending_blocks.get();
            self.pending_blocks.set(4);
            for &g in &anchors {
                let (cand, count) = self.short_slip(g, &raw, !bad.is_empty(), single.as_ref(), false);
                tries += count;
                if let Some(cand) = cand {
                    let is_single = winner.as_ref().map(|c| c.id) == single_id;
                    if is_single || winner.as_ref().is_some_and(|w| cand.sc() < w.sc()) {
                        winner = Some(cand);
                    }
                }
            }
            self.pending_blocks.set(previous);
        }
        if winner.is_none() && bad.is_empty() {
            let (pick, n) = self.perimeter_slip(&raw);
            return (pick, tries + n);
        }
        (winner, tries)
    }

    pub(crate) fn range_outliers(&self) -> Option<Vec<usize>> {
        let geo = self.geo();
        let mut bad = Vec::new();
        for si in 0..geo.ncomp.min(self.qt.len()) {
            let ids: Vec<usize> = (0..self.pix.len())
                .filter(|&g| geo.blk_comp[g] == si && outside8(&self.pix[g]))
                .collect();
            for group in ids.chunks(8192) {
                let blocks: Vec<Block> = group.iter().map(|&g| self.pix[g]).collect();
                let conflict = sample_conflicts(&blocks, &self.qt[si]);
                bad.extend(group.iter().zip(conflict).filter(|(_, c)| *c).map(|(&g, _)| g));
                if bad.len() > 2 {
                    return None;
                }
            }
        }
        Some(bad)
    }

    pub(crate) fn short_slip(
        &self,
        g: usize,
        raw: &[usize],
        physical: bool,
        single: Option<&Cand>,
        flat_start: bool,
    ) -> (Option<Cand>, i64) {
        let geo = self.geo();
        let ns = self.ns;
        let m = (g / ns) as i64;
        let (lo, hi) = self.d.iv_mcus[self.d.interval_of_mcu(m)];
        let first = if physical {
            (lo as usize * ns).max(g.saturating_sub(1))
        } else {
            g
        };
        if g + 1 >= hi as usize * ns {
            return (None, 0);
        }
        let win = self.make_window(None, lo.max(m - 2), hi.min(m + 3));
        let mut best: Option<Cand> = None;
        let (mut lead, mut runner) = (0.0f64, 0.0f64);
        let mut tries = 0i64;
        for pos in self.d.blk_pos[first]..self.d.blk_pos[g + 1] {
            let rb = self.d.start + raw[(pos / 8) as usize];
            let c = self.eval_flip(rb, (pos % 8) as u8, win.strip);
            tries += 1;
            if c.status != Status::Valid
                || c.shift != 0
                || c.g_sync.is_none()
                || !(c.g0() <= g as i64 && (g as i64) < c.g_sync.unwrap())
                || c.g_sync != Some(c.g0() + c.nrec() as i64)
            {
                continue;
            }
            if !(2..=4).contains(&c.nrec()) {
                continue;
            }
            if !self.slip_offsets(&c, hi, physical) {
                continue;
            }
            let (gs, px) = self.changed_blocks(&c, &win);
            let count = c.nrec();
            let old: Vec<Block> = gs[..count].iter().map(|&x| self.pix[x]).collect();
            let a_old = activity(&old);
            let a_new = activity(&px[..count]);
            let activity_gain = sum32(&a_old) - sum32(&a_new);
            if flat_start {
                let p0 = &px[0];
                let ptp =
                    p0.iter().copied().fold(f32::NEG_INFINITY, f32::max) - p0.iter().copied().fold(f32::INFINITY, f32::min);
                let g0 = c.g0() as usize;
                let same_dc = c.rec.rd[..] == self.d.dc[g0..c.g_sync.unwrap() as usize];
                if c.any_delta()
                    || activity_gain <= 0.0
                    || ptp > 1e-4
                    || geo.blk_comp[gs[0]] == geo.blk_comp[gs[count - 1]]
                    || !same_dc
                    || self.cost_delta(&win, &gs[..1], &px[..1], true, None, false) >= 0.0
                {
                    continue;
                }
                let last = &gs[count - 1..count];
                let oldb = &self.pix[last[0]..last[0] + 1];
                let newb = &px[count - 1..count];
                let clipping = |b: &Block| -> f64 {
                    b.iter()
                        .map(|&v| {
                            let d = (v - v.clamp(-128.0, 127.0)) as f64;
                            d * d
                        })
                        .sum::<f64>()
                        .sqrt()
                };
                if clipping(&oldb[0]) - clipping(&newb[0]) < 2.0
                    || activity(oldb)[0] <= activity(newb)[0]
                    || self.cost_delta(&win, last, newb, true, None, false) >= 0.0
                {
                    continue;
                }
            } else if activity_gain < if physical { 0.0 } else { 12.0 } {
                continue;
            }
            let local = -self.cost_delta(&win, &gs[..count], &px[..count], true, None, false);
            if local < 60.0 {
                continue;
            }
            let gain = -self.cost_delta(&win, &gs, &px, true, None, false);
            if gain <= runner {
                continue;
            }
            let mut comps: Vec<usize> = gs.iter().map(|&x| geo.blk_comp[x]).collect();
            comps.sort_unstable();
            comps.dedup();
            let conflict = comps.iter().any(|&si| {
                let sel: Vec<Block> = (0..gs.len())
                    .filter(|&i| geo.blk_comp[gs[i]] == si)
                    .map(|i| px[i])
                    .collect();
                sample_conflicts(&sel, &self.qt[si]).iter().any(|&b| b)
            });
            if conflict {
                continue;
            }
            if gain > lead {
                runner = lead;
                lead = gain;
                best = Some(c);
            } else {
                runner = gain;
            }
        }
        let margin = if physical { 10.0 } else { 64.0 };
        if lead < (if flat_start { 64.0 } else { 100.0f64 }).max(runner + margin) {
            return (None, tries);
        }
        if let Some(single) = single {
            if single.g0 != Some(g as i64) {
                return (None, tries);
            }
            let (gs, px) = self.changed_blocks(single, &win);
            if lead + self.cost_delta(&win, &gs, &px, true, None, false) < margin {
                return (None, tries);
            }
        }
        let mut best = best.unwrap();
        best.score = Some(-lead);
        best.why = "short slip across adjacent blocks".into();
        if physical && !flat_start {
            let (checked, n) = self.recheck_stripe(best);
            return (Some(checked), tries + n);
        }
        (Some(best), tries)
    }

    pub(crate) fn slip_offsets(&self, c: &Cand, b: i64, physical: bool) -> bool {
        let geo = self.geo();
        let width = geo.mcux as i64;
        let ns = self.ns as i64;
        let n = self.d.n as i64;
        let a = (c.g_sync.unwrap() + ns - 1).div_euclid(ns);
        let tops = self.tops.as_ref().unwrap();
        for (si, &units) in c.delta.as_ref().unwrap().iter().enumerate() {
            if units == 0 {
                continue;
            }
            let shift = (units as f32 * self.qdc[si]) as f64;
            let top = &tops[si];
            let slice = |lo: i64, hi: i64| -> &[f64] {
                let lo = lo.max(0) as usize;
                let hi = (hi.max(0) as usize).min(top.len());
                if lo >= hi {
                    &[]
                } else {
                    &top[lo..hi]
                }
            };
            let tail = slice(width.max(a), (c.g0() / ns + width).min(b));
            let below = slice((a + width).max(b), (b + width).min(n));
            let div = (8 * geo.hv[si].0) as f64;
            let edge: Vec<f64> = tail
                .iter()
                .map(|&t| t / div)
                .chain(below.iter().map(|&t| -t / div))
                .collect();
            if physical
                && edge.len() < 4
                && shift.abs() <= 1.0
                && ((b - a <= 4 && !edge.is_empty()) || self.onset_evidence(c, si, shift))
            {
                continue;
            }
            if edge.len() < 4 {
                return false;
            }
            let gain = |xs: &[f64]| sum_by(xs.len(), |i| xs[i].abs() - (xs[i] + shift).abs()) / xs.len() as f64;
            if physical
                && shift.abs() <= 1.
                && self.d.hdr().ri > 0
                && self.d.hdr().ri < geo.mcux
                && tail.len().min(below.len()) >= 8
                && [&edge[..tail.len()], &edge[tail.len()..]]
                    .iter()
                    .all(|part| (median64(part) + shift).abs() <= 0.5 * shift.abs() && gain(part) > 0.05 * shift.abs())
            {
                continue;
            }
            let benefit = gain(&edge);
            if physical
                && c.nrec() == 2
                && units.abs() == 1
                && edge.len() >= 8
                && c.delta.as_ref().unwrap().iter().filter(|&&v| v != 0).count() == 1
                && benefit >= 0.5 * shift.abs()
                && (c.g0() as usize..c.g_sync.unwrap() as usize)
                    .all(|g| sample_conflicts(&self.pix[g..g + 1], &self.qt[geo.blk_comp[g]])[0])
                && !self.shift_outside(c)
            {
                continue;
            }
            if (median64(&edge) + shift).abs() > 0.5 * shift.abs() || benefit < 0.2 * shift.abs() {
                return false;
            }
        }
        true
    }

    pub(crate) fn range_edit(&self, g: usize, raw: &[usize]) -> (Option<Cand>, i64) {
        let geo = self.geo();
        let m = (g / self.ns) as i64;
        if g + 1 >= self.iv_end_block(g) {
            return (None, 0);
        }
        let si = geo.blk_comp[g];
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        if !(0 < x && x < geo.bw[si] - 1 && 0 < y && y < geo.bh[si] - 1) {
            return (None, 0);
        }
        let (pool, coefs, count) = self.local_options(g, raw);
        if pool.is_empty() {
            return (None, count);
        }
        let q = &self.qt[si];
        let blocks: Vec<Block> = coefs.iter().map(|c| idct_block(c, q)).collect();
        let conflicts = sample_conflicts(&blocks, q);
        let ids: Vec<usize> = (0..blocks.len()).filter(|&i| !conflicts[i]).collect();
        if ids.is_empty() {
            return (None, count);
        }
        let mut trial: Vec<Block> = vec![self.pix[g]];
        trial.extend(ids.iter().map(|&i| blocks[i]));
        let (_, seam, texture) = self.local_costs(g, &trial[1..]);
        let clipping: Vec<f32> = trial
            .iter()
            .map(|b| {
                let s: f32 = sum_by(64, |i| {
                    let d = b[i] - b[i].clamp(-128.0, 127.0);
                    d * d
                });
                s.sqrt()
            })
            .collect();
        let mut cost: Vec<f32> = (0..trial.len()).map(|i| texture[i] + clipping[i]).collect();
        let order = argsort32(&cost[1..]);
        let mut i = order[0];
        if cost[0] - cost[i + 1] < 4.0 {
            return (None, count);
        }
        if order.len() > 1 && cost[order[1] + 1] - cost[i + 1] < 2.0 {
            let minimum = cost[i + 1];
            let order = argsort32(&texture[1..]);
            i = order[0];
            let seam_arg = argsort32(&seam[1..])[0];
            let seam_min = {
                let mut bi = 0;
                for j in 1..seam.len() - 1 {
                    if seam[1 + j] < seam[1 + bi] {
                        bi = j;
                    }
                }
                bi
            };
            let _ = seam_arg;
            if i != seam_min
                || seam[0] - seam[i + 1] < 4.0
                || texture[0] - texture[i + 1] < 4.0
                || texture[order[1] + 1] - texture[i + 1] < 2.0
                || cost[i + 1] - minimum >= 2.0
            {
                return (None, count);
            }
            cost = texture;
        }
        let (rb, bit) = pool[ids[i]];
        let mut best = self.eval_flip(rb, bit, (m, m + 1));
        if best.status != Status::Valid || best.g_sync != Some(g as i64 + 1) || best.shift != 0 || best.any_delta() {
            return (None, count);
        }
        best.score = Some((cost[i + 1] - cost[0]) as f64);
        best.why = "incompatible with eight-bit source samples".into();
        (Some(best), count)
    }
}
