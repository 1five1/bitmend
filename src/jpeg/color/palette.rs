use super::*;
use std::collections::BTreeMap;
use std::sync::OnceLock;

fn wave(k: usize) -> &'static Block {
    static WAVES: OnceLock<[Block; 64]> = OnceLock::new();
    &WAVES.get_or_init(|| {
        from_fn(|i| {
            let mut mode = [0.; 64];
            mode[i] = 1.;
            idct(&mode)
        })
    })[k]
}

pub(super) fn shifted(b: &Block, k: usize, delta: f32) -> Block {
    let mode = wave(k);
    from_fn(|i| b[i] + delta * mode[i])
}

fn ac_symbols(r: &Repairer) -> impl Iterator<Item = (usize, usize, i32)> + '_ {
    r.d.ac.iter().filter_map(|&a| {
        let g = (a >> 17) as usize;
        let k = ZIGZAG[((a >> 11) & 63) as usize];
        let val = (a & 2047) as i32 - 1024;
        (val != 0).then_some((g, k, val))
    })
}

fn palette_fit(b: &Block, levels: &[f32], scale: f32) -> (f64, i32) {
    let distances: Block = from_fn(|i| {
        let k = levels.partition_point(|&z| z < b[i]);
        (b[i] - levels[k.saturating_sub(1)])
            .abs()
            .min((b[i] - levels[k.min(levels.len() - 1)]).abs())
    });
    (
        sum_by(64, |i| (distances[i] as f64 / scale as f64).ln_1p()),
        distances.iter().filter(|&&d| d < scale).count() as i32,
    )
}

fn drift(b: &Block, q: &Block, tone: Option<f32>) -> f32 {
    let error: Block = match tone {
        Some(t) => from_fn(|i| ((b[i] - t) * t.signum()).max(0.)),
        None => from_fn(|i| b[i].clamp(-128., 127.).round_ties_even() - b[i]),
    };
    let freq = fdct(&error);
    let allowance = if tone.is_some() { 0.25 } else { 0. };
    sum_by(64, |i| (freq[i].abs() - q[i] / 2. - allowance).max(0.))
}

fn edge_fit(
    reference: &Edges,
    prev: &Edges,
    before: &Block,
    after: &Block,
    floor: f32,
    mixed: bool,
    strong: bool,
) -> (bool, bool) {
    let outer = borders(before);
    let edited = borders(after);
    let noise: Edges = from_fn(|s| from_fn(|i| floor + (reference[s][i] - prev[s][i]).abs()));
    let edges: [f32; 4] = from_fn(|s| {
        sum_by(8, |i| {
            let r = reference[s][i];
            log1pf((outer[s][i] - r).abs() / noise[s][i])
                - log1pf((edited[s][i] - r).abs() / noise[s][i])
        })
    });
    let support = strong
        && sum32(&edges) >= 1.
        && edges.iter().all(|&z| z >= -0.5)
        && edges.iter().filter(|&&z| z > 0.).count() >= 3;
    if !mixed || edges.iter().any(|&z| z < 0.5) || sum32(&edges) < 4. {
        return (support, false);
    }
    let jump = |s: usize, block: &Block, edge: &Edges| -> [f32; 8] {
        from_fn(|i| {
            let inner = block[match s {
                0 => 8 + i,
                1 => 48 + i,
                2 => 8 * i + 1,
                _ => 8 * i + 6,
            }];
            let x = edge[s][i];
            let r = reference[s][i];
            x - r + 0.5 * (x - inner - r + prev[s][i])
        })
    };
    let fit = (0..4).all(|s| {
        let a = jump(s, before, &outer);
        let b = jump(s, after, &edited);
        let power = sum_by(8, |i| (b[i] - a[i]).powi(2) / noise[s][i]);
        let prediction = -sum_by(8, |i| a[i] * (b[i] - a[i]) / noise[s][i]);
        let error = sum_by(8, |i| b[i].powi(2) / noise[s][i]);
        (prediction - power).abs() < power * 0.5 && error <= power * 2.
    });
    (support || fit, fit)
}

impl ColorScan<'_> {
    pub(super) fn palette_sign(&self) -> Edit {
        if self.periodic() || self.qt.iter().flatten().any(|&q| q <= 0.) {
            return (None, 0);
        }
        let geo = self.geo();
        let mut palettes: [Vec<f32>; 3] = from_fn(|_| Vec::new());
        let flat = self.counts();
        let mut tone = None;
        for (si, &(bx, by)) in geo.hv.iter().enumerate() {
            let mut counts = BTreeMap::new();
            let mut whole = 0;
            let mut sample = 0;
            for g in 0..self.pix.len() {
                if geo.blk_comp[g] != si
                    || (geo.blk_bx[g] + 1) * 8 * self.h > geo.x * bx
                    || (geo.blk_by[g] + 1) * 8 * self.v > geo.y * by
                {
                    continue;
                }
                whole += 1;
                if flat[g] == 0 {
                    sample += 1;
                    *counts.entry(self.d.dc[g]).or_insert(0usize) += 1;
                }
            }
            if sample < 4 || sample * 8 < whole {
                continue;
            }
            let largest = *counts.values().max().unwrap();
            if si == 0 && largest * 4 >= whole {
                let (&level, _) = counts.iter().find(|&(_, n)| *n == largest).unwrap();
                tone = Some(level as f32 * self.qdc[0]);
            }
            if largest >= 4 && largest * 8 >= whole {
                palettes[si] = counts
                    .into_iter()
                    .filter(|&(_, n)| n >= 4.max(sample / 128))
                    .map(|(level, _)| level as f32 * self.qdc[si])
                    .collect();
            }
        }
        if palettes.iter().all(Vec::is_empty) {
            return (None, 0);
        }
        let overflow: Vec<_> = (0..self.d.n)
            .map(|m| {
                if interior(m, geo) {
                    self.native_over(self.frame(m))
                } else {
                    0.
                }
            })
            .collect();
        let mut suspects: BTreeMap<usize, BTreeMap<usize, f32>> = BTreeMap::new();
        let mut any = false;
        for (g, k, val) in ac_symbols(self) {
            let si = geo.blk_comp[g];
            if palettes[si].is_empty() || overflow[g / self.ns] < 8. {
                continue;
            }
            any = true;
            let new = flip_sign(val);
            let delta = (new - val) as f32 * self.qt[si][k];
            if delta.abs() < 40. || (k / 8).max(k % 8) < 3 {
                continue;
            }
            let old = &self.pix[g];
            let trial = shifted(old, k, delta);
            if block_variation(old) - block_variation(&trial) < 128.
                || overflow[g / self.ns] - self.native_over(&self.trial(g, &trial)) < 8.
            {
                continue;
            }
            suspects.entry(g).or_default().insert(k, new as f32);
            if suspects.len() > 64 {
                return (None, 0);
            }
        }
        if !any {
            return (None, 0);
        }
        let mut tries = 0;
        let mut best = None;
        for (g, allowed) in suspects {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coeff) = self.options(g, &mut tries);
            if pool.len() < 2 {
                continue;
            }
            let si = geo.blk_comp[g];
            let blocks = self.trials(g, &coeff);
            let tv: Vec<_> = blocks.iter().map(block_variation).collect();
            let i = argmin(&tv);
            if i == 0 || tv[0] - tv[i] < 128. || second(&tv) - tv[i] < 32. {
                continue;
            }
            let Some(k) = changed_mode(&self.d.coef_block(g), &coeff[i - 1]) else {
                continue;
            };
            if allowed.get(&k) != Some(&coeff[i - 1][k]) {
                continue;
            }
            let act = activity(&blocks);
            let (sides, _, joint) = self.local_costs(g, &blocks[1..]);
            let gain = gains(&sides, i);
            if act[0] - act[i] < 1.5
                || argmin(&act) != i
                || sum32(&gain) < 4.
                || gain.iter().filter(|&&z| z > 0.).count() < 3
                || gain.iter().any(|&z| z < -1.)
                || second(&joint) - joint[i] < 2.
            {
                continue;
            }
            let color = self.clip_costs(g, &blocks, true);
            if color[0] - color[i] < 8. || second(&color) - color[i] < 4. {
                continue;
            }
            let scale = (median32(&self.qt[si]) / 5.).max(1.);
            let fit: Vec<_> = blocks
                .iter()
                .map(|b| palette_fit(b, &palettes[si], scale))
                .collect();
            if fit[0].0 - fit[i].0 < 3.
                || fit[i].1 - fit[0].1 < 2
                || (0..fit.len()).any(|j| j != i && fit[j].1 >= fit[i].1)
                || self.profile_recurs(g)
                || self.impossible_color(g, &blocks[i])
            {
                continue;
            }
            if let Some(c) = self.eval_color(
                g,
                pool[i - 1],
                joint[0] - joint[i],
                "a sign reversal restores recurring tones, color limits and boundaries",
            ) {
                if best.is_some() {
                    return (None, tries);
                }
                best = Some(c);
            }
        }
        if best.is_none() && !palettes[0].is_empty() {
            let (pick, n) = self.palette_magnitude();
            best = pick;
            tries += n;
        }
        if best.is_none() {
            if let Some(t) = tone.filter(|t| t.abs() >= 96.) {
                let (pick, n) = self.field_sign(t);
                best = pick;
                tries += n;
            }
        }
        (best, tries)
    }

    fn palette_magnitude(&self) -> Edit {
        let q = &self.qt[0];
        let floor = (median32(q) / 8.).max(1.5);
        let mut suspects: BTreeMap<usize, BTreeMap<usize, (f32, bool)>> = BTreeMap::new();
        for (g, k, val) in ac_symbols(self) {
            if self.geo().blk_comp[g] != 0 || val.abs() < 2 || !interior(g / self.ns, self.geo()) {
                continue;
            }
            let new = flip_magnitude(val);
            let down = new.abs() < val.abs();
            let mixed = k / 8 != 0 && k % 8 != 0;
            let shift = (new - val) as f32 * q[k];
            if (!down && !mixed) || shift.abs() < 40. {
                continue;
            }
            let old = &self.pix[g];
            let trial = shifted(old, k, shift);
            let strong = down && block_variation(old) - block_variation(&trial) >= 96.;
            if !strong && !mixed {
                continue;
            }
            let (r, prev) = self.neighbors(g);
            let (good, fit) = edge_fit(&r, &prev, old, &trial, floor, mixed, strong);
            if good {
                suspects.entry(g).or_default().insert(k, (new as f32, fit));
                if suspects.len() > 64 {
                    return (None, 0);
                }
            }
        }
        let mut best = None;
        let mut tries = 0;
        for (g, allowed) in suspects {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coeff) = self.options(g, &mut tries);
            if pool.len() < 2 {
                continue;
            }
            let blocks = self.trials(g, &coeff);
            let tv: Vec<_> = blocks.iter().map(block_variation).collect();
            let (_, seam, joint) = self.local_costs(g, &blocks[1..]);
            let p = argmin(&seam);
            let old = self.d.coef_block(g);
            let gradient = p != 0
                && seam[0] - seam[p] >= 4.
                && second(&seam) - seam[p] >= 1.
                && joint[0] - joint[p] >= 4.
                && second(&joint) - joint[p] >= 1.
                && changed_mode(&old, &coeff[p - 1])
                    .is_some_and(|k| allowed.get(&k).is_some_and(|&(_, fit)| fit));
            let i = if gradient { p } else { argmin(&tv) };
            if !gradient && (i == 0 || tv[0] - tv[i] < 96. || second(&tv) - tv[i] < 16.) {
                continue;
            }
            let Some(k) = changed_mode(&old, &coeff[i - 1]) else {
                continue;
            };
            if allowed.get(&k).map(|v| v.0) != Some(coeff[i - 1][k]) {
                continue;
            }
            let act = activity(&blocks);
            if (!gradient && act[0] <= act[i]) || seam[0] - seam[i] < 1. || self.profile_recurs(g) {
                continue;
            }
            let color = self.clip_costs(g, &blocks, true);
            if gradient && color[i] > color[0] {
                continue;
            }
            if !gradient && color[0] - color[i] < 8. && !self.profile_recurs_block(g, &blocks[i]) {
                let clip: Vec<_> = blocks.iter().map(clip_norm).collect();
                let coarse = self.clip_costs(g, &[blocks[0], blocks[i]], false);
                if clip[0] - clip[i] < 8.
                    || [&clip, &color, &seam, &joint, &act]
                        .iter()
                        .any(|s| second(s) <= s[i])
                    || coarse[1] > coarse[0]
                {
                    continue;
                }
            }
            let edges = seam[0] - seam[i] >= 6.
                && second(&seam) - seam[i] >= 2.
                && second(&joint) - joint[i] >= 2.;
            if !edges && !gradient {
                if act[0] - act[i] < 1.5
                    || second(&act) - act[i] < 0.5
                    || second(&color) - color[i] < 4.
                {
                    continue;
                }
                let cost: Vec<_> = blocks.iter().map(|b| drift(b, q, None)).collect();
                if cost[0] - cost[i] < 8. || second(&cost) - cost[i] < 4. {
                    continue;
                }
            }
            if self.impossible_color(g, &blocks[i]) {
                continue;
            }
            let why = if gradient {
                "four gradients predict the amplitude correction"
            } else {
                "a magnitude correction restores a recurring tone or color limit"
            };
            if let Some(c) = self.eval_color(g, pool[i - 1], joint[0] - joint[i], why) {
                if best.is_some() {
                    return (None, tries);
                }
                best = Some(c);
            }
        }
        (best, tries)
    }
}

impl ColorScan<'_> {
    fn field_support(&self, g: usize, tone: f32) -> bool {
        let geo = self.geo();
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let mut local = 0;
        let mut support = 0;
        let flat = self.counts();
        for r in y.saturating_sub(4)..(y + 5).min(geo.y / 8) {
            for c in x.saturating_sub(4)..(x + 5).min(geo.x / 8) {
                let p = (r / self.v * geo.mcux + c / self.h) * self.ns
                    + r % self.v * self.h
                    + c % self.h;
                if flat[p] == 0 {
                    local += 1;
                    if (self.d.dc[p] as f32 * self.qdc[0] - tone).abs() <= 4. {
                        support += 1
                    }
                }
            }
        }
        support >= 20 && 4 * support >= 3 * local
    }

    fn field_sign(&self, tone: f32) -> Edit {
        let q = &self.qt[0];
        let distance = |b: &Block| sum_by(64, |k| (b[k] - tone).abs().min(20.));
        let error = |b: &Block| drift(b, q, Some(tone));
        let mut suspects: BTreeMap<usize, BTreeMap<usize, (f32, bool, bool)>> = BTreeMap::new();
        for (g, k, val) in ac_symbols(self) {
            if self.geo().blk_comp[g] != 0 || !interior(g / self.ns, self.geo()) {
                continue;
            }
            let new = flip_sign(val);
            let shift = (new - val) as f32 * q[k];
            if shift.abs() < 40. {
                continue;
            }
            let old = &self.pix[g];
            let trial = shifted(old, k, shift);
            let tv = block_variation(old) - block_variation(&trial);
            if tv <= 0. {
                continue;
            }
            let cut = clip_norm(old) - clip_norm(&trial);
            let bg = cut >= 2.
                && distance(old) - distance(&trial) >= 32.
                && error(old) - error(&trial) >= 12.;
            let axis = (k % 8 == 0 || k / 8 == 0) && tv >= 128. && cut > 0.;
            if bg || axis {
                suspects
                    .entry(g)
                    .or_default()
                    .insert(k, (new as f32, bg, axis));
                if suspects.len() > 64 {
                    return (None, 0);
                }
            }
        }
        let mut best = None;
        let mut tries = 0;
        for (g, allowed) in suspects {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coeff) = self.options(g, &mut tries);
            if pool.len() < 2 {
                continue;
            }
            let blocks = self.trials(g, &coeff);
            let (_, seam, joint) = self.local_costs(g, &blocks[1..]);
            let i = argmin(&joint);
            if i == 0
                || joint[0] - joint[i] < 1.5
                || second(&joint) - joint[i] < 0.2
                || seam[i] >= seam[0]
                || self.profile_recurs(g)
            {
                continue;
            }
            let Some(k) = changed_mode(&self.d.coef_block(g), &coeff[i - 1]) else {
                continue;
            };
            let Some(&(expected, mut bg, mut axis)) = allowed.get(&k) else {
                continue;
            };
            if coeff[i - 1][k] != expected {
                continue;
            }
            let jumps = self.jumps(g, &blocks);
            let act = activity(&blocks);
            if jumps[0] - jumps[i] < 12. || act[0] <= act[i] {
                continue;
            }
            let margin = |cost: &[f32]| second(cost) - cost[i];
            if bg {
                let start = (g / self.ns + 1) * self.ns - 2;
                let gray = (0..2).all(|j| {
                    self.counts()[start + j] == 0
                        && (self.d.dc[start + j] as f32 * self.qdc[1 + j]).abs() < 4.
                });
                bg = self.field_support(g, tone)
                    && margin(&blocks.iter().map(distance).collect::<Vec<_>>()) >= 8.
                    && margin(&blocks.iter().map(error).collect::<Vec<_>>()) >= 1.;
                if bg && (!gray || (k / 8 != 0 && k % 8 != 0)) {
                    bg = margin(&blocks.iter().map(block_variation).collect::<Vec<_>>()) >= 16.;
                } else if bg {
                    bg = 2. * (jumps[i] - jumps[argmin(&jumps)]) < jumps[0] - jumps[i];
                }
                if bg && !gray {
                    let offset = (if tone < 0. { -128. } else { 127. }) - tone;
                    let adjusted: Vec<Block> =
                        blocks.iter().map(|b| b.map(|z| z + offset)).collect();
                    let conflict = sample_conflicts(&adjusted, q);
                    bg = !conflict[i] && conflict.iter().filter(|&&v| !v).count() == 1;
                }
            }
            if axis {
                let costs = |order: usize| -> Vec<f32> {
                    blocks
                        .iter()
                        .map(|b| {
                            sum_by((8 - order) * 8, |p| {
                                let (idx, stride) = diff_index(p, k >= 8, order);
                                directional(b, idx, stride, order).abs()
                            })
                        })
                        .collect()
                };
                let first = costs(1);
                let curvature = costs(2);
                axis = curvature[0] - curvature[i] >= 64.
                    && act[0] - act[i] >= 1.5
                    && margin(&act) >= 0.5
                    && [&first, &curvature, &jumps]
                        .iter()
                        .all(|s| margin(s) >= 16.);
            }
            if !(bg || axis) {
                continue;
            }
            let color = self.clip_costs(g, &[blocks[0], blocks[i]], true);
            if color[0] - color[1] < 1. || self.impossible_color(g, &blocks[i]) {
                continue;
            }
            let why = if bg {
                "sign change restores the local background and its quantization"
            } else {
                "axial gradients and edge jumps select a sign change"
            };
            if let Some(c) = self.eval_color(g, pool[i - 1], joint[0] - joint[i], why) {
                if best.is_some() {
                    return (None, tries);
                }
                best = Some(c);
            }
        }
        (best, tries)
    }
}
