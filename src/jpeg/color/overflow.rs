use super::*;

impl ColorScan<'_> {
    pub(super) fn overflow_slip(&self, excess: &[f32]) -> Edit {
        if self.periodic() || self.impossible_scan() {
            return (None, 0);
        }
        let mut clip = Vec::new();
        let mut groups = Vec::new();
        for m in 0..self.d.n {
            if !interior(m, self.geo()) {
                continue;
            }
            for slot in 0..self.ns - 2 {
                let g = m * self.ns + slot;
                let value = clip_norm(&self.pix[g]);
                if value >= 6. {
                    clip.push((g, value))
                }
            }
        }
        let mut ids: Vec<_> = (0..clip.len()).collect();
        largest(&mut ids, |i| clip[i].1, 64);
        groups.extend(ids.iter().map(|&i| clip[i].0));
        let mut ms: Vec<_> = (0..self.d.n).filter(|&m| excess[m] >= 6.).collect();
        largest(&mut ms, |m| excess[m], 32);
        for m in ms {
            groups.extend(m * self.ns..(m + 1) * self.ns);
        }
        groups.sort_unstable();
        groups.dedup();
        let mut best = None;
        let mut tries = 0;
        for g in groups {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coeff) = self.options(g, &mut tries);
            if pool.len() < 3 {
                continue;
            }
            let blocks = self.trials(g, &coeff);
            let (sides, _, joint) = self.local_costs(g, &blocks[1..]);
            let i = argmin(&joint);
            let margin = |a: &[f32]| second(a) - a[i];
            if i == 0 || joint[0] - joint[i] < 5. || margin(&joint) < 1. {
                continue;
            }
            let edge = gains(&sides, i);
            if sum32(&edge) < 2. || edge.iter().any(|&a| a < -1.5) || self.profile_recurs(g) {
                continue;
            }
            let tv: Vec<_> = blocks.iter().map(block_variation).collect();
            let act: Vec<_> = joint
                .iter()
                .zip(&sides)
                .map(|(&a, v)| a - sum32(v))
                .collect();
            if tv[0] - tv[i] < 64. || act[0] - act[i] < 0.5 {
                continue;
            }
            let rgb = self.clip_costs(g, &blocks, true);
            let coarse = self.clip_costs(g, &[blocks[0], blocks[i]], false);
            if coarse[1] > coarse[0] + 1.
                || rgb[i] >= rgb[0]
                || (rgb[0] - rgb[i] < 8. && (coarse[0] - coarse[1] < 8. || margin(&rgb) < 1.))
                || (margin(&act) < 0.5 && margin(&rgb) < 1.)
            {
                continue;
            }
            let jumps = self.jumps(g, &[blocks[0], blocks[i]]);
            let old = self.d.coef_block(g);
            let changed: Vec<_> = (0..64).filter(|&k| coeff[i - 1][k] != old[k]).collect();
            if changed.len() == 1 {
                let k = changed[0];
                if old[k] * coeff[i - 1][k] >= 0.
                    || margin(&tv) < 32.
                    || margin(&act) < 0.5
                    || margin(&joint) < 4.
                    || sum32(&edge) < 4.
                    || edge.iter().filter(|&&x| x > 0.).count() < 3
                    || jumps[0] - jumps[1] < 32.
                {
                    continue;
                }
            } else {
                if changed.len() < 3 || edge.iter().any(|&x| x < -1.) || jumps[0] - jumps[1] < 16. {
                    continue;
                }
                let supported = joint[0] - joint[i] >= 8.
                    && sum32(&edge) >= 6.
                    && edge.iter().filter(|&&x| x > 0.).count() >= 3
                    && jumps[0] - jumps[1] >= 32.;
                if !supported
                    && (self.geo().blk_comp[g] != 0
                        || margin(&tv) < 128.
                        || margin(&act) < 2.
                        || clip_norm(&blocks[0]) - clip_norm(&blocks[i]) < 12.)
                {
                    continue;
                }
            }
            if self.impossible_color(g, &blocks[i]) {
                continue;
            }
            if let Some(c) = self.eval_color(
                g,
                pool[i - 1],
                joint[0] - joint[i],
                "clipping, texture and boundary gains agree on a local correction",
            ) {
                if best.is_some() {
                    return (None, tries);
                }
                best = Some(c);
            }
        }
        (best, tries)
    }

    pub(super) fn sibling_magnitude(&self, excess: &[f32]) -> Edit {
        let (h, v, ns, geo) = (self.h, self.v, self.ns, self.geo());
        let q = &self.qt[0];
        if h * v == 1
            || q.iter().any(|&q| q <= 0.)
            || self.periodic()
            || !excess.iter().any(|&x| x >= 8.)
        {
            return (None, 0);
        }
        let mut first = vec![0i32; self.pix.len()];
        let mut best = None;
        let mut tries = 0;
        for (span, stride, mode, vertical) in [(h, 1, 8, false), (v, h, 1, true)] {
            if span != 2 {
                continue;
            }
            first.fill(0);
            for &a in &self.d.ac {
                if ZIGZAG[(a as usize >> 11) & 63] == mode {
                    first[(a >> 17) as usize] = (a & 2047) as i32 - 1024
                }
            }
            let mut suspects = Vec::new();
            for (g, &z) in first.iter().enumerate() {
                if z.abs() < 8 || g % ns >= h * v || excess[g / ns] < 8. {
                    continue;
                }
                let peer = if g % ns / stride % 2 != 0 {
                    g - stride
                } else {
                    g + stride
                };
                if self.d.dc[g] != self.d.dc[peer]
                    || z * first[peer] <= 0
                    || (z - first[peer]).abs() < 4
                {
                    continue;
                }
                let new = flip_magnitude(z);
                if (new - first[peer]).abs() <= 1 {
                    suspects.push((g, peer, new));
                    if suspects.len() > 32 {
                        break;
                    }
                }
            }
            if suspects.len() > 32 {
                continue;
            }
            for (g, peer, new) in suspects {
                let m = g / ns;
                let (y, x) = (m / geo.mcux, m % geo.mcux);
                if x == 0
                    || y == 0
                    || (x + 2) * h * 8 > geo.x
                    || (y + 2) * v * 8 > geo.y
                    || g + 1 >= self.iv_end_block(g)
                    || self.native_over(self.frame(m)) < 8.
                {
                    continue;
                }
                let peers: Vec<_> = (0..first.len())
                    .filter(|&p| {
                        p % ns < h * v
                            && self.d.dc[p] == self.d.dc[g]
                            && (first[p] - new).abs() <= 1
                    })
                    .take(257)
                    .collect();
                if !(3..=256).contains(&peers.len()) {
                    continue;
                }
                let mut target = self.d.coef_block(g);
                target[mode] = new as f32;
                let mut close = Vec::new();
                for p in peers {
                    let nearby = fdct(&self.pix[p]);
                    let dist = sum_by(64, |i| {
                        if i == mode {
                            0.
                        } else {
                            (nearby[i] - target[i] * q[i]).powi(2)
                        }
                    });
                    if dist.sqrt() <= 4. * q[mode] {
                        close.push(p);
                    }
                }
                if close.len() < 3 || !close.contains(&peer) || self.impossible_scan() {
                    continue;
                }
                let (pool, coeff) = self.options(g, &mut tries);
                let Some(i) = unique_match(&coeff, &target) else {
                    continue;
                };
                let blocks = self.trials(g, &coeff);
                let (_, seam, joint) = self.local_costs(g, &blocks[1..]);
                if [&seam, &joint]
                    .iter()
                    .any(|s| s[0] - s[i] < 6. || second(s) - s[i] < 2.)
                {
                    continue;
                }
                let across = (if vertical { ns * geo.mcux } else { ns }) - stride;
                let (left, right) = if peer < g {
                    (g - stride, g + across)
                } else {
                    (g - across, g + stride)
                };
                let measures: Vec<_> = blocks
                    .iter()
                    .map(|b| continuity(&self.pix[left], b, &self.pix[right], vertical))
                    .collect();
                if (0..2).any(|j| {
                    measures[i][j] >= second(&measures.iter().map(|a| a[j]).collect::<Vec<_>>())
                }) {
                    continue;
                }
                if self.native_over(&self.trial(g, &blocks[i])) != 0.
                    || outside8(&blocks[i])
                    || self.profile_recurs(g)
                {
                    continue;
                }
                if let Some(c) = self.eval_color(
                    g,
                    pool[i - 1],
                    joint[0] - joint[i],
                    "adjacent luma, repeated profiles and RGB limits agree",
                ) {
                    if best.is_some() {
                        return (None, tries);
                    }
                    best = Some(c);
                }
            }
        }
        (best, tries)
    }
}

fn continuity(a: &Block, b: &Block, c: &Block, vertical: bool) -> [f32; 2] {
    let pixel = |j: usize, k: usize| {
        let (block, x) = match k {
            0..=1 => (a, k + 6),
            2..=9 => (b, k - 2),
            _ => (c, k - 10),
        };
        block[if vertical { x * 8 + j } else { j * 8 + x }]
    };
    let jump = |j, k| pixel(j, k + 1) - pixel(j, k);
    [
        sum_by(88, |p| jump(p / 11, p % 11).abs()),
        sum_by(80, |p| {
            (jump(p / 10, p % 10 + 1) - jump(p / 10, p % 10)).abs()
        }),
    ]
}
