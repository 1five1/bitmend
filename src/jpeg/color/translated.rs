use super::*;

type Site = (usize, usize);
const RING: [Site; 12] = [
    (0, 0),
    (0, 4),
    (0, 8),
    (0, 12),
    (4, 0),
    (4, 12),
    (8, 0),
    (8, 12),
    (12, 0),
    (12, 4),
    (12, 8),
    (12, 12),
];

fn disjoint((y, x): Site, (a, b): Site) -> bool {
    (y / 8 > (a + 15) / 8 || (y + 15) / 8 < a / 8 || x / 8 > (b + 15) / 8 || (x + 15) / 8 < b / 8)
        && (y % 8 != a % 8 || x % 8 != b % 8)
}

fn three_peers(mut votes: Vec<(f32, Site)>) -> Option<[Site; 3]> {
    votes.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let mut peers = [(0, 0); 3];
    for peer in &mut peers {
        let &(cost, location) = votes.first()?;
        if votes.get(1).is_some_and(|(runner, _)| *runner == cost) {
            return None;
        }
        *peer = location;
        votes.retain(|&(_, p)| disjoint(p, location));
    }
    Some(peers)
}

impl Repairer {
    pub(crate) fn translated_color_edit(&self) -> Edit {
        self.color_scan()
            .filter(|s| s.h * s.v == 1 && s.geo().mcux.min(s.geo().mcuy) >= 3)
            .map_or((None, 0), |s| s.translated_color())
    }
}

impl ColorScan<'_> {
    fn translated_votes(&self, m: usize, si: usize, blocks: &[Block], pick: usize) -> bool {
        let geo = self.geo();
        let (h, w) = (geo.y, geo.x);
        let (y, x) = (8 * (m / geo.mcux) - 4, 8 * (m % geo.mcux) - 4);
        let at = |c: usize, r: usize, s: usize| {
            self.pix[(r / 8 * geo.mcux + s / 8) * 3 + c][r % 8 * 8 + s % 8]
        };
        let mut avg = vec![0f32; (h - 3) * w];
        for (r, row) in avg.chunks_exact_mut(w).enumerate() {
            for (s, z) in row.iter_mut().enumerate() {
                *z = at(0, r, s) + at(0, r + 1, s) + at(0, r + 2, s) + at(0, r + 3, s);
            }
            for s in 0..w - 3 {
                row[s] = (row[s] + row[s + 1] + row[s + 2] + row[s + 3]) / 16.;
            }
        }
        let ring = RING.map(|(a, b)| (a * w + b, avg[(y + a) * w + x + b]));
        let mut sites = Vec::new();
        for r in 0..h - 15 {
            for s in 0..w - 15 {
                let base = r * w + s;
                let mut cost = 0.;
                for &(k, z) in &ring {
                    cost += (avg[base + k] - z).powi(2);
                    if cost > 768. {
                        break;
                    }
                }
                if cost <= 768. {
                    sites.push((r, s));
                    if sites.len() > 4096 {
                        return false;
                    }
                }
            }
        }
        let mut votes = Vec::new();
        'site: for &(r, s) in &sites {
            if !disjoint((r, s), (y, x)) {
                continue;
            }
            let mut cost = 0.;
            for c in 0..3 {
                let error = sum_by(192, |p| {
                    let index = if p < 64 {
                        p
                    } else if p >= 128 {
                        p + 64
                    } else {
                        let column = (p - 64) % 8;
                        (4 + (p - 64) / 8) * 16 + if column < 4 { column } else { column + 8 }
                    };
                    let (u, v) = (index / 16, index % 16);
                    (at(c, r + u, s + v) - at(c, y + u, x + v)).powi(2)
                });
                let rms = (error / 192.).sqrt();
                if rms > 8. {
                    continue 'site;
                }
                cost += rms;
            }
            votes.push((cost, (r, s)));
        }
        let Some(peers) = three_peers(votes) else {
            return false;
        };
        for (r, s) in peers {
            let diff = |c: usize, b: &Block| {
                sum_by(64, |i| (b[i] - at(c, r + 4 + i / 8, s + 4 + i % 8)).powi(2)) / 64.
            };
            for c in [0, 3 - si] {
                if diff(c, &self.pix[3 * m + c]) > 144. {
                    return false;
                }
            }
            let err: Vec<_> = blocks.iter().map(|b| diff(si, b).sqrt()).collect();
            if err[0] - err[pick] < 1. || second(&err) - err[pick] < 0.25 {
                return false;
            }
        }
        true
    }

    pub(super) fn translated_color(&self) -> Edit {
        if self.qt.iter().flatten().any(|&q| q <= 0.) || self.periodic() {
            return (None, 0);
        }
        let geo = self.geo();
        let mut candidates = Vec::new();
        let counts = self.counts();
        let ids: Vec<_> = (1..geo.y / 8 - 1)
            .flat_map(|y| (1..geo.x / 8 - 1).map(move |x| y * geo.mcux + x))
            .filter(|&m| counts[3 * m..3 * m + 3].iter().all(|&n| n >= 8))
            .collect();
        for chunk in ids.chunks(2048) {
            let coefficients: Vec<Channels> = chunk
                .iter()
                .map(|&m| from_fn(|si| fdct(&self.pix[3 * m + si])))
                .collect();
            let quant: Vec<Channels> = coefficients
                .iter()
                .map(|f| from_fn(|c| from_fn(|k| (f[c][k] / self.qt[c][k]).round_ties_even())))
                .collect();
            for si in [1, 2] {
                for k in [1, 8] {
                    let q = self.qt[si][k] as f64;
                    for (j, &m) in chunk.iter().enumerate() {
                        let old = quant[j][si][k] as i32;
                        if old.abs() < 4 || (old.abs() as f64) * q < 48. {
                            continue;
                        }
                        let new = flip_magnitude(old);
                        if ((new - old).abs() as f64) * q < 24. {
                            continue;
                        }
                        let band = |c: usize, i: usize| {
                            if i == 0 || i == k {
                                0.
                            } else {
                                quant[j][c][i] as f64 * self.qt[c][i] as f64
                            }
                        };
                        let energy = sum_by(64, |i| band(si, i).powi(2));
                        if energy <= 1024. {
                            continue;
                        }
                        if ![0, 3 - si].iter().all(|&c| {
                            let power = sum_by(64, |i| band(c, i).powi(2));
                            let dot = sum_by(64, |i| band(si, i) * band(c, i));
                            let estimate = dot / power.max(1.) * coefficients[j][c][k] as f64;
                            power > 1024.
                                && dot * dot > 0.85 * power * energy
                                && (estimate - new as f64 * q).abs() <= q
                        }) {
                            continue;
                        }
                        let mut target = quant[j][si];
                        target[k] = new as f32;
                        candidates.push((m, si, target));
                        if candidates.len() > 32 {
                            return (None, 0);
                        }
                    }
                }
            }
        }

        let (mut tries, mut winner, mut searches) = (0, None, 0);
        for (m, si, target) in candidates {
            let g = 3 * m + si;
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let block = idct_block(&target, &self.qt[si]);
            let (sides, _, _) = self.local_costs(g, &[block]);
            let gain = gains(&sides, 1);
            if gain.iter().any(|&a| a <= 0.) || sum32(&gain) < 2. {
                continue;
            }
            if tries + self.d.blk_pos[g + 1] - self.d.blk_pos[g] > self.max_tries.min(32768) {
                return (None, tries);
            }
            let (pool, coeff) = self.options(g, &mut tries);
            let Some(i) = unique_match(&coeff, &target) else {
                continue;
            };
            let blocks = self.trials(g, &coeff);
            let (_, seam, _) = self.local_costs(g, &blocks[1..]);
            if seam[i] >= second(&seam) {
                continue;
            }
            let clip = self.clip_costs(g, &blocks, false);
            if clip[0] - clip[i] < 4.
                || second(&clip) - clip[i] < 0.5
                || sample_conflicts(&[block], &self.qt[si])[0]
                || self.conflict(&self.trial(g, &block))
            {
                continue;
            }
            searches += 1;
            if searches > 2 {
                return (None, tries);
            }
            if !self.translated_votes(m, si, &blocks, i) {
                continue;
            }
            if let Some(c) = self.eval_color(
                g,
                pool[i - 1],
                sum32(&gain),
                "translated copies and both other color planes agree on the amplitude",
            ) {
                if winner.is_some() {
                    return (None, tries);
                }
                winner = Some(c);
            }
        }
        (winner, tries)
    }
}
