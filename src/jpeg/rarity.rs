use super::repair::{Cand, Repairer};
use super::scan::{dct_basis, Block};

struct Step {
    before: f64,
    after: f64,
    change: f64,
    louder: usize,
    rows: usize,
    typical: f64,
    beside: f64,
}

const MOST_RIVALS: usize = 3;
const MOST_LOUDER: usize = 10;

type Rim = [f32; 32];

fn rim(b: &Block) -> Rim {
    std::array::from_fn(|k| {
        let i = k % 8;
        let (edge, inner) = match k / 8 {
            0 => (i, 8 + i),
            1 => (56 + i, 48 + i),
            2 => (8 * i, 8 * i + 1),
            _ => (8 * i + 7, 8 * i + 6),
        };
        1.5 * b[edge] - 0.5 * b[inner]
    })
}

fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return 0.;
    }
    let mid = v.len() / 2;
    *v.select_nth_unstable_by(mid, f64::total_cmp).1
}

impl Repairer {
    pub(super) fn occurs_naturally(&self, c: &Cand) -> bool {
        if c.shift != 0 || c.g_sync.is_none() || self.breaks_eight_bits(c) {
            return false;
        }
        if c.any_delta() {
            return self.step_rarity(c).is_some_and(|s| {
                s.after > 0.3 * s.change
                    || s.before > -0.5 * s.change
                    || s.beside < -0.4 * s.change
                    || s.louder > MOST_LOUDER.max(s.rows / 20)
                    || s.before.abs() < 4. * s.typical.max(0.01)
            });
        }
        self.local_rivals(c).is_some_and(|rivals| rivals > MOST_RIVALS)
    }

    fn breaks_eight_bits(&self, c: &Cand) -> bool {
        let first = c.g0() as usize;
        let blocks: Vec<usize> = (first..first + c.nrec()).collect();
        let now: Vec<Block> = blocks.iter().map(|&g| self.pix[g]).collect();
        self.impossible_blocks(&blocks, &now) && !self.impossible_blocks(&blocks, &self.rec_pixels(c))
    }

    fn unit_rims(&self, si: usize) -> Vec<(Rim, f32)> {
        let basis = dct_basis();
        (1..64)
            .map(|k| {
                let q = self.qt[si][k];
                let shape: Block = std::array::from_fn(|p| basis[(p / 8) * 8 + k / 8] * basis[(p % 8) * 8 + k % 8] * q);
                let r = rim(&shape);
                (r, r.iter().map(|x| x * x).sum())
            })
            .collect()
    }

    fn local_rivals(&self, c: &Cand) -> Option<usize> {
        if c.shift != 0 || c.nrec() == 0 {
            return None;
        }
        let first = c.g0() as usize;
        let fixed = self.rec_pixels(c);
        let geo = self.geo();
        let mut target = None;
        for (i, block) in fixed.iter().enumerate() {
            let change: f32 = block.iter().zip(&self.pix[first + i]).map(|(a, b)| (a - b).powi(2)).sum();
            if target.is_none_or(|(_, most)| change > most) {
                target = Some((i, change));
            }
        }
        let (index, _) = target?;
        let site = first + index;
        let si = geo.blk_comp[site];
        let (w, h, grid) = self.comp_grid(si);
        let rims: Vec<Rim> = grid.iter().map(|&g| rim(&self.pix[g])).collect();
        let units = self.unit_rims(si);
        let gap = |x: usize, y: usize, own: &Rim| -> Rim {
            let other = |dx: i64, dy: i64, from: usize, i: usize| {
                let (u, v) = (x as i64 + dx, y as i64 + dy);
                if u < 0 || v < 0 || u >= w as i64 || v >= h as i64 {
                    None
                } else {
                    Some(rims[v as usize * w + u as usize][from * 8 + i])
                }
            };
            std::array::from_fn(|k| {
                let i = k % 8;
                let near = match k / 8 {
                    0 => other(0, -1, 1, i),
                    1 => other(0, 1, 0, i),
                    2 => other(-1, 0, 3, i),
                    _ => other(1, 0, 2, i),
                };
                near.map_or(0., |n| own[k] - n)
            })
        };
        let base = 32. * f64::from(self.noise_base(si)).powi(2) * 0.25;
        let weigh = |old: f64, new: f64| 16. * ((old + base) / (new + base)).ln();
        let energy = |e: &Rim| e.iter().map(|&x| f64::from(x * x)).sum::<f64>();
        let (sx, sy) = (geo.blk_bx[site], geo.blk_by[site]);
        let old = energy(&gap(sx, sy, &rims[sy * w + sx]));
        let new = energy(&gap(sx, sy, &rim(&fixed[index])));
        let evidence = weigh(old, new);
        let mut rivals = 0;
        for y in 0..h {
            for x in 0..w {
                if x.abs_diff(sx) <= 1 && y.abs_diff(sy) <= 1 {
                    continue;
                }
                let e = gap(x, y, &rims[y * w + x]);
                let whole = energy(&e);
                if weigh(whole, 0.) < evidence {
                    continue;
                }
                let mut gain = 0f64;
                for (shape, size) in &units {
                    let dot: f32 = e.iter().zip(shape).map(|(a, b)| a * b).sum();
                    let steps = (dot / size).round();
                    gain = gain.max(f64::from(steps * (2. * dot - steps * size)));
                }
                rivals += usize::from(weigh(whole, (whole - gain).max(0.)) >= evidence);
            }
        }
        Some(rivals)
    }

    fn step_rarity(&self, c: &Cand) -> Option<Step> {
        let delta = c.delta.as_ref()?;
        let geo = self.geo();
        let si = (0..delta.len()).filter(|&s| delta[s] != 0).max_by(|&a, &b| {
            (delta[a] as f32 * self.qdc[a]).abs().total_cmp(&(delta[b] as f32 * self.qdc[b]).abs())
        })?;
        let start = c.g_sync? as usize;
        let end = self.iv_end_block(c.g0() as usize);
        let (w, h, grid) = self.comp_grid(si);
        if h < 4 {
            return None;
        }
        let q = f64::from(self.qdc[si]);
        let level = |y: usize, x: usize| self.d.dc[grid[y * w + x]] as f64 * q;
        let moved = |y: usize, x: usize| (start..end).contains(&grid[y * w + x]);
        let bend = |y: usize, x: usize| {
            let step = level(y, x) - level(y - 1, x);
            let above = (y >= 2).then(|| level(y - 1, x) - level(y - 2, x));
            let below = (y + 1 < h).then(|| level(y + 1, x) - level(y, x));
            step - match (above, below) {
                (Some(a), Some(b)) => (a + b) / 2.,
                (a, b) => a.or(b).unwrap_or(0.),
            }
        };
        let change = delta[si] as f64 * q;
        let (mut old, mut new, mut beside) = (vec![], vec![], vec![]);
        for y in 1..h {
            let sign = (0..w).find_map(|x| {
                let (a, b) = (moved(y - 1, x), moved(y, x));
                (a != b).then_some(if b { change.signum() } else { -change.signum() })
            });
            for x in 0..w {
                let (a, b) = (moved(y - 1, x), moved(y, x));
                if a != b {
                    let v = bend(y, x);
                    let d = if b { change } else { -change };
                    old.push(v * d.signum());
                    new.push((v + d) * d.signum());
                } else if let Some(sign) = sign {
                    beside.push(bend(y, x) * sign);
                }
            }
        }
        if old.is_empty() || geo.bw[si] != w {
            return None;
        }
        let before = median(&mut old);
        let after = median(&mut new);
        let mut every: Vec<f64> = (1..h)
            .map(|y| median(&mut (0..w).map(|x| bend(y, x)).collect::<Vec<_>>()).abs())
            .collect();
        let louder = every.iter().filter(|&&v| v >= before.abs()).count();
        Some(Step {
            before,
            after,
            change: change.abs(),
            louder,
            rows: h - 1,
            typical: median(&mut every),
            beside: median(&mut beside),
        })
    }
}
