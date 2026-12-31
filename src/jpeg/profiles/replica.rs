use super::{leads, only_match, syncs};
use crate::jpeg::local::{activity, log1pf};
use crate::jpeg::repair::{borders, Cand, Repairer, Status};
use crate::jpeg::scan::{
    block_variation, dct_basis, idct_block, outside8, sample_conflicts, Block, ZIGZAG,
};
use crate::numpy::{mean32, mm8, sum32, sum_by};
use std::array::from_fn;
use std::sync::OnceLock;

type Tile = [f32; 16];
type Choice = (Option<Cand>, i64);

fn sums() -> &'static Block {
    static B: OnceLock<Block> = OnceLock::new();
    B.get_or_init(|| {
        let a = dct_basis();
        from_fn(|i| {
            if i >= 32 {
                0.0
            } else {
                let k = i / 8 * 16 + i % 8;
                a[k] + a[k + 8]
            }
        })
    })
}

fn reduce(b: &Block) -> Tile {
    from_fn(|j| {
        let k = j / 4 * 16 + j % 4 * 2;
        (b[k] + b[k + 1] + b[k + 8] + b[k + 9]) * 0.25
    })
}

fn quantized(c: &Block, q: &Block) -> Block {
    from_fn(|i| c[i] * q[i])
}

fn averaged(samples: &Block, transpose: bool) -> Tile {
    let b = sums();
    let p = mm8(&mm8(b, false, samples, false), false, b, true);
    from_fn(|i| {
        p[if transpose {
            i % 4 * 8 + i / 4
        } else {
            i / 4 * 8 + i % 4
        }] * 0.25
    })
}

fn model(tile: &Tile) -> Block {
    let b = sums();
    let z = from_fn(|i| {
        if i / 8 < 4 && i % 8 < 4 {
            tile[i / 8 * 4 + i % 8]
        } else {
            0.0
        }
    });
    mm8(&mm8(b, true, &z, false), false, b, false)
}

fn conflicts(c: &Block, q: &Block, slack: f32) -> (f32, bool) {
    static RATIOS: OnceLock<[f32; 3]> = OnceLock::new();
    let ratios = RATIOS
        .get_or_init(|| from_fn(|i| ((i + 1) as f64 * std::f64::consts::PI / 16.0).tan() as f32));
    let mut supported = false;
    let mut score = 0.0;
    for swapped in [false, true] {
        let at = |i: usize, j: usize| if swapped { j * 8 + i } else { i * 8 + j };
        let mut errors = [0.0; 24];
        for row in 0..8 {
            for (k, &r) in ratios.iter().enumerate() {
                let (a, b) = (at(row, k + 1), at(row, 7 - k));
                let low = c[a] * q[a] * r;
                let high = c[b] * q[b];
                let limit = (q[a] * r + q[b]) * 0.5 + slack * (1.0 + r);
                errors[row * 3 + k] = ((low + high).abs() - limit).max(0.0);
                supported |= low != 0.0 && high != 0.0;
            }
        }
        score += sum32(&errors);
        score += sum_by(8, |i| {
            let k = at(i, 4);
            (c[k] * q[k]).abs()
        });
    }
    (score, supported)
}

fn argmin(v: &[f32]) -> usize {
    v.iter()
        .enumerate()
        .min_by(|a, b| a.1.total_cmp(b.1))
        .unwrap()
        .0
}

fn spread(values: &[f32]) -> f32 {
    let lo = values.iter().copied().fold(f32::INFINITY, f32::min);
    let hi = values.iter().copied().fold(f32::NEG_INFINITY, f32::max);
    hi - lo
}

struct Grid {
    ids: Vec<usize>,
    stride: usize,
    width: usize,
    height: usize,
    transpose: bool,
}
impl Grid {
    fn new(r: &Repairer, crop: bool) -> Self {
        let (w, h, ids) = r.comp_grid(0);
        let geo = r.geo();
        let width = if crop { w.min(geo.x / 8) } else { w };
        let height = if crop { h.min(geo.y / 8) } else { h };
        Self {
            ids,
            stride: w,
            width,
            height,
            transpose: false,
        }
    }
    fn swap(&mut self) {
        self.transpose = !self.transpose;
        std::mem::swap(&mut self.width, &mut self.height);
    }
    fn at(&self, y: usize, x: usize) -> usize {
        self.ids[if self.transpose {
            x * self.stride + y
        } else {
            y * self.stride + x
        }]
    }
    fn inner(&self) -> impl Iterator<Item = (usize, usize, usize)> + '_ {
        (1..self.height.saturating_sub(1)).flat_map(move |y| {
            (1..self.width.saturating_sub(1)).map(move |x| (y, x, self.at(y, x)))
        })
    }
    fn neighbors(&self, y: usize, x: usize) -> [usize; 4] {
        [
            self.at(y - 1, x),
            self.at(y + 1, x),
            self.at(y, x - 1),
            self.at(y, x + 1),
        ]
    }
    fn area(&self, y: usize, x: usize) -> [usize; 9] {
        from_fn(|i| self.at(y + i / 3 - 1, x + i % 3 - 1))
    }
}

impl Repairer {
    pub(crate) fn replica_veto(&self, c: &Cand, planes: &[bool]) -> bool {
        if c.nrec() != 1 {
            return false;
        }
        let si = self.geo().blk_comp[c.g0() as usize];
        if !planes[si] {
            return false;
        }
        let mut coeff = [0.0; 64];
        for &a in &c.rec.ra {
            coeff[ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
        }
        conflicts(&coeff, &self.qt[si], 1.5).0 > 0.0
    }

    pub(crate) fn replicated_edit(&self) -> (Option<Cand>, i64, Vec<bool>) {
        let mut best: Option<Cand> = None;
        let mut tries = 0;
        let mut planes = vec![false; self.qt.len()];
        let mut dense = None;
        let mut raw = None;
        let a = dct_basis();
        for (si, q) in self.qt.iter().enumerate() {
            if q.iter().any(|&x| x <= 0.0) {
                continue;
            }
            let ids: Vec<_> = self
                .geo()
                .blk_comp
                .iter()
                .enumerate()
                .filter_map(|(g, &i)| (i == si).then_some(g))
                .collect();
            let n = ids.len().min(256);
            if n < 8 {
                continue;
            }
            let step = (ids.len() - 1) as f64 / (n - 1) as f64;
            let mut supported = 0;
            let mut bad = 0;
            for j in 0..n {
                let i = if j + 1 == n {
                    ids.len() - 1
                } else {
                    (j as f64 * step) as usize
                };
                let coef = mm8(&mm8(a, true, &self.pix[ids[i]], false), false, a, false);
                let probe = from_fn(|k| (coef[k] / q[k]).round_ties_even());
                let (err, ok) = conflicts(&probe, q, 1.5);
                supported += usize::from(ok);
                bad += usize::from(err != 0.0);
                if bad > 2 {
                    break;
                }
            }
            if bad > 2 || supported < 8 {
                continue;
            }
            let data = dense.get_or_insert_with(|| self.d.coef_array());
            let mut broken = Vec::new();
            let mut support = 0;
            for &g in &ids {
                let (err, ok) = conflicts(&data[g], q, 1.5);
                if err != 0.0 {
                    broken.push((g, err));
                    if broken.len() > 2 {
                        break;
                    }
                } else {
                    support += usize::from(ok);
                }
            }
            if broken.len() > 2 || support < 64 {
                continue;
            }
            planes[si] = true;
            for &(g, err) in &broken {
                let raw = raw.get_or_insert_with(|| self.raw_index());
                let (slip, count) = self.replica_slip(data, g, si, raw);
                tries += count;
                if slip || g + 1 >= self.iv_end_block(g) {
                    continue;
                }
                let (pool, candidates, count) = self.local_options(g, raw);
                tries += count;
                if pool.is_empty() {
                    continue;
                }
                let errors = |slack: f32| {
                    candidates
                        .iter()
                        .map(|c| conflicts(c, q, slack).0)
                        .collect::<Vec<_>>()
                };
                let mut scores = errors(1.5);
                if err >= 3.0 && scores.iter().filter(|&&x| x == 0.0).count() > 1 {
                    if ids.iter().any(|&j| {
                        !broken.iter().any(|&(b, _)| b == j)
                            && conflicts(&data[j], q, 0.25).0 != 0.0
                    }) {
                        continue;
                    }
                    scores = errors(0.25);
                }
                let mut hits = scores.iter().enumerate().filter(|(_, x)| **x == 0.0);
                let Some((i, _)) = hits.next() else {
                    continue;
                };
                if hits.next().is_some() {
                    continue;
                }
                let margin = scores
                    .iter()
                    .copied()
                    .filter(|&x| x > 0.0)
                    .fold(err, f32::min);
                if margin < 1.0 || best.as_ref().is_some_and(|b| margin as f64 <= -b.sc()) {
                    continue;
                }
                let m = (g / self.ns) as i64;
                let mut c = self.eval_flip(pool[i].0, pool[i].1, (m, m + 1));
                if syncs(&c, g) {
                    c.score = Some(-(margin as f64));
                    c.why = "restores the replicated-pixel DCT constraints".into();
                    best = Some(c);
                }
            }
        }
        if best.is_none() && planes[0] && !self.periodic() {
            let dense = dense.as_deref().unwrap();
            let raw = raw.get_or_insert_with(|| self.raw_index());
            let probes: [fn(&Repairer, &[Block], &[usize]) -> Choice; 5] = [
                Self::replica_magnitude,
                Self::replica_palette,
                Self::replica_ramp,
                Self::replica_mixed,
                Self::replica_gradient,
            ];
            for probe in probes {
                let (candidate, count) = probe(self, dense, raw);
                tries += count;
                if candidate.is_some() {
                    best = candidate;
                    break;
                }
            }
        }
        (best, tries, planes)
    }

    fn replica_slip(&self, dense: &[Block], g: usize, si: usize, raw: &[usize]) -> (bool, i64) {
        let comp = &self.geo().blk_comp;
        if g == 0
            || comp[g - 1] == si
            || dense[g - 1][1..].iter().all(|&x| x == 0.0)
            || g + 1 >= self.iv_end_block(g - 1)
        {
            return (false, 0);
        }
        let win = self.make_window(None, ((g - 1) / self.ns) as i64, (g / self.ns + 1) as i64);
        let limit = self.pending_blocks.replace(3);
        let mut tries = 0;
        let mut found = false;
        for p in self.d.blk_pos[g - 1]..self.d.blk_pos[g] {
            let mut c =
                self.eval_flip(self.d.start + raw[p as usize / 8], (p % 8) as u8, win.strip);
            tries += 1;
            let Some(delta) = &c.delta else {
                continue;
            };
            let stop = g - 1 + c.nrec();
            if c.status != Status::Valid
                || c.g0 != Some((g - 1) as i64)
                || c.shift != 0
                || delta[si] == 0
                || delta.iter().filter(|&&x| x != 0).count() != 1
                || !(2..=3).contains(&c.nrec())
                || c.g_sync != Some(stop as i64)
                || stop > comp.len()
                || comp[g..stop].iter().any(|&i| i != si)
            {
                continue;
            }
            let mut blocks = [[0.; 64]; 2];
            let mut prev = 0;
            let mut mismatch = false;
            for &a in &c.rec.ra {
                let j = (a >> 17) as usize;
                let k = ZIGZAG[((a >> 11) & 63) as usize];
                let value = ((a & 2047) - 1024) as f32;
                if j == g - 1 {
                    prev += 1;
                    mismatch |= dense[g - 1][k] != value;
                } else {
                    blocks[j - g][k] = value;
                }
            }
            if mismatch
                || prev >= dense[g - 1][1..].iter().filter(|&&x| x != 0.0).count()
                || blocks[..stop - g]
                    .iter()
                    .any(|b| conflicts(b, &self.qt[si], 1.5).0 > 0.0)
            {
                continue;
            }
            let step = delta[si].abs() as f64 * self.qdc[si] as f64;
            self.score(&mut c, &win, false);
            if c.sc() < -4.0 * self.geo().mcux as f64 * step {
                found = true;
                break;
            }
        }
        self.pending_blocks.set(limit);
        (found, tries)
    }
}

fn oriented(block: &Block, transpose: bool) -> Block {
    if transpose {
        from_fn(|i| block[(i % 8) * 8 + i / 8])
    } else {
        *block
    }
}

fn repeated_columns(row: &[Block], x: usize, delta: f32) -> bool {
    let b = sums();
    let mut mode: [f32; 4] = from_fn(|i| b[i * 8 + 1] * 0.5);
    let length = sum_by(4, |i| mode[i] * mode[i]).sqrt();
    let expected = (delta as f64 * length as f64) / 8.0f64.sqrt();
    for z in &mut mode {
        *z /= length;
    }
    let cols = 4 * row.len();
    let mut levels = Vec::with_capacity(cols);
    let mut residual: Vec<[f32; 4]> = Vec::with_capacity(cols);
    for block in row {
        let tile = reduce(block);
        for j in 0..4 {
            let level = sum_by(4, |i| tile[i * 4 + j] * mode[i]);
            levels.push(level);
            residual.push(from_fn(|i| tile[i * 4 + j] - level * mode[i]));
        }
    }
    for j in x * 4..x * 4 + 3 {
        let mut pairs = 0;
        let mut blocks = 0;
        let mut prev = None;
        let mut ok = true;
        for i in 0..cols - 1 {
            if i + 1 >= 4 * x && i < 4 * x + 4 {
                continue;
            }
            if sum_by(8, |k| {
                (residual[i + k % 2][k / 2] - residual[j + k % 2][k / 2]).powi(2)
            }) >= 8.0 * 6.25
            {
                continue;
            }
            pairs += 1;
            if prev != Some(i / 4) {
                blocks += 1;
                prev = Some(i / 4);
            }
            if (0..2).any(|k| {
                ((levels[i + k] - levels[j + k]) as f64 - expected).abs() >= expected.abs() / 3.0
            }) {
                ok = false;
                break;
            }
        }
        if ok && pairs >= 5 && blocks >= 3 {
            return true;
        }
    }
    false
}

fn edge_index(side: usize, offset: usize, depth: usize) -> usize {
    match side {
        0 => depth * 8 + offset,
        1 => (7 - depth) * 8 + offset,
        2 => offset * 8 + depth,
        _ => offset * 8 + 7 - depth,
    }
}

impl Repairer {
    fn replica_magnitude(&self, dense: &[Block], raw: &[usize]) -> Choice {
        let mut grid = Grid::new(self, false);
        let q = &self.qt[0];
        let (mut best, mut tries, mut suspects) = (None, 0, 0);
        for k in [8, 1] {
            if k == 1 {
                grid.swap();
            }
            let transpose = grid.transpose;
            for bit in 0..9 {
                let step = 1 << bit;
                if !(16.0..=64.0).contains(&(step as f32 * q[k])) {
                    continue;
                }
                for (y, x, g) in grid.inner() {
                    let value = dense[g][k] as i32;
                    if value.abs() < 2 * step {
                        continue;
                    }
                    let delta = (value.signum()
                        * if value.abs() & step != 0 { -step } else { step })
                        as f32;
                    let adj = grid
                        .neighbors(y, x)
                        .map(|j| oriented(&self.pix[j], transpose));
                    let cur = oriented(&self.pix[g], transpose);
                    let shift: Block =
                        from_fn(|i| delta * q[k] * dct_basis()[i / 8 * 8 + 1] / 8.0f32.sqrt());
                    let edge = borders(&cur);
                    let correction = borders(&shift);
                    let reference: [f32; 32] =
                        from_fn(|j| adj[j / 8][edge_index((j / 8) ^ 1, j % 8, 0)]);
                    let near: [f32; 32] =
                        from_fn(|j| adj[j / 8][edge_index((j / 8) ^ 1, j % 8, 1)]);
                    let scale: [f32; 32] = from_fn(|j| 2.0 + (reference[j] - near[j]).abs());
                    let gain: [f32; 4] = from_fn(|s| {
                        sum_by(8, |i| {
                            let j = s * 8 + i;
                            let err = edge[s][i] - reference[j];
                            log1pf(err.abs() / scale[j])
                                - log1pf((err + correction[s][i]).abs() / scale[j])
                        })
                    });
                    if sum32(&gain) <= 6.0
                        || gain.iter().filter(|&&z| z > 0.0).count() < 3
                        || gain.iter().any(|&z| z <= -2.0)
                        || g + 1 >= self.iv_end_block(g)
                    {
                        continue;
                    }
                    suspects += 1;
                    if suspects > 64 {
                        return (None, tries);
                    }
                    let row: Vec<_> = (0..grid.width)
                        .map(|j| oriented(&self.pix[grid.at(y, j)], transpose))
                        .collect();
                    if !repeated_columns(&row, x, delta * q[k]) {
                        continue;
                    }
                    let mut target = dense[g];
                    target[k] += delta;
                    if conflicts(&target, q, 0.25).0 > 0.0 {
                        continue;
                    }
                    let (pool, coeff, n) = self.local_options(g, raw);
                    tries += n;
                    if pool.len() < 2 {
                        continue;
                    }
                    let Some(index) = only_match(&coeff, &target) else {
                        continue;
                    };
                    let i = index + 1;
                    let mut trial = vec![cur];
                    trial.extend(coeff.iter().map(|b| oriented(&idct_block(b, q), transpose)));
                    let texture = activity(&trial);
                    let mut errors = Vec::new();
                    let mut seam = Vec::new();
                    let mut grad = Vec::new();
                    for b in trial {
                        let diff: [f32; 32] =
                            from_fn(|j| b[edge_index(j / 8, j % 8, 0)] - reference[j]);
                        errors.push(sum_by(32, |j| diff[j].abs()));
                        seam.push(sum_by(32, |j| log1pf(diff[j].abs() / scale[j])));
                        grad.push(sum_by(32, |j| {
                            let inner = b[edge_index(j / 8, j % 8, 1)];
                            let outer = b[edge_index(j / 8, j % 8, 0)];
                            let adj = diff[j] - 0.5 * (reference[j] - near[j] + inner - outer);
                            log1pf(adj.abs() / scale[j])
                        }));
                    }
                    let joint: Vec<_> = seam.iter().zip(texture).map(|(a, b)| a + b).collect();
                    if errors[0] - errors[i] < 50.0
                        || grad[0] - grad[i] < 6.0
                        || !leads(&errors, i, 20.0)
                        || !leads(&seam, i, 2.5)
                        || !leads(&grad, i, 1.0)
                        || !leads(&joint, i, 3.0)
                    {
                        continue;
                    }
                    let m = (g / self.ns) as i64;
                    let mut c = self.eval_flip(pool[index].0, pool[index].1, (m, m + 1));
                    if syncs(&c, g) {
                        if best.is_some() {
                            return (None, tries);
                        }
                        c.score = Some(-((seam[0] - seam[i]) as f64));
                        c.why = "restores first AC magnitude predicted by repeated columns".into();
                        best = Some(c);
                    }
                }
            }
        }
        (best, tries)
    }
}

fn strip_errors(choices: &[Block], q: &Block, levels: &[f32]) -> Vec<f32> {
    let mut errors = vec![f32::INFINITY; choices.len()];
    let slack: Block = from_fn(|k| q[k] * 0.5 + 0.25);
    for &level in levels {
        if !(-128.0..=127.0).contains(&level) {
            continue;
        }
        for (i, c) in choices.iter().enumerate() {
            let center = quantized(c, q);
            for side in 0..4 {
                let mut trial = center;
                let mut diff = [0.; 64];
                for _ in 0..12 {
                    let mut tile = averaged(&trial, false);
                    for (j, x) in tile.iter_mut().enumerate() {
                        let free = if side < 2 {
                            j / 4 == side * 3
                        } else {
                            j % 4 == (side - 2) * 3
                        };
                        *x = if free { x.clamp(-128.0, 127.0) } else { level };
                    }
                    let encoded = model(&tile);
                    diff = from_fn(|k| encoded[k] - center[k]);
                    trial = from_fn(|k| center[k] + diff[k].clamp(-slack[k], slack[k]));
                }
                let distance = sum_by(64, |k| (diff[k].abs() - slack[k]).max(0.0).powi(2)).sqrt();
                errors[i] = errors[i].min(distance);
            }
        }
    }
    errors
}

fn binary_errors(choices: &[Block], q: &Block, level: f32) -> Vec<f32> {
    let mut errors = vec![f32::INFINITY; choices.len()];
    if !(-128.0..=126.0).contains(&level) {
        return errors;
    }
    let targets: Vec<_> = choices.iter().map(|c| quantized(c, q)).collect();
    for mask in 0u32..65536 {
        if (8.0 * level + mask.count_ones() as f32 * 0.5 - targets[0][0]).abs() > q[0] * 0.5 + 0.251
        {
            continue;
        }
        let field = model(&from_fn(|k| level + ((mask >> k) & 1) as f32));
        for (i, target) in targets.iter().enumerate() {
            let mut excess = f32::NEG_INFINITY;
            for k in 0..64 {
                excess = excess.max((field[k] - target[k]).abs() - q[k] * 0.5);
                if excess >= errors[i] {
                    break;
                }
            }
            errors[i] = errors[i].min(excess);
        }
    }
    errors
}

impl Repairer {
    fn replica_palette(&self, dense: &[Block], raw: &[usize]) -> Choice {
        const AXES: [usize; 6] = [1, 2, 3, 8, 16, 24];
        let mut grid = Grid::new(self, false);
        let geo = self.geo();
        let (h, v) = if geo.ncomp > 1 {
            geo.hv[0]
        } else {
            (geo.hmax, geo.vmax)
        };
        grid.width = grid.width.min(geo.x * h / (8 * geo.hmax));
        grid.height = grid.height.min(geo.y * v / (8 * geo.vmax));
        let q = &self.qt[0];
        let mean = |j: usize| self.d.dc[j] as f32 * self.qdc[0];
        let mut count = vec![0; dense.len()];
        for &a in &self.d.ac {
            count[(a >> 17) as usize] += 1;
        }
        let mut sites = Vec::new();
        for (y, x, g) in grid.inner() {
            let adj = grid.neighbors(y, x);
            let strips = adj.iter().any(|&j| count[j] == 0)
                && AXES.iter().any(|&k| dense[g][k].abs() >= 2.0);
            let fraction = (mean(g) - mean(g).round_ties_even()).abs();
            let binary = (2..=6).contains(&count[g])
                && fraction > (q[0] * 0.5 + 0.25) / 8.0
                && adj.chunks_exact(2).any(|pair| {
                    pair.iter()
                        .all(|&j| (mean(j) - mean(g)).abs() <= 1.0 && count[j] <= 6)
                });
            if strips || binary {
                sites.push((g, adj, strips, binary));
            }
            if sites.len() > 1024 {
                return (None, 0);
            }
        }
        let (mut best, mut tries, mut exhaustive) = (None, 0, 0);
        for (g, adj, strips, binary) in sites {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (pool, coeff, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let pix: Vec<_> = coeff.iter().map(|b| idct_block(b, q)).collect();
            let (edges, _, joint) = self.local_costs(g, &pix);
            let seam: Vec<_> = edges.iter().map(|a| sum32(a)).collect();
            let i = argmin(&seam);
            let margin = seam[0] - seam[i];
            if i == 0
                || margin < 2.0
                || !leads(&seam, i, 1.0)
                || !leads(&joint, i, 1.0)
                || (0..4).filter(|&j| edges[0][j] - edges[i][j] > 0.25).count() < 3
            {
                continue;
            }
            let mut choices = vec![dense[g]];
            choices.extend(coeff);
            if conflicts(&choices[i], q, 0.25).0 > 0.0 {
                continue;
            }
            let changed: Vec<_> = (0..64)
                .filter(|&k| choices[0][k] != choices[i][k])
                .collect();
            if strips && changed.len() == 1 {
                let k = changed[0];
                if !AXES.contains(&k)
                    || choices[0][k] * choices[i][k] >= 0.0
                    || margin < 5.0
                    || !leads(&joint, i, 2.0)
                {
                    continue;
                }
                let tv: Vec<_> = std::iter::once(&self.pix[g])
                    .chain(&pix)
                    .map(block_variation)
                    .collect();
                if argmin(&tv) != i {
                    continue;
                }
                let mut levels: Vec<_> = adj
                    .iter()
                    .copied()
                    .filter(|&j| count[j] == 0)
                    .map(|j| mean(j).round_ties_even())
                    .collect();
                levels.sort_by(f32::total_cmp);
                levels.dedup();
                let error = strip_errors(&choices, q, &levels);
                if error[i] > 0.5 || error.iter().enumerate().any(|(j, &e)| j != i && e < 3.0) {
                    continue;
                }
            } else if binary && (2..=6).contains(&changed.len()) && choices.len() <= 32 {
                exhaustive += 1;
                if exhaustive > 4 {
                    return (None, tries);
                }
                let error = binary_errors(&choices, q, mean(g).floor());
                if error[i] > 1e-4 || error.iter().enumerate().any(|(j, &e)| j != i && e < 0.25) {
                    continue;
                }
            } else {
                continue;
            }
            let m = (g / self.ns) as i64;
            let mut c = self.eval_flip(pool[i - 1].0, pool[i - 1].1, (m, m + 1));
            if syncs(&c, g) {
                if best.is_some() {
                    return (None, tries);
                }
                c.score = Some(-(margin as f64));
                c.why = "restores a local palette on a replicated plane".into();
                best = Some(c);
            }
        }
        (best, tries)
    }
}

fn edge4(s: usize, k: usize, depth: usize) -> usize {
    match s {
        0 => 4 * depth + k,
        1 => (3 - depth) * 4 + k,
        2 => k * 4 + depth,
        _ => k * 4 + 3 - depth,
    }
}

fn rim(adj: &[Tile; 4], depth: usize) -> Tile {
    from_fn(|i| adj[i / 4][edge4((i / 4) ^ 1, i % 4, depth)])
}

fn mixed(c: &Block) -> bool {
    (9..64).any(|i| i % 8 != 0 && c[i] != 0.)
}

impl Repairer {
    fn replica_ramp(&self, dense: &[Block], raw: &[usize]) -> Choice {
        let mut grid = Grid::new(self, false);
        let (geo, q) = (self.geo(), &self.qt[0]);
        let (h, v) = if geo.ncomp == 1 {
            (geo.hmax, geo.vmax)
        } else {
            geo.hv[0]
        };
        let ratio = (std::f64::consts::PI / 16.).tan() as f32;
        let mut best = None;
        let mut tries = 0;
        for k in [8, 1] {
            if k == 1 {
                grid.swap();
            }
            let margin =
                |lo: f32, hi: f32| q[k * 7] * 0.5 - (hi * q[k * 7] + lo * q[k] * ratio).abs();
            let slack = q[k] * ratio * 0.5 + 0.25 * (1. + ratio);
            let targets: Vec<_> = grid
                .inner()
                .filter(|&(_, _, g)| {
                    let (lo, hi) = (dense[g][k], dense[g][k * 7]);
                    lo.abs() >= 4. && hi != 0. && (0.0..=slack).contains(&margin(lo, hi))
                })
                .take(257)
                .collect();
            if targets.len() > 256 {
                return (None, tries);
            }
            let tile = |b: &Block| averaged(&quantized(b, q), grid.transpose);
            for (y, x, g) in targets {
                let coeff = &dense[g];
                let value = coeff[k];
                if !mixed(coeff)
                    || value.abs() * q[k]
                        < 0.8 * sum_by(63, |j| (coeff[j + 1] * q[j + 1]).powi(2)).sqrt()
                    || ((geo.blk_bx[g] + 1) * 8 + 4) * geo.hmax > geo.x * h
                    || ((geo.blk_by[g] + 1) * 8 + 4) * geo.vmax > geo.y * v
                    || g + 1 >= self.iv_end_block(g)
                {
                    continue;
                }
                let area = grid.area(y, x).map(|j| tile(&dense[j]));
                let sign = -value.signum();
                let before = area[4].map(|x| x * sign);
                if (0..12).any(|j| before[j + 4] < before[j])
                    || (0..12).all(|j| before[j + 4].floor() >= before[j].ceil())
                {
                    continue;
                }
                let (pool, options, n) = self.local_options(g, raw);
                tries += n;
                if pool.len() < 2 {
                    continue;
                }
                let mut trial = vec![area[4]];
                trial.extend(options.iter().map(tile));
                let adj = [area[1], area[7], area[3], area[5]];
                let [a, b, c, e] = adj;
                let (reference, near) = (rim(&adj, 0), rim(&adj, 1));
                let mut error = Vec::new();
                let mut seam = Vec::new();
                let mut grad = Vec::new();
                for t in &trial {
                    let diff: Tile = from_fn(|j| (t[edge4(j / 4, j % 4, 0)] - reference[j]).abs());
                    error.push(sum32(&diff));
                    seam.push(sum_by(16, |j| log1pf(diff[j])));
                    grad.push(sum_by(16, |j| {
                        log1pf(diff[j] / (1. + (near[j] - reference[j]).abs()))
                    }));
                }
                let i = argmin(&error);
                if i == 0
                    || argmin(&grad) != i
                    || error[0] - error[i] < 4.
                    || !leads(&error, i, 1.)
                    || seam[0] - seam[i] < 1.
                    || !leads(&seam, i, 0.5)
                {
                    continue;
                }
                let next = &options[i - 1];
                if margin(next[k], coeff[7 * k]) < 2. * slack
                    || (0..64).filter(|&j| next[j] != coeff[j]).count() != 1
                    || (value - next[k]) * sign * q[k] < 8.
                    || conflicts(next, q, 0.25).0 > 0.
                {
                    continue;
                }
                let fixed = trial[i].map(|z| z * sign);
                let means: [f32; 4] = from_fn(|j| mean32(&fixed[4 * j..4 * j + 4]));
                let span = spread(&means);
                if (0..12).any(|j| fixed[j + 4].floor() <= fixed[j].ceil())
                    || fixed.chunks_exact(4).any(|row| spread(row) >= span / 4.)
                    || (0..4).filter(|&j| fixed[j] > sign * a[12 + j]).count() < 3
                    || (0..4).filter(|&j| fixed[j + 12] < sign * b[j]).count() < 3
                {
                    continue;
                }
                let corners = [
                    (0, [a[12], c[3], area[0][15]]),
                    (3, [a[15], e[0], area[2][12]]),
                    (12, [b[0], c[15], area[6][3]]),
                    (15, [b[3], e[12], area[8][0]]),
                ];
                if !corners.iter().any(|(j, neighbors)| {
                    spread(neighbors) < span / 4.
                        && neighbors
                            .iter()
                            .all(|&z| (z - trial[i][*j]).abs() > span / 2.)
                }) {
                    continue;
                }
                if sample_conflicts(&[idct_block(next, q)], q)[0] {
                    continue;
                }
                let m = (g / self.ns) as i64;
                let mut pick = self.eval_flip(pool[i - 1].0, pool[i - 1].1, (m, m + 1));
                if syncs(&pick, g) {
                    if best.is_some() {
                        return (None, tries);
                    }
                    pick.score = Some(-((error[0] - error[i]) as f64));
                    pick.why = "restores a replicated ramp at a corner".into();
                    best = Some(pick);
                }
            }
        }
        (best, tries)
    }
}

fn corner_support(pixels: &[Block; 9], trial: &Block) -> bool {
    let tiles = pixels.map(|b| reduce(&b));
    if spread(&tiles.map(|t| mean32(&t))) < 4. {
        return false;
    }
    let next = reduce(trial);
    let coords = |j: usize, i: usize| {
        (
            (4 * (j % 3) + i % 4) as f64 - 4.,
            (4 * (j / 3) + i / 4) as f64 - 4.,
        )
    };
    for (a, b) in [(1, 3), (1, 5), (7, 3), (7, 5)] {
        let neighbors = [a, b, a + b - 4];
        let sample = |j: usize| {
            let n = neighbors[j / 16];
            let i = j % 16;
            let (x, y) = coords(n, i);
            (x, y, tiles[n][i] as f64)
        };
        let mx = sum_by(48, |j| sample(j).0) / 48.;
        let my = sum_by(48, |j| sample(j).1) / 48.;
        let mz = sum_by(48, |j| sample(j).2) / 48.;
        let (mut xx, mut xy, mut yy, mut xz, mut yz) = (0., 0., 0., 0., 0.);
        for j in 0..48 {
            let (x, y, z) = sample(j);
            let (x, y, z) = (x - mx, y - my, z - mz);
            xx += x * x;
            xy += x * y;
            yy += y * y;
            xz += x * z;
            yz += y * z;
        }
        let det = xx * yy - xy * xy;
        let sx = (xz * yy - yz * xy) / det;
        let sy = (yz * xx - xz * xy) / det;
        let pred = |x: f64, y: f64| mz + (x - mx) * sx + (y - my) * sy;
        if sum_by(48, |j| {
            let (x, y, z) = sample(j);
            (pred(x, y) - z).powi(2)
        }) / 48.
            > 0.25
        {
            continue;
        }
        let edges = [if a == 1 { 0 } else { 1 }, if b == 3 { 2 } else { 3 }];
        let rms = |t: &Tile| {
            edges.map(|s| {
                sum_by(4, |k| {
                    let j = edge4(s, k, 0);
                    let (x, y) = coords(4, j);
                    (t[j] as f64 - pred(x, y)).powi(2)
                })
                .sqrt()
                    * 0.5
            })
        };
        let (p, q) = (rms(&tiles[4]), rms(&next));
        if q[0] < p[0]
            && q[1] < p[1]
            && q[0].min(q[1]) < 0.5
            && p[0].min(p[1]) - q[0].min(q[1]) > 0.25
        {
            return true;
        }
    }
    false
}

fn tile_variation(t: &Tile) -> f32 {
    sum_by(12, |i| (t[i + 4] - t[i]).abs())
        + sum_by(12, |i| {
            let j = i + i / 3;
            (t[j + 1] - t[j]).abs()
        })
}

fn mixed_vote(tile: &Tile, shift: &Tile, adj: &[Tile; 4]) -> bool {
    let (near, outer) = (rim(adj, 0), rim(adj, 1));
    for s in 0..4 {
        let err: [f32; 4] = from_fn(|i| tile[edge4(s, i, 0)] - near[s * 4 + i]);
        let change: [f32; 4] = from_fn(|i| shift[edge4(s, i, 0)]);
        let after: [f32; 4] = from_fn(|i| err[i] + change[i]);
        let std = |v: &[f32; 4]| {
            let mean = mean32(v);
            (sum_by(4, |j| (v[j] - mean).powi(2)) / 4.).sqrt()
        };
        if std(&err) - std(&after) <= 0.05
            || sum_by(4, |i| {
                (err[i] - (near[s * 4 + i] - outer[s * 4 + i])) * change[i]
            }) >= -0.5 * sum_by(4, |i| change[i] * change[i])
        {
            return false;
        }
    }
    tile_variation(&from_fn(|i| tile[i] + shift[i])) < tile_variation(tile)
}

impl Repairer {
    fn replica_mixed(&self, dense: &[Block], raw: &[usize]) -> Choice {
        let (geo, hdr) = (self.geo(), self.d.hdr());
        if geo.ncomp != 3
            || geo.hv[1..] != [(1, 1), (1, 1)]
            || !hdr.allow_ycbcr
            || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        {
            return (None, 0);
        }
        let grid = Grid::new(self, true);
        let mut main = 0;
        let mut sites = Vec::new();
        for (y, x, g) in grid.inner() {
            let stop = (g / self.ns + 1) * self.ns;
            if dense[stop - 2..stop]
                .iter()
                .any(|p| p[1..].iter().any(|&v| v != 0.))
            {
                continue;
            }
            main += 1;
            if main > 65536 {
                return (None, 0);
            }
            for k in 9..64 {
                if k % 8 != 0 && dense[g][k].abs() == 1. {
                    sites.push((y, x, g, k));
                    if sites.len() > 65536 {
                        return (None, 0);
                    }
                }
            }
        }
        let q = &self.qt[0];
        let (mut best, mut tries, mut checked) = (None, 0, 0);
        let b = sums().map(|x| x * 0.5);
        for (y, x, g, k) in sites {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let correction = -2. * dense[g][k] * q[k];
            let shift = from_fn(|i| correction * b[(i / 4) * 8 + k / 8] * b[(i % 4) * 8 + k % 8]);
            let adj = grid.neighbors(y, x).map(|j| reduce(&self.pix[j]));
            if !mixed_vote(&reduce(&self.pix[g]), &shift, &adj) {
                continue;
            }
            let mut target = dense[g];
            target[k] *= -1.;
            if conflicts(&target, q, 0.25).0 > 0. {
                continue;
            }
            checked += 1;
            if checked > 128 {
                return (None, tries);
            }
            let (pool, coeff, n) = self.local_options(g, raw);
            tries += n;
            if pool.len() < 2 {
                continue;
            }
            let Some(index) = only_match(&coeff, &target) else {
                continue;
            };
            let i = index + 1;
            let pixels: Vec<_> = coeff.iter().map(|v| idct_block(v, q)).collect();
            let (edges, _, joint) = self.local_costs(g, &pixels);
            let seam: Vec<_> = edges.iter().map(|a| sum32(a)).collect();
            if (0..4).any(|j| edges[0][j] - edges[i][j] < 0.4)
                || seam[0] - seam[i] < 2.
                || !leads(&seam, i, 1.)
                || !leads(&joint, i, 1.)
                || outside8(&pixels[index])
            {
                continue;
            }
            let neighborhood = grid.area(y, x).map(|j| self.pix[j]);
            if !corner_support(&neighborhood, &pixels[index]) {
                continue;
            }
            let m = (g / self.ns) as i64;
            let mut c = self.eval_flip(pool[index].0, pool[index].1, (m, m + 1));
            if syncs(&c, g) {
                if best.is_some() {
                    return (None, tries);
                }
                c.score = Some(-((seam[0] - seam[i]) as f64));
                c.why = "restores all four edge profiles of a repeated texture".into();
                best = Some(c);
            }
        }
        (best, tries)
    }
}

fn offsets<const N: usize>() -> Vec<[f32; N]> {
    let mut out = Vec::new();
    for mut mask in 0..3usize.pow((N - 1) as u32) {
        let mut levels = [0.; N];
        for i in 1..N {
            levels[i] = levels[i - 1] + (mask % 3) as f32 - 1.;
            mask /= 3;
        }
        if spread(&levels) <= 2. {
            out.push(levels);
        }
    }
    out
}

fn strip_fits(
    reference: &Tile,
    choices: &[Block],
    q: &Block,
    transpose: bool,
    reverse: bool,
) -> Vec<usize> {
    let mut fits = vec![0; choices.len()];
    let row = if transpose { 1 } else { 8 };
    let weights: [f32; 4] =
        from_fn(|j| sums()[(if reverse { 3 - j } else { j }) * 8 + 1] / 2.0f32.sqrt());
    let mut levels: Vec<_> = choices.iter().map(|b| b[row] * q[row]).collect();
    levels.sort_by(f32::total_cmp);
    levels.dedup();
    let dc = (choices[0][0] * q[0]) as f64;
    let avg = mean32(&reference[..12]) as f64;
    let columns = offsets::<4>();
    for rows in offsets::<3>() {
        for upper in &columns {
            let band: [f32; 12] = from_fn(|j| rows[j / 4] + upper[j % 4]);
            if spread(&band) > 2. {
                continue;
            }
            let top = (avg - sum32(&band) as f64 / 12.).round_ties_even();
            for lower in &columns {
                let contribution = (sum32(&band) + sum32(lower)) as f64 / 2.;
                for step in -1..=1 {
                    let high = top + step as f64;
                    let low = (dc - contribution - 6. * high) / 2.;
                    for adj in -2..=2 {
                        let bottom = low.round_ties_even() + adj as f64;
                        if (bottom - low).abs() > q[0] as f64 / 4. + 0.125 {
                            continue;
                        }
                        let tile: Tile = from_fn(|i| {
                            if i < 12 {
                                band[i] + high as f32
                            } else {
                                lower[i - 12] + bottom as f32
                            }
                        });
                        if tile.iter().any(|z| !(-128.0..=127.0).contains(z)) {
                            continue;
                        }
                        let ac = sum_by(4, |j| {
                            sum32(&tile[j * 4..j * 4 + 4]) as f64 * weights[j] as f64
                        });
                        if levels
                            .iter()
                            .all(|&level| (ac - level as f64).abs() > q[row] as f64 * 0.5 + 0.5)
                        {
                            continue;
                        }
                        let field: Block = from_fn(|i| {
                            let (y, x) = (i / 16, (i % 8) / 2);
                            let (y, x) = if transpose { (x, y) } else { (y, x) };
                            tile[4 * (if reverse { 3 - y } else { y }) + x]
                        });
                        let encoded = crate::jpeg::texture::jpeg_cycle(&field, q, true);
                        for (j, trial) in choices.iter().enumerate() {
                            if encoded == *trial {
                                fits[j] += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    fits
}

fn reversed(tile: Tile, reverse: bool) -> Tile {
    if reverse {
        from_fn(|j| tile[(3 - j / 4) * 4 + j % 4])
    } else {
        tile
    }
}

fn strip_costs(left: &Tile, center: &Tile, right: &Tile) -> [f32; 4] {
    let mut d2 = [0.0f32; 24];
    let mut d3 = [0.0f32; 20];
    for i in 0..4 {
        let j = 4 * i;
        let strip = [
            left[j + 2],
            left[j + 3],
            center[j],
            center[j + 1],
            center[j + 2],
            center[j + 3],
            right[j],
            right[j + 1],
        ];
        for k in 0..6 {
            d2[6 * i + k] = (strip[k + 2] - strip[k + 1]) - (strip[k + 1] - strip[k]);
        }
        for k in 0..5 {
            d3[5 * i + k] = d2[6 * i + k + 1] - d2[6 * i + k];
        }
    }
    [
        d2.iter().fold(0.0f32, |v, x| v.max(x.abs())),
        sum_by(24, |k| d2[k] * d2[k]),
        sum_by(20, |k| d3[k].abs()),
        sum_by(20, |k| d3[k] * d3[k]),
    ]
}

impl Repairer {
    fn replica_gradient(&self, dense: &[Block], raw: &[usize]) -> Choice {
        let q = &self.qt[0];
        if q[0] > 6. || q.iter().any(|&z| z <= 0.) {
            return (None, 0);
        }
        let mut grid = Grid::new(self, true);
        let (mut best, mut tries, mut checked) = (None, 0, 0);
        for transpose in [false, true] {
            if transpose {
                grid.swap();
            }
            let (row, col) = if transpose { (1, 8) } else { (8, 1) };
            let mut sites: Vec<_> = grid
                .inner()
                .filter(|&(_, _, g)| {
                    dense[g][row].abs() * q[row] >= 16.
                        && dense[g][2 * col].abs() == 1.
                        && dense[g][col].abs() >= 1.
                })
                .take(4097)
                .collect();
            if sites.len() > 4096 {
                return (None, tries);
            }
            sites.retain(|&(_, _, g)| !mixed(&dense[g]));
            if sites.len() > 256 {
                return (None, tries);
            }
            for (y, x, g) in sites {
                if g + 1 >= self.iv_end_block(g) {
                    continue;
                }
                let tile = |c: &Block| averaged(&quantized(c, q), transpose);
                let mut area = grid.area(y, x).map(|j| tile(&dense[j]));
                let profile: [f32; 4] = from_fn(|i| mean32(&area[4][i * 4..i * 4 + 4]));
                let reverse = (profile[1] - profile[0]).abs() > (profile[3] - profile[2]).abs();
                if reverse {
                    for i in 0..3 {
                        area.swap(i, i + 6);
                    }
                    area = area.map(|t| reversed(t, true));
                }
                let (top, bottom, left, right, before) =
                    (&area[1], &area[7], &area[3], &area[5], &area[4]);
                let jump = sum_by(4, |j| before[12 + j] - before[8 + j]) / 4.;
                if jump.abs() < 6.
                    || spread(&before[..12]) > 4.
                    || spread(&before[12..]) > 3.
                    || area[3..6].iter().any(|t| {
                        (mean32(&t[12..]) - mean32(&t[8..12]) - jump).abs() > jump.abs() / 2.
                    })
                    || spread(&top[12..]) > 3.
                    || (0..4).any(|j| {
                        (before[j] - top[12 + j]).abs() > 2.
                            || (bottom[j] - before[12 + j]) * jump.signum() < 2. * jump.abs()
                    })
                {
                    continue;
                }
                checked += 1;
                if checked > 4 {
                    return (None, tries);
                }
                let (pool, options, n) = self.local_options(g, raw);
                tries += n;
                let mut target = dense[g];
                target[2 * col] *= -1.;
                let Some(index) = only_match(&options, &target) else {
                    continue;
                };
                if conflicts(&target, q, 0.25).0 > 0. {
                    continue;
                }
                let side = (sum_by(8, |k| left[4 * (k / 2) + 2 + k % 2])
                    - sum_by(8, |k| right[4 * (k / 2) + k % 2]))
                    / 8.;
                if side * dense[g][col].signum() < 0.5 {
                    continue;
                }
                let mut choices = vec![dense[g]];
                choices.extend(options);
                let i = index + 1;
                let cost = |b: &Block| strip_costs(left, &reversed(tile(b), reverse), right);
                let optimum = cost(&choices[i]);
                if choices
                    .iter()
                    .enumerate()
                    .any(|(j, b)| j != i && cost(b).iter().zip(optimum).any(|(&z, low)| z <= low))
                {
                    continue;
                }
                let fits = strip_fits(before, &choices, q, transpose, reverse);
                if fits[i] != 1 || fits.iter().sum::<usize>() != 1 {
                    continue;
                }
                let m = (g / self.ns) as i64;
                let mut c = self.eval_flip(pool[index].0, pool[index].1, (m, m + 1));
                if syncs(&c, g) {
                    if best.is_some() {
                        return (None, tries);
                    }
                    c.score = Some(-(jump.abs() as f64));
                    c.why = "unique replicated integer shading along an edge".into();
                    best = Some(c);
                }
            }
        }
        (best, tries)
    }
}
