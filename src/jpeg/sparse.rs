use super::local::activity;
use super::repair::{Cand, Repairer, Status};
use super::resize::solve;
use super::scan::{
    block_variation, dct_basis, idct_block, outside8, sample_conflicts, Block, ZIGZAG,
};
use super::translated::{rfft, transform};
use crate::numpy::{argsort32, mean32, median32, mm8, sum32, sum_by};
use std::collections::{BTreeMap, BTreeSet};

fn stddev(data: &[f32]) -> f32 {
    let mean = mean32(data);
    (sum_by(data.len(), |j| (data[j] - mean).powi(2)) / data.len() as f32).sqrt()
}
fn ordered(mut b: Block) -> Block {
    b.sort_unstable_by(f32::total_cmp);
    b
}
fn minimum(b: &[f32]) -> f32 {
    b.iter().copied().fold(f32::INFINITY, f32::min)
}
fn maximum(b: &[f32]) -> f32 {
    b.iter().copied().fold(f32::NEG_INFINITY, f32::max)
}
fn margin(cost: &[f32], i: usize) -> f32 {
    cost.iter()
        .enumerate()
        .filter_map(|(j, &v)| (j != i).then_some(v - cost[i]))
        .fold(f32::INFINITY, f32::min)
}
fn norm(b: &Block) -> f32 {
    sum_by(64, |j| b[j].powi(2)).sqrt()
}
fn deficit(b: &Block, floor: f32) -> f32 {
    sum_by(64, |j| (b[j] - floor).min(0.).powi(2)).sqrt()
}
fn sign_delta(v: f32) -> f32 {
    if v == 0. {
        return 0.;
    }
    -v.signum() * ((3 * (1 << (v.abs() as u32).ilog2()) - 1) as f32)
}
fn dct(p: &Block) -> Block {
    let a = dct_basis();
    mm8(&mm8(a, true, p, false), false, a, false)
}
fn idct(c: &Block) -> Block {
    idct_block(c, &[1.; 64])
}

fn neighbors(r: &Repairer, grid: &[usize], g: usize, radius: usize) -> Vec<usize> {
    let geo = r.geo();
    let (w, h) = (geo.bw[0], geo.bh[0]);
    let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
    let mut ids = Vec::new();
    for row in y.saturating_sub(radius)..=(y + radius).min(h - 1) {
        for col in x.saturating_sub(radius)..=(x + radius).min(w - 1) {
            let id = grid[row * w + col];
            if id != g {
                ids.push(id);
            }
        }
    }
    ids
}

fn strong_wave(input: &[f32], width: usize, height: usize) -> bool {
    let energy = sum_by(input.len(), |j| input[j] * input[j]);
    if energy < input.len() as f32 {
        return false;
    }
    let horizontal: Vec<_> = input
        .chunks_exact(width)
        .map(|row| rfft(row, 2 * width))
        .collect();
    let norm = |(x, y): (f32, f32)| x * x + y * y;
    for col in 1..width {
        let line: Vec<_> = horizontal.iter().map(|row| row[col]).collect();
        let power = transform(&line, 2 * height);
        let start = if col <= width / 4 { height / 4 + 1 } else { 1 };
        for y in start..height {
            let pair = norm(power[y]) + norm(power[2 * height - y]);
            if 2. * pair > input.len() as f32 * energy / 16. {
                return true;
            }
        }
    }
    false
}

impl Repairer {
    pub(crate) fn unreliable_background(&self, c: &Cand) -> bool {
        self.check_background(c, None)
    }

    fn check_background(&self, c: &Cand, remaining: Option<(f32, f32)>) -> bool {
        let Some(g) = c.g0.and_then(|g| usize::try_from(g).ok()) else {
            return false;
        };
        let geo = self.geo();
        if geo.blk_comp.get(g) != Some(&0)
            || c.g_sync != Some(g as i64 + 1)
            || c.shift != 0
            || c.any_delta()
            || sample_conflicts(&self.pix[g..=g], &self.qt[0])[0]
        {
            return false;
        }
        let (w, h, grid) = self.comp_grid(0);
        if remaining.is_none()
            && median32(
                &grid
                    .iter()
                    .map(|&id| self.d.dc[id] as f32 * self.qdc[0])
                    .collect::<Vec<_>>(),
            )
            .abs()
                < 112.
        {
            return false;
        }
        let ids = neighbors(self, &grid, g, 4);
        if ids.len() < 16 {
            return false;
        }
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let (x0, y0) = (x.saturating_sub(4), y.saturating_sub(4));
        let (width, height) = (8 * ((x + 5).min(w) - x0), 8 * ((y + 5).min(h) - y0));
        let mut field = vec![0.; width * height];
        let mut fractions = Vec::new();
        for k in ids {
            let block = &self.pix[k];
            if let Some((_, sign)) = remaining {
                let mean = mean32(block);
                let z = ordered(block.map(|v| sign * (v - mean)));
                fractions
                    .push(sum_by(8, |j| z[56 + j].powi(2)) / sum_by(64, |j| z[j].powi(2)).max(1.));
            }
            let med = median32(block);
            let limit = 2. * median32(&block.map(|v| (v - med).abs()));
            let clipped = block.map(|v| (v - med).clamp(-limit, limit));
            let mean = mean32(&clipped);
            let (bx, by) = ((geo.blk_bx[k] - x0) * 8, (geo.blk_by[k] - y0) * 8);
            for j in 0..64 {
                field[(by + j / 8) * width + bx + j % 8] = clipped[j] - mean;
            }
        }
        remaining.is_some_and(|(v, _)| v > median32(&fractions))
            || strong_wave(&field, width, height)
    }
}

struct Sparse<'a> {
    r: &'a Repairer,
    ids: Vec<usize>,
    grid: Vec<usize>,
    dense: Vec<Block>,
    clip: Vec<f32>,
    raw: &'a [usize],
    q: &'a Block,
    sign: f32,
    low: f32,
    mode: f32,
    tries: i64,
}

struct Options {
    edits: Vec<(usize, u8)>,
    coeff: Vec<Block>,
    pixels: Vec<Block>,
}
impl Options {
    fn matching(&self, target: Block) -> Option<usize> {
        let mut iter = self
            .coeff
            .iter()
            .enumerate()
            .skip(1)
            .filter(|(_, v)| **v == target);
        let (i, _) = iter.next()?;
        iter.next().is_none().then_some(i)
    }
    fn changed(&self, i: usize) -> Vec<usize> {
        (0..64)
            .filter(|&j| self.coeff[i][j] != self.coeff[0][j])
            .collect()
    }
}

struct Fit {
    clip: f32,
    base: f32,
    excess: f32,
    tail: f32,
    adjusted: Block,
}
impl Fit {
    fn score(&self) -> f32 {
        self.clip + self.base + 2. * self.excess + self.tail
    }
}

impl Repairer {
    pub(crate) fn sparse_edit(&self) -> (Option<Cand>, i64) {
        let Some(mut scan) = Sparse::new(self) else {
            return (None, 0);
        };
        let edit = scan.find().filter(|c| scan.consistent(c));
        (edit, scan.tries)
    }
}

impl<'a> Sparse<'a> {
    fn new(r: &'a Repairer) -> Option<Self> {
        let ids: Vec<_> = (0..r.pix.len())
            .filter(|&g| r.geo().blk_comp[g] == 0)
            .collect();
        if ids.is_empty() {
            return None;
        }
        let mut histogram = BTreeMap::new();
        for &g in &ids {
            *histogram.entry(r.d.dc[g]).or_insert(0usize) += 1;
        }
        let level = histogram.into_iter().rev().max_by_key(|&(_, n)| n)?.0;
        let sign = if level <= 0 { 1. } else { -1. };
        let low = if sign > 0. { -128. } else { -127. };
        let mode = sign * level as f32 * r.qdc[0];
        if !(0.0..=8.0).contains(&(mode - low)) {
            return None;
        }
        let mut textured = vec![false; r.pix.len()];
        for &a in &r.d.ac {
            textured[(a >> 17) as usize] = true;
        }
        let (mut near, mut texture, mut far) = (0usize, 0usize, 0usize);
        for &g in &ids {
            let diff = sign * (r.d.dc[g] - level) as f32 * r.qdc[0];
            if diff.abs() <= 8. {
                near += 1;
                texture += usize::from(textured[g]);
            }
            if diff > 8. {
                far += 1;
            }
        }
        if 2 * near < ids.len()
            || 2 * texture < near
            || 100 * texture > 98 * near
            || far < 8.max(ids.len() / 100)
        {
            return None;
        }
        let clip = ids
            .iter()
            .map(|&g| deficit(&r.pix[g].map(|v| v * sign), low))
            .collect();
        let (_, _, grid) = r.comp_grid(0);
        Some(Self {
            r,
            ids,
            grid,
            dense: r.d.coef_array(),
            clip,
            raw: r.raw_index(),
            q: &r.qt[0],
            sign,
            low,
            mode,
            tries: 0,
        })
    }
    fn interior(&self, g: usize) -> bool {
        let geo = self.r.geo();
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        x > 0 && y > 0 && x + 1 < geo.bw[0] && y + 1 < geo.bh[0]
    }
    fn real_neighbors(&self, g: usize, extra: usize) -> bool {
        let geo = self.r.geo();
        let (h, v) = if geo.ncomp > 1 {
            geo.hv[0]
        } else {
            (geo.hmax, geo.vmax)
        };
        ((geo.blk_bx[g] + 1) * 8 + extra) * geo.hmax < geo.x * h
            && ((geo.blk_by[g] + 1) * 8 + extra) * geo.vmax < geo.y * v
    }
    fn options(&mut self, g: usize) -> Option<Options> {
        if g + 1 >= self.r.iv_end_block(g) {
            return None;
        }
        let (edits, mut coeff, n) = self.r.local_options(g, &self.raw);
        self.tries += n;
        if edits.len() < 2 {
            return None;
        }
        coeff.insert(0, self.dense[g]);
        let pixels = coeff.iter().map(|b| idct_block(b, self.q)).collect();
        Some(Options {
            edits,
            coeff,
            pixels,
        })
    }
    fn candidate(&self, g: usize, edit: (usize, u8), gain: f32, why: &str) -> Option<Cand> {
        let m = (g / self.r.ns) as i64;
        let mut c = self.r.eval_flip(edit.0, edit.1, (m, m + 1));
        if c.status != Status::Valid
            || c.g_sync != Some(g as i64 + 1)
            || c.shift != 0
            || c.any_delta()
        {
            return None;
        }
        c.score = Some(-(gain as f64));
        c.why = why.into();
        Some(c)
    }
    fn norm_pixels(&self, g: usize) -> Block {
        self.r.pix[g].map(|v| self.sign * v)
    }
    fn center(&self, b: &Block) -> Block {
        std::array::from_fn(|j| self.sign * self.q[j] * b[j])
    }
    fn nearby(&self, g: usize, radius: usize) -> Vec<usize> {
        neighbors(self.r, &self.grid, g, radius)
    }

    fn fit(&self, coeff: &Block, shrink: f32) -> Fit {
        let center = self.center(coeff);
        let mut p = idct(&center);
        let clip = deficit(&p, self.low);
        let base = deficit(&p, self.mode);
        for _ in 0..3 {
            let estimate = p.map(|x| {
                let d = x - self.mode;
                (self.mode + (d.abs() - shrink).max(0.).copysign(d))
                    .clamp(self.low, self.low + 255.)
            });
            let target = dct(&estimate);
            let corrected = std::array::from_fn(|k| {
                let limit = self.q[k] * 0.5 + 0.2;
                center[k] + (target[k] - center[k]).clamp(-limit, limit)
            });
            p = idct(&corrected);
        }
        Fit {
            clip,
            base,
            excess: deficit(&p, self.low),
            tail: deficit(&p, self.mode),
            adjusted: p,
        }
    }

    fn corroborated(&self, g: usize, i: usize, pool: &Options, fit: &[Fit], lead: f32) -> bool {
        if lead < 0.5
            || pool.changed(i).len() < 2
            || fit[0].excess < 1.
            || fit[i].excess > 0.5
            || fit[0].tail - fit[i].tail < 3.
            || !self.interior(g)
        {
            return false;
        }
        let (sides, _, _) = self.r.local_costs(g, &pool.pixels[1..]);
        let gain: [f32; 4] = std::array::from_fn(|j| sides[0][j] - sides[i][j]);
        let act = activity(&pool.pixels);
        let tv: Vec<_> = pool.pixels.iter().map(block_variation).collect();
        if sum32(&gain) <= 0.
            || gain.iter().filter(|&&x| x > 0.).count() < 3
            || act[i] >= act[0]
            || tv[i] >= tv[0]
        {
            return false;
        }
        if lead >= 6. && fit[i].tail <= 0.5 {
            return true;
        }
        let edge: Vec<_> = sides.iter().map(|s| sum32(s)).collect();
        fit[i].clip <= 0.5
            && fit[0].excess >= 2.5
            && minimum(&gain) > 0.
            && [&act, &tv, &edge].iter().all(|c| argsort32(c)[0] == i)
    }

    fn find(&mut self) -> Option<Cand> {
        let shrink = (median32(self.q) / 6.).max(2.);
        let active: Vec<_> = self
            .ids
            .iter()
            .zip(&self.clip)
            .filter_map(|(&g, &v)| (v > 3.).then_some(g))
            .collect();
        if active.is_empty() {
            return self.raised_floor();
        }
        let fit: Vec<_> = active
            .iter()
            .map(|&g| self.fit(&self.dense[g], shrink).excess)
            .collect();
        let ranked: Vec<_> = argsort32(&fit)
            .into_iter()
            .rev()
            .take(64)
            .map(|i| active[i])
            .collect();
        let mut primary: BTreeSet<_> = ranked.iter().copied().take(32).collect();
        primary.extend(
            argsort32(&self.clip)
                .into_iter()
                .rev()
                .take(24)
                .map(|i| self.ids[i]),
        );
        let mut suspects = primary.clone();
        suspects.extend(ranked);
        let mut best: Option<Cand> = None;
        let mut remaining = 0.;
        for g in suspects {
            let Some(pool) = self.options(g) else {
                continue;
            };
            let fit: Vec<_> = pool.coeff.iter().map(|b| self.fit(b, shrink)).collect();
            let scores: Vec<_> = fit.iter().map(Fit::score).collect();
            let order = argsort32(&scores);
            let i = order[0];
            let lead = scores[order[1]] - scores[i];
            let (a, b) = (&fit[0], &fit[i]);
            if i == 0
                || b.tail > 0.75 * a.tail
                || lead < 0.5
                || a.clip - b.clip < 3.
                || a.base - b.base < 2.
                || fit
                    .iter()
                    .any(|f| b.clip > f.clip || b.base > f.base || b.tail > f.tail)
            {
                continue;
            }
            let mut clear = lead >= 3.
                && a.tail - b.tail >= 3.
                && ((a.excess >= 2.5 && b.excess <= 1.)
                    || (lead >= 6. && a.clip >= 4. && b.clip <= 0.5 && b.base <= a.base / 2.));
            let marginal = !primary.contains(&g) || lead < 1.;
            if marginal || !clear {
                let supported = self.corroborated(g, i, &pool, &fit, lead);
                if marginal && !supported {
                    continue;
                }
                clear |= supported;
            }
            if !clear {
                if (a.clip - b.clip).min(a.base - b.base) < 8. {
                    continue;
                }
                let before: Vec<_> = pool
                    .pixels
                    .iter()
                    .map(|p| stddev(&ordered_levels(p, self.sign)[..48]))
                    .collect();
                let after: Vec<_> = fit
                    .iter()
                    .map(|f| stddev(&ordered(f.adjusted)[..48]))
                    .collect();
                if argsort32(&before)[0] != i
                    || after[i] > 1.
                    || after[i] > after[0] / 2.
                    || margin(&after, i) < 0.1
                {
                    continue;
                }
            }
            let gain = scores[0] - scores[i];
            if gain < 14.
                || best.as_ref().is_some_and(|c| gain as f64 <= -c.sc())
                || sample_conflicts(&pool.pixels[i..=i], self.q)[0]
            {
                continue;
            }
            if let Some(c) = self.candidate(
                g,
                pool.edits[i - 1],
                gain,
                "restores a sparse background within the quantization intervals",
            ) {
                best = Some(c);
                remaining = (b.clip / a.clip + b.tail / a.tail.max(0.5)) / 2.;
            }
        }
        if let Some(c) = best {
            return (!self.r.check_background(&c, Some((remaining, self.sign)))).then_some(c);
        }
        self.raised_floor()
            .or_else(|| self.tail_edit())
            .or_else(|| self.chroma_floor())
            .or_else(|| self.pulse_sign())
            .or_else(|| self.points())
            .or_else(|| self.axial(false))
            .or_else(|| self.axial(true))
    }

    fn consistent(&self, c: &Cand) -> bool {
        let g = c.g0() as usize;
        let sign = if median32(
            &self
                .ids
                .iter()
                .map(|&k| self.r.d.dc[k] as f32)
                .collect::<Vec<_>>(),
        ) <= 0.
        {
            1.
        } else {
            -1.
        };
        let low = if sign > 0. { -128. } else { -127. };
        let clipped = minimum(&self.r.pix[g].map(|v| v * sign)) < low;
        let near = self.nearby(g, 1);
        let mut coeff = [0.; 64];
        coeff[0] = c.rec.rd[0] as f32;
        for &ac in &c.rec.ra {
            coeff[ZIGZAG[((ac >> 11) & 63) as usize]] = ((ac & 2047) - 1024) as f32;
        }
        let changed = (0..64).filter(|&k| self.dense[g][k] != coeff[k]).count();
        let levels: Vec<_> = near
            .iter()
            .map(|&k| ordered_levels(&self.r.pix[k], sign)[16])
            .collect();
        if !near.is_empty() && stddev(&levels) > 8. && (clipped || changed > 1) {
            return false;
        }
        if (!clipped && changed == 1) || (clipped && changed < 6) {
            let fixed = idct_block(&coeff, self.q);
            let (_, seam, _) = self.r.local_costs(g, &[fixed]);
            if clipped {
                if near.len() < 5
                    || seam[1] + 0.5 > seam[0]
                    || block_variation(&self.r.pix[g]) - block_variation(&fixed) < 8.
                {
                    return false;
                }
            } else if seam[1] > seam[0] + 2. {
                return false;
            }
        }
        true
    }

    fn raised_floor(&mut self) -> Option<Cand> {
        let eligible: Vec<_> = self
            .ids
            .iter()
            .copied()
            .zip(self.clip.iter().copied())
            .filter(|&(_, v)| v >= 2.)
            .collect();
        let priority: Vec<_> = eligible
            .iter()
            .map(|&(g, v)| v * (self.sign * median32(&self.r.pix[g]) - self.low).max(0.))
            .collect();
        for j in argsort32(&priority).into_iter().rev().take(8) {
            let g = eligible[j].0;
            if !self.interior(g) {
                continue;
            }
            let floor = median32(
                &self
                    .nearby(g, 1)
                    .iter()
                    .map(|&k| ordered(self.norm_pixels(k))[16])
                    .collect::<Vec<_>>(),
            );
            if floor - self.low < 4. {
                continue;
            }
            let Some(pool) = self.options(g) else {
                continue;
            };
            let (samples, def, spread) = floor_deficits(&pool, self.sign, floor);
            let i = argsort32(&def)[0];
            if i == 0
                || def[0] - def[i] < 10.
                || margin(&def, i) < 6.
                || spread[0] - spread[i] < 2.
                || margin(&spread, i) < 1.
                || minimum(&samples[i]) < self.low
                || sample_conflicts(&pool.pixels[i..=i], self.q)[0]
            {
                continue;
            }
            if let Some(c) = self.candidate(
                g,
                pool.edits[i - 1],
                def[0] - def[i],
                "restores a locally consistent background above the sample limit",
            ) {
                return Some(c);
            }
        }
        None
    }
}

fn ordered_levels(b: &Block, sign: f32) -> Block {
    ordered(b.map(|v| sign * v))
}

fn floor_deficits(pool: &Options, sign: f32, floor: f32) -> (Vec<Block>, Vec<f32>, Vec<f32>) {
    let samples: Vec<_> = pool.pixels.iter().map(|b| b.map(|v| v * sign)).collect();
    let def = samples.iter().map(|p| deficit(p, floor)).collect();
    let spread = samples.iter().map(|&p| stddev(&ordered(p)[..48])).collect();
    (samples, def, spread)
}

fn line_at(p: &Block, column: bool, j: usize) -> [f32; 8] {
    std::array::from_fn(|i| p[if column { i * 8 + j } else { j * 8 + i }])
}
fn floor_lines(p: &Block, column: bool, count: usize) -> [f32; 8] {
    std::array::from_fn(|j| {
        let mut a = line_at(p, column, j);
        a.sort_unstable_by(f32::total_cmp);
        mean32(&a[..count])
    })
}

impl Sparse<'_> {
    fn tail_edit(&mut self) -> Option<Cand> {
        let geo = self.r.geo();
        let (w, h) = (geo.bw[0], geo.bh[0]);
        if w.min(h) < 3 {
            return None;
        }
        let mut stats = vec![(0., 0., 0.); self.r.pix.len()];
        for &g in &self.ids {
            let b = self.norm_pixels(g);
            let mean = mean32(&b);
            let p = ordered(b);
            let skew = -sum_by(64, |j| (b[j] - mean).powi(3))
                / sum_by(64, |j| (b[j] - mean).powi(2)).max(64.);
            stats[g] = (p[4], p[16], skew);
        }
        let mut line = BTreeSet::new();
        let mut centers = Vec::new();
        let basis = dct_basis();
        let mut asym = Vec::new();
        for &g in &self.grid {
            if !self.interior(g) {
                continue;
            }
            let near = self.nearby(g, 1);
            let floor = median32(&near.iter().map(|&k| stats[k].1).collect::<Vec<_>>());
            let lo = median32(&near.iter().map(|&k| stats[k].0).collect::<Vec<_>>());
            let noise = (floor - lo).max(1.5);
            let block = self.norm_pixels(g).map(|v| v - floor);
            let norm = sum_by(64, |j| block[j].min(0.).powi(2));
            let mut strength = 0f32;
            if norm > 32. * noise * noise && floor > self.low + 4. {
                for stride in [1, 8] {
                    for k in 1..8 {
                        let delta =
                            sign_delta(self.sign * self.dense[g][k * stride]) * self.q[k * stride];
                        if delta == 0. {
                            continue;
                        }
                        let score = sum_by(64, |j| {
                            let shift = delta * basis[((j / stride) % 8) * 8 + k] / 8f32.sqrt();
                            (block[j] + shift).min(0.).powi(2)
                        });
                        strength = strength.max(norm - score);
                    }
                }
                strength /= norm + 8. * noise * noise;
            }
            if strength >= 0.7 {
                line.insert(centers.len());
            }
            if line.len() > 16 {
                return None;
            }
            centers.push((g, floor, strength));
            asym.push(stats[g].2);
        }
        for j in argsort32(&asym).into_iter().rev().take(128) {
            if asym[j] > 0. && centers[j].1 > self.low + 4. {
                line.insert(j);
            }
        }
        let mut best = None;
        for j in line {
            let (g, floor, strength) = centers[j];
            let Some(pool) = self.options(g) else {
                continue;
            };
            let (samples, def, spread) = floor_deficits(&pool, self.sign, floor);
            let i = argsort32(&def)[0];
            if i == 0
                || def[0] - def[i] < 10.
                || margin(&def, i) < 4.
                || spread[0] - spread[i] < 1.5
                || margin(&spread, i) < 0.25
                || minimum(&samples[i]) < self.low
            {
                continue;
            }
            let changed = pool.changed(i);
            if let &[k] = changed.as_slice() {
                if strength < 0.7
                    || (k >= 8 && k % 8 != 0)
                    || self.dense[g][k] * pool.coeff[i][k] >= 0.
                    || def[i] > 0.4 * def[0]
                {
                    continue;
                }
                let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
                let (pos, limit) = if k < 8 { (y, h) } else { (x, w) };
                let run = pos.saturating_sub(4)..(pos + 5).min(limit);
                if run.len() >= 6
                    && run.into_iter().all(|t| {
                        let other = self.grid[if k < 8 { t * w + x } else { y * w + t }];
                        self.dense[other][k] * self.dense[g][k] > 0.
                    })
                {
                    continue;
                }
            } else {
                let mean = mean32(&samples[i]);
                if changed.len() < 6
                    || asym[j] <= 0.
                    || minimum(&samples[0]) >= self.low
                    || sum_by(64, |k| (samples[i][k] - mean).powi(3)) <= 0.
                    || minimum(&samples[i]) - minimum(&samples[0]) < 5.
                {
                    continue;
                }
            }
            if sample_conflicts(&pool.pixels[i..=i], self.q)[0] {
                continue;
            }
            if let Some(c) = self.candidate(
                g,
                pool.edits[i - 1],
                def[0] - def[i],
                "restores the local background and its brightness distribution",
            ) {
                if best.is_some() {
                    return None;
                }
                best = Some(c);
            }
        }
        best
    }

    fn axial(&mut self, unclipped: bool) -> Option<Cand> {
        let mut suspects = Vec::new();
        let a = dct_basis();
        for (&g, &clipping) in self.ids.iter().zip(&self.clip) {
            if (clipping == 0.) != unclipped {
                continue;
            }
            let b = self.norm_pixels(g);
            for stride in [1, 8] {
                let line = floor_lines(&b, stride == 1, 2);
                let variance = stddev(&line).powi(2);
                for k in 1..8 {
                    let mode = k * stride;
                    let value = self.dense[g][mode];
                    let delta = sign_delta(value);
                    if (value + delta).abs() >= value.abs() {
                        continue;
                    }
                    let shift = self.sign * delta * self.q[mode] / 8f32.sqrt();
                    let gain = -shift * (2. * sum_by(8, |j| line[j] * a[j * 8 + k]) + shift) / 8.;
                    if gain > 4. && gain > 0.75 * variance {
                        suspects.push((g, mode, delta));
                        if suspects.len() > 64 {
                            return None;
                        }
                    }
                }
            }
        }
        let mut best = None;
        'candidate: for (g, mode, delta) in suspects {
            if !self.interior(g) || !self.real_neighbors(g, usize::from(unclipped)) {
                continue;
            }
            let Some(pool) = self.options(g) else {
                continue;
            };
            let mut target = self.dense[g];
            target[mode] += delta;
            let Some(i) = pool.matching(target) else {
                continue;
            };
            if outside8(&pool.pixels[i]) {
                continue;
            }
            let p: Vec<_> = pool
                .pixels
                .iter()
                .map(|b| b.map(|v| self.sign * v))
                .collect();
            let (sides, seam, joint) = self.r.local_costs(g, &pool.pixels[1..]);
            let spread = |col, count| {
                p.iter()
                    .map(|b| stddev(&floor_lines(b, col, count)))
                    .collect::<Vec<_>>()
            };
            let estimates = if unclipped {
                let tv: Vec<_> = pool.pixels.iter().map(block_variation).collect();
                if (0..4).any(|k| sides[i][k] >= sides[0][k])
                    || margin(&tv, i) <= 0.
                    || outside8(&pool.pixels[0])
                    || margin(&spread(mode >= 8, 4), i) <= 0.
                {
                    continue;
                }
                (1..=4).map(|n| (mode < 8, n)).collect()
            } else {
                vec![(true, 2), (false, 2)]
            };
            for (col, count) in estimates {
                let s = spread(col, count);
                if s[0] - s[i] < 1. || margin(&s, i) < 0.5 {
                    continue 'candidate;
                }
            }
            if seam[0] - seam[i] < 2.
                || margin(&seam, i) < 0.5
                || margin(&joint, i) < 0.5
                || margin(&activity(&p), i) < 0.05
            {
                continue;
            }
            let levels: Vec<_> = p.iter().copied().map(ordered).collect();
            for count in [8, 16, 24] {
                let cost: Vec<_> = p
                    .iter()
                    .zip(&levels)
                    .map(|(block, l)| {
                        let floor = mean32(&l[8..48]);
                        let coeff =
                            dct(&block.map(|v| if v >= l[64 - count] { 0. } else { v - floor }));
                        sum_by(64, |k| {
                            (coeff[k].abs() - self.q[k] * 0.5 - 0.25).max(0.).powi(2)
                        })
                        .sqrt()
                    })
                    .collect();
                if cost[0] - cost[i] < 6. || margin(&cost, i) < 3. {
                    continue 'candidate;
                }
            }
            let reason = if unclipped {
                "restores displaced lines beneath sparse points"
            } else {
                "restores the row and column background beneath sparse points"
            };
            if let Some(c) = self.candidate(g, pool.edits[i - 1], joint[0] - joint[i], reason) {
                if best.is_some() || (unclipped && self.r.unreliable_background(&c)) {
                    return None;
                }
                best = Some(c);
            }
        }
        best
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Density {
    Pulse,
    Crowded,
    Middle,
}

fn fit_points(
    pixels: &Block,
    center: &Block,
    q: &Block,
    level: f32,
    count: usize,
    kind: Density,
) -> f32 {
    let mut current = *pixels;
    let mut cost = 0.;
    let steps = if kind == Density::Crowded { 1 } else { 4 };
    for step in 0..steps {
        let cutoff = *current
            .clone()
            .select_nth_unstable_by(64 - count, f32::total_cmp)
            .1;
        let estimate = current.map(|v| {
            if v < cutoff {
                level
            } else if kind == Density::Crowded {
                v
            } else {
                v.max(level)
            }
        });
        let pred = dct(&estimate);
        let gap = std::array::from_fn(|j| {
            let d = pred[j] - center[j];
            let limit = q[j] * 0.5 + 0.25;
            d - d.clamp(-limit, limit)
        });
        if step + 1 == steps {
            cost = norm(&gap);
        } else {
            let error = idct(&gap);
            current = std::array::from_fn(|j| estimate[j] - error[j]);
        }
    }
    cost
}

impl Sparse<'_> {
    fn point_mode(&self, k: usize) -> bool {
        k >= 8 && k % 8 != 0 && self.q[k] >= 14.
    }
    fn recurrent_mode(&self, g: usize, k: usize) -> bool {
        self.nearby(g, 1)
            .iter()
            .filter(|&&id| self.dense[id][k] != 0.)
            .count()
            >= 4
    }
    fn weak_mode(&self, ids: &[usize], mode: usize) -> bool {
        let mut power = [0.; 64];
        for &g in ids {
            for k in 1..64 {
                power[k] += (self.dense[g][k] * self.q[k]).abs();
            }
        }
        power[1..].iter().filter(|&&v| v > power[mode]).count() >= 8
    }
    fn positive_tail(&self, ids: &[usize]) -> bool {
        let skew: Vec<_> = ids
            .iter()
            .map(|&g| {
                let p = self.norm_pixels(g);
                let m = mean32(&p);
                let v = sum_by(64, |k| (p[k] - m).powi(2)) / 64.;
                sum_by(64, |k| (p[k] - m).powi(3)) / 64. / v.max(1.).powf(1.5)
            })
            .collect();
        median32(&skew) >= 0.5
    }

    fn pulse_sign(&mut self) -> Option<Cand> {
        let mut suspects = Vec::new();
        for &g in &self.ids {
            let p = self.norm_pixels(g);
            let sorted = ordered(p);
            let floor = mean32(&sorted[8..48]);
            if sorted[63] - floor < 24. {
                continue;
            }
            let cutoff = (sorted[63] + floor) * 0.5;
            if !(3..=12).contains(&p.iter().filter(|&&v| v >= cutoff).count()) {
                continue;
            }
            let pred = dct(&p.map(|v| if v < cutoff { floor } else { v }));
            let center = self.center(&self.dense[g]);
            let error = std::array::from_fn(|k| {
                ((pred[k] - center[k]).abs() - self.q[k] / 2. - 0.25).max(0.)
            });
            let threshold = 0.3 * (1. + norm(&error)).powi(2);
            for k in 9..64 {
                if !self.point_mode(k) || self.dense[g][k].abs() != 1. {
                    continue;
                }
                let alt = ((pred[k] + center[k]).abs() - self.q[k] / 2. - 0.25).max(0.);
                if error[k] * error[k] - alt * alt > threshold {
                    suspects.push((g, k, floor));
                    if suspects.len() > 32 {
                        return None;
                    }
                }
            }
        }
        self.check_points(suspects, Density::Pulse)
    }

    fn points(&mut self) -> Option<Cand> {
        let modes: Vec<_> = (9..64).filter(|&k| self.point_mode(k)).collect();
        if modes.is_empty() {
            return None;
        }
        let mut eligible = Vec::new();
        for &g in &self.ids {
            let b = self.norm_pixels(g);
            let mean = mean32(&b);
            let upper = maximum(&b);
            if mean > self.low + 16.
                && upper > mean + 20.
                && minimum(&b) > self.low
                && upper < self.low + 255.
            {
                eligible.push(g);
            }
        }
        if eligible.is_empty() {
            return None;
        }
        for kind in [Density::Crowded, Density::Middle] {
            let suspects = self.point_suspects(&eligible, &modes, kind);
            if let Some(candidate) = self.check_points(suspects, kind) {
                return Some(candidate);
            }
        }
        None
    }

    fn point_suspects(
        &self,
        eligible: &[usize],
        modes: &[usize],
        kind: Density,
    ) -> Vec<(usize, usize, f32)> {
        let a = dct_basis();
        let mut suspects = Vec::new();
        for &g in eligible {
            let p = self.norm_pixels(g);
            let old = ordered(p);
            let floor = if kind == Density::Crowded {
                mean32(&old[..32])
            } else {
                mean32(&old[8..48])
            };
            let center = self.center(&self.dense[g]);
            let mut baseline = None;
            for &k in modes {
                if self.dense[g][k].abs() != 1. {
                    continue;
                }
                let alt = std::array::from_fn(|j| {
                    let basis = a[(j / 8) * 8 + k / 8] * a[(j % 8) * 8 + k % 8];
                    p[j] - 2. * center[k] * basis
                });
                if kind == Density::Middle {
                    if maximum(&alt) > old[63] || minimum(&alt) <= old[0] {
                        continue;
                    }
                    let new = ordered(alt);
                    if [44, 48]
                        .iter()
                        .any(|&n| stddev(&old[..n]) - stddev(&new[..n]) <= 1.5)
                    {
                        continue;
                    }
                } else {
                    if minimum(&alt) - old[0] < 4. {
                        continue;
                    }
                    let before = *baseline
                        .get_or_insert_with(|| fit_points(&p, &center, self.q, floor, 24, kind));
                    let mut target = center;
                    target[k] *= -1.;
                    if before - fit_points(&alt, &target, self.q, floor, 24, kind) < 10.
                        || stddev(&old[..16]) - stddev(&ordered(alt)[..16]) < 2.
                    {
                        continue;
                    }
                }
                suspects.push((g, k, floor));
                if suspects.len() > 32 {
                    return vec![];
                }
            }
        }
        suspects
    }

    fn check_points(&mut self, suspects: Vec<(usize, usize, f32)>, kind: Density) -> Option<Cand> {
        let mut best = None;
        'candidate: for (g, k, floor) in suspects {
            if !self.interior(g)
                || (kind != Density::Middle && self.recurrent_mode(g, k))
                || (kind == Density::Middle && !self.real_neighbors(g, 0))
            {
                continue;
            }
            let mut region = self.nearby(g, 3);
            if kind == Density::Pulse {
                region.push(g);
                if !self.weak_mode(&region, k) {
                    continue;
                }
            }
            let Some(pool) = self.options(g) else {
                continue;
            };
            let mut target = self.dense[g];
            target[k] *= -1.;
            let Some(i) = pool.matching(target) else {
                continue;
            };
            let p = &pool.pixels;
            let (sides, _, _) = self.r.local_costs(g, &p[i..=i]);
            let gain: [f32; 4] = std::array::from_fn(|j| sides[0][j] - sides[1][j]);
            let improved = gain.iter().filter(|&&x| x > 0.).count();
            let normalized: Vec<_> = p.iter().map(|b| b.map(|v| v * self.sign)).collect();
            let clipped = outside8(&p[0]) || outside8(&p[i]);
            let counts: &[usize] = match kind {
                Density::Pulse => {
                    let act = activity(&[p[0], p[i]]);
                    let relief = block_variation(&p[0]) - block_variation(&p[i]);
                    if act[0] <= act[1] || relief <= 0. || sum32(&gain) < 1. || improved < 3 {
                        continue;
                    }
                    if clipped {
                        let overflow = |b: &Block| norm(&b.map(|x| x - x.clamp(-128., 127.)));
                        if !self.real_neighbors(g, 0)
                            || overflow(&p[0]) - overflow(&p[i]) < 2.
                            || minimum(&gain) < 0.25
                            || sum32(&gain) < 4.
                            || relief < 100.
                            || sample_conflicts(&p[i..=i], self.q)[0]
                        {
                            continue;
                        }
                        let (_, _, joint) = self.r.local_costs(g, &p[1..]);
                        let tv: Vec<_> = p.iter().map(block_variation).collect();
                        if margin(&joint, i) < 3.
                            || margin(&tv, i) < 80.
                            || margin(&activity(p), i) < 1.
                        {
                            continue;
                        }
                        &[4, 6, 8]
                    } else {
                        &[8, 12]
                    }
                }
                Density::Crowded => {
                    if minimum(&normalized[i]) < self.low
                        || maximum(&normalized[i]) > maximum(&normalized[0])
                    {
                        continue;
                    }
                    &[20, 24, 28, 32]
                }
                Density::Middle => {
                    if improved < 4 || sum32(&sides[0]) - sum32(&sides[1]) < 2. {
                        continue;
                    }
                    let sorted: Vec<_> = normalized.iter().copied().map(ordered).collect();
                    for n in [44, 48] {
                        let spread: Vec<_> = sorted.iter().map(|b| stddev(&b[..n])).collect();
                        if margin(&spread, i) < 1. {
                            continue 'candidate;
                        }
                    }
                    &[12, 16, 20]
                }
            };
            let mut lead = 0.;
            for &count in counts {
                let scores: Vec<_> = normalized
                    .iter()
                    .zip(&pool.coeff)
                    .map(|(b, c)| fit_points(b, &self.center(c), self.q, floor, count, kind))
                    .collect();
                lead = scores[0] - scores[i];
                let diff = margin(&scores, i);
                let pass = match kind {
                    Density::Pulse => 2. * scores[i] <= scores[0] && lead >= 5. && diff >= 3.,
                    Density::Middle => lead >= 8. && diff >= 2.,
                    Density::Crowded => scores[i] <= 0.75 * scores[0] && lead >= 10. && diff >= 2.,
                };
                if !pass {
                    continue 'candidate;
                }
            }
            let why = match kind {
                Density::Pulse => "restores a sparse foreground within the quantization intervals",
                Density::Middle => "background spread and point support agree on an AC sign",
                Density::Crowded => "restores a consistent denser point foreground",
            };
            if let Some(c) = self.candidate(g, pool.edits[i - 1], lead, why) {
                if best.is_some() {
                    return None;
                }
                if kind != Density::Pulse && !self.positive_tail(&region) {
                    return None;
                }
                if kind == Density::Middle && !self.weak_mode(&region, k) {
                    return None;
                }
                if kind == Density::Crowded {
                    let dc: Vec<_> = region.iter().map(|&j| self.r.d.dc[j] as f32).collect();
                    if stddev(&dc) * self.r.qdc[0] < 4. || improved < 2 {
                        return None;
                    }
                }
                best = Some(c);
            }
        }
        best
    }
}

type Profile = ([f32; 8], f32);

fn line_agreement(
    profiles: &[Profile],
    first: usize,
    trials: &[Block],
    col: bool,
    i: usize,
    k: usize,
) -> bool {
    let observed: Vec<[f32; 8]> = trials
        .iter()
        .map(|p| std::array::from_fn(|j| mean32(&line_at(p, col, j))))
        .collect();
    let a = dct_basis();
    for ordered in [false, true] {
        let features: Vec<_> = profiles
            .iter()
            .map(|&(mut line, _)| {
                if ordered {
                    line.sort_unstable_by(f32::total_cmp);
                }
                line
            })
            .collect();
        let norms: Vec<_> = features
            .iter()
            .map(|line| sum_by(8, |j| line[j] * line[j]))
            .collect();
        let mut neighbors = Vec::with_capacity(8);
        for target in &features[first..first + 8] {
            let dist: Vec<_> = features
                .iter()
                .enumerate()
                .map(|(j, b)| {
                    if (first..first + 8).contains(&j) {
                        f32::INFINITY
                    } else {
                        norms[j] - 2. * sum_by(8, |u| b[u] * target[u])
                    }
                })
                .collect();
            let mut ids: Vec<_> = (0..dist.len()).collect();
            let cmp = |&a: &usize, &b: &usize| dist[a].total_cmp(&dist[b]);
            ids.select_nth_unstable_by(128, cmp);
            ids.truncate(129);
            ids.sort_unstable_by(cmp);
            if [64, 128].iter().any(|&n| dist[ids[n - 1]] == dist[ids[n]]) {
                return false;
            }
            neighbors.push(ids);
        }
        for size in [64, 128] {
            let mut estimate = [0.; 8];
            let mut noise = [0.; 8];
            for j in 0..8 {
                let mut normal = vec![vec![0.; 9]; 9];
                let mut rhs = vec![[0.]; 9];
                let target = features[first + j];
                let mut rows = Vec::new();
                for &id in &neighbors[j][..size] {
                    let design: [f64; 9] = std::array::from_fn(|t| {
                        if t == 0 {
                            1.
                        } else {
                            (features[id][t - 1] - target[t - 1]) as f64
                        }
                    });
                    let response = profiles[id].1 as f64;
                    for u in 0..9 {
                        rhs[u][0] += design[u] * response;
                        for v in 0..9 {
                            normal[u][v] += design[u] * design[v];
                        }
                    }
                    rows.push((design, response));
                }
                for u in 1..9 {
                    normal[u][u] += 4. * size as f64;
                }
                let Some(beta) = solve(normal, rhs) else {
                    return false;
                };
                estimate[j] = beta[0][0];
                let residual: Vec<_> = rows
                    .iter()
                    .map(|(x, y)| y - (0..9).map(|t| x[t] * beta[t][0]).sum::<f64>())
                    .collect();
                let mean = residual.iter().sum::<f64>() / size as f64;
                noise[j] = 2.
                    + (residual.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / size as f64)
                        .sqrt();
            }
            let implied = (0..8)
                .map(|j| estimate[j] * a[j * 8 + k] as f64)
                .sum::<f64>();
            let shift = sum_by(8, |j| (observed[i][j] - observed[0][j]) * a[j * 8 + k]);
            let corrected = sum_by(8, |j| observed[i][j] * a[j * 8 + k]);
            if (implied - corrected as f64).abs() > shift.abs() as f64 / 4. {
                return false;
            }
            let cost: Vec<_> = observed
                .iter()
                .map(|v| sum_by(8, |j| ((v[j] as f64 - estimate[j]) / noise[j]).powi(2)))
                .collect();
            if cost[0] - cost[i] < 2.
                || cost
                    .iter()
                    .enumerate()
                    .any(|(j, &v)| j != i && v - cost[i] < 0.1)
            {
                return false;
            }
        }
    }
    true
}

fn interp(z: f32, support: &[(f32, [f32; 2])], i: usize) -> f32 {
    let index = support.partition_point(|&(x, _)| x < z);
    if index == 0 {
        return support[0].1[i];
    }
    if index >= support.len() {
        return support[index - 1].1[i];
    }
    let (x, a) = support[index - 1];
    let (y, b) = support[index];
    a[i] + (z - x) * (b[i] - a[i]) / (y - x)
}

impl Sparse<'_> {
    fn saturation(&self, g: usize) -> Block {
        let (h, v) = self.r.geo().hv[0];
        let slot = g % self.r.ns;
        let base = g - slot + h * v;
        std::array::from_fn(|k| {
            let j = (8 * (slot / h) + k / 8) / v * 8 + (8 * (slot % h) + k % 8) / h;
            ((self.r.pix[base][j].powi(2) + self.r.pix[base + 1][j].powi(2)) * 0.5).sqrt()
        })
    }

    fn chroma_floor(&mut self) -> Option<Cand> {
        let geo = self.r.geo();
        let d = &self.r.d;
        if geo.ncomp != 3
            || !d.hdr().allow_ycbcr
            || geo.hv[1..] != [(1, 1), (1, 1)]
            || !matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
            || !d.hdr().scan.iter().map(|c| c.id).eq([1, 2, 3])
        {
            return None;
        }
        let mut scatter = [0f64; 3];
        let mut chroma = Vec::with_capacity(d.n);
        for row in d.dc.chunks_exact(self.r.ns) {
            let u = row[self.r.ns - 2] as f64 * self.r.qdc[1] as f64;
            let v = row[self.r.ns - 1] as f64 * self.r.qdc[2] as f64;
            scatter[0] += u * u;
            scatter[1] += u * v;
            scatter[2] += v * v;
            chroma.push(((u * u + v * v) * 0.5).sqrt());
        }
        let trace = scatter[0] + scatter[2];
        if trace <= 0. || scatter[0] * scatter[2] - scatter[1] * scatter[1] > 0.09 * trace * trace {
            return None;
        }

        let mut hist = vec![0f32; 144 * 288];
        for &g in &self.ids {
            let z = self.saturation(g);
            let p = self.norm_pixels(g);
            for k in 0..64 {
                let y = (p[k] - self.low).round_ties_even().clamp(0., 255.) as usize;
                let level = z[k].round_ties_even().clamp(0., 127.) as usize;
                hist[(level + 8) * 288 + y + 16] += 1.;
            }
        }
        let mut next = hist.clone();
        for (stride, rounds) in [(288, 3), (1, 8)] {
            for _ in 0..rounds {
                next.fill(0.);
                for j in stride..hist.len() - stride {
                    next[j] = (2. * hist[j] + hist[j + stride] + hist[j - stride]) * 0.25;
                }
                std::mem::swap(&mut next, &mut hist);
            }
        }
        let mut support = Vec::new();
        for (j, row) in hist.chunks_exact_mut(288).enumerate() {
            for k in 1..288 {
                row[k] += row[k - 1];
            }
            if row[287] >= 128. {
                let quantiles =
                    [0.15, 0.25].map(|q| row.partition_point(|&v| v < q * row[287]) as f32 - 16.);
                support.push((j as f32 - 8., quantiles));
            }
        }
        if support.len() < 8 {
            return None;
        }
        let a = dct_basis();
        let modes = [2, 3, 4, 5, 6, 7, 16, 24, 32, 40, 48, 56];
        let mut tested = Vec::new();
        for &g in &self.ids {
            let z = self.saturation(g);
            if minimum(&z) < 6. || maximum(&z) > support.last().unwrap().0 {
                continue;
            }
            let floor = z.map(|x| interp(x, &support, 0));
            let p = self.norm_pixels(g);
            let delta: Block = std::array::from_fn(|j| p[j] - self.low - floor[j]);
            let before = deficit(&delta, 0.);
            if before < 6. {
                continue;
            }
            for k in modes {
                let value = self.sign * self.dense[g][k];
                if value.abs() < 2. {
                    continue;
                }
                let shift = sign_delta(value) * self.q[k];
                let fixed = std::array::from_fn(|j| {
                    delta[j] + shift * (a[(j / 8) * 8 + k / 8] * a[(j % 8) * 8 + k % 8])
                });
                if deficit(&fixed, 0.) < 0.25 * before {
                    tested.push((g, floor, z.map(|x| interp(x, &support, 1))));
                    if tested.len() > 16 {
                        return None;
                    }
                    break;
                }
            }
        }
        let mut best = None;
        for (g, floor, quarter) in tested {
            if !self.interior(g) {
                continue;
            }
            let Some(pool) = self.options(g) else {
                continue;
            };
            let deviation = |b: &Block, ref_level: &Block| {
                std::array::from_fn(|j| b[j] * self.sign - self.low - ref_level[j])
            };
            let def: Vec<_> = pool
                .pixels
                .iter()
                .map(|p| deficit(&deviation(p, &floor), 0.))
                .collect();
            let i = argsort32(&def)[0];
            if i == 0 || def[i] > 0.25 * def[0] || def[0] - def[i] < 6. || margin(&def, i) < 3. {
                continue;
            }
            let changes = pool.changed(i);
            let &[k] = changes.as_slice() else { continue };
            if !modes.contains(&k)
                || self.dense[g][k].abs() < 2.
                || self.dense[g][k] * pool.coeff[i][k] >= 0.
            {
                continue;
            }
            let upper: Vec<_> = pool
                .pixels
                .iter()
                .map(|p| deficit(&deviation(p, &quarter), 0.))
                .collect();
            let width: Vec<_> = pool
                .pixels
                .iter()
                .map(|p| stddev(&ordered(deviation(p, &floor))[..16]))
                .collect();
            if margin(&upper, i) < 2.
                || width[i] > 2.
                || width[0] - width[i] < 2.
                || margin(&width, i) < 0.5
            {
                continue;
            }
            let (_, seam, _) = self.r.local_costs(g, &pool.pixels[i..=i]);
            if seam[1] > seam[0] || outside8(&pool.pixels[i]) {
                continue;
            }
            if let Some(c) = self.candidate(
                g,
                pool.edits[i - 1],
                def[0] - def[i],
                "restores the chroma-dependent background",
            ) {
                let z = self.saturation(g);
                let mean = mean32(&z);
                let tone = z.map(|v| v - mean);
                let power = sum_by(64, |j| tone[j].powi(2));
                let fit = sum_by(2, |axis| {
                    sum_by(8, |j| {
                        sum32(&line_at(&tone, axis == 0, j)) * (j as f32 - 3.5)
                    })
                    .powi(2)
                });
                if best.is_some() || power < 1. || fit < 0.75 * power * 8. * 42. {
                    return None;
                }
                best = Some(c);
            }
        }
        best.or_else(|| self.line_means(&chroma))
    }

    fn line_means(&mut self, chroma: &[f64]) -> Option<Cand> {
        if self.ids.len() < 32 {
            return None;
        }
        let mut slope = 0.;
        let mut norm = 0.;
        for (row, &c) in self.ids.chunks_exact(self.r.ns - 2).zip(chroma) {
            let luma = row
                .iter()
                .map(|&g| self.r.d.dc[g] as f32 * self.r.qdc[0] * self.sign - self.low)
                .sum::<f32>()
                / row.len() as f32;
            slope += c * luma as f64;
            norm += c * c;
        }
        let slope = (slope / norm.max(1.)) as f32;
        let noise = sum_by(64, |k| self.q[k] * self.q[k]) / 64. / 12.;
        let a = dct_basis();
        let mut suspects = Vec::new();
        for &g in &self.ids {
            let z = self.saturation(g);
            if minimum(&z) < 3. {
                continue;
            }
            let p = self.norm_pixels(g);
            for stride in [1, 8] {
                let column = stride == 1;
                let background: [f32; 8] = std::array::from_fn(|j| mean32(&line_at(&z, column, j)));
                let scale = sum_by(8, |j| background[j] * background[j]) / 8. + noise;
                let mut partial: [[f32; 8]; 8] = std::array::from_fn(|j| line_at(&p, column, j));
                for line in &mut partial {
                    line.sort_unstable_by(f32::total_cmp);
                    for k in 1..8 {
                        line[k] += line[k - 1];
                    }
                }
                for k in 2..8 {
                    let mode = stride * k;
                    let value = self.sign * self.dense[g][mode];
                    if value.abs() < 2. {
                        continue;
                    }
                    let delta = sign_delta(value);
                    let shift = delta * self.q[mode];
                    if (2..8).all(|n| {
                        let signal = sum_by(8, |j| {
                            (partial[j][n - 1] / n as f32 - slope * background[j]) * a[8 * j + k]
                        }) * 8f32.sqrt();
                        signal * signal - (signal + shift).powi(2) > 5. * scale
                            && signal * value > value * value * self.q[mode]
                    }) {
                        suspects.push((g, column, mode, self.sign * delta));
                        if suspects.len() > 16 {
                            return None;
                        }
                    }
                }
            }
        }
        let mut best = None;
        let mut profiles: [Option<Vec<Profile>>; 2] = [None, None];
        for (g, column, mode, delta) in suspects {
            let Some(pool) = self.options(g) else {
                continue;
            };
            let mut target = self.dense[g];
            target[mode] += delta;
            let Some(i) = pool.matching(target) else {
                continue;
            };
            if outside8(&pool.pixels[0]) || outside8(&pool.pixels[i]) {
                continue;
            }
            let data = profiles[usize::from(column)].get_or_insert_with(|| {
                let mut data = Vec::with_capacity(self.ids.len() * 8);
                for &k in &self.ids {
                    for j in 0..8 {
                        let b = line_at(&self.r.pix[k], column, j);
                        let mean = mean32(&b);
                        data.push((b.map(|v| v - mean), mean));
                    }
                }
                data
            });
            let first = self.ids.partition_point(|&k| k < g) * 8;
            if !line_agreement(
                data,
                first,
                &pool.pixels,
                column,
                i,
                if column { mode } else { mode / 8 },
            ) {
                continue;
            }
            if let Some(c) = self.candidate(
                g,
                pool.edits[i - 1],
                delta.abs() * self.q[mode],
                "independent column profiles predict the same axial sign",
            ) {
                if best.is_some() {
                    return None;
                }
                best = Some(c);
            }
        }
        best
    }
}
