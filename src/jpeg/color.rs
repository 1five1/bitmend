use super::local::{activity, log1pf, Edges};
use super::repair::{borders, Cand, Repairer, Status};
use super::scan::{
    block_variation, dct_basis, idct_block, outside8, sample_conflicts, Block, Geometry, ZIGZAG,
};
use crate::numpy::*;
use std::{array::from_fn, cell::OnceCell, ops::Deref};

pub(super) mod affine;
mod chroma;
pub(super) mod contour;
pub(super) mod continuity;
pub(super) mod contradiction;
pub(super) mod coupled;
pub(super) mod drift;
mod gradient;
pub(super) mod interval_choice;
pub(super) mod linked_ac;
pub(super) mod linked_dc;
pub(super) mod overprint;
mod overflow;
mod palette;
pub(super) mod resampled;
pub(super) mod screen;
pub(super) mod small_shift;
mod texture;
mod translated;

type Channels = [Block; 3];
type Edit = (Option<Cand>, i64);
type Flip = (usize, u8);

fn fdct(b: &Block) -> Block {
    let a = dct_basis();
    mm8(&mm8(a, true, b, false), false, a, false)
}

fn idct(b: &Block) -> Block {
    let a = dct_basis();
    mm8(&mm8(a, false, b, false), false, a, true)
}

fn zeros3() -> Channels {
    [[0.; 64]; 3]
}

#[inline]
fn luma_index(i: usize, j: usize, h: usize, v: usize) -> (usize, usize) {
    let y = (i / 8) * v + j / h;
    let x = (i % 8) * h + j % h;
    ((y / 8) * h + x / 8, (y % 8) * 8 + x % 8)
}

fn sample_grid(blocks: &[Block], h: usize, v: usize) -> Channels {
    let n = h * v;
    let y = if n == 1 {
        blocks[0]
    } else {
        from_fn(|i| {
            let mut total = 0.;
            for j in 0..n {
                let (b, k) = luma_index(i, j, h, v);
                total += blocks[b][k];
            }
            total / n as f32
        })
    };
    [y, blocks[n], blocks[n + 1]]
}

fn lift(weights: &Channels, h: usize, v: usize, out: &mut [Block]) {
    let n = h * v;
    for i in 0..64 {
        let weight = weights[0][i] / n as f32;
        for j in 0..n {
            let (b, k) = luma_index(i, j, h, v);
            out[b][k] = weight;
        }
    }
    out[n] = weights[1];
    out[n + 1] = weights[2];
}

const R_CR: f32 = 1.402;
const G_CB: f32 = -0.344136;
const G_CR: f32 = -0.714136;
const B_CB: f32 = 1.772;

#[inline]
fn to_rgb(c: &Channels) -> Channels {
    let [y, u, v] = c;
    [
        from_fn(|i| R_CR.mul_add(v[i], y[i])),
        from_fn(|i| G_CR.mul_add(v[i], G_CB.mul_add(u[i], y[i]))),
        from_fn(|i| B_CB.mul_add(u[i], y[i])),
    ]
}

fn transpose_rgb(c: &Channels) -> Channels {
    let [r, g, b] = c;
    [
        from_fn(|i| r[i] + g[i] + b[i]),
        from_fn(|i| B_CB.mul_add(b[i], G_CB * g[i])),
        from_fn(|i| G_CR.mul_add(g[i], R_CR * r[i])),
    ]
}

fn excess2(x: f32) -> f32 {
    let over = ((x + 0.5).abs() - 127.5).max(0.);
    over * over
}

pub(crate) fn rgb_overflow(blocks: &[Block], h: usize, v: usize) -> f32 {
    let rgb = to_rgb(&sample_grid(blocks, h, v));
    sum_by(192, |i| excess2(rgb[i / 64][i % 64])).sqrt()
}

pub(crate) fn native_rgb_overflow(blocks: &[Block], h: usize, v: usize) -> f32 {
    let n = h * v;
    if n == 1 {
        return rgb_overflow(blocks, h, v);
    }
    let tint = to_rgb(&[[0.; 64], blocks[n], blocks[n + 1]]);
    (sum_by(192 * n, |p| {
        let i = p / n;
        let (b, k) = luma_index(i % 64, p % n, h, v);
        excess2(blocks[b][k] + tint[i / 64][i % 64])
    }) / n as f32)
        .sqrt()
}

pub(crate) fn rgb_conflicts(blocks: &[Block], tables: &[Block], h: usize, v: usize) -> bool {
    let grid = sample_grid(blocks, h, v);
    let initial = to_rgb(&grid);
    if initial
        .iter()
        .flatten()
        .all(|&z| (-128.0..=127.0).contains(&z))
    {
        return false;
    }
    let margin = if h * v > 1 { 1.01 } else { 0.51 };
    let rounding = [0.51, margin, margin];
    let n = h * v + 2;
    let bounds: Vec<Block> = tables
        .iter()
        .map(|q| from_fn(|k| q[k] * 0.5 + 0.25))
        .collect();
    let mut shift = vec![[0f32; 64]; n];
    let mut last_shift = shift.clone();
    let mut bias = zeros3();
    let mut last_bias = bias;
    let mut local = shift.clone();
    for iter in 0..32usize {
        let rgb = if iter == 0 {
            initial
        } else {
            for (out, b) in local.iter_mut().zip(&shift) {
                *out = idct(b);
            }
            let mut sample = sample_grid(&local, h, v);
            for c in 0..3 {
                for i in 0..64 {
                    sample[c][i] = grid[c][i] + sample[c][i] + bias[c][i];
                }
            }
            to_rgb(&sample)
        };
        let mut normal = zeros3();
        let mut diff = zeros3();
        for c in 0..3 {
            for k in 0..64 {
                let clipped = rgb[c][k].clamp(-128., 127.);
                normal[c][k] = rgb[c][k] - clipped;
                diff[c][k] = initial[c][k] - clipped;
            }
        }
        if normal.iter().flatten().all(|&x| x == 0.) {
            return false;
        }
        let weights = transpose_rgb(&normal);
        lift(&weights, h, v, &mut local);
        for b in &mut local {
            *b = fdct(b);
        }
        let mut gap = sum_by(192, |p| diff[p / 64][p % 64] * normal[p / 64][p % 64]);
        gap -= sum_by(192, |p| weights[p / 64][p % 64].abs() * rounding[p / 64])
            + sum_by(n * 64, |p| {
                local[p / 64][p % 64].abs() * bounds[p / 64][p % 64]
            });
        let norm = sum_by(n * 64, |p| local[p / 64][p % 64].powi(2)).sqrt();
        if gap > 2. * norm.max(1e-5) {
            return true;
        }
        let momentum = iter.saturating_sub(1) as f32 / (iter + 2) as f32;
        for b in 0..n {
            for k in 0..64 {
                let q = bounds[b][k];
                let x = (shift[b][k] - 0.1 * local[b][k]).clamp(-q, q);
                shift[b][k] = x + momentum * (x - last_shift[b][k]);
                last_shift[b][k] = x;
            }
        }
        for c in 0..3 {
            for k in 0..64 {
                let x = (bias[c][k] - 0.1 * weights[c][k]).clamp(-rounding[c], rounding[c]);
                bias[c][k] = x + momentum * (x - last_bias[c][k]);
                last_bias[c][k] = x;
            }
        }
    }
    false
}

fn interior(m: usize, geo: &Geometry) -> bool {
    let (y, x) = (m / geo.mcux, m % geo.mcux);
    x > 0 && x + 1 < geo.mcux && y > 0 && y + 1 < geo.mcuy
}

fn argmin(x: &[f32]) -> usize {
    (0..x.len()).min_by(|&i, &j| x[i].total_cmp(&x[j])).unwrap()
}

fn second(x: &[f32]) -> f32 {
    let (mut a, mut b) = (f32::INFINITY, f32::INFINITY);
    for &z in x {
        if z < a {
            b = a;
            a = z;
        } else if z < b {
            b = z;
        }
    }
    b
}

fn gains(costs: &[[f32; 4]], i: usize) -> [f32; 4] {
    from_fn(|k| costs[0][k] - costs[i][k])
}

fn unique_match(coeff: &[Block], target: &Block) -> Option<usize> {
    let mut hits = (0..coeff.len()).filter(|&i| coeff[i] == *target);
    let i = hits.next()?;
    hits.next().is_none().then_some(i + 1)
}

fn flip_magnitude(x: i32) -> i32 {
    let step = 1 << (x.unsigned_abs().ilog2() - 1);
    x.signum() * (x.abs() ^ step)
}

fn largest(ids: &mut Vec<usize>, score: impl Fn(usize) -> f32, cap: usize) {
    if ids.len() > cap {
        ids.select_nth_unstable_by(cap, |&i, &j| score(j).total_cmp(&score(i)).then(i.cmp(&j)));
        ids.truncate(cap);
    }
}

struct ColorScan<'a> {
    source: &'a Repairer,
    h: usize,
    v: usize,
    tables: Vec<Block>,
    counts: OnceCell<Vec<usize>>,
}
impl Deref for ColorScan<'_> {
    type Target = Repairer;
    fn deref(&self) -> &Repairer {
        self.source
    }
}

impl Repairer {
    fn color_scan(&self) -> Option<ColorScan<'_>> {
        let geo = self.geo();
        if !self.d.valid
            || geo.ncomp != 3
            || !self.d.hdr().allow_ycbcr
            || geo.hv[1..] != [(1, 1), (1, 1)]
            || !self.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        {
            return None;
        }
        let (h, v) = geo.hv[0];
        if !matches!((h, v), (1, 1) | (2, 1) | (2, 2)) {
            return None;
        }
        Some(ColorScan {
            source: self,
            h,
            v,
            tables: geo.slot_comp.iter().map(|&c| self.qt[c]).collect(),
            counts: OnceCell::new(),
        })
    }

    pub(crate) fn color_edit(&self) -> Edit {
        self.color_scan()
            .filter(|s| s.geo().mcux.min(s.geo().mcuy) >= 3)
            .map_or((None, 0), |color| color.find_edit())
    }
}

impl ColorScan<'_> {
    fn raw(&self) -> &[usize] {
        self.raw_index()
    }
    fn counts(&self) -> &[usize] {
        self.counts.get_or_init(|| {
            let mut counts = vec![0usize; self.pix.len()];
            for &a in &self.d.ac {
                counts[(a >> 17) as usize] += 1;
            }
            counts
        })
    }

    fn frame(&self, m: usize) -> &[Block] {
        &self.pix[m * self.ns..(m + 1) * self.ns]
    }

    fn over(&self, frame: &[Block]) -> f32 {
        rgb_overflow(frame, self.h, self.v)
    }
    fn native_over(&self, frame: &[Block]) -> f32 {
        native_rgb_overflow(frame, self.h, self.v)
    }
    fn conflict(&self, frame: &[Block]) -> bool {
        rgb_conflicts(frame, &self.tables, self.h, self.v)
    }

    fn trial(&self, g: usize, b: &Block) -> Vec<Block> {
        let mut frame = self.frame(g / self.ns).to_vec();
        frame[g % self.ns] = *b;
        frame
    }

    fn options(&self, g: usize, tries: &mut i64) -> (Vec<Flip>, Vec<Block>) {
        let (pool, coeff, n) = self.local_options(g, self.raw());
        *tries += n;
        (pool, coeff)
    }

    fn trials(&self, g: usize, coeff: &[Block]) -> Vec<Block> {
        let q = &self.qt[self.geo().blk_comp[g]];
        std::iter::once(self.pix[g])
            .chain(coeff.iter().map(|c| idct_block(c, q)))
            .collect()
    }

    fn clip_costs(&self, g: usize, blocks: &[Block], native: bool) -> Vec<f32> {
        let mut frame = self.frame(g / self.ns).to_vec();
        blocks
            .iter()
            .map(|b| {
                frame[g % self.ns] = *b;
                if native {
                    self.native_over(&frame)
                } else {
                    self.over(&frame)
                }
            })
            .collect()
    }

    fn eval_color(&self, g: usize, flip: Flip, gain: f32, reason: &str) -> Option<Cand> {
        let m = (g / self.ns) as i64;
        let mut c = self.eval_flip(flip.0, flip.1, (m, m + 1));
        if c.status != Status::Valid
            || c.g_sync != Some(g as i64 + 1)
            || c.shift != 0
            || c.any_delta()
        {
            return None;
        }
        c.score = Some(-f64::from(gain));
        c.why = reason.into();
        Some(c)
    }

    fn find_edit(&self) -> Edit {
        let excess: Vec<_> = (0..self.d.n)
            .map(|m| {
                if interior(m, self.geo()) {
                    self.over(self.frame(m))
                } else {
                    0.
                }
            })
            .collect();
        let mut ids: Vec<_> = (0..self.d.n).filter(|&m| excess[m] > 24.).collect();
        if ids.len() > 16 {
            let spread: [usize; 8] = from_fn(|j| ids[j * (ids.len() - 1) / 7]);
            largest(&mut ids, |m| excess[m], 16);
            ids.extend(spread);
            ids.sort_unstable();
            ids.dedup();
        }
        ids.retain(|&m| self.conflict(self.frame(m)));
        if ids.len() > 2 {
            return (None, 0);
        }
        if !ids.is_empty() {
            return self.resolve_conflict(&ids, &excess);
        }
        let mut tries = 0;
        macro_rules! attempt {
            ($action:expr) => {{
                let (pick, n) = $action;
                tries += n;
                if pick.is_some() {
                    return (pick, tries);
                }
            }};
        }
        let full = self.h * self.v == 1;
        attempt!(self.color_texture(&excess));
        if full && !self.periodic() {
            attempt!(self.color_projection(&excess));
        }
        attempt!(self.chroma_sign());
        attempt!(self.chroma_magnitude(&excess));
        if !full {
            attempt!(self.saturated_sign());
        }
        attempt!(self.palette_sign());
        if full {
            attempt!(self.chroma_run());
            attempt!(self.translated_color_edit());
        }
        attempt!(self.overflow_slip(&excess));
        if !full {
            attempt!(self.sibling_magnitude(&excess));
        }
        (None, tries)
    }

    fn resolve_conflict(&self, bad: &[usize], excess: &[f32]) -> Edit {
        let mut tries = 0;
        let mut best = None;
        let mut strongest = f32::NEG_INFINITY;
        for &m in bad {
            let mut choices = Vec::new();
            for slot in 0..self.ns {
                let g = m * self.ns + slot;
                if g + 1 >= self.iv_end_block(g) {
                    continue;
                }
                let (pool, coeff) = self.options(g, &mut tries);
                let qt = &self.tables[slot];
                let mut frame = self.frame(m).to_vec();
                let mut eligible = Vec::new();
                let mut blocks = Vec::new();
                for (flip, c) in pool.into_iter().zip(&coeff) {
                    let block = idct_block(c, qt);
                    frame[slot] = block;
                    let over = self.over(&frame);
                    if over >= excess[m]
                        || sample_conflicts(&[block], qt)[0]
                        || self.conflict(&frame)
                    {
                        continue;
                    }
                    blocks.push(block);
                    eligible.push((flip, over));
                }
                if blocks.is_empty() {
                    continue;
                }
                let (_, seam, joint) = self.local_costs(g, &blocks);
                for (i, (flip, over)) in eligible.into_iter().enumerate() {
                    choices.push((
                        joint[0] - joint[i + 1] + excess[m] - over,
                        seam[0] - seam[i + 1],
                        flip,
                        g,
                    ));
                }
            }
            if choices.is_empty() {
                continue;
            }
            choices.sort_unstable_by(|a, b| b.partial_cmp(a).unwrap());
            let (gain, seam, flip, g) = choices[0];
            if gain < 12.
                || seam < 4.
                || (choices.len() > 1 && gain - choices[1].0 < 4.)
                || gain <= strongest
            {
                continue;
            }
            if let Some(c) =
                self.eval_color(g, flip, gain, "restores plausible joint color samples")
            {
                best = Some(c);
                strongest = gain;
            }
        }
        (best, tries)
    }
}

fn clip_norm(b: &Block) -> f32 {
    sum_by(64, |i| (b[i] - b[i].clamp(-128., 127.)).powi(2)).sqrt()
}

fn norm(b: &Block) -> f32 {
    sum_by(64, |i| b[i] * b[i]).sqrt()
}
fn dot(a: &Block, b: &Block) -> f32 {
    sum_by(64, |i| a[i] * b[i])
}
fn center(b: &Block) -> Block {
    let mean = mean32(b);
    from_fn(|i| b[i] - mean)
}

fn flip_sign(v: i32) -> i32 {
    let mag = (3 << v.unsigned_abs().ilog2()) - 1;
    v - v.signum() * mag
}

fn changed_mode(a: &Block, b: &Block) -> Option<usize> {
    let mut diff = (0..64).filter(|&k| a[k] != b[k]);
    let k = diff.next()?;
    diff.next().is_none().then_some(k)
}

fn diff_index(i: usize, vertical: bool, order: usize) -> (usize, usize) {
    if vertical {
        (i, 8)
    } else {
        (i + i / (8 - order) * order, 1)
    }
}

fn directional(b: &Block, i: usize, stride: usize, order: usize) -> f32 {
    let a = b[i + stride] - b[i];
    if order == 1 {
        a
    } else {
        b[i + 2 * stride] - b[i + stride] - a
    }
}

fn color_difference(rgb: &Channels, vertical: bool, order: usize, log: bool) -> f32 {
    sum_by((8 - order) * 8, |i| {
        let (i, stride) = diff_index(i, vertical, order);
        let x = sum_by(3, |c| directional(&rgb[c], i, stride, order).powi(2)).sqrt();
        if log {
            log1pf(x / 5.)
        } else {
            x
        }
    })
}

impl ColorScan<'_> {
    fn neighbors(&self, g: usize) -> (Edges, Edges) {
        let geo = self.geo();
        let (h, v) = geo.hv[geo.blk_comp[g]];
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let dx = self.ns - h + 1;
        let dy = geo.mcux * self.ns - (v - 1) * h;
        self.neighbour_edges(
            g - if y % v > 0 { h } else { dy },
            g + if y % v == v - 1 { dy } else { h },
            g - if x % h > 0 { 1 } else { dx },
            g + if x % h == h - 1 { dx } else { 1 },
        )
    }

    fn jumps(&self, g: usize, blocks: &[Block]) -> Vec<f32> {
        let (reference, _) = self.neighbors(g);
        blocks
            .iter()
            .map(|b| {
                let edge = borders(b);
                sum_by(32, |i| (edge[i / 8][i % 8] - reference[i / 8][i % 8]).abs())
            })
            .collect()
    }

    fn impossible_color(&self, g: usize, b: &Block) -> bool {
        sample_conflicts(&[*b], &self.tables[g % self.ns])[0] || self.conflict(&self.trial(g, b))
    }
}
