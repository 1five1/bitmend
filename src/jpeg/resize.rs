use super::local::{activity, log1pf};
use super::repair::{Cand, Repairer, Status};
use super::scan::{block_variation, dct_basis, idct_block, outside8, sample_conflicts, Block};
use crate::numpy::{argsort32, median32, sum_by};
use std::collections::BTreeSet;

const N: usize = 40;
type Tile = [[f32; N]; N];

pub(crate) fn residual_basis(cols: &[Vec<f64>], n: usize) -> Vec<Vec<f64>> {
    if cols.len() >= n {
        return Vec::new();
    }
    let mut work = cols.to_vec();
    let apply = |v: &[f64], w: &mut [f64]| {
        let scale = 2. * v.iter().zip(w.iter()).map(|(a, b)| a * b).sum::<f64>();
        for (x, y) in w.iter_mut().zip(v) {
            *x -= scale * y;
        }
    };
    for i in 0..work.len() {
        let (first, rest) = work.split_at_mut(i + 1);
        let v = &mut first[i][i..];
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm == 0. {
            continue;
        }
        v[0] += norm.copysign(v[0]);
        let length = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in &mut *v {
            *x /= length;
        }
        for w in rest {
            apply(v, &mut w[i..]);
        }
    }
    (cols.len()..n)
        .map(|k| {
            let mut e = vec![0.; n];
            e[k] = 1.;
            for i in (0..work.len()).rev() {
                apply(&work[i][i..], &mut e[i..]);
            }
            e
        })
        .collect()
}

pub(super) fn solve<const M: usize>(
    mut a: Vec<Vec<f64>>,
    mut b: Vec<[f64; M]>,
) -> Option<Vec<[f64; M]>> {
    let n = a.len();
    for i in 0..n {
        let pivot = (i..n).max_by(|&k, &l| a[k][i].abs().total_cmp(&a[l][i].abs()))?;
        a.swap(i, pivot);
        b.swap(i, pivot);
        let d = a[i][i];
        if !d.is_finite() || d == 0. {
            return None;
        }
        for x in &mut a[i][i + 1..] {
            *x /= d;
        }
        for x in &mut b[i] {
            *x /= d;
        }
        let (left, right) = a.split_at_mut(i + 1);
        for (k, row) in right.iter_mut().enumerate() {
            let factor = row[i];
            for j in i + 1..n {
                row[j] -= factor * left[i][j];
            }
            for j in 0..M {
                b[i + 1 + k][j] -= factor * b[i][j];
            }
        }
    }
    for i in (0..n).rev() {
        for k in i + 1..n {
            for j in 0..M {
                b[i][j] -= a[i][k] * b[k][j];
            }
        }
    }
    b.iter().flatten().all(|x| x.is_finite()).then_some(b)
}

fn sinc(x: f64) -> f64 {
    if x == 0. {
        1.
    } else {
        let t = x * std::f64::consts::PI;
        t.sin() / t
    }
}

fn weights(x: usize, ratio: f64, length: usize, model: usize) -> Option<Vec<Vec<f64>>> {
    let src = (length as f64 * ratio).round_ties_even() as i32;
    let first = (8 * (x - 2)) as f64;
    let points: [f64; N] = std::array::from_fn(|i| (first + i as f64 + 0.5) * ratio - 0.5);
    let left = (points[0] as i32 - 3).max(0);
    let right = (points[N - 1] as i32 + 4).min(src);
    let mut cols: Vec<_> = (left..right).map(|_| vec![0.; N]).collect();
    for (k, p) in points.iter().enumerate() {
        let mut total = 0.;
        for (i, col) in cols.iter_mut().enumerate() {
            let d = (*p - (left as usize + i) as f64).abs();
            col[k] = match model {
                0 if d < 3. => sinc(d) * sinc(d / 3.),
                1 if d <= 1. => 1. + d * d * (-2.5 + 1.5 * d),
                1 if d < 2. => 2. + d * (-4. + d * (2.5 - 0.5 * d)),
                2 => (1. - d).max(0.),
                _ => 0.,
            };
            total += col[k];
        }
        if total <= 0. {
            return None;
        }
        for c in &mut cols {
            c[k] /= total;
        }
    }
    Some(cols)
}

#[derive(Clone, Copy)]
struct Axis {
    width: usize,
    height: usize,
    vertical: bool,
}

impl Axis {
    fn new(w: usize, h: usize, vertical: bool) -> Self {
        if vertical {
            Self {
                width: h,
                height: w,
                vertical,
            }
        } else {
            Self {
                width: w,
                height: h,
                vertical,
            }
        }
    }
    fn index(self, row: usize, col: usize) -> usize {
        if self.vertical {
            col * self.height + row
        } else {
            row * self.width + col
        }
    }
    fn freq(self, u: usize, v: usize) -> usize {
        if self.vertical {
            v * 8 + u
        } else {
            u * 8 + v
        }
    }
    fn center(self, x: usize) -> usize {
        x.clamp(2, self.width - 3)
    }
    fn strip(self, coef: &[Block], y: usize, x: usize, u: usize) -> [f32; N] {
        std::array::from_fn(|i| coef[self.index(y, x - 2 + i / 8)][self.freq(u, i % 8)])
    }
}

fn sampled(start: usize, n: usize) -> Vec<usize> {
    let count = n.min(24);
    (0..count)
        .map(|i| start + i * (n - 1) / (count - 1).max(1))
        .collect()
}

fn lanczos_supported(pix: &[Block], grid: &[usize], ax: Axis, ratio: f64, length: usize) -> bool {
    let w = ax.width.min(length / 8);
    if w < 5 || ax.height < 5 {
        return false;
    }
    let rows = sampled(0, ax.height);
    let mut cost = [0f64; 3];
    for x in sampled(2, w - 4) {
        for (m, score) in cost.iter_mut().enumerate() {
            let Some(cols) = weights(x, ratio, length, m) else {
                return false;
            };
            let mut a = vec![vec![0.; N]; N];
            let mut rhs = vec![[0.; 8]; N];
            for i in 0..N {
                a[i][i] = 1e-3;
                if (16..24).contains(&i) {
                    rhs[i][i - 16] = 1e-3;
                }
                for j in 0..N {
                    a[i][j] += cols.iter().map(|c| c[i] * c[j]).sum::<f64>();
                }
            }
            let Some(n) = solve(a, rhs) else { return false };
            for &y in &rows {
                for u in 0..8 {
                    let mut sample = [0.; 8];
                    for (j, r) in n.iter().enumerate() {
                        let value = pix[grid[ax.index(y, x - 2 + j / 8)]][ax.freq(u, j % 8)] as f64;
                        for k in 0..8 {
                            sample[k] += value * r[k];
                        }
                    }
                    *score += sample.iter().map(|x| x.abs()).sum::<f64>();
                }
            }
        }
    }
    1.1 * cost[0] < cost[1].min(cost[2])
}

struct Projection {
    image: Box<Tile>,
    basis: Vec<Vec<f64>>,
}

fn projector(x: usize, ratio: f64, length: usize) -> Projection {
    let mut image = Box::new([[0.; N]; N]);
    for (i, row) in image.iter_mut().enumerate() {
        row[i] = 1.;
    }
    let Some(mut cols) = weights(x, ratio, length, 0) else {
        return Projection {
            image,
            basis: vec![],
        };
    };
    cols.retain(|c| c.iter().map(|x| x * x).sum::<f64>().sqrt() > 0.05);
    let a = dct_basis();
    for c in &mut cols {
        for strip in c.chunks_exact_mut(8) {
            let t: [f64; 8] =
                std::array::from_fn(|v| (0..8).map(|i| a[i * 8 + v] as f64 * strip[i]).sum());
            strip.copy_from_slice(&t);
        }
    }
    let basis = residual_basis(&cols, N);
    for i in 0..N {
        for j in 0..N {
            image[i][j] -= basis.iter().map(|c| c[i] * c[j]).sum::<f64>() as f32;
        }
    }
    Projection { image, basis }
}

fn residual(p: &Tile, i: usize, j: usize) -> f32 {
    (i == j) as u8 as f32 - p[i][j]
}

fn category_delta(coef: f32, q: f32) -> f32 {
    if coef == 0. {
        return 0.;
    }
    let mag = (coef / q).abs().round() as u32;
    if mag == 0 {
        return 0.;
    }
    -coef.signum() * ((3 * (1 << mag.ilog2()) - 1) as f32) * q
}

struct Model {
    ax: Axis,
    projections: Vec<Projection>,
}

impl Model {
    fn new(ax: Axis, ratio: f64, length: usize) -> Self {
        let projections = (2..ax.width - 2)
            .map(|x| projector(x, ratio, length))
            .collect();
        Self { ax, projections }
    }
    fn at(&self, x: usize) -> &Projection {
        &self.projections[self.ax.center(x) - 2]
    }
    fn score(
        &self,
        coef: &[Block],
        q: &Block,
        peak: &mut [f32],
        gains: &mut [Block],
        removed: &mut [Block],
    ) {
        let ax = self.ax;
        for j in 0..ax.width {
            let x = ax.center(j);
            let offset = (j + 2 - x) * 8;
            let p = &self.at(x).image;
            let n: [[f32; 8]; N] =
                std::array::from_fn(|i| std::array::from_fn(|k| residual(p, i, offset + k)));
            for u in 0..8 {
                let mut noise = [0f32; 8];
                for (i, row) in n.iter().enumerate() {
                    let variance = q[ax.freq(u, i % 8)].powi(2) / 12.;
                    for k in 0..8 {
                        noise[k] += variance * (row[k] * row[k]);
                    }
                }
                for y in 0..ax.height {
                    let id = ax.index(y, j);
                    let mut err = [0f32; 8];
                    let line = ax.strip(coef, y, x, u);
                    for i in 0..N {
                        for k in 0..8 {
                            err[k] += line[i] * n[i][k];
                        }
                    }
                    for k in 0..8 {
                        if x == j {
                            peak[id] = peak[id].max(err[k].abs());
                        }
                        let index = ax.freq(u, k);
                        let v = coef[id][index];
                        let shift = category_delta(v, q[index]) * n[offset + k][k];
                        let change = v * n[offset + k][k];
                        gains[id][index] -= shift * (2. * err[k] + shift) / noise[k].max(1e-5);
                        removed[id][index] += change * (2. * err[k] - change) / noise[k].max(1e-5);
                    }
                }
            }
        }
    }
}

#[inline(always)]
fn multiply(a: &Tile, b: &Tile, out: &mut Tile) {
    for i in 0..N {
        out[i].fill(0.);
        for (k, row) in b.iter().enumerate() {
            for j in 0..N {
                out[i][j] += a[i][k] * row[j];
            }
        }
    }
}

fn project(tile: &Tile, py: &Tile, px: &Tile) -> Box<Tile> {
    let mut temp = Box::new([[0.; N]; N]);
    let mut result = Box::new([[0.; N]; N]);
    multiply(py, tile, &mut temp);
    multiply(&temp, px, &mut result);
    result
}

struct Window {
    tile: Box<Tile>,
    px: Box<Tile>,
    py: Box<Tile>,
}
struct Error {
    raw: Vec<f32>,
    remaining: Vec<f32>,
    score: Vec<f32>,
}

impl Window {
    fn new(
        coef: &[Block],
        x: usize,
        y: usize,
        bx: &Model,
        by: &Model,
        repair: &Repairer,
    ) -> Option<Self> {
        let xc = bx.ax.center(x);
        let yc = by.ax.center(y);
        if (xc + 3) * 8 > repair.geo().x || (yc + 3) * 8 > repair.geo().y {
            return None;
        }
        let rotate = |center: usize, target: usize, i: usize| (i + (target + 5 - center) * 8) % N;
        let mut tile = Box::new([[0.; N]; N]);
        let mut px = tile.clone();
        let mut py = tile.clone();
        let vx = &bx.at(xc).image;
        let vy = &by.at(yc).image;
        for i in 0..N {
            let r = rotate(yc, y, i);
            for j in 0..N {
                let s = rotate(xc, x, j);
                tile[i][j] = coef[bx.ax.index(yc - 2 + r / 8, xc - 2 + s / 8)][(r % 8) * 8 + s % 8];
                px[i][j] = vx[rotate(xc, x, i)][s];
                py[i][j] = vy[r][rotate(yc, y, j)];
            }
        }
        Some(Self { tile, px, py })
    }
    fn with(&self, block: &Block) -> Box<Tile> {
        let mut a = self.tile.clone();
        for j in 0..8 {
            a[16 + j][16..24].copy_from_slice(&block[8 * j..8 * j + 8]);
        }
        a
    }
    fn error(&self, values: &[Block], q: &Block) -> Error {
        let mut raw = Vec::with_capacity(values.len());
        let mut remaining = Vec::with_capacity(values.len());
        for block in values {
            let base = self.with(block);
            let mut current = base.clone();
            for iter in 0..4 {
                let mut estimate = project(&current, &self.py, &self.px);
                if iter == 0 || iter == 3 {
                    let error = sum_by(64, |j| {
                        let (r, c) = (16 + j / 8, 16 + j % 8);
                        (current[r][c] - estimate[r][c]).powi(2)
                    })
                    .sqrt();
                    if iter == 0 {
                        raw.push(error);
                    } else {
                        remaining.push(error);
                    }
                }
                if iter == 3 {
                    break;
                }
                for r in 0..N {
                    for c in 0..N {
                        let half = q[(r % 8) * 8 + c % 8] / 2.;
                        estimate[r][c] =
                            base[r][c] + (estimate[r][c] - base[r][c]).clamp(-half, half);
                    }
                }
                current = estimate;
            }
        }
        let score = raw
            .iter()
            .zip(&remaining)
            .map(|(&a, &b)| a + 2. * b)
            .collect();
        Error {
            raw,
            remaining,
            score,
        }
    }

    fn precision(&self, values: &[Block], q: &Block) -> Vec<f64> {
        let mut costs = vec![0.; values.len()];
        for (vertical, p) in [(false, &*self.px), (true, &*self.py)] {
            let ax = Axis::new(1, 1, vertical);
            let n: Vec<Vec<f64>> = (0..N)
                .map(|i| {
                    (0..N)
                        .map(|j| (i == j) as u8 as f64 - p[i][j] as f64)
                        .collect()
                })
                .collect();
            for u in 0..8 {
                let mut a: Vec<Vec<_>> = p
                    .iter()
                    .map(|row| row.iter().map(|&x| x as f64).collect())
                    .collect();
                let mut b = vec![[0.; 8]; N];
                for i in 0..N {
                    for j in 0..N {
                        let factor = n[i][j] * (q[ax.freq(u, j % 8)].powi(2) / 12.) as f64;
                        for k in 0..N {
                            a[i][k] += factor * n[j][k];
                        }
                    }
                    b[i].copy_from_slice(&n[i][16..24]);
                }
                let Some(solution) = solve(a, b) else {
                    return vec![0.; values.len()];
                };
                let mut weight = [[0.; 8]; N];
                let mut gradient = [0.; 8];
                for i in 0..N {
                    for j in 0..N {
                        for k in 0..8 {
                            weight[i][k] += n[i][j] * solution[j][k];
                        }
                    }
                    let source = if vertical {
                        self.tile[i][16 + u]
                    } else {
                        self.tile[16 + u][i]
                    };
                    for k in 0..8 {
                        gradient[k] += source as f64 * weight[i][k];
                    }
                }
                for (dst, v) in costs.iter_mut().zip(values) {
                    let delta: [f64; 8] = std::array::from_fn(|k| {
                        let j = ax.freq(u, k);
                        (v[j] - values[0][j]) as f64
                    });
                    for k in 0..8 {
                        let shift = (0..8).map(|j| delta[j] * weight[16 + j][k]).sum::<f64>();
                        *dst += (2. * gradient[k] + shift) * delta[k];
                    }
                }
            }
        }
        if costs.iter().any(|x| !x.is_finite()) {
            costs.fill(0.);
        }
        costs
    }

    fn background(
        &self,
        values: &[Block],
        q: &Block,
        order: &[usize],
        errors: &Error,
    ) -> Option<usize> {
        let (i, j, k) = (order[0], order[1], order[2]);
        let Error {
            score,
            raw,
            remaining,
        } = errors;
        if i == 0
            || j == 0
            || score[j] - score[i] > 2.
            || remaining[i].max(remaining[j]) > 0.1
            || raw[i].max(raw[j]) > 0.55 * raw[0]
            || score[k] < raw[i].max(raw[j]) + 1.
        {
            return None;
        }
        let mut surround = Vec::new();
        for b in 0..25 {
            if b != 12 {
                let coef =
                    std::array::from_fn(|j| self.tile[8 * (b / 5) + j / 8][8 * (b % 5) + j % 8]);
                surround.extend(idct_block(&coef, &[1.; 64]));
            }
        }
        let median = median32(&surround);
        let scale = median32(
            &surround
                .iter()
                .map(|&x| (x - median).abs())
                .collect::<Vec<_>>(),
        )
        .max(1.);
        if scale > 2. {
            return None;
        }
        let selected = [values[0], values[i], values[j]];
        let precision = self.precision(&selected, q);
        if precision[1].max(precision[2]) > -20. {
            return None;
        }
        let clipped = selected.each_ref().map(|b| {
            let est = project(&self.with(b), &self.py, &self.px);
            std::array::from_fn(|j| {
                b[j] + (est[16 + j / 8][16 + j % 8] - b[j]).clamp(-q[j] / 2., q[j] / 2.)
            })
        });
        let mut choice = None;
        for blocks in [selected, clipped] {
            let cost = blocks.each_ref().map(|b| {
                let pix = idct_block(b, &[1.; 64]);
                sum_by(64, |k| log1pf(((pix[k] - median) / scale).powi(2)))
            });
            if cost[0] - cost[1].min(cost[2]) < 24. || (cost[1] - cost[2]).abs() < 4. {
                return None;
            }
            let winner = if cost[2] < cost[1] { j } else { i };
            if choice.is_some_and(|c| c != winner) {
                return None;
            }
            choice = Some(winner);
        }
        choice
    }
}

fn clip(block: &Block) -> f32 {
    sum_by(64, |k| (block[k] - block[k].clamp(-128., 127.)).powi(2)).sqrt()
}

fn matches_precision(cost: &[f64], i: usize, limit: f64, lead: f64) -> bool {
    cost[i] <= limit
        && cost
            .iter()
            .enumerate()
            .all(|(j, &v)| j == i || cost[i] + lead < v)
}

fn margin(cost: &[f32], i: usize) -> f32 {
    cost.iter()
        .enumerate()
        .filter_map(|(j, &v)| (j != i).then_some(v - cost[i]))
        .fold(f32::INFINITY, f32::min)
}

struct Candidates {
    edits: Vec<(usize, u8)>,
    values: Vec<Block>,
}
struct Resize<'a> {
    r: &'a Repairer,
    raw: &'a [usize],
    grid: Vec<usize>,
    coef: Vec<Block>,
    bx: Model,
    by: Model,
    q: &'a Block,
}

impl Resize<'_> {
    fn candidates(&self, id: usize, tries: &mut i64) -> Option<Candidates> {
        let g = self.grid[id];
        if g + 1 >= self.r.iv_end_block(g) {
            return None;
        }
        let (edits, blocks, n) = self.r.local_options(g, &self.raw);
        *tries += n;
        if edits.len() < 2 {
            return None;
        }
        let mut values = vec![self.coef[id]];
        values.extend(
            blocks
                .iter()
                .map(|b| std::array::from_fn(|j| b[j] * self.q[j])),
        );
        Some(Candidates { edits, values })
    }

    fn candidate(&self, id: usize, edit: (usize, u8), score: f32, why: &str) -> Option<Cand> {
        let g = self.grid[id];
        let m = (g / self.r.ns) as i64;
        let mut c = self.r.eval_flip(edit.0, edit.1, (m, m + 1));
        if c.status != Status::Valid
            || c.g_sync != Some(g as i64 + 1)
            || c.shift != 0
            || c.any_delta()
        {
            return None;
        }
        c.score = Some(score as f64);
        c.why = why.into();
        Some(c)
    }

    fn window(&self, id: usize) -> Option<Window> {
        let w = self.bx.ax.width;
        Window::new(&self.coef, id % w, id / w, &self.bx, &self.by, self.r)
    }

    fn find(&self) -> (Option<Cand>, i64) {
        let n = self.grid.len();
        let (w, h) = (self.bx.ax.width, self.by.ax.width);
        let mut errx = vec![0.; n];
        let mut erry = vec![0.; n];
        let mut gains = vec![[0.; 64]; n];
        let mut removed = gains.clone();
        self.bx
            .score(&self.coef, self.q, &mut errx, &mut gains, &mut removed);
        self.by
            .score(&self.coef, self.q, &mut erry, &mut gains, &mut removed);
        let peaks: Vec<_> = (0..n)
            .map(|i| {
                let (x, y) = (i % w, i / w);
                if x < 2 || y < 2 || x + 2 >= w || y + 2 >= h {
                    0.
                } else {
                    errx[i].hypot(erry[i])
                }
            })
            .collect();
        let mut suspects = Vec::new();
        for id in argsort32(&peaks).into_iter().rev().take(1024) {
            if peaks[id] < 12. {
                break;
            }
            let Some(window) = self.window(id) else {
                continue;
            };
            let error = window.error(&self.coef[id..=id], self.q);
            if error.remaining[0] >= 6. {
                suspects.push((error.remaining[0] / error.raw[0].max(1.), id));
            }
        }
        suspects.sort_by(|a, b| b.partial_cmp(a).unwrap());
        let mut shortlist: Vec<_> = suspects.iter().take(16).map(|&(_, id)| id).collect();
        let strong = shortlist.len();
        let signs: Vec<_> = gains
            .iter()
            .zip(&removed)
            .map(|(gain, undo)| (1..64).map(|k| gain[k].max(undo[k])).fold(0f32, f32::max))
            .collect();
        drop(gains);
        drop(removed);
        for id in argsort32(&signs).into_iter().rev().take(32) {
            if signs[id] < 16. {
                break;
            }
            if !shortlist.contains(&id) {
                shortlist.push(id);
            }
        }

        let mut best: Option<Cand> = None;
        let mut tries = 0;
        for (index, id) in shortlist.into_iter().enumerate() {
            let Some(win) = self.window(id) else { continue };
            let Some(Candidates { edits, values }) = self.candidates(id, &mut tries) else {
                continue;
            };
            let error = win.error(&values, self.q);
            let Error {
                raw,
                remaining,
                score,
            } = &error;
            let order = argsort32(score);
            let (mut i, runner) = (order[0], order[1]);
            if i == 0 || remaining[i] > 1. {
                continue;
            }
            let changed: Vec<_> = (0..64).filter(|&k| values[i][k] != values[0][k]).collect();
            if let Some(j) = win.background(&values, self.q, &order, &error) {
                i = j;
            } else if index >= strong
                && remaining[0] >= 4.
                && raw[i] < 0.55 * raw[0]
                && changed.len() > 1
            {
                if !matches_precision(&win.precision(&values, self.q), i, -40., 6.) {
                    continue;
                }
            } else if index < strong && raw[i] <= 0.7 * raw[0] {
                if score[i] + 2. >= score[runner]
                    && (raw[i] > 0.5 * raw[0]
                        || !matches_precision(&win.precision(&values, self.q), i, -36., 2.))
                {
                    continue;
                }
            } else if signs[id] < 16.
                || remaining[0] < 2.
                || remaining[i] > 0.3 * remaining[0]
                || raw[i] > 0.9 * raw[0]
                || changed.len() != 1
                || values[i][changed[0]] * values[0][changed[0]] >= 0.
                || !matches_precision(&win.precision(&values, self.q), i, -16., 8.)
            {
                continue;
            }
            let fixed = idct_block(&values[i], &[1.; 64]);
            let before = &self.r.pix[self.grid[id]];
            let (old, new) = (clip(before), clip(&fixed));
            if new > old
                || (remaining[0] < 6.
                    && new == old
                    && activity(&[fixed])[0] > activity(&[*before])[0])
                || sample_conflicts(&[fixed], self.q)[0]
                || best
                    .as_ref()
                    .is_some_and(|c| remaining[0] as f64 <= -c.sc())
            {
                continue;
            }
            if let Some(c) = self.candidate(
                id,
                edits[i - 1],
                -remaining[0],
                "restores consistency with inferred resampling",
            ) {
                best = Some(c);
            }
        }
        if best.is_none() {
            best = self.weighted(&mut tries);
        }
        (best, tries)
    }
}

impl Repairer {
    pub(crate) fn resize_edit(&self) -> (Option<Cand>, i64) {
        let geo = self.geo();
        let (w, h) = (geo.bw[0], geo.bh[0]);
        let q = &self.qt[0];
        if w.min(h) < 5 || w * 8 < geo.x || h * 8 < geo.y || q.iter().any(|&v| v <= 0.) {
            return (None, 0);
        }
        let Some(rx) = self.resize_ratio(false) else {
            return (None, 0);
        };
        let Some(ry) = self.resize_ratio(true) else {
            return (None, 0);
        };
        if (rx - ry).abs() > 0.002 {
            return (None, 0);
        }
        let (_, _, grid) = self.comp_grid(0);
        let (x, y) = (Axis::new(w, h, false), Axis::new(w, h, true));
        if !lanczos_supported(&self.pix, &grid, x, rx, geo.x)
            || !lanczos_supported(&self.pix, &grid, y, ry, geo.y)
        {
            return (None, 0);
        }
        let dense = self.d.coef_array();
        let coef = grid
            .iter()
            .map(|&g| std::array::from_fn(|j| dense[g][j] * q[j]))
            .collect();
        drop(dense);
        Resize {
            r: self,
            raw: self.raw_index(),
            grid,
            coef,
            q,
            bx: Model::new(x, rx, geo.x),
            by: Model::new(y, ry, geo.y),
        }
        .find()
    }
}

type Center = [Block; 8];
type Centers = Vec<Option<Box<Center>>>;
struct Weighted {
    gradient: Vec<Block>,
    x: Centers,
    y: Centers,
}

impl Model {
    fn weighted_rows(
        &self,
        coef: &[Block],
        variance: &[f64; 64],
        gradient: &mut [Block],
    ) -> Option<Centers> {
        let ax = self.ax;
        let mut centers: Centers = (0..ax.width).map(|_| None).collect();
        for x in 2..ax.width - 2 {
            let basis = &self.at(x).basis;
            let n = basis.len();
            if n == 0 {
                continue;
            }
            let mut center = Box::new([[0.; 64]; 8]);
            for u in 0..8 {
                let mut covariance = vec![vec![0.; n]; n];
                let mut rhs = vec![[0.; 8]; n];
                for (i, row) in covariance.iter_mut().enumerate() {
                    rhs[i].copy_from_slice(&basis[i][16..24]);
                    for k in 0..N {
                        let factor = basis[i][k] * variance[ax.freq(u, k % 8)];
                        for j in 0..n {
                            row[j] += factor * basis[j][k];
                        }
                    }
                }
                let solution = solve(covariance, rhs)?;
                let mut rows = [[0f32; 8]; N];
                for i in 0..N {
                    for k in 0..8 {
                        rows[i][k] =
                            (0..n).map(|j| basis[j][i] * solution[j][k]).sum::<f64>() as f32;
                    }
                }
                for i in 0..8 {
                    center[u][i * 8..i * 8 + 8].copy_from_slice(&rows[16 + i]);
                }
                for y in 0..ax.height {
                    let strip = ax.strip(coef, y, x, u);
                    let mut value = [0.; 8];
                    for i in 0..N {
                        for k in 0..8 {
                            value[k] += strip[i] * rows[i][k];
                        }
                    }
                    let dst = &mut gradient[ax.index(y, x)];
                    for k in 0..8 {
                        dst[ax.freq(u, k)] += value[k];
                    }
                }
            }
            centers[x] = Some(center);
        }
        Some(centers)
    }
}

impl Weighted {
    fn costs(&self, id: usize, values: &[Block]) -> Vec<f32> {
        let x = self.x[id % self.x.len()].as_ref().unwrap();
        let y = self.y[id / self.x.len()].as_ref().unwrap();
        values
            .iter()
            .map(|value| {
                let delta: Block = std::array::from_fn(|j| value[j] - values[0][j]);
                sum_by(64, |j| {
                    let (u, v) = (j / 8, j % 8);
                    let mut vx = 0.;
                    let mut vy = 0.;
                    for k in 0..8 {
                        vx += delta[u * 8 + k] * x[u][k * 8 + v];
                        vy += delta[k * 8 + v] * y[v][k * 8 + u];
                    }
                    (2. * self.gradient[id][j] + vx + vy) * delta[j]
                })
            })
            .collect()
    }

    fn supports(&self, id: usize) -> bool {
        self.x[id % self.x.len()].is_some() && self.y[id / self.x.len()].is_some()
    }
}

impl Resize<'_> {
    fn variances(&self) -> Option<[[f64; 64]; 2]> {
        let mut counts = [0usize; 64];
        let mut energy = Vec::new();
        for row in &self.coef {
            if (row[0] / 8. + 0.5).abs() > 127.5 + self.q[0] / 16. {
                return None;
            }
            let e = sum_by(64, |j| row[j] * row[j]) - row[0] * row[0];
            if e > 1. {
                energy.push(e);
            }
            for j in 0..64 {
                counts[j] += usize::from(row[j] != 0.);
            }
        }
        if energy.len() < 64 {
            return None;
        }
        energy.sort_unstable_by(f32::total_cmp);
        let quartile = |k: usize| {
            let j = (energy.len() - 1) * k;
            energy[j / 4] + (energy[j.div_ceil(4)] - energy[j / 4]) * (j % 4) as f32 / 4.
        };
        if quartile(3) < 4. * quartile(1) {
            return None;
        }
        let plain = std::array::from_fn(|k| (self.q[k].powi(2) / 12. + 0.25) as f64);
        let scaled = std::array::from_fn(|k| {
            let rate = (counts[k] as f64 / self.coef.len() as f64).clamp(0.1, 1.);
            rate * (self.q[k].powi(2) / 12.) as f64 + 0.7
        });
        Some([plain, scaled])
    }

    fn weighted(&self, tries: &mut i64) -> Option<Cand> {
        let n = self.coef.len();
        let mut models = Vec::new();
        let mut choices = BTreeSet::new();
        let mut supported = vec![0u64; n];
        let w = self.bx.ax.width;
        for (pass, noise) in self.variances()?.iter().enumerate() {
            let mut gradient = vec![[0.; 64]; n];
            let x = self.bx.weighted_rows(&self.coef, noise, &mut gradient)?;
            let y = self.by.weighted_rows(&self.coef, noise, &mut gradient)?;
            let mut priority = vec![0f32; n];
            let mut growth = vec![0f32; n];
            for id in 2 * w..n - 2 * w {
                let row = &self.coef[id];
                let (xmat, ymat) = (&x[id % w], &y[id / w]);
                for j in 1..64 {
                    if row[j] == 0. {
                        continue;
                    }
                    let (u, v) = (j / 8, j % 8);
                    let diagonal = xmat.as_ref().map_or(0., |m| m[u][v * 9])
                        + ymat.as_ref().map_or(0., |m| m[v][u * 9]);
                    let delta = category_delta(row[j], self.q[j]);
                    let slope = gradient[id][j];
                    let gain = -delta * (2. * slope + diagonal * delta);
                    priority[id] = priority[id].max(gain);
                    if pass == 0 {
                        if u != 0 && v != 0 && delta.abs() > 2. * row[j].abs() && gain > 0. {
                            supported[id] |= 1 << j;
                        }
                        let amp = (row[j] / self.q[j]).abs() as usize;
                        if slope * row[j] < 0. && amp >= 2 {
                            let slope = 2. * slope.abs() * self.q[j];
                            let curve = diagonal * self.q[j].powi(2);
                            for bit in 0..amp.ilog2() {
                                let d = 1usize << bit;
                                if (amp & d) == 0 {
                                    growth[id] =
                                        growth[id].max(d as f32 * (slope - d as f32 * curve));
                                }
                            }
                        }
                    } else if gain < 4. {
                        supported[id] &= !(1 << j);
                    }
                }
                priority[id] /=
                    sum_by(64, |k| if k == 0 { 0. } else { row[k] * row[k] }).sqrt() + 16.;
            }
            for (scores, limit, min) in [(&growth, 64, 16.), (&priority, 32, 0.2)] {
                for id in argsort32(scores).into_iter().rev().take(limit) {
                    if scores[id] < min {
                        break;
                    }
                    choices.insert(id);
                }
            }
            models.push(Weighted { gradient, x, y });
        }
        let mut best: Option<Cand> = None;
        for id in choices {
            if !models[0].supports(id) {
                continue;
            }
            let Some(win) = self.window(id) else { continue };
            let Some(Candidates { edits, values }) = self.candidates(id, tries) else {
                continue;
            };
            let a = models[0].costs(id, &values);
            let b = models[1].costs(id, &values);
            if a.iter().chain(&b).any(|x| !x.is_finite()) {
                continue;
            }
            let i = argsort32(&a)[0];
            if i == 0 || a[i] > -8. || b[i] > -16. || margin(&a, i) < 2. || margin(&b, i) < 5. {
                continue;
            }
            let Error {
                score, remaining, ..
            } = win.error(&values, self.q);
            if argsort32(&score)[0] != i || remaining[i] > 0.25 {
                continue;
            }
            let pix: Vec<_> = values.iter().map(|v| idct_block(v, &[1.; 64])).collect();
            if clip(&pix[i]) > clip(&pix[0]) || sample_conflicts(&pix[i..=i], self.q)[0] {
                continue;
            }
            let tv: Vec<_> = pix.iter().map(block_variation).collect();
            let lead = margin(&score, i);
            if !(score[0] - score[i] >= 2.
                && lead >= 0.35
                && margin(&a, i) >= 4.
                && margin(&b, i) >= 10.
                && tv[0] - tv[i] >= (tv[0] / 8.).max(24.)
                && margin(&tv, i) >= 12.)
            {
                let delta: Block = std::array::from_fn(|j| values[i][j] - values[0][j]);
                if delta.iter().filter(|&&v| v != 0.).count() != 1
                    || sum_by(64, |j| values[0][j] * delta[j]) <= 0.
                    || a[i] > -16.
                    || b[i] > -20.
                    || score[0] - score[i] < 1.5
                    || lead < 0.25
                    || remaining[0] - remaining[i] < 0.4
                    || tv[i] > tv[0] * 1.01
                {
                    continue;
                }
                let (_, seam, _) = self.r.local_costs(self.grid[id], &pix[i..=i]);
                if seam[1] >= seam[0] {
                    continue;
                }
            }
            if best.as_ref().is_none_or(|c| c.sc() > a[i] as f64) {
                if let Some(c) = self.candidate(
                    id,
                    edits[i - 1],
                    a[i],
                    "quantization and activity estimates agree on an interpolation correction",
                ) {
                    best = Some(c);
                }
            }
        }
        best.or_else(|| self.resized_sign(tries, &models[1], supported))
    }

    fn resized_sign(&self, tries: &mut i64, model: &Weighted, supported: Vec<u64>) -> Option<Cand> {
        if supported.iter().map(|mask| mask.count_ones()).sum::<u32>() > 16384 {
            return None;
        }
        let mut best = None;
        let basis = dct_basis();
        for (id, mut mask) in supported.into_iter().enumerate() {
            if !model.supports(id) {
                continue;
            }
            while mask != 0 {
                let k = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let g = self.grid[id];
                let old = self.r.pix[g];
                let shift = category_delta(self.coef[id][k], self.q[k]);
                let new = std::array::from_fn(|j| {
                    old[j] + shift * basis[(j / 8) * 8 + k / 8] * basis[(j % 8) * 8 + k % 8]
                });
                if block_variation(&old) - block_variation(&new) < 64. {
                    continue;
                }
                let act = activity(&[old, new]);
                if act[0] - act[1] < 1.5 {
                    continue;
                }
                let Some(win) = self.window(id) else { continue };
                let Some(Candidates { edits, values }) = self.candidates(id, tries) else {
                    continue;
                };
                let mut target = self.coef[id];
                target[k] += shift;
                let mut indices = values.iter().enumerate().filter(|(_, v)| **v == target);
                let Some((i, _)) = indices.next() else {
                    continue;
                };
                if i == 0 || indices.next().is_some() {
                    continue;
                }
                let pixels: Vec<_> = values.iter().map(|v| idct_block(v, &[1.; 64])).collect();
                let (_, seam, joint) = self.r.local_costs(g, &pixels[1..]);
                let tv: Vec<_> = pixels.iter().map(block_variation).collect();
                if seam[0] - seam[i] < 1.
                    || margin(&seam, i) < 0.1
                    || margin(&joint, i) < 1.
                    || margin(&tv, i) < 32.
                    || margin(&activity(&pixels), i) < 1.
                {
                    continue;
                }
                let spread: Vec<_> = pixels
                    .iter()
                    .map(|p| {
                        let m = median32(p);
                        sum_by(64, |j| log1pf((p[j] - m).abs()))
                    })
                    .collect();
                if margin(&spread, i) < 4. || outside8(&pixels[0]) || outside8(&pixels[i]) {
                    continue;
                }
                let cost = model.costs(id, &values);
                if margin(&cost, i) < 1. {
                    continue;
                }
                let Error { raw, remaining, .. } = win.error(&values, self.q);
                if margin(&raw, i) < 0.1
                    || margin(&remaining, i) < 0.02
                    || remaining[i] > remaining[0] * 0.5
                    || remaining[i] > 0.25
                {
                    continue;
                }
                if let Some(c) = self.candidate(
                    id,
                    edits[i - 1],
                    cost[i],
                    "sign correction improves both resampling fit and texture",
                ) {
                    if c.g0 != Some(g as i64) {
                        continue;
                    }
                    if best.is_some() {
                        return None;
                    }
                    best = Some(c);
                }
            }
        }
        best
    }
}
