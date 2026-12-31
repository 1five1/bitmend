use super::local::{activity, log1pf, Suspect};
use super::repair::{borders, tone_fit, Cand, Repairer, Status};
use super::scan::*;
use crate::numpy::*;
use std::array::from_fn;
use std::collections::{BTreeMap, BTreeSet};

type Choice = (Option<Cand>, i64);
type Edit = (usize, u8);
type Edges = [[f32; 8]; 4];

struct Grid {
    w: usize,
    h: usize,
    ids: Vec<usize>,
}

impl Grid {
    fn luma(r: &Repairer) -> Self {
        let (w, h, ids) = r.comp_grid(0);
        Grid { w, h, ids }
    }

    fn inner(&self) -> impl Iterator<Item = usize> + '_ {
        (1..self.h.saturating_sub(1))
            .flat_map(move |y| (1..self.w.saturating_sub(1)).map(move |x| y * self.w + x))
    }

    fn neighbors(&self, i: usize) -> [usize; 4] {
        [i - self.w, i + self.w, i - 1, i + 1]
    }

    fn index(&self, r: &Repairer, g: usize) -> usize {
        r.geo().blk_by[g] * self.w + r.geo().blk_bx[g]
    }

    fn inside(&self, j: usize) -> bool {
        let (x, y) = (j % self.w, j / self.w);
        x > 0 && y > 0 && x + 1 < self.w && y + 1 < self.h
    }

    fn outer(&self, r: &Repairer, i: usize, depth: usize) -> Edges {
        let [a, b, c, d] = self.neighbors(i).map(|j| &r.pix[self.ids[j]]);
        [
            from_fn(|k| a[56 - depth * 8 + k]),
            from_fn(|k| b[depth * 8 + k]),
            from_fn(|k| c[8 * k + 7 - depth]),
            from_fn(|k| d[8 * k + depth]),
        ]
    }
}

fn fdct(p: &Block) -> Block {
    let a = dct_basis();
    mm8(&mm8(a, true, p, false), false, a, false)
}

fn spatial(p: &Block) -> Block {
    let a = dct_basis();
    mm8(&mm8(a, false, p, false), false, a, true)
}

fn quantize(p: &Block, q: &Block) -> Block {
    let c = fdct(p);
    from_fn(|k| (c[k] / q[k]).round_ties_even())
}

fn transpose(p: &Block) -> Block {
    from_fn(|k| p[k % 8 * 8 + k / 8])
}

fn project(a: &[f32; 8], mode: usize) -> f32 {
    let basis = dct_basis();
    (0..8).fold(0., |acc, i| a[i].mul_add(basis[8 * i + mode], acc))
}

fn sq(x: f32) -> f32 {
    x * x
}
fn norm(x: &[f32]) -> f32 {
    sum_by(x.len(), |j| sq(x[j])).sqrt()
}
fn clip(p: &Block) -> f32 {
    sum_by(64, |k| sq(p[k] - p[k].clamp(-128., 127.))).sqrt()
}
fn span(p: &[f32]) -> f32 {
    max(p) - min(p)
}
fn min(v: &[f32]) -> f32 {
    v.iter().copied().fold(f32::INFINITY, f32::min)
}
fn max(v: &[f32]) -> f32 {
    v.iter().copied().fold(f32::NEG_INFINITY, f32::max)
}
fn var(p: &[f32]) -> f32 {
    let m = mean32(p);
    sum_by(p.len(), |k| sq(p[k] - m)) / p.len() as f32
}
fn argmin(v: &[f32]) -> usize {
    (1..v.len()).fold(0, |best, i| if v[i] < v[best] { i } else { best })
}
fn second(v: &[f32]) -> f32 {
    let (mut a, mut b) = (f32::INFINITY, f32::INFINITY);
    for &x in v {
        if x < a {
            b = a;
            a = x;
        } else if x < b {
            b = x;
        }
    }
    b
}

fn shortlist<T: PartialOrd>(values: &[T], n: usize) -> Vec<usize> {
    let mut order: Vec<_> = (0..values.len()).collect();
    if order.len() > n {
        let start = order.len() - n;
        order.select_nth_unstable_by(start, |&i, &j| {
            values[i]
                .partial_cmp(&values[j])
                .unwrap_or(std::cmp::Ordering::Equal)
                .then(i.cmp(&j))
        });
        order.drain(..start);
    }
    order
}
fn close_competitor(v: &[f32], i: usize, gain: f32, lead: f32) -> bool {
    v[0] - v[i] < gain || second(v) - v[i] < lead
}

fn jump(edge: &Block, reference: &Edges, near: &Edges, floor: f32) -> f32 {
    let p = borders(edge);
    sum_by(32, |j| {
        let (i, k) = (j / 8, j % 8);
        log1pf((p[i][k] - reference[i][k]).abs() / (floor + (reference[i][k] - near[i][k]).abs()))
    })
}

fn residuals(a: &Edges, b: &Edges) -> Edges {
    from_fn(|j| from_fn(|k| a[j][k] - b[j][k]))
}

fn group_count(x: &[f32], y: &[f32]) -> usize {
    x.iter().zip(y).filter(|(a, b)| a != b).count()
}

fn unique_hit(list: &[Block], target: &Block) -> Option<usize> {
    let mut it = list.iter().enumerate().filter(|(_, v)| *v == target);
    let i = it.next()?.0;
    it.next().is_none().then_some(i)
}

impl Repairer {
    fn texture_cand(&self, g: usize, edit: Edit, gain: f32, reason: &str) -> Option<Cand> {
        let m = (g / self.ns) as i64;
        let mut c = self.eval_flip(edit.0, edit.1, (m, m + 1));
        if c.status != Status::Valid
            || c.g_sync != Some(g as i64 + 1)
            || c.shift != 0
            || c.any_delta()
        {
            return None;
        }
        c.score = Some(-f64::from(gain));
        c.why = reason.to_owned();
        Some(c)
    }

    fn texture_pixels(&self, g: usize, coef: &[Block]) -> Vec<Block> {
        std::iter::once(self.pix[g])
            .chain(coef.iter().map(|c| idct_block(c, &self.qt[0])))
            .collect()
    }

    fn texture_ac(&self, g: usize) -> &[i64] {
        let ac = &self.d.ac;
        let start = ac.partition_point(|&x| x < (g as i64) << 17);
        let end = ac.partition_point(|&x| x < ((g + 1) as i64) << 17);
        &ac[start..end]
    }

    fn texture_conflict(&self, p: &Block) -> bool {
        sample_conflicts(std::slice::from_ref(p), &self.qt[0])[0]
    }

    pub(crate) fn profile_shift(&self, starts: &[usize]) -> Choice {
        if starts.is_empty() || self.d.hdr().ri != 0 || self.dc_strength.is_empty() {
            return (None, 0);
        }
        let Some(tops) = &self.tops else {
            return (None, 0);
        };
        let raw = self.raw_index();
        let width = self.geo().mcux;
        let mut tries = 0;
        let mut options = Vec::new();
        for &g in starts {
            let m = g / self.ns;
            if (m % width).min(width - m % width) < 8
                || m < width
                || m + width >= self.d.n
                || self.dc_strength.iter().all(|v| v[m] < 8.)
            {
                continue;
            }
            for pos in self.d.blk_pos[g]..self.d.blk_pos[g + 1] {
                let mi = m as i64;
                let mut c = self.eval_flip(
                    self.d.start + raw[pos as usize / 8],
                    (pos % 8) as u8,
                    (mi, mi + 1),
                );
                tries += 1;
                let Some(delta) = &c.delta else { continue };
                if c.status != Status::Valid
                    || c.g0 != Some(g as i64)
                    || c.shift != 0
                    || delta.iter().map(|d| d.abs()).sum::<i64>() != 1
                    || !(1..=2).contains(&c.nrec())
                    || c.g_sync != Some((g + c.nrec()) as i64)
                    || (g + c.nrec() - 1) / self.ns != m
                {
                    continue;
                }
                let si = delta.iter().position(|&v| v != 0).unwrap();
                if self.dc_strength[si][m] < 8. {
                    continue;
                }
                let step = delta[si] as f64 * f64::from(self.qdc[si]);
                let split = (m / width + 1) * width;
                if [m + 1..split, split..m + width].iter().any(|range| {
                    sum_by(range.len(), |i| {
                        let z = tops[si][range.start + i] / (8 * self.geo().hv[si].0) as f64;
                        z.abs() - (z + step).abs()
                    }) / (range.len() as f64)
                        < 0.3 * step.abs()
                }) {
                    continue;
                }
                let win = self.make_window(None, mi, mi + 1);
                let (gs, pixels) = self.changed_blocks(&c, &win);
                if gs.len() < c.nrec() {
                    continue;
                }
                let old: Vec<_> = gs[..c.nrec()].iter().map(|&j| self.pix[j]).collect();
                let new = &pixels[..c.nrec()];
                if sum32(&activity(&old)) - sum32(&activity(new)) < 2. {
                    continue;
                }
                for (across, stride) in [(true, self.ns), (false, width * self.ns)] {
                    if new.iter().any(|p| profile_span(p, across) > 1e-4)
                        || old.iter().all(|p| profile_span(p, across) < 4.)
                    {
                        continue;
                    }
                    let fits = new.iter().enumerate().all(|(j, p)| {
                        let part = self.geo().blk_comp[g + j];
                        if self.geo().hv[part] != (1, 1) {
                            return false;
                        }
                        let left = profile(&self.pix[g + j - stride], across);
                        let right = profile(&self.pix[g + j + stride], across);
                        let t = profile(p, across);
                        let off = delta[part] as f32 * self.qdc[part];
                        span(&t) >= 1.
                            && (0..8).all(|k| {
                                (left[k] - t[k]).abs().max((right[k] + off - t[k]).abs())
                                    <= 4. * self.qdc[part]
                            })
                    });
                    if fits {
                        self.score(&mut c, &win, false);
                        if c.sc() < -0.25 * width as f64 * 8. * step.abs() {
                            c.why = "restores a repeated profile and a predictor offset".into();
                            options.push(c);
                        }
                        break;
                    }
                }
            }
        }
        (
            if options.len() == 1 {
                options.pop()
            } else {
                None
            },
            tries,
        )
    }
}

fn line(p: &Block, across: bool, j: usize) -> [f32; 8] {
    from_fn(|k| p[if across { j * 8 + k } else { k * 8 + j }])
}
fn profile_span(p: &Block, across: bool) -> f32 {
    (0..8).map(|j| span(&line(p, across, j))).fold(0., f32::max)
}
fn profile(p: &Block, across: bool) -> [f32; 8] {
    from_fn(|j| {
        let l = line(p, across, j);
        if across {
            mean32(&l)
        } else {
            l.into_iter().sum::<f32>() / 8.
        }
    })
}
mod edges;
mod spectral;
mod stationary;

pub(super) const JPEG_MATRIX: [[i64; 8]; 8] = [
    [8192, 8192, 8192, 8192, 8192, 8192, 8192, 8192],
    [11363, 9633, 6437, 2260, -2260, -6437, -9633, -11363],
    [10703, 4433, -4433, -10703, -10703, -4433, 4433, 10703],
    [9633, -2259, -11362, -6436, 6436, 11362, 2259, -9633],
    [8192, -8192, -8192, 8192, 8192, -8192, -8192, 8192],
    [6437, -11362, 2261, 9633, -9633, -2261, 11362, -6437],
    [4433, -10704, 10704, -4433, -4433, 10704, -10704, 4433],
    [2260, -6436, 9633, -11363, 11363, -9633, 6436, -2260],
];

pub(crate) fn jpeg_cycle(previous: &Block, q: &Block, samples: bool) -> Block {
    use self::JPEG_MATRIX as M;
    let shift = |x: i64, n: u32| (x + (1i64 << (n - 1))) >> n;
    let mut p = previous.map(|x| x as i64);
    if !samples {
        let temp: [i64; 64] =
            from_fn(|i| shift((0..8).map(|k| M[k][i / 8] * p[8 * k + i % 8]).sum(), 11));
        p = from_fn(|i| {
            shift((0..8).map(|k| temp[i / 8 * 8 + k] * M[k][i % 8]).sum(), 18).clamp(-128, 127)
        });
    }
    let temp: [i64; 64] =
        from_fn(|i| shift((0..8).map(|k| p[i / 8 * 8 + k] * M[i % 8][k]).sum(), 11));
    from_fn(|i| {
        let out = shift((0..8).map(|k| M[i / 8][k] * temp[k * 8 + i % 8]).sum(), 15);
        let step = q[i] as i64;
        if step <= 0 {
            return 0.;
        }
        (out.signum() * ((out.abs() + 4 * step) / (8 * step))) as f32
    })
}
mod compression;
mod corner;
mod signs;
mod stroke;

impl Grid {
    fn unpadded(&self, r: &Repairer) -> (usize, usize) {
        let geo = r.geo();
        let (h, v) = if geo.ncomp == 1 {
            (geo.hmax, geo.vmax)
        } else {
            geo.hv[0]
        };
        (
            self.w.min(geo.x * h / (8 * geo.hmax)),
            self.h.min(geo.y * v / (8 * geo.vmax)),
        )
    }
    fn full_inner(&self, r: &Repairer) -> impl Iterator<Item = usize> + '_ {
        let (w, h) = self.unpadded(r);
        (1..h.saturating_sub(1))
            .flat_map(move |y| (1..w.saturating_sub(1)).map(move |x| y * self.w + x))
    }
}

fn reversed_sign(old: &Block, new: &Block) -> bool {
    let mut diff = (0..64).filter(|&i| old[i] != new[i]);
    let Some(k) = diff.next() else {
        return false;
    };
    diff.next().is_none() && k >= 8 && k % 8 != 0 && old[k] == -new[k]
}

fn untextured(d: &Decoded) -> Vec<bool> {
    let mut flat = vec![true; d.dc.len()];
    for &a in &d.ac {
        flat[(a >> 17) as usize] = false;
    }
    flat
}
