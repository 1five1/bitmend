use super::{unsupported, Block, Repairer};
use crate::jpeg::{ac_repeat::Correction, edit_review, feasible, scan::dct_basis};

const NS: usize = 6;
fn cr(m: usize) -> usize {
    NS * m + NS - 1
}

fn index(vertical: bool, band: usize, u: usize) -> usize {
    if vertical {
        8 * u + band
    } else {
        8 * band + u
    }
}

struct Edge {
    vertical: bool,
    near: [f64; 8],
    far: [f64; 8],
    variance: [f64; 8],
}
impl Edge {
    fn new(q: &Block, vertical: bool, extra: f64) -> Self {
        let weight = |a: usize, b: usize| {
            std::array::from_fn(|k| {
                let d = dct_basis();
                (1. + extra) * f64::from(d[a * 8 + k]) - extra * f64::from(d[b * 8 + k])
            })
        };
        let near: [f64; 8] = weight(0, 1);
        let far: [f64; 8] = weight(7, 6);
        let variance = std::array::from_fn(|band| {
            (0..8)
                .map(|u| {
                    let step = f64::from(q[index(vertical, band, u)]);
                    (near[u] * near[u] + far[u] * far[u]) * (step * step / 12. + 0.35)
                })
                .sum()
        });
        Self {
            vertical,
            near,
            far,
            variance,
        }
    }
    fn samples(&self, q: &Block, block: &Block, band: usize) -> [f64; 2] {
        let mut out = [0.; 2];
        for u in 0..8 {
            let k = index(self.vertical, band, u);
            let v = f64::from(block[k] * q[k]);
            out[0] += v * self.near[u];
            out[1] += v * self.far[u];
        }
        out
    }
}

struct Grid<'a> {
    blocks: &'a [Block],
    q: &'a Block,
    stride: usize,
    edges: [Edge; 4],
}

impl Grid<'_> {
    fn evidence(&self, m: usize, trial: &Block) -> (f64, bool) {
        let old = &self.blocks[cr(m)];
        let mut weakest = f64::INFINITY;
        let mut halves = true;
        for edge in &self.edges {
            let step = if edge.vertical { self.stride } else { 1 };
            let mut gains = [0.; 2];
            for band in 0..8 {
                if !(0..8).any(|u| {
                    let k = index(edge.vertical, band, u);
                    trial[k] != old[k]
                }) {
                    continue;
                }
                let a = edge.samples(self.q, old, band);
                let b = edge.samples(self.q, trial, band);
                for (side, adj) in [m - step, m + step].into_iter().enumerate() {
                    let v = edge.samples(self.q, &self.blocks[cr(adj)], band)[1 - side];
                    let before = a[side] - v;
                    let after = b[side] - v;
                    halves &= 2. * after.abs() < before.abs();
                    gains[side] += (before * before - after * after) / edge.variance[band];
                }
            }
            weakest = weakest.min(gains[0]).min(gains[1]);
        }
        (weakest, halves)
    }

    fn propose(&self, sites: &[usize]) -> Option<(usize, usize, f64)> {
        let mut found = None;
        for &m in sites {
            let old = self.blocks[cr(m)];
            for k in 1..64 {
                if k % 8 == 0 || k / 8 == 0 || old[k].abs() != 1. {
                    continue;
                }
                let mut trial = old;
                trial[k] *= -1.;
                let (gain, halves) = self.evidence(m, &trial);
                if halves && gain >= 4. && found.replace((m, k, gain)).is_some() {
                    return None;
                }
            }
        }
        found
    }
}

type Matrix = Vec<Vec<f64>>;
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(u, v)| u * v).sum()
}

fn factor(a: &mut Matrix) -> Option<f64> {
    let mut log_det = 0.;
    for i in 0..a.len() {
        for j in 0..=i {
            let t = a[i][j] - dot(&a[i][..j], &a[j][..j]);
            a[i][j] = if i == j {
                if !t.is_finite() || t <= 0. {
                    return None;
                }
                log_det += t.ln();
                t.sqrt()
            } else {
                t / a[j][j]
            };
        }
    }
    Some(log_det)
}

fn whiten(a: &Matrix, v: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(v.len());
    for (&value, row) in v.iter().zip(a) {
        let i = out.len();
        out.push((value - dot(&row[..i], &out)) / row[i]);
    }
    out
}

struct Strips {
    length: usize,
    noise: Matrix,
    lines: Matrix,
    held: usize,
    response: Vec<f64>,
}

impl Strips {
    fn new(grid: &Grid, m: usize, k: usize, vertical: bool, length: usize) -> Self {
        let columns = grid.stride;
        let rows = grid.blocks.len() / NS / columns;
        let (along, across, held, pos, band, mode) = if vertical {
            (rows, columns, m % columns, m / columns, k % 8, k / 8)
        } else {
            (columns, rows, m / columns, m % columns, k / 8, k % 8)
        };
        let n = along * 8;
        let mut noise = vec![vec![0.; n]; n];
        let mut lines = vec![vec![0.; n]; across];
        let mut response = vec![0.; n];
        for u in 0..8 {
            let t = index(vertical, band, u);
            let q = f64::from(grid.q[t]);
            let basis: [f64; 8] = std::array::from_fn(|x| f64::from(dct_basis()[8 * x + u]));
            for i in 0..along {
                for x in 0..8 {
                    let p = 8 * i + x;
                    for y in 0..8 {
                        noise[p][8 * i + y] += basis[x] * basis[y] * (q * q / 12. + 0.35);
                    }
                    for (j, line) in lines.iter_mut().enumerate() {
                        let at = if vertical {
                            i * columns + j
                        } else {
                            j * columns + i
                        };
                        line[p] += basis[x] * q * f64::from(grid.blocks[cr(at)][t]);
                    }
                    if i == pos && u == mode {
                        response[p] = basis[x] * q * f64::from(grid.blocks[cr(m)][k]);
                    }
                }
            }
        }
        Self {
            length,
            noise,
            lines,
            held,
            response,
        }
    }

    fn kernel(&self, scale: f64, smooth: bool) -> Matrix {
        let n = self.noise.len();
        let corr: Vec<_> = (0..2 * n)
            .map(|d| {
                let r = d as f64 / (2. * scale);
                if smooth {
                    (-0.5 * r * r).exp()
                } else {
                    (1. + r + r * r / 3.) * (-r).exp()
                }
            })
            .collect();
        let clip = |i: usize| i.min(self.length - 1);
        let mut values = vec![vec![0.; n]; n];
        for (i, row) in values.iter_mut().enumerate() {
            for (j, entry) in row.iter_mut().enumerate() {
                for x in 0..2 {
                    for y in 0..2 {
                        *entry += 0.25 * corr[clip(2 * i + x).abs_diff(clip(2 * j + y))];
                    }
                }
            }
        }
        values
    }

    fn learn(&self, smooth: bool, full: usize) -> Option<(Matrix, Option<Matrix>)> {
        if !(2..=self.lines.len()).contains(&full) || self.held >= full {
            return None;
        }
        let mut best = None;
        let mut trimmed = None;
        let mut least = f64::INFINITY;
        let mut least_full = f64::INFINITY;
        for scale in [0.75, 1.25, 2., 3., 4.5, 6.75, 10.] {
            let kernel = self.kernel(scale, smooth);
            for power in [1., 4., 16., 64., 256., 1024., 4096., 16384.] {
                let mut cov = self.noise.clone();
                for (row, sample) in cov.iter_mut().zip(&kernel) {
                    for (v, &a) in row.iter_mut().zip(sample) {
                        *v += power * a;
                    }
                }
                let log_det = factor(&mut cov)?;
                let mut cost = log_det * (self.lines.len() - 1) as f64;
                let mut complete = log_det * (full - 1) as f64;
                for (j, y) in self.lines.iter().enumerate() {
                    if j != self.held {
                        let v = whiten(&cov, y);
                        let e = dot(&v, &v);
                        cost += e;
                        if j < full {
                            complete += e;
                        }
                    }
                }
                if full < self.lines.len() && complete < least_full {
                    least_full = complete;
                    trimmed = Some(cov.clone());
                }
                if cost < least {
                    least = cost;
                    best = Some(cov);
                }
            }
        }
        if full < self.lines.len() && trimmed.is_none() {
            return None;
        }
        Some((best?, trimmed))
    }

    fn supports(&self, smooth: bool, full: usize) -> Option<()> {
        let (cov, trimmed) = self.learn(smooth, full)?;
        self.check(&cov, true)?;
        if let Some(ref other) = trimmed {
            self.check(other, false)?;
        }
        Some(())
    }

    fn check(&self, cov: &Matrix, primary: bool) -> Option<()> {
        let old = whiten(cov, &self.lines[self.held]);
        let unit = whiten(cov, &self.response);
        let p = dot(&unit, &unit);
        let g = dot(&unit, &old);
        let sigma = p.sqrt();
        (p > 0.
            && g > 3. * sigma
            && (g - 2. * p).abs() < 2. * sigma
            && g > 4. * p / 3.
            && (!primary || (g > 3.5 * sigma && 4. * (g - p) > 12.)))
            .then_some(())
    }
}

pub(in crate::jpeg) fn repair(r: &mut Repairer, tries: &mut i64) -> Option<Correction> {
    if unsupported(r, *tries) || r.ns != NS || r.d.buf.len() > 8192 {
        return None;
    }
    let geo = r.geo();
    let (nx, ny) = (geo.x / 16, geo.y / 16);
    if nx.min(ny) < 4 || geo.mcux.max(geo.mcuy) > 8 {
        return None;
    }
    let (w, h) = (geo.x, geo.y);
    let stride = geo.mcux;
    let sites: Vec<_> = (1..ny - 1)
        .flat_map(|y| (1..nx - 1).map(move |x| y * stride + x))
        .collect();
    let blocks = r.d.coef_array();
    let q = r.qt[2];
    let grid = Grid {
        blocks: &blocks,
        q: &q,
        stride,
        edges: [
            Edge::new(&q, false, 0.),
            Edge::new(&q, false, 0.5),
            Edge::new(&q, true, 0.),
            Edge::new(&q, true, 0.5),
        ],
    };
    let (m, k, gain) = grid.propose(&sites)?;
    let g = cr(m);
    if crate::jpeg::texture_guard::phase_change(r, g, k) {
        return None;
    }
    let mut target = blocks[g];
    target[k] *= -1.;
    let mut selected = None;
    r.blkpos_init();
    for &site in &sites {
        let j = cr(site);
        let bits = r.ac_block_stop(j) - r.d.blk_pos[j];
        if !(1..=512).contains(&bits) || tries.checked_add(bits)? > r.max_tries {
            return None;
        }
        let (flips, values, used) = r.aligned_ac_options(j, r.raw_index());
        *tries += used;
        if *tries > r.max_tries || flips.len() != values.len() || values.len() > 256 {
            return None;
        }
        for (flip, trial) in flips.into_iter().zip(values) {
            if j == g && trial == target {
                if selected.replace(flip).is_some() {
                    return None;
                }
            } else if grid.evidence(site, &trial).0 + 3. >= gain {
                return None;
            }
        }
    }
    let flip = selected?;
    if tries.checked_add(2)? > r.max_tries {
        return None;
    }
    for (vertical, length) in [(false, w), (true, h)] {
        let strips = Strips::new(&grid, m, k, vertical, length);
        let full = if vertical { nx } else { ny };
        strips.supports(false, full)?;
        strips.supports(true, full)?;
    }
    let change = edit_review::Change {
        g,
        k,
        value: target[k],
    };
    let result = edit_review::replay(r, blocks, change, true, tries)?;
    if flip != (result.offset, result.bit) {
        return None;
    }
    *tries += 1;
    let fixed = Repairer::from_shared(result.bytes.clone(), r.sh.clone(), false);
    (!feasible::conflicts(&fixed, m)).then_some(result)
}
