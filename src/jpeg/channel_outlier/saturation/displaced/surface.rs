use super::super::*;
use super::{Row, Surface};
use crate::jpeg::factor::{add, dot as inner, Factor};
use std::sync::OnceLock;

const BLUE: f64 = RGB[2][1];

fn transform() -> &'static [Row] {
    static P: OnceLock<Vec<Row>> = OnceLock::new();
    P.get_or_init(|| {
        let axis: Row = std::array::from_fn(|i| {
            let (p, k) = (i / 8, i % 8);
            if k == 0 {
                1. / 8f64.sqrt()
            } else {
                0.5 * (((2 * p + 1) * k) as f64 * std::f64::consts::PI / 16.).cos()
            }
        });
        (0..64)
            .map(|p| std::array::from_fn(|k| axis[p / 8 * 8 + k / 8] * axis[p % 8 * 8 + k % 8]))
            .collect()
    })
}

struct Design {
    ids: Vec<usize>,
    cols: Vec<Row>,
}

fn design(
    r: &Repairer,
    noise: &Noise,
    site: Site,
    x: &[Vec<f64>],
    y: &[Vec<f64>],
) -> Option<Design> {
    let (nx, ny) = (x.first()?.len(), y.first()?.len());
    let a = 8 * (site.m % r.geo().mcux);
    let b = 8 * (site.m / r.geo().mcux);
    let xx = x.get(a..a + 8)?;
    let yy = y.get(b..b + 8)?;
    let mut ids = Vec::new();
    let mut cols = Vec::new();
    for v in 0..ny {
        if yy.iter().all(|row| row[v] == 0.) {
            continue;
        }
        for u in 0..nx {
            if xx.iter().all(|row| row[u] == 0.) {
                continue;
            }
            if ids.len() >= 64 {
                return None;
            }
            ids.push(v * nx + u);
            cols.push(std::array::from_fn(|k| yy[k / 8][v] * xx[k % 8][u]));
        }
    }
    if ids.is_empty() {
        return None;
    }
    for (axis, length) in [r.geo().x, r.geo().y].into_iter().enumerate() {
        ids.push(nx * ny + axis);
        cols.push(std::array::from_fn(|k| {
            let p = noise.coord(site, k);
            p[axis] + 0.5 * (length as f64 - 1.) * p[2]
        }));
    }
    Some(Design { ids, cols })
}

fn near_clipping(noise: &Noise, tile: &[Block]) -> Vec<usize> {
    let coeff: [Row; 3] = std::array::from_fn(|c| tile[c].map(f64::from));
    transform()
        .iter()
        .enumerate()
        .filter_map(|(i, p)| {
            let rgb = rgb(std::array::from_fn(|c| inner(p, &coeff[c])));
            (0..3)
                .any(|c| {
                    let sd = dot(noise.spatial[i], RGB[c].map(|v| v * v)).sqrt();
                    127.5 - (rgb[c] + 0.5).abs() < 2. * sd
                })
                .then_some(i)
        })
        .collect()
}

fn clipping_factor(near: &[usize], w: &Row) -> Option<Factor> {
    let p = transform();
    let n = near.len();
    let mut gram = vec![0.; n * n];
    for (i, &a) in near.iter().enumerate() {
        let row: Row = std::array::from_fn(|k| p[a][k] * w[k]);
        for (j, &b) in near[..=i].iter().enumerate() {
            gram[i * n + j] = inner(&row, &p[b]);
        }
    }
    Factor::new(gram, n)
}

fn weighted(col: &Row, w: &Row, near: &[usize], factor: Option<&Factor>) -> Option<Row> {
    let mut result: Row = std::array::from_fn(|k| col[k] * w[k]);
    if let Some(factor) = factor {
        let p = transform();
        let z = factor.solve(near.iter().map(|&i| inner(&p[i], &result)).collect())?;
        let mut correction = [0.; 64];
        for (&i, a) in near.iter().zip(z) {
            add(&mut correction, &p[i], a);
        }
        for k in 0..64 {
            result[k] -= w[k] * correction[k];
        }
    }
    Some(result)
}

struct System {
    gram: Vec<f64>,
    rhs: Vec<f64>,
    weight: Row,
    share: Row,
}

impl System {
    fn new(n: usize, noise: &Noise, b: f64) -> Self {
        let mut gram = vec![0.; n * n];
        for i in 0..n {
            gram[i * n + i] = 1e-6;
        }
        let y = noise.freq.map(|v| (v[0] + 0.15).recip());
        let cb = noise.freq.map(|v| (v[1] * b * b + 0.15).recip());
        let weight: Row = std::array::from_fn(|k| y[k] + cb[k]);
        let share = std::array::from_fn(|k| cb[k] / weight[k]);
        Self {
            gram,
            rhs: vec![0.; n],
            weight,
            share,
        }
    }

    fn observe(
        &mut self,
        noise: &Noise,
        site: Site,
        tile: &[Block],
        plane: Plane,
        mut local: Design,
    ) -> Option<()> {
        let near = near_clipping(noise, tile);
        if near.len() == 64 {
            return Some(());
        }
        let factor = if near.is_empty() {
            None
        } else {
            Some(clipping_factor(&near, &self.weight)?)
        };
        let n = self.rhs.len();
        local.ids.push(n - 1);
        local.cols.push(tile[2].map(f64::from));
        let [_, b, c] = plane.normal;
        let observed: Row = std::array::from_fn(|k| {
            let [y, cb, cr] = sample(tile, k);
            let second = dot(plane.tilt, noise.coord(site, k)) - c * cr - b * cb;
            y + self.share[k] * (second - y)
        });
        for (i, &a) in local.ids.iter().enumerate() {
            let v = weighted(&local.cols[i], &self.weight, &near, factor.as_ref())?;
            self.rhs[a] += inner(&v, &observed);
            for (j, &b) in local.ids[..=i].iter().enumerate() {
                self.gram[a * n + b] += inner(&v, &local.cols[j]);
            }
        }
        Some(())
    }
}

fn predict(
    factor: &Factor,
    theta: &[f64],
    design: &Design,
    fixed: f64,
) -> Option<[(Row, Vec<Row>); 2]> {
    let n = theta.len();
    let lower = factor.lower();
    let last = n.checked_sub(1)?;
    if lower.len() != n * n || !fixed.is_finite() {
        return None;
    }
    let shift = (fixed - theta[last]) * lower[last * n + last];
    let mut free = [0.; 64];
    let mut smooth = [0.; 64];
    let mut spread = vec![[0.; 64]; 64];
    let mut reduced = vec![[0.; 64]; 64];
    let mut rows = vec![0.; 64 * n];
    for k in 0..64 {
        let (prev, tail) = rows.split_at_mut(k * n);
        let u = &mut tail[..n];
        for (&a, col) in design.ids.iter().zip(&design.cols) {
            u[a] = col[k];
        }
        free[k] = inner(u, theta);
        for i in 0..n {
            u[i] = (u[i] - inner(&lower[i * n..i * n + i], &u[..i])) / lower[i * n + i];
        }
        smooth[k] = free[k] + u[last] * shift;
        if !free[k].is_finite() || !smooth[k].is_finite() || u.iter().any(|v| !v.is_finite()) {
            return None;
        }
        for (j, v) in prev
            .chunks_exact(n)
            .chain(std::iter::once(&u[..]))
            .enumerate()
        {
            let small = inner(&u[..last], &v[..last]);
            let large = small + u[last] * v[last];
            if !small.is_finite() || !large.is_finite() {
                return None;
            }
            reduced[k][j] = small;
            reduced[j][k] = small;
            spread[k][j] = large;
            spread[j][k] = large;
        }
    }
    Some([(free, spread), (smooth, reduced)])
}

fn offsets(
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    target: Site,
    side: usize,
    a: f64,
) -> Option<(Row, f64, f64)> {
    let mut gram = vec![0.; 16];
    let mut rhs = vec![0.; 4];
    let donors = || cells.iter().filter(|s| s.interval % 2 == side);
    let row = |s: Site, k: usize| {
        let [x, y, one] = noise.coord(s, k);
        let [luma, _, cr] = sample(&coef[3 * s.m..], k);
        ([x, y, one, luma - a * cr], cr)
    };
    for &s in donors() {
        for k in [0, 1, 8] {
            let (x, cr) = row(s, k);
            for i in 0..4 {
                rhs[i] += cr * x[i];
                add(&mut gram[i * 4..=i * 4 + i], &x[..=i], x[i]);
            }
        }
    }
    let beta = Factor::new(gram, 4)?.solve(rhs)?;
    let center = std::array::from_fn(|k| {
        let [x, y, one] = noise.coord(target, k);
        x * beta[0] + y * beta[1] + one * beta[2]
    });
    let mut energy = 0.;
    let mut count = 0;
    for &s in donors() {
        for k in 0..64 {
            if k / 8 + k % 8 < 5 {
                continue;
            }
            let (x, cr) = row(s, k);
            let error = cr - inner(&x, &beta);
            let qvar = |c: usize| noise.freq[k][c] - 1. / 12.;
            energy +=
                error * error - (1. + a * beta[3]).powi(2) * qvar(2) - beta[3].powi(2) * qvar(0);
            count += 1;
        }
    }
    if count == 0 || !energy.is_finite() || center.iter().any(|v| !v.is_finite()) {
        return None;
    }
    Some((center, beta[3], (energy / count as f64).max(1.).sqrt()))
}

#[allow(clippy::too_many_arguments)]
pub(super) fn fit(
    r: &Repairer,
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    target: Site,
    plane: Plane,
    side: usize,
    x: &[Vec<f64>],
    y: &[Vec<f64>],
) -> Option<[Surface; 2]> {
    let (nx, ny) = (x.first()?.len(), y.first()?.len());
    let [unit, b, c] = plane.normal;
    if r.ns != 3
        || !(1..=180).contains(&r.d.n)
        || side > 1
        || coef.len() != 3 * r.d.n
        || !(1..=20).contains(&nx)
        || !(1..=20).contains(&ny)
        || nx * ny > 324
        || x.len() != 8 * (r.geo().x / 8)
        || y.len() != 8 * (r.geo().y / 8)
        || x.iter().any(|row| row.len() != nx)
        || y.iter().any(|row| row.len() != ny)
        || unit != 1.
        || (BLUE - b).abs() < 1e-10
        || target.m >= r.d.n
        || cells.len() >= r.d.n
    {
        return None;
    }
    let fixed = -BLUE * c / (BLUE - b);
    let mut system = System::new(nx * ny + 3, noise, b);
    let mut used = vec![false; r.d.n];
    for &s in cells {
        if s.m >= r.d.n
            || s.m == target.m
            || s.interval == target.interval
            || std::mem::replace(&mut used[s.m], true)
        {
            return None;
        }
        let local = design(r, noise, s, x, y)?;
        system.observe(noise, s, &coef[s.m * 3..][..3], plane, local)?;
    }
    let local = design(r, noise, target, x, y)?;
    let factor = Factor::new(system.gram, system.rhs.len())?;
    let theta = factor.solve(system.rhs)?;
    let [free, smooth] = predict(&factor, &theta, &local, fixed)?;
    let finish = |(mean, cov), loading| {
        let (center, gamma, scatter) = offsets(noise, coef, cells, target, side, loading)?;
        Some(Surface {
            mean,
            cov,
            loading,
            center,
            gamma,
            scatter,
        })
    };
    Some([finish(free, *theta.last()?)?, finish(smooth, fixed)?])
}
