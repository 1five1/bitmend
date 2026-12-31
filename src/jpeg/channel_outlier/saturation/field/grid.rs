use super::{Block, Observation};
use crate::jpeg::factor::{dot, Factor};

type Basis = Vec<Vec<f64>>;
type Bands = [f64; 3];

fn cubic(x: f64) -> f64 {
    let d = x.abs();
    if d < 1. {
        1. + d * d * (1.5 * d - 2.5)
    } else if d < 2. {
        -0.5 * (d - 1.) * (d - 2.).powi(2)
    } else {
        0.
    }
}

fn design(length: usize, count: usize, dct: &[[f64; 8]; 8]) -> Option<Basis> {
    let mut rows = vec![vec![0.; count]; length / 8 * 8];
    let mut weights = vec![0.; count];
    for i in 0..rows.len() {
        let pos = (i as f64 + 0.5) * count as f64 / length as f64 - 0.5;
        let mut sum = 0.;
        for (j, v) in weights.iter_mut().enumerate() {
            *v = cubic(pos - j as f64);
            sum += *v;
        }
        if !sum.is_finite() || sum <= 0. {
            return None;
        }
        for k in 0..8 {
            let w = dct[i % 8][k] / sum;
            let row = &mut rows[(i / 8) * 8 + k];
            for (a, b) in row.iter_mut().zip(&weights) {
                *a += w * b;
            }
        }
    }
    Some(rows)
}

fn transform() -> [[f64; 8]; 8] {
    std::array::from_fn(|i| {
        std::array::from_fn(|k| {
            if k == 0 {
                1. / 8f64.sqrt()
            } else {
                0.5 * (((2 * i + 1) * k) as f64 * std::f64::consts::PI / 16.).cos()
            }
        })
    })
}

struct Group {
    mask: u16,
    indices: Vec<usize>,
    lines: Vec<Vec<Bands>>,
}

fn projection(rows: &Basis, indices: &[usize]) -> Option<Vec<(Vec<f64>, f64)>> {
    let n = rows.first()?.len();
    let mut gram = vec![0.; n * n];
    for j in 0..n {
        gram[j * n + j] = 0.05;
    }
    for &i in indices {
        let x = &rows[i];
        for j in 0..n {
            for l in 0..=j {
                gram[j * n + l] += x[j] * x[l];
            }
        }
    }
    let factor = Factor::new(gram, n)?;
    let mut result = Vec::with_capacity(indices.len());
    for &i in indices {
        let v = factor.solve(rows[i].clone())?;
        let residual = 1. - dot(&v, &rows[i]);
        if !residual.is_finite() {
            return None;
        }
        result.push((v, residual.max(0.02).recip()));
    }
    Some(result)
}

fn loss(rows: &Basis, groups: &[Group], variance: &[Bands; 8]) -> Option<f64> {
    let n = rows.first()?.len();
    let mut total = 0.;
    let mut count = 0;
    let mut rhs = vec![[0.; 3]; n];
    for group in groups {
        let map = projection(rows, &group.indices)?;
        for line in &group.lines {
            rhs.fill([0.; 3]);
            for (&i, bands) in group.indices.iter().zip(line) {
                for (v, &x) in rhs.iter_mut().zip(&rows[i]) {
                    for c in 0..3 {
                        v[c] += x * bands[c];
                    }
                }
            }
            for ((&i, observed), (proj, adjustment)) in group.indices.iter().zip(line).zip(&map) {
                let mut fit = [0.; 3];
                for (v, &x) in rhs.iter().zip(proj) {
                    for c in 0..3 {
                        fit[c] += x * v[c];
                    }
                }
                for c in 0..3 {
                    let err = (observed[c] - fit[c]) * adjustment;
                    if !err.is_finite() {
                        return None;
                    }
                    total += (err * err / variance[i % 8][c]).min(25.);
                    count += 1;
                }
            }
        }
    }
    (count > 0 && total.is_finite()).then(|| total / count as f64)
}

fn mode(vertical: bool, k: usize, band: usize) -> usize {
    if vertical {
        8 * k + band
    } else {
        8 * band + k
    }
}

fn infer(groups: &[Group], variance: &[Bands; 8], length: usize) -> Option<Basis> {
    let dct = transform();
    let mut result = None;
    let (mut first, mut second) = (f64::INFINITY, f64::INFINITY);
    for n in 4..=20.min(length / 4) {
        let rows = design(length, n, &dct)?;
        let score = loss(&rows, groups, variance)?;
        if score < first {
            second = first;
            first = score;
            result = Some(rows);
        } else {
            second = second.min(score);
        }
    }
    if !second.is_finite() || second - first <= 0.05 * first.max(1e-6) {
        return None;
    }
    result
}

fn axis(
    raster: &[Option<&Observation>],
    width: usize,
    height: usize,
    vertical: bool,
    q: &[Block],
    loading: f64,
) -> Option<Basis> {
    let stride = width.div_ceil(8);
    let (length, lines) = if vertical {
        (height, width / 8)
    } else {
        (width, height / 8)
    };
    let mut groups: Vec<Group> = Vec::new();
    for line in 0..lines {
        let mut mask = 0u16;
        let mut data = Vec::new();
        for block in 0..length / 8 {
            let m = if vertical {
                block * stride + line
            } else {
                line * stride + block
            };
            let Some(site) = raster[m] else {
                continue;
            };
            mask |= 1u16 << block;
            for k in 0..8 {
                data.push(std::array::from_fn(|c| {
                    let f = mode(vertical, k, c);
                    f64::from(site.coeff[0][f]) - loading * f64::from(site.coeff[2][f])
                }));
            }
        }
        if mask == 0 {
            continue;
        }
        if let Some(g) = groups.iter_mut().find(|v| v.mask == mask) {
            g.lines.push(data);
        } else {
            let indices = (0..length / 8 * 8)
                .filter(|&i| mask & (1u16 << (i / 8)) != 0)
                .collect();
            groups.push(Group {
                mask,
                indices,
                lines: vec![data],
            });
        }
    }
    let variance = std::array::from_fn(|k| {
        std::array::from_fn(|c| {
            let f = mode(vertical, k, c);
            0.25 + (f64::from(q[0][f]).powi(2) + (loading * f64::from(q[2][f])).powi(2)) / 12.
        })
    });
    infer(&groups, &variance, length)
}

pub(super) fn basis(
    sites: &[Observation],
    width: usize,
    height: usize,
    q: &[Block],
) -> Option<(Vec<Vec<f64>>, Vec<Vec<f64>>)> {
    if !(24..=128).contains(&width)
        || !(24..=128).contains(&height)
        || sites.is_empty()
        || sites.len() > 180
        || q.len() != 3
        || q.iter().flatten().any(|v| !(1.0..=255.).contains(v))
    {
        return None;
    }
    let stride = width.div_ceil(8);
    let tiles = stride * height.div_ceil(8);
    if tiles > 180 {
        return None;
    }
    let mut raster = vec![None; tiles];
    let (mut cross, mut energy) = (0., 0.);
    for site in sites {
        let m = site.m;
        if m % stride >= width / 8 || m / stride >= height / 8 || raster[m].replace(site).is_some()
        {
            return None;
        }
        for k in 0..64 {
            if k / 8 + k % 8 < 5 {
                continue;
            }
            let cr = f64::from(site.coeff[2][k]);
            cross += cr * f64::from(site.coeff[0][k]);
            energy += cr * cr;
        }
    }
    if energy <= 0. || !energy.is_finite() || !cross.is_finite() {
        return None;
    }
    let loading = cross / energy;
    let x = axis(&raster, width, height, false, q, loading)?;
    let y = axis(&raster, width, height, true, q, loading)?;
    if x[0].len() * y[0].len() > 256 {
        return None;
    }
    Some((x, y))
}
