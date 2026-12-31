use super::{
    edit_review, fdct, feasible, model, phase, resize, Block, Budget, Correction, Parameters,
    Point, Repairer,
};
use crate::jpeg::scan::dct_basis;

type Row = [f64; 8];
type Precision = [[Row; 8]; 8];

fn precision(width: usize, q: &Block, lambda: f64) -> Option<Precision> {
    let mut b = [[0.; 8]; 8];
    for i in 0usize..8 {
        for k in 0..8 {
            b[i.min(width - 1)][k] += f64::from(dct_basis()[8 * i + k]);
        }
    }
    let mut out = [[[0.; 8]; 8]; 8];
    for (v, matrix) in out.iter_mut().enumerate() {
        let w: Row = std::array::from_fn(|k| 12. / f64::from(q[v * 8 + k]).powi(2));
        let mut gram = vec![vec![0.; width]; width];
        let mut rhs = vec![[0.; 8]; width];
        for i in 0..width {
            for k in 0..8 {
                rhs[i][k] = w[k] * b[i][k];
                for j in 0..width {
                    gram[i][j] += rhs[i][k] * b[j][k];
                }
            }
            gram[i][i] += lambda;
        }
        let fit = resize::solve(gram, rhs.clone())?;
        for i in 0..8 {
            matrix[i][i] = w[i];
            for j in 0..8 {
                for k in 0..width {
                    matrix[i][j] -= rhs[k][i] * fit[k][j];
                }
            }
        }
    }
    Some(out)
}

fn gradient(p: &Precision, q: &Block, old: &Block, predicted: &Block, k: usize) -> f64 {
    let row = &p[k / 8][k % 8];
    let start = k / 8 * 8;
    row.iter()
        .enumerate()
        .map(|(j, &weight)| {
            let t = start + j;
            weight * f64::from(old[t] * q[t] - predicted[t])
        })
        .sum()
}

fn gain(p: &Precision, q: &Block, old: &Block, new: &Block, predicted: &Block) -> f64 {
    (1..64)
        .filter(|&k| new[k] != old[k])
        .map(|k| {
            let delta = f64::from((old[k] - new[k]) * q[k]);
            delta * (gradient(p, q, old, predicted, k) + gradient(p, q, new, predicted, k))
        })
        .sum()
}

fn edge_block(r: &Repairer, y: usize) -> usize {
    3 * ((y + 1) * r.geo().mcux) - 1
}

fn locate(r: &Repairer, width: usize) -> Option<(usize, usize)> {
    let q = &r.qt[2];
    let p = precision(width, q, 0.)?;
    let mut found = None;
    for y in 0..r.geo().y / 8 {
        let old = r.d.coef_block(edge_block(r, y));
        for k in 1..64 {
            if k % 8 == 0 || old[k].abs() != 1. || p[k / 8][k % 8][k % 8] <= 1e-9 {
                continue;
            }
            let mut new = old;
            new[k] = -old[k];
            if gain(&p, q, &old, &new, &[0.; 64]) >= 6. && found.replace((y, k)).is_some() {
                return None;
            }
        }
    }
    found
}

fn predict(r: &Repairer, side: usize, held: usize) -> Option<(Parameters, Vec<Block>)> {
    let (p, trend, scale, grid) = phase(r, Some(side), &[held])?;
    let loss = grid
        .iter()
        .map(|&t| (model(&p, t).0 - t.cr).powi(2))
        .sum::<f64>();
    if !loss.is_finite() || loss >= 25. * grid.len() as f64 {
        return None;
    }
    let geo = r.geo();
    let width = geo.x % 8;
    let mut tiles = Vec::new();
    for row in 0..geo.y / 8 {
        let cb = &r.pix[edge_block(r, row) - 1];
        let mut pixels = [0.; 64];
        for j in 0..8 {
            for i in 0..width {
                let (x, y) = ((geo.x - width + i) as f64, (row * 8 + j) as f64);
                let (u, v) = (
                    (x + 0.5) / geo.x as f64 - 0.5,
                    (y + 0.5) / geo.y as f64 - 0.5,
                );
                let z = (f64::from(cb[j * 8 + i]) - trend[0] - trend[1] * u - trend[2] * v) / scale;
                pixels[j * 8 + i] = model(
                    &p,
                    Point {
                        x,
                        y,
                        u,
                        v,
                        z,
                        cr: 0.,
                    },
                )
                .0 as f32;
            }
            let last = pixels[j * 8 + width - 1];
            pixels[j * 8 + width..j * 8 + 8].fill(last);
        }
        tiles.push(fdct(&pixels));
    }
    Some((p, tiles))
}

#[derive(Default)]
struct Comparison {
    gain: f64,
    rival: f64,
    error: f64,
    control: f64,
}

impl Comparison {
    fn supports(&self) -> bool {
        self.gain >= 12.
            && self.gain > self.rival + 4.
            && self.error > 1.5
            && self.error < 2.5
            && self.error > 1.4 * self.control
    }
}

pub(super) fn repair(r: &mut Repairer, budget: &mut Budget) -> Option<Correction> {
    let width = r.geo().x % 8;
    let rows = r.geo().y / 8;
    if width < 2
        || !(8..=32).contains(&rows)
        || r.ns != 3
        || r.d.hdr().ri == 0
        || r.qt[2].iter().any(|q| !(1.0..=255.).contains(q))
    {
        return None;
    }
    let (site, k) = locate(r, width)?;
    let edge = crate::jpeg::edge_extension::Side::new(r.geo().x, 1, false, &r.qt[2])?;
    let mut witnesses = 0;
    for y in 0..r.geo().mcuy {
        let mut b = r.d.coef_block(edge_block(r, y));
        if y == site {
            b[k] = -b[k];
        } else if y < rows && (1..64).any(|i| i % 8 != 0 && b[i] != 0.) {
            witnesses += 1;
        }
        if edge.excess(&b) > 1e-5 {
            return None;
        }
    }
    if witnesses < 3 {
        return None;
    }
    let target = edge_block(r, site);
    let held = target / 3 / r.d.hdr().ri;
    budget.fits(1)?;
    let q = r.qt[2];
    let metrics = [
        precision(width, &q, 1. / 4.)?,
        precision(width, &q, 1. / 16.)?,
    ];
    if metrics
        .iter()
        .any(|p| p[k / 8][k % 8][k % 8] * f64::from(q[k]).powi(2) <= 2.)
    {
        return None;
    }
    let (a, first) = predict(r, 0, held)?;
    let (b, second) = predict(r, 1, held)?;
    if (0..2).any(|j| (a[j] - b[j]).abs() > 0.5 || (a[j + 2] - b[j + 2]).abs() > 0.015) {
        return None;
    }
    let mut scores: [Comparison; 4] = std::array::from_fn(|_| Comparison::default());
    let mut winner = None;
    for y in 0..rows {
        let g = edge_block(r, y);
        let old = r.d.coef_block(g);
        let mut expected = old;
        expected[k] = -old[k];
        let (bits, blocks) = budget.options(r, g)?;
        let target_edit = if y == site {
            let i = blocks.iter().position(|trial| *trial == expected)?;
            winner = Some(bits[i]);
            Some(i)
        } else {
            None
        };
        for (i, p) in metrics.iter().enumerate() {
            let diagonal = p[k / 8][k % 8][k % 8];
            if diagonal <= 1e-9 {
                return None;
            }
            for (j, pred) in [&first[y], &second[y]].into_iter().enumerate() {
                let entry = &mut scores[2 * i + j];
                let error = gradient(p, &q, &old, pred, k) / diagonal / f64::from(q[k]);
                if !error.is_finite() {
                    return None;
                }
                if y == site {
                    entry.error = error * f64::from(old[k]);
                } else {
                    entry.control = entry.control.max(error.abs());
                }
                for (n, block) in blocks.iter().enumerate() {
                    let value = gain(p, &q, &old, block, pred);
                    if !value.is_finite() {
                        return None;
                    }
                    if Some(n) == target_edit {
                        entry.gain = value;
                    } else {
                        entry.rival = entry.rival.max(value);
                    }
                }
            }
        }
    }
    if !scores.iter().all(Comparison::supports) {
        return None;
    }
    let change = edit_review::Change {
        g: target,
        k,
        value: -r.d.coef_block(target)[k],
    };
    budget.fits(2)?;
    let fixed = edit_review::replay(r, r.d.coef_array(), change, true, budget.tries)?;
    if winner != Some((fixed.offset, fixed.bit)) {
        return None;
    }
    *budget.tries += 1;
    let check = Repairer::from_shared(fixed.bytes.clone(), r.sh.clone(), false);
    (!feasible::conflicts(&check, target / 3)).then_some(fixed)
}
