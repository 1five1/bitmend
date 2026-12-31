use super::super::predictor::sensor::{self, JOINT};
use super::*;

pub(in crate::jpeg::color::resampled::latent) struct Local {
    pub diagonals: Vec<f64>,
    pub blocks: Vec<Vec<f64>>,
}

fn triangular(tile: &mut Active, factor: &Factor, transpose: bool) {
    let d = tile.ids.len();
    let lower = factor.lower();
    for step in 0..JOINT {
        let i = if transpose { JOINT - 1 - step } else { step };
        let k = sensor::mode(i);
        let l = &lower[i * JOINT..=i * JOINT + i];
        let (previous, rest) = tile.v.split_at_mut(k * d);
        let row = &mut rest[..d];
        let mut e = tile.residual[k];
        if !transpose {
            for (j, &a) in l[..i].iter().enumerate() {
                if a != 0. {
                    let p = sensor::mode(j);
                    add(row, &previous[p * d..][..d], -a);
                    e -= a * tile.residual[p];
                }
            }
        }
        let scale = l[i].recip();
        for x in row.iter_mut() {
            *x *= scale;
        }
        e *= scale;
        tile.residual[k] = e;
        if transpose {
            for (j, &a) in l[..i].iter().enumerate() {
                if a != 0. {
                    let p = sensor::mode(j);
                    add(&mut previous[p * d..][..d], row, -a);
                    tile.residual[p] -= a * e;
                }
            }
        }
    }
}

fn incorporate(
    tile: &mut Active,
    q: &Spectrum,
    variance: &Spectrum,
    mut covariance: Vec<f64>,
    matrix: &mut [f64],
    rhs: &mut [f64],
) -> Option<(Spectrum, Vec<f64>)> {
    if covariance.len() != JOINT * JOINT
        || tile.ids.is_empty()
        || tile.ids.len() > MAX_LOCAL
        || tile.ids.iter().any(|&i| i >= rhs.len())
        || tile.v.len() != 384 * tile.ids.len()
        || matrix.len() != rhs.len() * rhs.len()
    {
        return None;
    }
    let mut diagonal = [1.; 384];
    for k in 0..384 {
        if !(1.0..=255.).contains(&q[k]) || !variance[k].is_finite() || variance[k] <= 0. {
            return None;
        }
        let noise = q[k] * q[k] / 12.;
        if let Some(i) = sensor::compressed(k) {
            covariance[i * JOINT + i] += noise;
        } else {
            diagonal[k] = (variance[k] + noise).recip();
        }
    }
    let factor = Factor::new(covariance, JOINT)?;
    triangular(tile, &factor, false);
    accumulate(
        &tile.ids,
        &mut tile.v,
        &tile.residual,
        &diagonal,
        matrix,
        rhs,
    );
    triangular(tile, &factor, true);
    let mut precision = factor.inverse();
    for i in 0..JOINT {
        let row = i * JOINT;
        if precision[row..=row + i].iter().any(|v| !v.is_finite()) || precision[row + i] <= 0. {
            return None;
        }
        for j in 0..i {
            precision[j * JOINT + i] = precision[row + j];
        }
        let k = sensor::mode(i);
        diagonal[k] = precision[row + i];
        tile.residual[k] /= diagonal[k];
    }
    Some((diagonal, precision))
}

pub(in crate::jpeg::color::resampled::latent) fn estimate(
    input: &Input,
    grid: &Grid,
    tiles: &[Tile],
    pilot: &Pilot,
    tau: f64,
) -> Option<Evidence> {
    let theta = &pilot.theta;
    let n = theta.len();
    let count = tiles.len();
    if !(SHARED + 1..=MAX_PARAMS).contains(&n)
        || !(1..=64).contains(&count)
        || input.raw.len() != count
        || input.prior.is_some()
        || !tau.is_finite()
        || tau <= 0.
        || !grid.gr.is_finite()
        || !pilot.width.is_finite()
        || pilot.width <= 0.
        || theta.iter().any(|v| !v.is_finite())
    {
        return None;
    }
    let knots = n - SHARED;
    let green_sd = grid.gr.abs() * tau;
    let mut matrix = vec![0.; n * n];
    let mut rhs = vec![0.; n];
    let mut active = Vec::with_capacity(count);
    let mut local = Local {
        diagonals: Vec::with_capacity(384 * count),
        blocks: Vec::with_capacity(count),
    };
    for (m, tile) in tiles.iter().enumerate() {
        if tile.cols.len() != tile.ids.len()
            || tile.ids.is_empty()
            || tile.ids.len() > MAX_LOCAL - SHARED
            || tile
                .ids
                .iter()
                .enumerate()
                .any(|(i, &id)| id >= knots || tile.ids[..i].contains(&id))
        {
            return None;
        }
        let moments = sensor::moments(input, tile, pilot, m, tau)?;
        let covariance = sensor::joint(&moments, input, m)?;
        let (_, jac) = linearize(tile, theta, pilot, tau, green_sd, true);
        let mut ids = tile.ids.clone();
        ids.extend(knots..n);
        let mut row = Active {
            ids,
            residual: std::array::from_fn(|k| input.raw[m][k] - moments.mean[k]),
            v: jac,
        };
        let (diagonal, precision) = incorporate(
            &mut row,
            &input.q,
            &moments.var,
            covariance,
            &mut matrix,
            &mut rhs,
        )?;
        local.diagonals.extend_from_slice(&diagonal);
        local.blocks.push(precision);
        active.push(row);
    }
    regularize(theta, theta, pilot.width, &mut matrix, &mut rhs);
    let factor = Factor::new(matrix, n)?;
    let delta = factor.solve(rhs)?;
    let u = inverse_transpose(&factor, n)?;
    let mut gradient = vec![0.; 384 * count];
    let mut basis = vec![0.; 384 * count * n];
    for (m, row) in active.into_iter().enumerate() {
        let start = 384 * m;
        let diagonal = local.diagonals[start..start + 384].try_into().ok()?;
        project_rows(
            &row,
            0..384,
            diagonal,
            &u,
            &delta,
            &mut gradient[start..start + 384],
            &mut basis[start * n..(start + 384) * n],
        )?;
    }
    Some(Evidence {
        weights: [0.; 384],
        gradient,
        basis,
        n,
        local: Some(local),
    })
}
