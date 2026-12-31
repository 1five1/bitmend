use super::*;

const RED_CR: f64 = 1.402;
const CR: usize = 320;

pub(super) fn suitable(input: &Input, b: &[f64; 6], coordinates: &[[[f64; 3]; 64]]) -> bool {
    quiet(input, b, coordinates, 1.)
}

pub(super) fn quiet(
    input: &Input,
    b: &[f64; 6],
    coordinates: &[[[f64; 3]; 64]],
    limit: f64,
) -> bool {
    let n = input.raw.len();
    if !(2..=64).contains(&n)
        || input.w == 0
        || input.h == 0
        || input.stride != input.w.div_ceil(16)
        || input.stride.checked_mul(input.h.div_ceil(16)) != Some(n)
        || input.var.len() != n
        || input.y.len() != n
        || input.prior.is_some_and(|m| m >= n)
        || coordinates.len() != n
        || b.iter().any(|x| !x.is_finite())
    {
        return false;
    }

    let mut loss = 0.;
    let mut count = 0;
    for m in 0..n {
        if input.prior == Some(m) {
            continue;
        }
        let coords = &coordinates[m];
        for (k, p) in coords.iter().enumerate().skip(1) {
            let error = dot(p, &b[..3])
                + b[3] * input.raw[m][256 + k]
                + b[4] * input.raw[m][CR + k]
                + input.y[m][k];
            let variance = (input.var[m][k]
                + (b[3] * input.q[256 + k]).powi(2)
                + (b[4] * input.q[CR + k]).powi(2))
                / 12.
                + 0.35;
            if !error.is_finite() || !variance.is_finite() || variance <= 0. {
                return false;
            }
            loss += (error * error / variance).min(9.);
            count += 1;
        }
    }
    loss < limit * count as f64
}

#[derive(Clone, Copy)]
struct Reading {
    error: [f64; 2],
    precision: [f64; 2],
}

fn measurement(input: &Input, m: usize, tile: &Tile, pilot: &Pilot) -> Option<Reading> {
    let n = pilot.theta.len().checked_sub(16)?;
    if n == 0
        || n > 256
        || tile.ids.is_empty()
        || tile.ids.len() > 64
        || tile.ids.len() != tile.cols.len()
        || tile.ids.iter().any(|&k| k >= n)
    {
        return None;
    }
    let field = pilot::field(tile, &pilot.theta[..n]);
    let coeff = &pilot.theta[n..n + 11];
    let mut total = [0.; 2];
    for x in field {
        let red = dot(&response(x, &pilot.knots, pilot.width).0, coeff);
        if !red.is_finite() {
            return None;
        }
        for (sum, &tau) in total.iter_mut().zip(&pilot.scales) {
            *sum += mean_clip(red, tau).0;
        }
    }
    let error = total.map(|s| input.raw[m][CR] + (input.y[m][0] - s / 32.) / RED_CR);
    let var = 0.35 + input.q[CR].powi(2) / 12. + input.var[m][0] / (12. * RED_CR * RED_CR);
    let precision = pilot
        .scales
        .map(|tau| (var + (0.5 * pilot.load[2] * tau).powi(2)).recip());
    if error.iter().any(|v| !v.is_finite()) || precision.iter().any(|&v| !v.is_finite() || v <= 0.)
    {
        return None;
    }
    Some(Reading { error, precision })
}

fn enough(suffix: &[Reading], delta: f64) -> bool {
    if suffix.len() < 2 || !delta.is_finite() || delta == 0. {
        return false;
    }
    let mut gains = [0.; 2];
    for sample in suffix {
        for (i, gain) in gains.iter_mut().enumerate() {
            let z = -delta * (sample.error[i] + 0.5 * delta) * sample.precision[i];
            if !z.is_finite() || z <= 0. {
                return false;
            }
            *gain += z;
        }
    }
    gains.iter().all(|&x| x.is_finite() && x >= 8.)
}

pub(super) fn displacement(width: usize, exponent: usize, old_one: bool) -> i64 {
    let weight = 1i64 << exponent;
    let amount = if exponent + 1 == width {
        3 * weight - 1
    } else {
        weight
    };
    if old_one {
        -amount
    } else {
        amount
    }
}

fn supports(samples: &[(f64, f64)], delta: f64) -> bool {
    let gain = samples
        .iter()
        .map(|&(error, precision)| -delta * (error + 0.5 * delta) * precision)
        .sum::<f64>();
    gain.is_finite() && gain > 2.
}

pub(super) fn offset(
    r: &Repairer,
    input: &Input,
    b: &[f64; 6],
    coords: &[[[f64; 3]; 64]],
) -> Option<bool> {
    scan(
        r,
        input,
        |m| {
            let e = dot(&coords[m][0], &b[..3])
                + b[3] * input.raw[m][256]
                + b[4] * input.raw[m][CR]
                + input.y[m][0];
            let var =
                (input.var[m][0] + (b[3] * input.q[256]).powi(2) + (b[4] * input.q[CR]).powi(2))
                    / 12.
                    + 0.35;
            Some((e, var.recip()))
        },
        |suffix, delta| supports(suffix, b[4] * delta),
    )
}

fn scan<T>(
    r: &Repairer,
    input: &Input,
    read: impl Fn(usize) -> Option<T>,
    test: impl Fn(&[T], f64) -> bool,
) -> Option<bool> {
    let n = r.d.n;
    if r.ns != 6
        || !r.d.valid
        || !(2..=64).contains(&n)
        || n != input.raw.len()
        || n != input.y.len()
        || n != input.var.len()
        || input.prior.is_some_and(|m| m >= n)
        || !(1.0..=255.).contains(&input.q[CR])
    {
        return None;
    }
    let raw = r.raw_index();
    for iv in &r.d.iv {
        let start = usize::try_from(iv.m0).ok()?;
        let end = usize::try_from(iv.m1).ok()?;
        if start >= end || end > n {
            return None;
        }
        if end - start < 2 {
            continue;
        }
        let mut suffix = Vec::with_capacity(end - start);
        for m in (start..end).rev() {
            if input.prior == Some(m) {
                continue;
            }
            suffix.push(read(m)?);
            if suffix.len() < 2 {
                continue;
            }
            let g = m * 6 + 5;
            let at = usize::try_from(*r.d.blk_pos.get(g)?).ok()?;
            r.d.w.get(at / 8)?;
            let (stop, width) = r.dc_amplitude(g);
            if width > 11 {
                return None;
            }
            for p in stop.checked_sub(width)?..stop {
                let byte = r.d.start.checked_add(*raw.get(p / 8)?)?;
                let old = *r.data.get(byte)?;
                let mask = 128u8 >> (p % 8);
                if old == 255 || old ^ mask == 255 {
                    continue;
                }
                let delta = displacement(width, stop - p - 1, old & mask != 0);
                if test(&suffix, delta as f64 * input.q[CR]) {
                    return Some(true);
                }
            }
        }
    }
    Some(false)
}

pub(super) fn plausible(r: &Repairer, input: &Input, tiles: &[Tile], pilot: &Pilot) -> bool {
    if tiles.len() != r.d.n
        || !pilot.width.is_finite()
        || pilot.width <= 0.
        || pilot.scales.iter().any(|&x| !x.is_finite() || x <= 0.)
    {
        return false;
    }
    scan(
        r,
        input,
        |m| measurement(input, m, &tiles[m], pilot),
        enough,
    ) == Some(true)
}
