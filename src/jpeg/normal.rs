const LOG_SQRT_TAU: f64 = 0.9189385332046727;

fn ratio_excess(x: f64) -> f64 {
    let mut extra = 0.;
    let depth = if x >= 16. {
        8
    } else if x >= 8. {
        14
    } else if x >= 4. {
        24
    } else {
        40
    };
    for i in (1..=depth).rev() {
        extra = i as f64 / (x + extra);
    }
    extra
}
pub(super) fn log_tail(x: f64) -> f64 {
    let t = x.abs();
    let lf = -0.5 * t * t - LOG_SQRT_TAU;
    if t > 2.5 {
        if x < -10. {
            return 0.;
        }
        let log = lf - (t + ratio_excess(t)).ln();
        return if x < 0. { (-log.exp()).ln_1p() } else { log };
    }
    let mut term = x;
    let mut sum = x;
    for n in 1..=32 {
        term *= x * x / (2 * n + 1) as f64;
        sum += term;
        if term.abs() < 1e-17 {
            break;
        }
    }
    (0.5 - lf.exp() * sum).ln()
}

fn bounds(value: f64, q: f64, mean: f64, sd: f64) -> (f64, f64, f64) {
    if !mean.is_finite()
        || !value.is_finite()
        || !(1.0..=255.).contains(&q)
        || !sd.is_finite()
        || sd <= 0.
    {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let (center, half) = if value == 0. {
        (0., q * 0.5 - 1. / 16.)
    } else {
        (q * value - value.signum() / 16., q * 0.5)
    };
    let d = (center - mean).abs();
    (
        (d - half) / sd,
        (d + half) / sd,
        if center >= mean { 1. } else { -1. },
    )
}
fn one_sided(a: f64, b: f64) -> bool {
    if a >= 0. {
        (b - a) * (b + a) > 82.
    } else {
        b >= 9.
    }
}
fn mass(a: f64, b: f64) -> f64 {
    let l = log_tail(a);
    if one_sided(a, b) {
        return l;
    }
    let delta = log_tail(b) - l;
    if delta < -40. {
        l
    } else {
        l + (-delta.exp_m1()).ln()
    }
}
pub(super) fn log_probability(value: f64, q: f64, mean: f64, sd: f64) -> f64 {
    let (a, b, _) = bounds(value, q, mean, sd);
    mass(a, b)
}

pub(super) fn likelihood(value: f64, q: f64, mean: f64, sd: f64) -> (f64, f64, f64) {
    let (a, b, sign) = bounds(value, q, mean, sd);
    if a > 2.5 && one_sided(a, b) {
        let extra = ratio_excess(a);
        let r = a + extra;
        let log = -0.5 * a * a - LOG_SQRT_TAU - r.ln();
        return (log, sign * r / sd, (r * extra).clamp(0., 1.) / (sd * sd));
    }
    let lp = mass(a, b);
    let lo = (-0.5 * a * a - LOG_SQRT_TAU - lp).exp();
    let hi = (-0.5 * b * b - LOG_SQRT_TAU - lp).exp();
    let z = lo - hi;
    let h = (z * z - a * lo + b * hi).clamp(0., 1.);
    (lp, sign * z / sd, h / (sd * sd))
}
