const PARTS: usize = 128;

const fn ln(c: f64) -> f64 {
    let z = (c - 1.) / (c + 1.);
    let (mut sum, mut k) = (0., 61);
    while k > 0 {
        sum = sum * z * z + 1. / k as f64;
        k -= 2;
    }
    2. * z * sum
}

const fn table() -> [(f64, f64); PARTS] {
    let mut out = [(0., 0.); PARTS];
    let mut i = 0;
    while i < PARTS {
        let middle = 1. + (i as f64 + 0.5) / PARTS as f64;
        let inverse = if i == 0 { 1. } else { ((1024. / middle) as i64) as f64 / 1024. };
        out[i] = (inverse, -ln(inverse));
        i += 1;
    }
    out
}

static TABLE: [(f64, f64); PARTS] = table();

#[inline]
pub(crate) fn log1pf(x: f32) -> f32 {
    if x == 0. {
        return x;
    }
    if !(1e-30..1e30).contains(&x) {
        return slow(x);
    }
    let x = x as f64;
    let v = if x < 1e-4 {
        x * (1. - x * (0.5 - x * (1. / 3. - x * 0.25)))
    } else {
        let bits = (1. + x).to_bits();
        let power = (bits >> 52) as i64 - 1023;
        let m = f64::from_bits(bits & ((1 << 52) - 1) | 1023 << 52);
        let (inverse, log) = TABLE[(bits >> 45) as usize & (PARTS - 1)];
        let r = m * inverse - 1.;
        let tail = r * r * (-0.5 + r * (1. / 3. + r * (-0.25 + r * (0.2 + r * (-1. / 6. + r * (1. / 7. - r * 0.125))))));
        power as f64 * std::f64::consts::LN_2 + log + (r + tail)
    };
    let doubt = if x < 1e-4 { v * 1e-15 } else { 4e-15 + v * 1e-15 };
    let (low, high) = ((v - doubt) as f32, (v + doubt) as f32);
    if low == high {
        low
    } else {
        slow(x as f32)
    }
}

#[cold]
#[inline(never)]
fn slow(x: f32) -> f32 {
    (x as f64).ln_1p() as f32
}
