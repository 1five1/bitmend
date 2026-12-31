use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

pub trait Real: Copy + std::ops::Add<Output = Self> + PartialOrd {
    const ZERO: Self;
    const NEG_ZERO: Self;
}
impl Real for f32 {
    const ZERO: f32 = 0.0;
    const NEG_ZERO: f32 = -0.0;
}
impl Real for f64 {
    const ZERO: f64 = 0.0;
    const NEG_ZERO: f64 = -0.0;
}

const PW_BLOCKSIZE: usize = 128;

fn pw_rec<T: Real, F: Fn(usize) -> T>(off: usize, n: usize, f: &F) -> T {
    if n < 8 {
        let mut res = T::NEG_ZERO;
        for i in 0..n {
            res = res + f(off + i);
        }
        res
    } else if n <= PW_BLOCKSIZE {
        let mut r = [T::ZERO; 8];
        for (j, slot) in r.iter_mut().enumerate() {
            *slot = f(off + j);
        }
        let mut i = 8;
        let lim = n - (n % 8);
        while i < lim {
            for (j, slot) in r.iter_mut().enumerate() {
                *slot = *slot + f(off + i + j);
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res = res + f(off + i);
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pw_rec(off, n2, f) + pw_rec(off + n2, n - n2, f)
    }
}

#[inline]
pub fn sum_by<T: Real, F: Fn(usize) -> T>(n: usize, f: F) -> T {
    T::ZERO + pw_rec(0, n, &f)
}

#[inline]
pub fn sum32(a: &[f32]) -> f32 {
    sum_by(a.len(), |i| a[i])
}

#[inline]
pub fn sum64(a: &[f64]) -> f64 {
    sum_by(a.len(), |i| a[i])
}

pub fn sum_by_cast64<F: Fn(usize) -> f32>(n: usize, f: F) -> f64 {
    const CHUNK: usize = 8192;
    let mut acc = 0.0f64;
    let mut s = 0;
    while s < n {
        let len = CHUNK.min(n - s);
        acc += pw_rec(0, len, &|i| f(s + i) as f64);
        s += len;
    }
    acc
}

pub fn median64(a: &[f64]) -> f64 {
    if a.is_empty() {
        return f64::NAN;
    }
    let mut v = a.to_vec();
    if v.iter().any(|x| x.is_nan()) {
        return f64::NAN;
    }
    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (-0.0 + v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

pub fn median32(a: &[f32]) -> f32 {
    if a.is_empty() {
        return f32::NAN;
    }
    let mut v = a.to_vec();
    if v.iter().any(|x| x.is_nan()) {
        return f32::NAN;
    }
    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (-0.0f32 + v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

pub fn mean64(a: &[f64]) -> f64 {
    sum64(a) / a.len() as f64
}

pub fn mean32(a: &[f32]) -> f32 {
    sum32(a) / a.len() as f32
}

pub fn argmax64(a: &[f64]) -> usize {
    let mut best = 0;
    for i in 1..a.len() {
        if a[best].is_nan() {
            return best;
        }
        if a[i] > a[best] || a[i].is_nan() {
            best = i;
        }
    }
    best
}

pub fn argmax32(a: &[f32]) -> usize {
    let mut best = 0;
    for i in 1..a.len() {
        if a[best].is_nan() {
            return best;
        }
        if a[i] > a[best] || a[i].is_nan() {
            best = i;
        }
    }
    best
}

pub fn argsort64(a: &[f64]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..a.len()).collect();
    idx.sort_by(|&i, &j| a[i].partial_cmp(&a[j]).unwrap_or(std::cmp::Ordering::Equal));
    idx
}

pub fn argsort32(a: &[f32]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..a.len()).collect();
    idx.sort_by(|&i, &j| a[i].partial_cmp(&a[j]).unwrap_or(std::cmp::Ordering::Equal));
    idx
}

pub fn second_largest32(a: &[f32]) -> f32 {
    let mut v = a.to_vec();
    v.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    v[v.len() - 2]
}

pub fn spacing32(x: f32) -> f32 {
    let a = x.abs();
    if a.is_infinite() || a.is_nan() {
        return f32::NAN;
    }
    let next = f32::from_bits(a.to_bits() + 1);
    let s = next - a;
    if x < 0.0 {
        -s
    } else {
        s
    }
}

#[inline(always)]
fn mm8_generic(a: &[f32; 64], at: bool, b: &[f32; 64], bt: bool, out: &mut [f32; 64]) {
    for i in 0..8 {
        for j in 0..8 {
            let mut acc = 0.0f32;
            for k in 0..8 {
                let x = if at { a[k * 8 + i] } else { a[i * 8 + k] };
                let y = if bt { b[j * 8 + k] } else { b[k * 8 + j] };
                acc = fused(x, y, acc);
            }
            out[i * 8 + j] = acc;
        }
    }
}

#[inline(always)]
fn fused(x: f32, y: f32, z: f32) -> f32 {
    #[cfg(target_arch = "wasm32")]
    {
        let product = x as f64 * y as f64;
        let sum = product + z as f64;
        let halfway = sum.to_bits() & 0x1fff_ffff == 0x1000_0000;
        let ordinary = sum.abs() >= f32::MIN_POSITIVE as f64 && sum.is_finite();
        if sum == 0.0 || (ordinary && !halfway) {
            return sum as f32;
        }
    }
    x.mul_add(y, z)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx,fma")]
unsafe fn mm8_fma(a: &[f32; 64], at: bool, b: &[f32; 64], bt: bool, out: &mut [f32; 64]) {
    use std::arch::x86_64::*;

    let mut rows = [_mm256_setzero_ps(); 8];
    for k in 0..8 {
        let right = if bt {
            _mm256_setr_ps(
                b[k],
                b[8 + k],
                b[16 + k],
                b[24 + k],
                b[32 + k],
                b[40 + k],
                b[48 + k],
                b[56 + k],
            )
        } else {
            unsafe { _mm256_loadu_ps(b[8 * k..].as_ptr()) }
        };
        for (i, row) in rows.iter_mut().enumerate() {
            let left = if at { a[8 * k + i] } else { a[8 * i + k] };
            *row = _mm256_fmadd_ps(_mm256_set1_ps(left), right, *row);
        }
    }
    for (dst, row) in out.chunks_exact_mut(8).zip(rows) {
        unsafe { _mm256_storeu_ps(dst.as_mut_ptr(), row) };
    }
}

#[inline]
pub fn mm8(a: &[f32; 64], at: bool, b: &[f32; 64], bt: bool) -> [f32; 64] {
    let mut out = [0.0f32; 64];
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx") && std::arch::is_x86_feature_detected!("fma")
        {
            unsafe { mm8_fma(a, at, b, bt, &mut out) };
            return out;
        }
    }
    mm8_generic(a, at, b, bt, &mut out);
    out
}

#[derive(Default, Clone, Copy)]
pub struct FxHasher {
    hash: u64,
}

impl Hasher for FxHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(b as u64);
        }
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.hash = (self.hash.rotate_left(5) ^ i).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
    #[inline]
    fn write_i64(&mut self, i: i64) {
        self.write_u64(i as u64);
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.write_u64(i as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }
}

pub type FxMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;
