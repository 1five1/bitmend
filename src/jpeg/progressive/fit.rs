use super::decode::Coefs;
use super::layout::Frame;
use std::collections::{BTreeMap, BTreeSet, HashMap};

pub const NATURAL: [usize; 64] = [
    0, 1, 8, 16, 9, 2, 3, 10, 17, 24, 32, 25, 18, 11, 4, 5, 12, 19, 26, 33, 40, 48, 41, 34, 27, 20, 13, 6, 7, 14, 21, 28,
    35, 42, 49, 56, 57, 50, 43, 36, 29, 22, 15, 23, 30, 37, 44, 51, 58, 59, 52, 45, 38, 31, 39, 46, 53, 60, 61, 54, 47, 55,
    62, 63,
];

pub fn basis() -> [[f32; 8]; 8] {
    let mut m = [[0f32; 8]; 8];
    for (x, row) in m.iter_mut().enumerate() {
        for (u, v) in row.iter_mut().enumerate() {
            let c = if u == 0 { std::f32::consts::FRAC_1_SQRT_2 } else { 1.0 };
            *v = 0.5 * c * (((2 * x + 1) as f32) * u as f32 * std::f32::consts::PI / 16.0).cos();
        }
    }
    m
}

pub fn pixels(block: &[i16], qt: &[u16; 64], m: &[[f32; 8]; 8]) -> [f32; 64] {
    let mut f = [0f32; 64];
    for k in 0..64 {
        f[NATURAL[k]] = block[k] as f32 * qt[k].max(1) as f32;
    }
    let nz: Vec<usize> = (0..64).filter(|&i| f[i] != 0.0).collect();
    if nz.len() <= 12 {
        let mut p = [0f32; 64];
        for &i in &nz {
            let (v, u) = (i / 8, i % 8);
            for y in 0..8 {
                let a = m[y][v] * f[i];
                for x in 0..8 {
                    p[y * 8 + x] += a * m[x][u];
                }
            }
        }
        return p;
    }
    let mut t = [0f32; 64];
    for v in 0..8 {
        for x in 0..8 {
            let mut s = 0.0;
            for u in 0..8 {
                s += m[x][u] * f[v * 8 + u];
            }
            t[v * 8 + x] = s;
        }
    }
    let mut p = [0f32; 64];
    for y in 0..8 {
        for x in 0..8 {
            let mut s = 0.0;
            for v in 0..8 {
                s += m[y][v] * t[v * 8 + x];
            }
            p[y * 8 + x] = s;
        }
    }
    p
}

pub fn seam(a: &[f32; 64], b: &[f32; 64], across: bool) -> f64 {
    let mut s = 0.0;
    for i in 0..8 {
        let at = |blk: &[f32; 64], j: usize| if across { blk[i * 8 + j] } else { blk[j * 8 + i] };
        s += (at(a, 6) - 3.0 * at(a, 7) + 3.0 * at(b, 0) - at(b, 1)).abs() as f64;
    }
    s
}

pub struct Pool {
    pub best: usize,
    pub picks: Vec<Pick>,
    base: Coefs,
    held: usize,
}

pub struct Pick {
    pub flip: (usize, u8),
    diff: Vec<BTreeMap<usize, [i16; 64]>>,
}

const HELD: usize = 1 << 20;

impl Pool {
    pub fn new() -> Self {
        Self { best: 0, picks: Vec::new(), base: Vec::new(), held: 0 }
    }

    pub fn add(&mut self, flip: (usize, u8), reach: usize, coefs: Coefs) -> bool {
        if self.picks.is_empty() || reach > self.best {
            self.best = reach;
            self.held = 0;
            self.picks = vec![Pick { flip, diff: vec![BTreeMap::new(); coefs.len()] }];
            self.base = coefs;
            return true;
        }
        if reach < self.best {
            return true;
        }
        let mut diff = vec![BTreeMap::new(); coefs.len()];
        for (c, (new, old)) in coefs.iter().zip(&self.base).enumerate() {
            for (at, (x, y)) in new.chunks_exact(64).zip(old.chunks_exact(64)).enumerate() {
                if x != y {
                    let mut b = [0i16; 64];
                    b.copy_from_slice(x);
                    diff[c].insert(at, b);
                    self.held += 1;
                }
            }
            if self.held > HELD {
                return false;
            }
        }
        self.picks.push(Pick { flip, diff });
        true
    }

    fn block(&self, i: usize, c: usize, at: usize) -> &[i16] {
        match self.picks[i].diff[c].get(&at) {
            Some(b) => b,
            None => &self.base[c][at * 64..at * 64 + 64],
        }
    }

    pub fn borders(&self, frame: &Frame, i: usize) -> (f64, f64) {
        let m = basis();
        let (mut old, mut new) = (0., 0.);
        for (c, comp) in frame.comps.iter().enumerate() {
            let qt = frame.qt.get(c).copied().unwrap_or([1; 64]);
            let changed = &self.picks[i].diff[c];
            for (&at, block) in changed {
                let (by, bx) = (at / comp.stride, at % comp.stride);
                if by >= comp.bh || bx >= comp.bw {
                    continue;
                }
                let sides = [(bx > 0, at.wrapping_sub(1), true, true), (bx + 1 < comp.bw, at + 1, true, false), (by > 0, at.wrapping_sub(comp.stride), false, true), (by + 1 < comp.bh, at + comp.stride, false, false)];
                for (_, other, across, first) in sides.into_iter().filter(|s| s.0 && !changed.contains_key(&s.1)) {
                    let side = pixels(self.block(0, c, other), &qt, &m);
                    for (b, sum) in [(self.block(0, c, at), &mut old), (&block[..], &mut new)] {
                        let me = pixels(b, &qt, &m);
                        *sum += if first { seam(&side, &me, across) } else { seam(&me, &side, across) };
                    }
                }
            }
        }
        (old, new)
    }

    pub fn costs(&self, frame: &Frame, picks: &[usize]) -> Vec<f64> {
        let m = basis();
        let mut total = vec![0f64; picks.len()];
        for (c, comp) in frame.comps.iter().enumerate() {
            let qt = frame.qt.get(c).copied().unwrap_or([1; 64]);
            let touched: BTreeSet<usize> = picks.iter().flat_map(|&i| self.picks[i].diff[c].keys().copied()).collect();
            let marked: Vec<(usize, usize)> = touched
                .into_iter()
                .filter(|&at| picks.iter().any(|&i| self.block(i, c, at) != self.block(picks[0], c, at)))
                .map(|at| (at / comp.stride, at % comp.stride))
                .filter(|&(by, bx)| by < comp.bh && bx < comp.bw)
                .collect();
            for (sum, &i) in total.iter_mut().zip(picks) {
                let mut cache: HashMap<(usize, usize), [f32; 64]> = HashMap::new();
                let mut px = |by: usize, bx: usize| -> [f32; 64] {
                    *cache.entry((by, bx)).or_insert_with(|| pixels(self.block(i, c, by * comp.stride + bx), &qt, &m))
                };
                let mut s = 0.0;
                for &(by, bx) in &marked {
                    let me = px(by, bx);
                    if bx > 0 {
                        s += seam(&px(by, bx - 1), &me, true);
                    }
                    if bx + 1 < comp.bw {
                        s += seam(&me, &px(by, bx + 1), true);
                    }
                    if by > 0 {
                        s += seam(&px(by - 1, bx), &me, false);
                    }
                    if by + 1 < comp.bh {
                        s += seam(&me, &px(by + 1, bx), false);
                    }
                }
                *sum += s;
            }
        }
        total
    }
}
