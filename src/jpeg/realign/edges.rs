use super::stream::{Path, Tables};
use crate::jpeg::scan::{dct_basis, idct_block, ZIGZAG};

pub(super) struct Grid {
    pub mcux: usize,
    pub mcuy: usize,
    pub n: usize,
    pub ns: usize,
    pub hv: Vec<(usize, usize)>,
    pub slot_comp: Vec<usize>,
    pub slot_at: Vec<Vec<usize>>,
    pub q0: Vec<f32>,
}

impl Grid {
    pub fn new(t: &Tables) -> Grid {
        let geo = &t.sh.geo;
        let slot_at = geo
            .hv
            .iter()
            .enumerate()
            .map(|(c, &(h, v))| {
                let mut at = vec![0; h * v];
                for (s, &(sc, sx, sy)) in geo.slots.iter().enumerate() {
                    if sc == c {
                        at[sy * h + sx] = s;
                    }
                }
                at
            })
            .collect();
        Grid {
            mcux: geo.mcux,
            mcuy: geo.mcuy,
            n: geo.nmcu,
            ns: geo.nslots,
            hv: geo.hv.clone(),
            slot_comp: geo.slot_comp.clone(),
            slot_at,
            q0: t.qn.iter().map(|q| q[0]).collect(),
        }
    }

    pub fn ncomp(&self) -> usize {
        self.hv.len()
    }

    pub fn block_of(&self, c: usize, bx: usize, by: usize) -> (usize, usize) {
        let (h, v) = self.hv[c];
        let m = (by / v) * self.mcux + bx / h;
        (m, self.slot_at[c][(by % v) * h + bx % h])
    }
}

pub(super) fn compute(path: &mut Path, t: &Tables) {
    let a = dct_basis();
    let ns = t.nslots();
    let comp = &t.sh.ctx.slot_comp;
    path.edges = path
        .ac
        .iter()
        .enumerate()
        .map(|(g, ac)| {
            let q = &t.qz[comp[g % ns]];
            let mut r = [[0f32; 8]; 4];
            let mut any = false;
            for k in 1..64 {
                if ac[k] == 0 {
                    continue;
                }
                any = true;
                let nat = ZIGZAG[k];
                let (v, u) = (nat / 8, nat % 8);
                let f = ac[k] as f32 * q[k];
                r[0][u] += a[v] * f;
                r[1][u] += a[56 + v] * f;
                r[2][v] += a[u] * f;
                r[3][v] += a[56 + u] * f;
            }
            let mut e = [[0f32; 8]; 4];
            if any {
                for (side, row) in e.iter_mut().enumerate() {
                    for (i, out) in row.iter_mut().enumerate() {
                        *out = (0..8).map(|j| a[i * 8 + j] * r[side][j]).sum();
                    }
                }
            }
            e
        })
        .collect();
    path.span = path
        .ac
        .iter()
        .enumerate()
        .map(|(g, ac)| {
            let q = &t.qz[comp[g % ns]];
            let mut f = [0f32; 64];
            let mut any = false;
            for k in 1..64 {
                any |= ac[k] != 0;
                f[ZIGZAG[k]] = ac[k] as f32 * q[k];
            }
            if !any {
                return (0., 0.);
            }
            let b = idct_block(&f, &[1.; 64]);
            b.iter().fold((f32::MAX, f32::MIN), |(l, h), &x| (l.min(x), h.max(x)))
        })
        .collect();
}

#[inline]
pub(super) fn px(p: &Path, g: usize, side: usize, i: usize, c: usize, q0: f32) -> f32 {
    p.edges[g][side][i] + (p.dc[g] + p.off[c]) as f32 * q0 / 8. + 128.
}

pub(super) fn gap(a: (&Path, usize), b: (&Path, usize), vertical: bool, c: usize, q0: f32) -> f32 {
    let (sa, sb) = if vertical { (1, 0) } else { (3, 2) };
    let mut s = 0.;
    for i in 0..8 {
        let x = px(a.0, a.1, sa, i, c, q0).clamp(0., 255.);
        let y = px(b.0, b.1, sb, i, c, q0).clamp(0., 255.);
        s += (x - y).abs();
    }
    s / 8.
}

pub(super) fn scale(grid: &Grid, p: &Path, lo: usize, hi: usize) -> Option<Vec<f32>> {
    let ns = grid.ns;
    let mut out = Vec::new();
    for c in 0..grid.ncomp() {
        let (h, v) = grid.hv[c];
        let mut d = Vec::new();
        let span = hi.saturating_sub(lo + grid.mcux);
        let stride = (span / 3000).max(1);
        let mut i = lo + grid.mcux;
        while i < hi {
            for sx in 0..h {
                let below = i * ns + grid.slot_at[c][sx];
                let above = (i - grid.mcux) * ns + grid.slot_at[c][(v - 1) * h + sx];
                d.push(gap((p, above), (p, below), true, c, grid.q0[c]));
            }
            i += stride;
        }
        if d.len() < 16 {
            return None;
        }
        d.sort_by(f32::total_cmp);
        out.push(d[d.len() / 2]);
    }
    Some(out)
}

pub(super) fn between(grid: &Grid, a: (&Path, usize), b: (&Path, usize), vertical: bool, c: usize) -> f32 {
    let (h, v) = grid.hv[c];
    let at = &grid.slot_at[c];
    let n = if vertical { h } else { v };
    (0..n)
        .map(|k| {
            let (x, y) = if vertical { (at[(v - 1) * h + k], at[k]) } else { (at[k * h + h - 1], at[k * h]) };
            gap((a.0, a.1 * grid.ns + x), (b.0, b.1 * grid.ns + y), vertical, c, grid.q0[c])
        })
        .sum::<f32>()
        / n as f32
}
