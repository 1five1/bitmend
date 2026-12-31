use super::super::scan::{idct_block, Block};

pub(super) type Edge = [[f32; 8]; 8];

fn edge(p: &Block) -> Edge {
    let row = |y: usize| -> [f32; 8] { std::array::from_fn(|x| p[y * 8 + x]) };
    let col = |x: usize| -> [f32; 8] { std::array::from_fn(|y| p[y * 8 + x]) };
    [row(0), row(1), row(6), row(7), col(0), col(1), col(6), col(7)]
}

pub(super) fn edges(blocks: &[[i16; 64]], per: usize, luma: usize, qt: &Block) -> Vec<Edge> {
    let mut out = Vec::with_capacity(blocks.len() / per.max(1) * luma);
    for m in blocks.chunks_exact(per) {
        for b in &m[..luma] {
            let coef: Block = std::array::from_fn(|i| f32::from(b[i]));
            out.push(edge(&idct_block(&coef, qt)));
        }
    }
    out
}

fn seam(a6: &[f32; 8], a7: &[f32; 8], b0: &[f32; 8], b1: &[f32; 8]) -> (f32, f32) {
    let (mut fine, mut coarse) = (0f32, 0f32);
    for x in 0..8 {
        let step = b0[x] - a7[x];
        let slope = (a7[x] - a6[x] + b1[x] - b0[x]) * 0.5;
        fine += (step - slope).abs();
        coarse += step - slope;
    }
    (fine / 8., (coarse / 8.).abs())
}

pub(super) struct Cost {
    pub cross: [f32; 2],
    pub rest: [f32; 2],
}

impl Cost {
    pub fn total(&self) -> f32 {
        self.cross[1] + self.rest[1]
    }
    pub fn fine(&self) -> f32 {
        self.cross[0] + self.rest[0]
    }
}

pub(super) fn cost(e: &[Edge], hy: usize, vy: usize, cols: usize, mcus: usize) -> Cost {
    let luma = hy * vy;
    let n = mcus.min(e.len() / luma.max(1));
    let (mut cs, mut cn, mut rs, mut rn) = ([0f64; 2], 0usize, [0f64; 2], 0usize);
    for m in 0..n {
        let mc = m % cols;
        for by in 0..vy {
            for bx in 0..hy {
                let a = &e[m * luma + by * hy + bx];
                let below = if by + 1 < vy {
                    Some((m * luma + (by + 1) * hy + bx, false))
                } else if m + cols < n {
                    Some(((m + cols) * luma + bx, true))
                } else {
                    None
                };
                if let Some((b, cross)) = below {
                    let (f, c) = seam(&a[2], &a[3], &e[b][0], &e[b][1]);
                    if cross {
                        cs[0] += f64::from(f);
                        cs[1] += f64::from(c);
                        cn += 1;
                    } else {
                        rs[0] += f64::from(f);
                        rs[1] += f64::from(c);
                        rn += 1;
                    }
                }
                let right = if bx + 1 < hy {
                    Some(m * luma + by * hy + bx + 1)
                } else if mc + 1 < cols && m + 1 < n {
                    Some((m + 1) * luma + by * hy)
                } else {
                    None
                };
                if let Some(b) = right {
                    let (f, c) = seam(&a[6], &a[7], &e[b][4], &e[b][5]);
                    rs[0] += f64::from(f);
                    rs[1] += f64::from(c);
                    rn += 1;
                }
            }
        }
    }
    let avg = |s: [f64; 2], n: usize| s.map(|v| (v / n.max(1) as f64) as f32);
    Cost {
        cross: avg(cs, cn),
        rest: avg(rs, rn),
    }
}

pub(super) fn factor_pairs(n: usize, mw: usize, mh: usize) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut c = 1;
    while c * c <= n {
        if n % c == 0 {
            for (a, b) in [(c, n / c), (n / c, c)] {
                let (w, h) = (a * mw, b * mh);
                if w <= 65535 && h <= 65535 && w * 10 >= h && h * 10 >= w && a >= 2 && b >= 2 && !out.contains(&(a, b)) {
                    out.push((a, b));
                }
            }
        }
        c += 1;
    }
    out
}
