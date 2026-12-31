use super::super::scan::{idct_block, Block};

pub(super) struct Grid<'a> {
    pub blocks: &'a [[i16; 64]],
    pub parts: &'a [(usize, usize)],
    pub tables: &'a [Block],
    pub cols: usize,
    pub rows: usize,
}

struct Plane {
    data: Vec<f32>,
    span: usize,
    across: usize,
    flat: Vec<bool>,
    factor: usize,
}

impl Plane {
    fn at(&self, t: usize, u: usize) -> f32 {
        self.data[t * self.across + u]
    }
}

fn planes(g: &Grid, vertical: bool) -> Option<Vec<Plane>> {
    let per: usize = g.parts.iter().map(|p| p.0 * p.1).sum();
    let (along, across_mcus) = if vertical { (g.rows, g.cols) } else { (g.cols, g.rows) };
    if along < 2 {
        return None;
    }
    let mut out = Vec::new();
    let mut offset = 0;
    for (c, &(h, v)) in g.parts.iter().enumerate() {
        let (fa, fc) = if vertical { (v, h) } else { (h, v) };
        let span = 16 * fa;
        let across = across_mcus * 8 * fc;
        let mut p = Plane {
            data: vec![0.; span * across],
            span,
            across,
            flat: vec![true; fa],
            factor: fa,
        };
        for step in 0..2 {
            let a = along - 2 + step;
            for o in 0..across_mcus {
                let m = if vertical { a * g.cols + o } else { o * g.cols + a };
                for by in 0..v {
                    for bx in 0..h {
                        let b = g.blocks.get(m * per + offset + by * h + bx)?;
                        let (ja, jc) = if vertical { (by, bx) } else { (bx, by) };
                        if step == 1 && b[1..].iter().any(|&x| x != 0) {
                            p.flat[ja] = false;
                        }
                        let coef: Block = std::array::from_fn(|i| f32::from(b[i]));
                        let px = idct_block(&coef, &g.tables[c]);
                        for y in 0..8 {
                            for x in 0..8 {
                                let (t, u) = if vertical { (y, x) } else { (x, y) };
                                let ti = step * 8 * fa + ja * 8 + t;
                                let ui = o * 8 * fc + jc * 8 + u;
                                p.data[ti * across + ui] = px[y * 8 + x] + 128.;
                            }
                        }
                    }
                }
            }
        }
        out.push(p);
        offset += h * v;
    }
    Some(out)
}

pub(super) fn edge(g: &Grid, vertical: bool) -> Option<usize> {
    let ps = planes(g, vertical)?;
    let fmax = ps.iter().map(|p| p.factor).max()?;
    for k in 1..8 * fmax {
        let (mut dev, mut dn, mut step, mut sn, mut along, mut an) = (0f64, 0usize, 0f64, 0usize, 0f64, 0usize);
        let mut dummy = true;
        for p in &ps {
            let half = p.span / 2;
            let kc = (k * p.factor).div_ceil(fmax);
            let real = kc.div_ceil(8);
            dummy &= p.flat[real..].iter().all(|&f| f);
            let last = half + kc - 1;
            for t in half + kc..half + 8 * real {
                for u in 0..p.across {
                    dev += f64::from((p.at(t, u) - p.at(last, u)).abs());
                }
                dn += p.across;
            }
            for u in 0..p.across {
                step += f64::from((p.at(last, u) - p.at(last - 1, u)).abs());
            }
            sn += p.across;
            for u in 1..p.across {
                along += f64::from((p.at(last, u) - p.at(last, u - 1)).abs());
            }
            an += p.across - 1;
        }
        if !dummy || dn == 0 {
            continue;
        }
        let dev = dev / dn as f64;
        let step = step / sn.max(1) as f64;
        let along = along / an.max(1) as f64;
        if along >= 8. && dev <= 0.15 * along && step >= 2. * dev {
            return Some(k);
        }
    }
    None
}
