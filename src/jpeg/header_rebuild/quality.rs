use super::super::scan::{idct_block, Block, ZIGZAG};

#[rustfmt::skip]
const LUMA: [u16; 64] = [
    16, 11, 10, 16, 24, 40, 51, 61, 12, 12, 14, 19, 26, 58, 60, 55, 14, 13, 16, 24, 40, 57, 69, 56,
    14, 17, 22, 29, 51, 87, 80, 62, 18, 22, 37, 56, 68, 109, 103, 77, 24, 35, 55, 64, 81, 104, 113, 92,
    49, 64, 78, 87, 103, 121, 120, 101, 72, 92, 95, 98, 112, 100, 103, 99,
];

#[rustfmt::skip]
const CHROMA: [u16; 64] = [
    17, 18, 24, 47, 99, 99, 99, 99, 18, 21, 26, 66, 99, 99, 99, 99, 24, 26, 56, 99, 99, 99, 99, 99,
    47, 66, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99,
    99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99, 99,
];

fn base(chroma: bool) -> &'static [u16; 64] {
    if chroma {
        &CHROMA
    } else {
        &LUMA
    }
}

pub(super) fn scaled(chroma: bool, q: usize) -> [u8; 64] {
    let s = if q < 50 { 5000 / q } else { 200 - 2 * q };
    std::array::from_fn(|k| ((usize::from(base(chroma)[ZIGZAG[k]]) * s + 50) / 100).clamp(1, 255) as u8)
}

pub(super) fn exact(t: &[u8; 64], chroma: bool) -> Option<usize> {
    (1..=100).find(|&q| scaled(chroma, q) == *t)
}

pub(super) fn nearest(t: &[u8; 64], chroma: bool) -> usize {
    let err = |q: usize| -> f32 {
        let s = scaled(chroma, q);
        (0..64).map(|k| (f32::from(t[k]).ln() - f32::from(s[k]).ln()).abs()).sum()
    };
    (1..=100).min_by(|&a, &b| err(a).total_cmp(&err(b))).unwrap_or(75)
}

pub(super) fn natural(t: &[u8; 64]) -> Block {
    let mut b = [0f32; 64];
    for k in 0..64 {
        b[ZIGZAG[k]] = f32::from(t[k]);
    }
    b
}

pub(super) struct View<'a> {
    pub blocks: &'a [[i16; 64]],
    pub parts: &'a [(usize, usize)],
    pub cols: usize,
    pub rows: usize,
}

pub(super) struct Plausible {
    pub over: f32,
    pub blocky: f32,
}

pub(super) fn plausible(v: &View, tables: &[Block], max_rows: usize) -> Plausible {
    let per: usize = v.parts.iter().map(|p| p.0 * p.1).sum();
    let hmax = v.parts.iter().map(|p| p.0).max().unwrap_or(1);
    let vmax = v.parts.iter().map(|p| p.1).max().unwrap_or(1);
    let (mw, mh) = (8 * hmax, 8 * vmax);
    let width = v.cols * mw;
    let color = v.parts.len() == 3;
    let take = v.rows.min(max_rows).max(1);
    let (mut over, mut count) = (0usize, 0usize);
    let (mut seam, mut inner) = (0f64, 0f64);
    let mut planes = vec![vec![0f32; width * mh]; v.parts.len()];
    for t in 0..take {
        let r = if take == v.rows { t } else { t * (v.rows - 1) / (take - 1).max(1) };
        for mc in 0..v.cols {
            let m = r * v.cols + mc;
            let mut b = m * per;
            if b + per > v.blocks.len() {
                break;
            }
            for (c, &(h, vv)) in v.parts.iter().enumerate() {
                let (sx, sy) = (hmax / h, vmax / vv);
                for by in 0..vv {
                    for bx in 0..h {
                        let coef: Block = std::array::from_fn(|i| f32::from(v.blocks[b][i]));
                        let p = idct_block(&coef, &tables[c]);
                        b += 1;
                        for y in 0..8 * sy {
                            let row = (by * 8 * sy + y) * width + mc * mw + bx * 8 * sx;
                            for x in 0..8 * sx {
                                planes[c][row + x] = p[(y / sy) * 8 + x / sx] + 128.;
                            }
                        }
                    }
                }
            }
        }
        for i in 0..width * mh {
            let y = planes[0][i];
            let rgb = if color {
                let (cb, cr) = (planes[1][i] - 128., planes[2][i] - 128.);
                [y + 1.402 * cr, y - 0.344_136 * cb - 0.714_136 * cr, y + 1.772 * cb]
            } else {
                [y; 3]
            };
            for z in rgb.iter().take(if color { 3 } else { 1 }) {
                count += 1;
                if *z < -8. || *z > 263. {
                    over += 1;
                }
            }
        }
        let p = &planes[0];
        for y in 0..mh {
            let row = &p[y * width..(y + 1) * width];
            for x in (8..width.saturating_sub(1)).step_by(8) {
                let s = |x: usize| -> f64 {
                    let step = row[x] - row[x - 1];
                    let slope = (row[x - 1] - row[x - 2] + row[x + 1] - row[x]) * 0.5;
                    f64::from((step - slope).abs())
                };
                seam += s(x);
                inner += s(x - 4);
            }
        }
    }
    Plausible {
        over: over as f32 / count.max(1) as f32,
        blocky: (seam / (inner + 1e-3)) as f32,
    }
}
