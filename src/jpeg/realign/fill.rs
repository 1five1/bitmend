use super::edges::Grid;
use super::preview::Preview;
use super::stream::Tables;
use super::strip::{paint, Colour, Picture};
use crate::jpeg::scan::{dct_basis, idct_block, ZIGZAG};

pub(super) fn shown(grid: &Grid, dc: &mut [i32], known: &[bool], preview: &Preview) {
    let ns = grid.ns;
    for c in 0..grid.ncomp() {
        let (h, v) = grid.hv[c];
        let q = grid.q0[c] / 8.;
        let (bw, bh) = (grid.mcux * h, grid.mcuy * v);
        let at = |bx: usize, by: usize| {
            let (m, s) = grid.block_of(c, bx, by);
            (m, s, m * ns + s)
        };
        let source = dc.to_vec();
        let off = |bx: usize, by: usize| {
            let (mut sum, mut n) = (0., 0.);
            for x in bx.saturating_sub(2)..(bx + 3).min(bw) {
                let (m, s, g) = at(x, by);
                if known[g] {
                    sum += source[g] as f32 * q - preview.at(grid, c, m, s);
                    n += 1.;
                }
            }
            (n > 0.).then(|| sum / n)
        };
        for bx in 0..bw {
            let mut by = 0;
            while by < bh {
                if known[at(bx, by).2] {
                    by += 1;
                    continue;
                }
                let start = by;
                while by < bh && !known[at(bx, by).2] {
                    by += 1;
                }
                let above = start.checked_sub(1).and_then(|y| off(bx, y));
                let below = (by < bh).then(|| off(bx, by)).flatten();
                for y in start..by {
                    let t = (y - start + 1) as f32 / (by - start + 1) as f32;
                    let d = match (above, below) {
                        (Some(a), Some(b)) => a + (b - a) * t,
                        (Some(a), None) => a * (1. - t),
                        (None, Some(b)) => b * t,
                        _ => 0.,
                    };
                    let (m, s, g) = at(bx, y);
                    dc[g] = ((preview.at(grid, c, m, s) + d) / q).round().clamp(-1023., 1023.) as i32;
                }
            }
        }
    }
}

pub(super) fn quiet(grid: &Grid, dc: &mut [i32], known: &[bool]) {
    let ns = grid.ns;
    for c in 0..grid.ncomp() {
        let (h, v) = grid.hv[c];
        let (bw, bh) = (grid.mcux * h, grid.mcuy * v);
        let g = |bx: usize, by: usize| {
            let (m, s) = grid.block_of(c, bx, by);
            m * ns + s
        };
        let mut done = vec![false; bw * bh];
        let mut sum = 0i64;
        let mut cnt = 0i64;
        for by in 0..bh {
            for bx in 0..bw {
                if known[g(bx, by)] {
                    done[by * bw + bx] = true;
                    sum += dc[g(bx, by)] as i64;
                    cnt += 1;
                }
            }
        }
        if cnt == 0 {
            continue;
        }
        let mean = (sum as f64 / cnt as f64).round() as i32;
        for bx in 0..bw {
            let mut above: Option<usize> = None;
            let mut by = 0;
            while by < bh {
                if known[g(bx, by)] {
                    above = Some(by);
                    by += 1;
                    continue;
                }
                let mut below = by;
                while below < bh && !known[g(bx, below)] {
                    below += 1;
                }
                let below = (below < bh).then_some(below);
                if above.is_none() && below.is_none() {
                    break;
                }
                for y in by..below.unwrap_or(bh) {
                    let value = match (above, below) {
                        (Some(a), Some(b)) => {
                            let (x, z) = (dc[g(bx, a)] as f64, dc[g(bx, b)] as f64);
                            (x + (z - x) * (y - a) as f64 / (b - a) as f64).round() as i32
                        }
                        (Some(a), None) => dc[g(bx, a)],
                        (None, Some(b)) => dc[g(bx, b)],
                        (None, None) => mean,
                    };
                    dc[g(bx, y)] = value;
                    done[y * bw + bx] = true;
                }
                by = below.unwrap_or(bh);
            }
        }
        for by in 0..bh {
            let row: Vec<usize> = (0..bw).filter(|&bx| done[by * bw + bx]).collect();
            for bx in 0..bw {
                if done[by * bw + bx] {
                    continue;
                }
                let near = row.iter().min_by_key(|&&x| x.abs_diff(bx));
                dc[g(bx, by)] = near.map_or(mean, |&x| dc[g(x, by)]);
            }
        }
    }
}

struct Sizes {
    most: (usize, usize),
    square: (usize, usize),
}

fn sizes(grid: &Grid) -> Sizes {
    let most = grid.hv.iter().fold((1, 1), |a, x| (a.0.max(x.0), a.1.max(x.1)));
    Sizes { most, square: (8 * most.0, 8 * most.1) }
}

pub(super) fn drawn(
    t: &Tables,
    grid: &Grid,
    dc: &mut [i32],
    ac: &mut [[i16; 64]],
    known: &[bool],
    preview: Option<&Preview>,
    long: bool,
) {
    if grid.ncomp() != 1 && grid.ncomp() != 3 {
        return;
    }
    let (ns, w) = (grid.ns, grid.mcux);
    let Sizes { most, square } = sizes(grid);
    let gone = |r: usize| (r * w..(r + 1) * w).any(|m| !known[m * ns]);
    let mut r = 0;
    while r < grid.mcuy {
        let start = r;
        while r < grid.mcuy && gone(r) {
            r += 1;
        }
        if r == start {
            r += 1;
            continue;
        }
        let near = ((r - start) * square.1 * 5 / 2 + 60).min(460).div_ceil(square.1) + 1;
        let rows = (start.saturating_sub(near), (r + near).min(grid.mcuy));
        let mut picture = show(t, grid, dc, ac, known, rows);
        let hint = |x: usize, y: usize| -> Colour {
            std::array::from_fn(|c| {
                let Some((p, &(h, v))) = preview.zip(grid.hv.get(c)) else { return 0. };
                let (m, s) = grid.block_of(c, x * h / most.0, rows.0 * v + y * v / most.1);
                p.at(grid, c, m, s) + if c == 0 { 128. } else { 0. }
            })
        };
        paint(&mut picture, preview.is_some().then_some(&hint), long);
        keep(t, grid, dc, ac, known, rows.0, &picture);
    }
}

fn show(t: &Tables, grid: &Grid, dc: &[i32], ac: &[[i16; 64]], known: &[bool], rows: (usize, usize)) -> Picture {
    let (ns, w) = (grid.ns, grid.mcux);
    let Sizes { most, square } = sizes(grid);
    let (wide, high) = (w * square.0, (rows.1 - rows.0) * square.1);
    let hole = |i: usize| !known[((rows.0 + i / wide / square.1) * w + i % wide / square.0) * ns];
    let mut picture = Picture { wide, high, pixels: vec![[0.; 3]; wide * high], hole: (0..wide * high).map(hole).collect() };
    for (c, &(h, v)) in grid.hv.iter().enumerate() {
        let (across, down) = (w * h * 8, (rows.1 - rows.0) * v * 8);
        let mut plane = vec![0f32; across * down];
        for by in 0..down / 8 {
            for bx in 0..w * h {
                let (m, s) = grid.block_of(c, bx, rows.0 * v + by);
                let g = m * ns + s;
                let mut coef = [0f32; 64];
                coef[0] = dc[g] as f32;
                (1..64).for_each(|k| coef[ZIGZAG[k]] = f32::from(ac[g][k]));
                for (i, value) in idct_block(&coef, &t.qn[c]).iter().enumerate() {
                    plane[(by * 8 + i / 8) * across + bx * 8 + i % 8] = value.clamp(-128., 127.);
                }
            }
        }
        let (sx, sy) = (most.0 / h, most.1 / v);
        for (i, pixel) in picture.pixels.iter_mut().enumerate() {
            let (x, y) = (i % wide, i / wide);
            let value = if sx == 1 && sy == 1 {
                plane[y * across + x]
            } else {
                let (fx, fy) = ((x as f32 + 0.5) / sx as f32 - 0.5, (y as f32 + 0.5) / sy as f32 - 0.5);
                let (left, top) = (fx.max(0.) as usize, fy.max(0.) as usize);
                let (p, q) = ((fx - left as f32).clamp(0., 1.), (fy - top as f32).clamp(0., 1.));
                let (right, low) = ((left + 1).min(across - 1), (top + 1).min(down - 1));
                let row = |y: usize| plane[y * across + left] * (1. - p) + plane[y * across + right] * p;
                row(top) * (1. - q) + row(low) * q
            };
            pixel[c] = value + if c == 0 { 128. } else { 0. };
        }
    }
    picture
}

fn keep(t: &Tables, grid: &Grid, dc: &mut [i32], ac: &mut [[i16; 64]], known: &[bool], top: usize, picture: &Picture) {
    let (ns, w) = (grid.ns, grid.mcux);
    let Sizes { most, square } = sizes(grid);
    let basis = dct_basis();
    for m in (top * w..top * w + picture.high / square.1 * w).filter(|m| !known[m * ns]) {
        for (c, &(h, v)) in grid.hv.iter().enumerate() {
            let (sx, sy) = (most.0 / h, most.1 / v);
            for (k, s) in grid.slot_at[c].iter().enumerate() {
                let x0 = m % w * square.0 + k % h * 8 * sx;
                let y0 = (m / w - top) * square.1 + k / h * 8 * sy;
                let mut block = [0f32; 64];
                for y in 0..8 * sy {
                    for x in 0..8 * sx {
                        let pixel = picture.pixels[(y0 + y) * picture.wide + x0 + x];
                        block[y / sy * 8 + x / sx] += pixel[c] / (sx * sy) as f32;
                    }
                }
                if c == 0 {
                    block.iter_mut().for_each(|x| *x -= 128.);
                }
                let half: [f32; 64] = std::array::from_fn(|i| (0..8).map(|y| basis[y * 8 + i / 8] * block[y * 8 + i % 8]).sum());
                let g = m * ns + s;
                for (k, &natural) in ZIGZAG.iter().enumerate() {
                    let value: f32 = (0..8).map(|x| half[natural / 8 * 8 + x] * basis[x * 8 + natural % 8]).sum();
                    let value = (value / t.qn[c][natural]).round().clamp(-1023., 1023.);
                    match k {
                        0 => dc[g] = value as i32,
                        _ => ac[g][k] = value as i16,
                    }
                }
            }
        }
    }
}
