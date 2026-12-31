use super::edges::Grid;
use super::stream::Path;
use crate::jpeg::scan::{idct_block, planes_from_blocks, qtables, Decoded, Plane, Shared};
use std::rc::Rc;

pub(super) struct Preview {
    want: Vec<Vec<f32>>,
    wide: Vec<usize>,
}

fn blobs(data: &[u8], start: usize) -> Vec<&[u8]> {
    let begins = |i: &usize| data[*i..].starts_with(&[0xFF, 0xD8, 0xFF]);
    let alone = |i: &usize| data[..*i].ends_with(&[0xFF, 0xD9]) || matches!(data.get(i + 3), Some(0xE0 | 0xE1 | 0xDB));
    let inside = (2..start).filter(begins).take(9).map(|i| &data[i..start]);
    let after = (start..data.len()).filter(begins).filter(alone).take(7).map(|i| &data[i..]);
    inside.chain(after).collect()
}

struct Picture {
    planes: Vec<Plane>,
    x: usize,
    y: usize,
    step: Vec<(usize, usize)>,
}

fn open(blob: &[u8]) -> Option<Picture> {
    let sh = Shared::new(blob).ok()?;
    let (x, y) = (sh.geo.x, sh.geo.y);
    if x < 60 || y < 60 || x * y > 12_000_000 {
        return None;
    }
    let end = blob[sh.hdr.scan_start..].windows(2).position(|w| w == [0xFF, 0xD9])? + sh.hdr.scan_start + 2;
    let d = Decoded::new(Rc::new(blob[..end].to_vec()), sh);
    if !d.valid {
        return None;
    }
    let geo = d.geo();
    let q = qtables(&d.sh);
    let blocks: Vec<_> = d.coef_array().iter().enumerate().map(|(g, c)| idct_block(c, &q[geo.blk_comp[g]])).collect();
    let (planes, _) = planes_from_blocks(geo, &blocks, 0, blocks.len());
    let step = geo.hv.iter().map(|&(h, v)| (geo.hmax / h, geo.vmax / v)).collect();
    Some(Picture { planes, x, y, step })
}

impl Picture {
    fn blocks(&self, sh: &Shared, grid: &Grid, c: usize, scale: (f32, f32), shift: (f32, f32)) -> Vec<f32> {
        let geo = &sh.geo;
        let (h, v) = grid.hv[c];
        let wide = grid.mcux * h;
        let (across, down) = ((8 * geo.hmax / h) as f32, (8 * geo.vmax / v) as f32);
        let one = |i: usize| {
            let (x, y) = ((i % wide) as f32 * across, (i / wide) as f32 * down);
            let (x1, y1) = ((x + across).min(geo.x as f32).max(x + 1.), (y + down).min(geo.y as f32).max(y + 1.));
            self.mean(c, shift.0 + x * scale.0, shift.1 + y * scale.1, shift.0 + x1 * scale.0, shift.1 + y1 * scale.1)
        };
        (0..wide * grid.mcuy * v).map(one).collect()
    }

    fn mean(&self, c: usize, x0: f32, y0: f32, x1: f32, y1: f32) -> f32 {
        let p = &self.planes[c];
        let (sx, sy) = self.step[c];
        let (w, h) = (self.x.div_ceil(sx), self.y.div_ceil(sy));
        let get = |x: isize, y: isize| p.d[y.clamp(0, h as isize - 1) as usize * p.w + x.clamp(0, w as isize - 1) as usize];
        let smooth = |x: f32, y: f32| {
            let (x, y) = (x / sx as f32 - 0.5, y / sy as f32 - 0.5);
            let (i, j) = (x.floor(), y.floor());
            let (a, b) = (x - i, y - j);
            let (i, j) = (i as isize, j as isize);
            (get(i, j) * (1. - a) + get(i + 1, j) * a) * (1. - b) + (get(i, j + 1) * (1. - a) + get(i + 1, j + 1) * a) * b
        };
        let (nx, ny) = (
            ((x1 - x0) / sx as f32 * 0.7).ceil().clamp(1., 4.) as usize,
            ((y1 - y0) / sy as f32 * 0.7).ceil().clamp(1., 4.) as usize,
        );
        let mut sum = 0.;
        for j in 0..ny {
            for i in 0..nx {
                sum += smooth(x0 + (x1 - x0) * (i as f32 + 0.5) / nx as f32, y0 + (y1 - y0) * (j as f32 + 0.5) / ny as f32);
            }
        }
        sum / (nx * ny) as f32
    }
}

fn line(pairs: &[(f32, f32)]) -> (f32, f32, f32) {
    let n = pairs.len() as f32;
    let (mx, my) = pairs.iter().fold((0., 0.), |a, p| (a.0 + p.0 / n, a.1 + p.1 / n));
    let (mut xy, mut xx, mut yy) = (0f32, 1e-3f32, 1e-3f32);
    for p in pairs {
        xy += (p.0 - mx) * (p.1 - my);
        xx += (p.0 - mx).powi(2);
        yy += (p.1 - my).powi(2);
    }
    let k = xy / xx;
    (k, my - k * mx, xy / (xx * yy).sqrt())
}

pub(super) fn find(data: &[u8], sh: &Shared, grid: &Grid, head: &Path, sound: usize) -> Option<Preview> {
    if sound < 40 {
        return None;
    }
    let geo = &sh.geo;
    let mut best: Option<(f32, Preview)> = None;
    for blob in blobs(data, sh.hdr.scan_start) {
        let Some(p) = open(blob).filter(|p| p.planes.len() >= grid.ncomp() && p.x < geo.x) else { continue };
        let (across, down) = (p.x as f32 / geo.x as f32, p.y as f32 / geo.y as f32);
        let mut views = vec![((across, down), (0., 0.))];
        if (across / down - 1.).abs() > 0.012 {
            let s = across.min(down);
            views.push(((s, s), ((p.x as f32 - s * geo.x as f32) / 2., (p.y as f32 - s * geo.y as f32) / 2.)));
        }
        for (scale, shift) in views {
            let mut preview = Preview {
                want: (0..grid.ncomp()).map(|c| p.blocks(sh, grid, c, scale, shift)).collect(),
                wide: grid.hv.iter().map(|hv| grid.mcux * hv.0).collect(),
            };
            let alike = preview.tune(grid, head, sound);
            let score = alike * (p.x as f32).powf(0.03);
            if alike > 0.9 && best.as_ref().is_none_or(|b| score > b.0) {
                best = Some((score, preview));
            }
        }
    }
    best.map(|b| b.1)
}

impl Preview {
    fn tune(&mut self, grid: &Grid, head: &Path, sound: usize) -> f32 {
        let mut score = 1f32;
        for c in 0..grid.ncomp() {
            let q = grid.q0[c] / 8.;
            let pairs: Vec<(f32, f32)> = (0..sound)
                .step_by((sound / 6000).max(1))
                .flat_map(|m| (0..grid.ns).filter(|&s| grid.slot_comp[s] == c).map(move |s| (m, s)))
                .map(|(m, s)| (self.at(grid, c, m, s), head.dc[m * grid.ns + s] as f32 * q))
                .collect();
            let (slope, base, alike) = line(&pairs);
            let apart = pairs.iter().map(|p| (p.0 - p.1).abs()).sum::<f32>() / pairs.len() as f32;
            if c == 0 {
                score = if apart < 2.5 { alike.max(0.93) } else { alike };
            }
            let (slope, base) = if alike > 0.8 {
                (slope.clamp(0.8, 1.25), base)
            } else {
                (1., pairs.iter().map(|p| p.1 - p.0).sum::<f32>() / pairs.len() as f32)
            };
            self.want[c].iter_mut().for_each(|x| *x = *x * slope + base);
        }
        score
    }

    pub fn at(&self, grid: &Grid, c: usize, pos: usize, slot: usize) -> f32 {
        let (h, v) = grid.hv[c];
        let k = grid.slot_at[c].iter().position(|&x| x == slot).unwrap();
        self.want[c][(pos / grid.mcux * v + k / h) * self.wide[c] + pos % grid.mcux * h + k % h]
    }

    pub fn shift(&self, grid: &Grid, p: &Path, part: (usize, usize), q: usize, c: usize, step: usize) -> (f32, f32) {
        let mut d = Vec::new();
        for m in (part.0..part.1).step_by(step) {
            for s in (0..grid.ns).filter(|&s| grid.slot_comp[s] == c) {
                d.push(self.at(grid, c, q + m - part.0, s) - p.dc[m * grid.ns + s] as f32 * grid.q0[c] / 8.);
            }
        }
        let mid = d.len() / 2;
        let level = *d.select_nth_unstable_by(mid, f32::total_cmp).1;
        d.iter_mut().for_each(|x| *x = (*x - level).abs());
        (level, *d.select_nth_unstable_by(mid, f32::total_cmp).1)
    }
}
