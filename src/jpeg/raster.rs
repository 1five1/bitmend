use super::{
    ac_repeat::Correction, byte_repair, edit_vote, motifs, scan::Block, texture::jpeg_cycle,
    Repairer,
};

#[derive(Clone, Copy)]
struct Ramp {
    origin: i64,
    dx: i64,
    dy: i64,
    w: i64,
    h: i64,
    tie: Option<bool>,
}

impl Ramp {
    fn tile(self, x: usize, y: usize, w: usize, h: usize, q: &Block) -> Block {
        let den = self.w * self.h;
        let p = std::array::from_fn(|k| {
            let u = (x * 8 + k % 8).min(w - 1) as i64;
            let v = (y * 8 + k / 8).min(h - 1) as i64;
            let num = self.origin * den + self.dx * u * self.h + self.dy * v * self.w;
            let n = num / den;
            let twice = 2 * (num % den);
            (n + i64::from(twice > den || (twice == den && self.tie.unwrap_or(n % 2 != 0))) - 128)
                as f32
        });
        jpeg_cycle(&p, q, true)
    }

    fn render(self, r: &Repairer, data: &[Block]) -> Option<Vec<Block>> {
        if [
            self.origin,
            self.origin + self.dx,
            self.origin + self.dy,
            self.origin + self.dx + self.dy,
        ]
        .iter()
        .any(|v| !(0..=255).contains(v))
        {
            return None;
        }
        let geo = r.geo();
        let mut ac = None;
        let mut shift = 0.;
        let mut result = Vec::with_capacity(data.len());
        for (g, b) in data.iter().enumerate() {
            let tile = self.tile(g % geo.mcux, g / geo.mcux, geo.x, geo.y, &r.qt[0]);
            let diff = tile[0] - b[0];
            if diff != shift {
                if ac.is_some() || shift != 0. || diff.abs() != 1. || g < 8 || data.len() - g < 8 {
                    return None;
                }
                shift = diff;
            }
            if tile[1..] != b[1..] {
                if ac.is_some() || shift != 0. {
                    return None;
                }
                let k = (1..64).find(|&k| tile[k] != b[k])?;
                if !matches!(k, 1 | 8)
                    || tile[k + 1..] != b[k + 1..]
                    || (tile[k] - b[k]).abs() != 1.
                    || tile[k] * b[k] <= 0.
                {
                    return None;
                }
                ac = Some((g, k, tile[k]));
            }
            result.push(tile);
        }
        if let Some((g, k, want)) = ac {
            for level in [want, data[g][k]] {
                if data
                    .iter()
                    .enumerate()
                    .filter(|(i, b)| *i != g && b[k] == level)
                    .take(8)
                    .count()
                    < 8
                {
                    return None;
                }
            }
        }
        Some(result)
    }
}

fn slopes(r: &Repairer, b: &[Block]) -> Option<[f64; 2]> {
    let geo = r.geo();
    let (w, h) = (geo.x / 8, geo.y / 8);
    let mut xy = [0.; 2];
    let mut xx = [0.; 2];
    for y in 0..h {
        for x in 0..w {
            let tile = &b[y * geo.mcux + x];
            if tile[1] == 0. || tile[8] == 0. || (9..64).any(|i| i % 8 != 0 && tile[i] != 0.) {
                return None;
            }
            for (i, u) in [
                (0, (2 * x + 1) as f64 - w as f64),
                (1, (2 * y + 1) as f64 - h as f64),
            ] {
                let pos = 4. * u;
                xy[i] += pos * f64::from(tile[0] * r.qdc[0]);
                xx[i] += pos * pos;
            }
        }
    }
    Some([xy[0] / xx[0], xy[1] / xx[1]])
}

pub(super) fn repair(r: &Repairer, tries: &mut i64) -> Option<Correction> {
    let geo = r.geo();
    if r.ns != 1
        || geo.ncomp != 1
        || r.d.iv.len() != 1
        || !(64..=512).contains(&r.d.n)
        || geo.x.min(geo.y) < 48
        || r.d.ac.len() > r.d.n * 6
        || r.data.len() > 1 << 20
        || r.d.buf.len() > 8192
        || r.max_tries <= *tries
        || !byte_repair::complete(r)
        || !(1.0..=16.0).contains(&r.qt[0][0])
    {
        return None;
    }
    let data = r.d.coef_array();
    let [sx, sy] = slopes(r, &data)?;
    let start = 128. + f64::from(data[0][0] * r.qdc[0]);
    let mut best = None;
    for (ix, iy) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
        let w = geo.x as i64 - ix;
        let h = geo.y as i64 - iy;
        let x = (sx * w as f64).round() as i64;
        let y = (sy * h as f64).round() as i64;
        if x.abs() > 256 || y.abs() > 258 {
            return None;
        }
        for dx in x - 1..=x + 1 {
            for dy in y - 3..=y + 3 {
                let s = start - 3.5 * (dx as f64 / w as f64 + dy as f64 / h as f64);
                let radius = 0.5 + f64::from(r.qdc[0]) * 0.5;
                for origin in (s - radius).ceil() as i64..=(s + radius).floor() as i64 {
                    let ties: &[Option<bool>] = if (w * h) % 2 == 0 {
                        &[None, Some(true), Some(false)]
                    } else {
                        &[None]
                    };
                    for &tie in ties {
                        let ramp = Ramp {
                            tie,
                            origin,
                            dx,
                            dy,
                            w,
                            h,
                        };
                        let Some(pred) = ramp.render(r, &data) else {
                            continue;
                        };
                        if pred == data {
                            return None;
                        }
                        let Some(bytes) = motifs::encode(r, &pred) else {
                            continue;
                        };
                        if bytes.len() != r.data.len() {
                            continue;
                        }
                        let mut delta = bytes
                            .iter()
                            .zip(r.data.iter())
                            .enumerate()
                            .filter(|(_, (u, v))| u != v);
                        let Some((offset, (&a, &b))) = delta.next() else {
                            return None;
                        };
                        if delta.next().is_some()
                            || !(a ^ b).is_power_of_two()
                            || a == 255
                            || b == 255
                            || offset < r.d.start
                            || offset >= r.d.eoi?
                        {
                            continue;
                        }
                        if best.as_ref().is_some_and(|c: &Correction| c.bytes != bytes) {
                            return None;
                        }
                        best = Some(Correction {
                            bytes,
                            offset,
                            bit: (a ^ b).leading_zeros() as u8,
                        });
                    }
                }
            }
        }
    }
    let fix = best?;
    if motifs::encode(r, &data)?.as_slice() != r.data.as_slice() {
        return None;
    }
    *tries += 1;
    let decoded = byte_repair::decode(&fix.bytes).ok()??;
    if !byte_repair::complete(&decoded)
        || decoded.d.blk_pos != r.d.blk_pos
        || decoded.first_conflict().is_some()
        || edit_vote::consistency(&decoded) == Some(false)
        || motifs::encode(&decoded, &decoded.d.coef_array())? != fix.bytes
    {
        return None;
    }
    Some(fix)
}
