use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible, motifs,
    scan::{ext, Block},
    Repairer,
};

#[derive(Clone, Copy, PartialEq, Eq)]
struct Jump {
    first: usize,
    end: usize,
    delta: i64,
    offset: usize,
    bit: u8,
}

struct Series<'a> {
    r: &'a Repairer,
    blocks: Vec<Block>,
    excluded: usize,
    rows: usize,
    first: usize,
    end: usize,
}

impl Series<'_> {
    fn prediction(&self, g: usize, pitch: usize) -> Option<(i64, i64)> {
        let r = self.r;
        let row = r.geo().mcux * r.ns;
        let stride = row * pitch;
        let up = g.saturating_sub(self.first) / stride + 1;
        let down = self.end.saturating_sub(g + 1) / stride + 1;
        let mut points = [(0i64, 0i64); 4];
        let mut count = 0;
        for k in 0..5 {
            for j in [
                g.checked_sub((up + k) * stride),
                Some(g + (down + k) * stride),
            ] {
                let Some(j) = j else { continue };
                if j / row >= self.rows || j / r.ns == self.excluded {
                    continue;
                }
                if self.blocks[j][1..] != self.blocks[g][1..] {
                    return None;
                }
                let distance = (j as i64 - g as i64) / stride as i64;
                points[count] = (distance, r.d.dc[j]);
                count += 1;
                if count == 4 {
                    let [(x, a), (y, b), ..] = points;
                    if (b - a) % (y - x) != 0 {
                        return None;
                    }
                    let slope = (b - a) / (y - x);
                    let mean = a - x * slope;
                    if points.iter().all(|&(d, v)| v == mean + d * slope) {
                        return Some((mean - r.d.dc[g], slope));
                    }
                    return None;
                }
            }
        }
        None
    }

    fn seam(&self, g: usize, shift: f32) -> bool {
        let r = self.r;
        let geo = r.geo();
        let (h, v) = geo.hv[geo.blk_comp[g]];
        if geo.blk_by[g] % v != 0 {
            return false;
        }
        let Some(j) = g.checked_sub(geo.mcux * r.ns - (v - 1) * h) else {
            return false;
        };
        if j >= self.first || j / r.ns == self.excluded {
            return false;
        }
        let (a, b) = (&r.pix[j], &r.pix[g]);
        let mut gain = [0.; 2];
        for x in 0..8 {
            let diff = b[x] - a[56 + x];
            let slope = 0.5 * (b[8 + x] - b[x] + a[56 + x] - a[48 + x]);
            for (sum, e) in gain.iter_mut().zip([diff, diff - slope]) {
                *sum += e.abs() - (e + shift).abs();
            }
        }
        gain.iter().all(|&v| v >= 4. * shift.abs())
    }

    fn supports(&self, pitch: usize, delta: i64, slope: i64) -> bool {
        let r = self.r;
        let geo = r.geo();
        let si = geo.blk_comp[self.first];
        let shift = delta as f32 * r.qdc[si];
        let left = (self.first / r.ns - 2) * r.ns;
        let right = if self.end % (r.ns * geo.mcux) != 0 {
            self.end + r.ns
        } else {
            self.end
        };
        let mut seams = 0;
        let mut textured = 0;
        for m in left / r.ns..right / r.ns {
            if m == self.excluded {
                return false;
            }
            let mut supported = false;
            let mut detail = false;
            for i in m * r.ns..(m + 1) * r.ns {
                if geo.blk_comp[i] != si {
                    continue;
                }
                let affected = (self.first..self.end).contains(&i);
                let required = if affected { delta } else { 0 };
                if self.prediction(i, pitch) != Some((required, slope)) {
                    return false;
                }
                if affected {
                    supported |= self.seam(i, shift);
                    detail |= self.blocks[i][1..]
                        .iter()
                        .filter(|&&v| v != 0.)
                        .take(2)
                        .count()
                        == 2;
                }
            }
            seams += usize::from(supported);
            textured += usize::from(detail);
        }
        seams >= 3 && textured >= 4
    }

    fn amplitude(&self, at: usize, delta: i64) -> Option<Jump> {
        let r = self.r;
        let (end, width) = r.dc_amplitude(self.first);
        if !(1..=11).contains(&width) {
            return None;
        }
        let start = end - width;
        let code = (start..end).fold(0i64, |v, p| {
            (v << 1) | i64::from((r.d.buf[p / 8] >> (7 - p % 8)) & 1)
        });
        let original = ext(code, width as u32);
        let p = (start..end)
            .find(|&p| ext(code ^ (1 << (end - 1 - p)), width as u32) - original == delta)?;
        let offset = r.d.start + r.raw_index()[p / 8];
        let bit = (p % 8) as u8;
        let b = r.data[offset];
        if offset == at || b == 255 || b ^ (128 >> bit) == 255 {
            return None;
        }
        Some(Jump {
            first: self.first,
            end: self.end,
            delta,
            offset,
            bit,
        })
    }
}

pub(super) fn second(r: &Repairer, at: usize, bit: u8) -> Option<Correction> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || r.pix.len() > 8192
        || r.data.len() > 2 << 20
        || !matches!(geo.ncomp, 1 | 3)
        || geo.mcux < 4
        || geo.mcuy < 5
        || r.d.ac.is_empty()
        || at < r.d.start
        || at >= r.d.eoi?
        || bit > 7
    {
        return None;
    }
    let pos = usize::try_from(r.d.u_of(at)).ok()? * 8 + bit as usize;
    let excluded = r.d.blk_pos[..r.pix.len()]
        .partition_point(|&x| x <= pos as i64)
        .checked_sub(1)?
        / r.ns;
    let (h, v) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let rows = geo.y / (8 * v);
    let mut series = Series {
        r,
        blocks: r.d.coef_array(),
        excluded,
        rows,
        first: 0,
        end: 0,
    };
    let mut winner = None;
    let mut budget = 200_000usize;
    for iv in &r.d.iv {
        let end = iv.m1 as usize;
        if end > rows * geo.mcux {
            continue;
        }
        series.end = end * r.ns;
        for m in iv.m0 as usize..end.saturating_sub(3) {
            let row_end = (m / geo.mcux + 1) * geo.mcux;
            if m % geo.mcux < 2
                || (m - 2..end).contains(&excluded)
                || (geo.x % (8 * h) != 0 && end >= row_end - 1)
            {
                continue;
            }
            for g in m * r.ns..(m + 1) * r.ns {
                if r.dc_amplitude(g).1 == 0 {
                    continue;
                }
                series.first = g;
                for pitch in 1..=((rows - 1) / 4).min(16) {
                    budget = budget.checked_sub(1)?;
                    let Some((delta, slope)) = series.prediction(g, pitch) else {
                        continue;
                    };
                    if delta.abs() as f32 * r.qdc[geo.blk_comp[g]] < 6. {
                        continue;
                    }
                    let Some(c) = series.amplitude(at, delta) else {
                        continue;
                    };
                    if winner == Some(c) {
                        continue;
                    }
                    budget = budget.checked_sub(series.end - g + 4 * r.ns)?;
                    if series.supports(pitch, delta, slope) && winner.replace(c).is_some() {
                        return None;
                    }
                }
            }
        }
    }
    let Jump {
        first,
        end,
        delta,
        offset,
        bit,
    } = winner?;
    let mut blocks = series.blocks;
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    for g in first..end {
        if geo.blk_comp[g] == geo.blk_comp[first] {
            blocks[g][0] += delta as f32;
        }
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    if motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    let check = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&check)
        || check.d.blk_pos != r.d.blk_pos
        || check.d.ac != r.d.ac
        || check.first_conflict().is_some()
        || (0..check.d.n).any(|m| feasible::conflicts(&check, m))
        || edit_vote::consistency(&check) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&check)?;
    Some(Correction { bytes, offset, bit })
}
