use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible, motifs,
    scan::{idct_block, Block},
    Repairer,
};
use std::collections::HashMap;

fn detail(k: usize) -> bool {
    !matches!(k, 0 | 1 | 8)
}

fn orient(value: f32, k: usize, axes: usize) -> f32 {
    if (k & axes).count_ones() % 2 != 0 {
        -value
    } else {
        value
    }
}

#[derive(Clone, Copy)]
struct Corner {
    key: (u32, u32),
    center: u32,
    ids: [usize; 3],
    axes: usize,
}
impl Corner {
    fn overlaps(&self, other: &Self, ns: usize) -> bool {
        self.ids[0] / ns == other.ids[0] / ns || self.ids.iter().any(|g| other.ids.contains(g))
    }
}

fn labels(blocks: &[Block]) -> Vec<[u32; 4]> {
    let mut map = HashMap::new();
    blocks
        .iter()
        .map(|b| {
            if (2..64).filter(|&k| detail(k) && b[k] != 0.).take(2).count() < 2 {
                return [0; 4];
            }
            std::array::from_fn(|j| {
                let axes = (j & 1) + (j / 2) * 8;
                let signed: [i16; 64] = std::array::from_fn(|k| {
                    if detail(k) {
                        orient(b[k], k, axes) as i16
                    } else {
                        0
                    }
                });
                let next = map.len() as u32 + 1;
                *map.entry(signed).or_insert(next)
            })
        })
        .collect()
}

fn predict(r: &Repairer, blocks: &[Block], group: &[Corner]) -> Option<(usize, Block)> {
    if group.len() < 4 {
        return None;
    }
    let common = group[group.len() / 2].center;
    let outlier = group.iter().find(|c| c.center != common)?;
    let g = outlier.ids[0];
    if common == 0 || group.iter().any(|c| c.center != common && c.ids[0] != g) {
        return None;
    }
    let geo = r.geo();
    let mut witnesses = Vec::<&Corner>::new();
    let mut direction = None;
    let mut spread = false;
    for donor in group {
        if donor.center != common
            || donor.overlaps(outlier, r.ns)
            || witnesses.iter().any(|prev| prev.overlaps(donor, r.ns))
        {
            continue;
        }
        let j = donor.ids[0];
        let dx = geo.blk_bx[j] as i64 - geo.blk_bx[g] as i64;
        let dy = geo.blk_by[j] as i64 - geo.blk_by[g] as i64;
        let (x, y) = *direction.get_or_insert((dx, dy));
        spread |= dx * y != dy * x;
        if witnesses.len() < 3 {
            witnesses.push(donor);
        }
        if spread && witnesses.len() >= 3 {
            break;
        }
    }
    if !spread || witnesses.len() < 3 {
        return None;
    }
    let donor = witnesses[0];
    let base = &blocks[donor.ids[0]];
    let axes = donor.axes ^ outlier.axes;
    let mut expected = blocks[g];
    let mut rich = 0;
    for k in 2..64 {
        if detail(k) {
            expected[k] = orient(base[k], k, axes);
            rich += usize::from(expected[k] != 0.);
        }
    }
    for other in group
        .iter()
        .filter(|c| c.ids[0] == g && c.axes != outlier.axes)
    {
        if (2..64).any(|k| detail(k) && orient(base[k], k, donor.axes ^ other.axes) != expected[k])
        {
            return None;
        }
    }
    (expected != blocks[g] && rich >= 4).then_some((g, expected))
}

fn neighborhoods(r: &Repairer, si: usize, labels: &[[u32; 4]], excluded: usize) -> Vec<Corner> {
    let geo = r.geo();
    let (h, v) = geo.hv[si];
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let (w, height) = (geo.x * h / (8 * hm), geo.y * v / (8 * vm));
    let (stride, _, ids) = r.comp_grid(si);
    let mut result = Vec::new();
    for y in 0..height {
        for x in 0..w {
            let g = ids[y * stride + x];
            if g / r.ns == excluded {
                continue;
            }
            for (s, axes) in [0, 1, 8, 9].into_iter().enumerate() {
                let xx = if axes & 1 == 0 {
                    x + 1
                } else {
                    x.wrapping_sub(1)
                };
                let yy = if axes & 8 == 0 {
                    y + 1
                } else {
                    y.wrapping_sub(1)
                };
                if xx >= w || yy >= height {
                    continue;
                }
                let a = ids[y * stride + xx];
                let b = ids[yy * stride + x];
                let key = (labels[a][s], labels[b][s]);
                if a / r.ns != excluded && b / r.ns != excluded && key.0 != 0 && key.1 != 0 {
                    result.push(Corner {
                        key,
                        center: labels[g][s],
                        ids: [g, a, b],
                        axes,
                    });
                }
            }
        }
    }
    result.sort_unstable_by_key(|c| (c.key, c.center, c.ids[0], c.axes));
    result
}

fn seam(r: &Repairer, corner: &Corner, new: &Block) -> bool {
    let g = corner.ids[0];
    for (n, stride, mask) in [(corner.ids[1], 1, 1), (corner.ids[2], 8, 8)] {
        let mut gains = [0.; 2];
        let mut movement = 0.;
        for k in 0..8 {
            let lo = k * (8 / stride);
            let hi = lo + 7 * stride;
            let (a, b, c, d) = if corner.axes & mask != 0 {
                (lo, lo + stride, hi, hi - stride)
            } else {
                (hi, hi - stride, lo, lo + stride)
            };
            let cost = |p: &Block| {
                let jump = p[a] - r.pix[n][c];
                let slope = 0.5 * (p[b] - p[a] + r.pix[n][c] - r.pix[n][d]);
                [jump.abs(), (jump - slope).abs()]
            };
            movement += (r.pix[g][a] - new[a]).abs();
            for ((gain, old), fixed) in gains.iter_mut().zip(cost(&r.pix[g])).zip(cost(new)) {
                *gain += old - fixed;
            }
        }
        if movement < 12. || gains.iter().any(|&gain| gain < 0.45 * movement) {
            return false;
        }
    }
    true
}

fn one_bit(r: &Repairer, g: usize, at: usize, bytes: Vec<u8>) -> Option<Correction> {
    if bytes.len() != r.data.len() {
        return None;
    }
    let mut differences = bytes
        .iter()
        .zip(r.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let (offset, (&a, &b)) = differences.next()?;
    let mask = a ^ b;
    if !mask.is_power_of_two()
        || differences.next().is_some()
        || offset == at
        || a == 255
        || b == 255
    {
        return None;
    }
    let bit = mask.leading_zeros() as u8;
    let p = usize::try_from(r.d.u_of(offset)).ok()? * 8 + bit as usize;
    if p < r.dc_amplitude(g).0 || (g + 1 < r.pix.len() && p >= r.d.blk_pos[g + 1] as usize) {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}

pub(super) fn second(r: &Repairer, at: usize, bit: u8) -> Option<Correction> {
    if !byte_repair::complete(r)
        || r.pix.len() > 4096
        || r.data.len() > 2 << 20
        || !matches!(r.geo().ncomp, 1 | 3)
        || r.d.ac.len() < 24
        || bit > 7
        || at < r.d.start
        || at >= r.d.eoi?
    {
        return None;
    }
    let p = usize::try_from(r.d.u_of(at)).ok()? * 8 + bit as usize;
    let excluded = r.d.blk_pos[..r.pix.len()]
        .partition_point(|&x| x <= p as i64)
        .checked_sub(1)?
        / r.ns;
    let mut blocks = r.d.coef_array();
    let labels = labels(&blocks);
    let mut proposals = Vec::new();
    for si in 0..r.geo().ncomp {
        let corners = neighborhoods(r, si, &labels, excluded);
        for group in corners.chunk_by(|a, b| a.key == b.key) {
            let Some((g, expected)) = predict(r, &blocks, group) else {
                continue;
            };
            if proposals.contains(&(g, expected)) {
                continue;
            }
            let pixels = idct_block(&expected, &r.qt[si]);
            if !group.iter().any(|c| c.ids[0] == g && seam(r, c, &pixels)) {
                continue;
            }
            if proposals.len() >= 4 {
                return None;
            }
            proposals.push((g, expected));
        }
    }
    if proposals.is_empty() || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    let mut answer = None;
    for (g, expected) in proposals {
        let old = std::mem::replace(&mut blocks[g], expected);
        let encoded = motifs::encode(r, &blocks);
        blocks[g] = old;
        if let Some(fix) = encoded.and_then(|b| one_bit(r, g, at, b)) {
            if answer.replace((fix, g, expected)).is_some() {
                return None;
            }
        }
    }
    let (fix, g, expected) = answer?;
    blocks[g] = expected;
    let check = byte_repair::decode(&fix.bytes).ok()??;
    if !byte_repair::complete(&check)
        || check.d.blk_pos != r.d.blk_pos
        || check.d.coef_array() != blocks
        || check.first_conflict().is_some()
        || (0..check.d.n).any(|m| feasible::conflicts(&check, m))
        || edit_vote::consistency(&check) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&check)?;
    Some(fix)
}
