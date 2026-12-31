use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible, motifs,
    scan::{dct_basis, ext, Block},
    Repairer,
};
use crate::numpy::mm8;

struct Field {
    cols: usize,
    rows: usize,
    ids: Vec<usize>,
    masks: Vec<u64>,
    gap: f64,
    middle: f64,
}

impl Field {
    fn new(r: &Repairer, si: usize) -> Option<Self> {
        let geo = r.geo();
        let (h, v) = geo.hv[si];
        let (hm, vm) = if geo.ncomp == 1 {
            (1, 1)
        } else {
            (geo.hmax, geo.vmax)
        };
        let (cols, rows) = (geo.x * h / (8 * hm), geo.y * v / (8 * vm));
        if cols.min(rows) < 4 || cols * rows < 24 {
            return None;
        }
        let (stride, _, grid) = r.comp_grid(si);
        let ids: Vec<_> = (0..cols * rows)
            .map(|i| grid[i / cols * stride + i % cols])
            .collect();
        let mut hist = [0usize; 256];
        for &g in &ids {
            for &p in &r.pix[g] {
                hist[(p + 128.).round().clamp(0., 255.) as usize] += 1;
            }
        }
        let n = ids.len() * 64;
        let percentile = |rank: usize| {
            let mut total = 0;
            hist.iter()
                .position(|&v| {
                    total += v;
                    total > rank
                })
                .map(|i| i as f64)
        };
        let mut levels = [percentile(n / 16)?, percentile(n - 1 - n / 16)?];
        for _ in 0..4 {
            if levels[1] - levels[0] < 48. {
                return None;
            }
            let mid = (levels[0] + levels[1]) * 0.5;
            let mut counts = [0; 2];
            let mut sums = [0.; 2];
            for (i, &count) in hist.iter().enumerate() {
                let side = usize::from(i as f64 > mid);
                counts[side] += count;
                sums[side] += (count * i) as f64;
            }
            if counts.into_iter().min()? * 16 < n {
                return None;
            }
            levels = std::array::from_fn(|i| sums[i] / counts[i] as f64);
        }
        let gap = levels[1] - levels[0];
        let middle = (levels[0] + levels[1]) * 0.5;
        let error = hist
            .iter()
            .enumerate()
            .map(|(i, &v)| {
                let d = i as f64 - levels[usize::from(i as f64 > middle)];
                d * d * v as f64
            })
            .sum::<f64>();
        if gap < 48. || error > n as f64 * (0.18 * gap).powi(2) {
            return None;
        }
        let mut masks = Vec::with_capacity(ids.len());
        for &g in &ids {
            let mut mask = 0u64;
            for (k, &p) in r.pix[g].iter().enumerate() {
                if f64::from(p) + 128. > middle {
                    mask |= 1 << k;
                }
            }
            masks.push(mask);
        }
        Some(Self {
            cols,
            rows,
            ids,
            masks,
            gap,
            middle,
        })
    }

    fn pitch(&self, vertical: bool) -> Option<usize> {
        let (stride, lines) = if vertical {
            (self.rows * 8, self.cols * 8)
        } else {
            (self.cols * 8, self.rows * 8)
        };
        let pixel = |i: usize, j: usize| {
            let (x, y) = if vertical { (j, i) } else { (i, j) };
            (self.masks[(y / 8) * self.cols + x / 8] >> (8 * (y % 8) + x % 8)) & 1
        };
        let same = |i, j| (0..lines).all(|line| pixel(i, line) == pixel(j, line));
        let mut prefix = vec![0; stride];
        for i in 1..stride {
            let mut k = prefix[i - 1];
            while k > 0 && !same(i, k) {
                k = prefix[k - 1];
            }
            prefix[i] = k + usize::from(same(i, k));
        }
        let p = stride - prefix[stride - 1];
        (2..=stride / 3).contains(&p).then_some(p)
    }
}

fn mixed(k: usize) -> bool {
    k >= 8 && k % 8 != 0
}

fn predict(mask: u64, gap: f64, b: &Block, q: &Block, k: usize) -> Option<(f64, f64)> {
    let pattern: Block = std::array::from_fn(|i| ((mask >> i) & 1) as f32);
    let d = dct_basis();
    let t = mm8(&mm8(d, true, &pattern, false), false, d, false);
    let mut xx = 0.;
    let mut xy = 0.;
    let mut uncertainty = 0.;
    let mut strong = 0;
    for i in (8..64).filter(|&i| mixed(i) && i != k) {
        let a = f64::from(t[i]);
        xx += a * a;
        xy += a * f64::from(q[i] * b[i]);
        uncertainty += a.abs() * (0.5 * f64::from(q[i]) + 0.375);
        strong += usize::from(b[i] != 0. && a.abs() * gap > f64::from(q[i]));
    }
    if xx < 1. || strong < 4 {
        return None;
    }
    let contrast = xy / xx;
    if !(0.7 * gap..=1.3 * gap).contains(&contrast) {
        return None;
    }
    let mut outside = 0.;
    for i in (8..64).filter(|&i| mixed(i) && i != k) {
        let error = (contrast * f64::from(t[i]) - f64::from(b[i] * q[i])).abs();
        outside += (error - 0.5 * f64::from(q[i]) - 0.375).max(0.).powi(2);
    }
    if outside > 16. {
        return None;
    }
    let a = f64::from(t[k]);
    let bound =
        0.5 * f64::from(q[k]) + 0.375 + a.abs() * uncertainty / xx + 4. * (1. + a * a / xx).sqrt();
    Some((a * contrast, bound))
}

#[derive(Clone, Copy, PartialEq)]
struct Change {
    g: usize,
    k: usize,
    value: i64,
}

fn infer(
    r: &Repairer,
    si: usize,
    field: &Field,
    tries: &mut i64,
    choice: &mut Option<Change>,
) -> Option<()> {
    let (Some(px), Some(py)) = (field.pitch(false), field.pitch(true)) else {
        return Some(());
    };
    let q = &r.qt[si];
    let mut groups: Vec<_> = (0..field.ids.len())
        .map(|i| (((i % field.cols) * 8 % px, (i / field.cols) * 8 % py), i))
        .collect();
    groups.sort_unstable();
    let mut bins = Vec::new();
    for group in groups.chunk_by(|a, b| a.0 == b.0) {
        if group.len() < 4 {
            continue;
        }
        let mask = field.masks[group[0].1];
        if mask == 0 || mask == u64::MAX {
            continue;
        }
        let blocks: Vec<_> = group
            .iter()
            .map(|&(_, i)| r.d.coef_block(field.ids[i]))
            .collect();
        for k in (8..64).filter(|&i| mixed(i)) {
            bins.clear();
            bins.extend(blocks.iter().enumerate().map(|(j, b)| (b[k] as i64, j)));
            bins.sort_unstable();
            let n = bins.len();
            for (odd, close, far) in [(0, 1, n - 1), (n - 1, n - 2, 0)] {
                let (received, j) = bins[odd];
                if received == 0
                    || received.abs_diff(bins[close].0) < 2
                    || bins[close].0.abs_diff(bins[far].0) > 1
                {
                    continue;
                }
                let g = field.ids[group[j].1];
                let Some((target, radius)) = predict(mask, field.gap, &blocks[j], q, k) else {
                    continue;
                };
                let scale = f64::from(q[k]);
                if (target - received as f64 * scale).abs() <= radius {
                    continue;
                }
                let width = 64 - received.unsigned_abs().leading_zeros();
                let code = if received < 0 {
                    received + (1 << width) - 1
                } else {
                    received
                };
                let mut winner = None;
                for shift in 0..width {
                    if *tries >= r.max_tries {
                        return None;
                    }
                    *tries += 1;
                    let v = ext(code ^ (1 << shift), width);
                    if (target - v as f64 * scale).abs() <= radius && winner.replace(v).is_some() {
                        return None;
                    }
                }
                let Some(value) = winner else { continue };
                if (target - value as f64 * scale).abs() > 0.75 * scale + 0.375 {
                    continue;
                }
                let mut witnesses = [usize::MAX; 3];
                let mut used = 0;
                for &(v, idx) in &bins {
                    let m = field.ids[group[idx].1] / r.ns;
                    if m == g / r.ns || v != value || witnesses.contains(&m) {
                        continue;
                    }
                    witnesses[used] = m;
                    used += 1;
                    if used == 3 {
                        break;
                    }
                }
                if used < 3 {
                    continue;
                }
                let proposed = Change { g, k, value };
                if choice.replace(proposed).is_some_and(|c| c != proposed) {
                    return None;
                }
            }
        }
    }
    Some(())
}

pub(super) fn repair(r: &mut Repairer, tries: &mut i64) -> Option<Correction> {
    if !byte_repair::complete(r)
        || !matches!(r.geo().ncomp, 1 | 3)
        || r.data.len() > 2 << 20
        || r.pix.len() > 1024
        || r.max_tries <= *tries
        || r.d.ac.is_empty()
        || r.qt.iter().flatten().any(|v| !(1.0..=255.).contains(v))
    {
        return None;
    }
    let mut choice = None;
    for si in 0..r.geo().ncomp {
        if let Some(field) = Field::new(r, si) {
            infer(r, si, &field, tries, &mut choice)?;
        }
    }
    let Change { g, k, value } = choice?;
    let mut blocks = r.d.coef_array();
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    blocks[g][k] = value as f32;
    let bytes = motifs::encode(r, &blocks)?;
    if bytes.len() != r.data.len() {
        return None;
    }
    let mut changes = bytes
        .iter()
        .zip(r.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let (offset, (&a, &b)) = changes.next()?;
    let mask = a ^ b;
    if changes.next().is_some() || !mask.is_power_of_two() || a == 255 || b == 255 {
        return None;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.coef_array() != blocks
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    let field = Field::new(r, r.geo().blk_comp[g])?;
    let labels = field.masks[field.ids.iter().position(|&i| i == g)?];
    if fixed.pix[g]
        .iter()
        .enumerate()
        .any(|(i, &v)| (f64::from(v) + 128. > field.middle) != ((labels >> i) & 1 != 0))
    {
        return None;
    }
    byte_evidence::score(&fixed)?;
    Some(Correction {
        bytes,
        offset,
        bit: mask.leading_zeros() as u8,
    })
}
