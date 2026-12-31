use super::{fdct, sample_grid, Block, Channels, ColorScan, B_CB, G_CB, G_CR, R_CR};
use crate::jpeg::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair, edit_vote, feasible,
    scan::{idct_block, outside8, sample_conflicts},
    Repairer,
};

type Weights = [f32; 3];
const RGB: [Weights; 3] = [[1., 0., R_CR], [1., G_CB, G_CR], [1., B_CB, 0.]];
const DIFFERENCES: [Weights; 3] = [
    [0., -G_CB, R_CR - G_CR],
    [0., -B_CB, R_CR],
    [0., G_CB - B_CB, G_CR],
];

struct Proof {
    weights: Weights,
    normal: Block,
    gap: f32,
}

fn separation(grid: &Channels, q: &[Block], subsampled: bool) -> Option<Proof> {
    let (axes, radius, slack) = if subsampled {
        (DIFFERENCES, 255., 1.01)
    } else {
        (RGB, 127.5, 0.51)
    };
    for w in axes {
        let p: Block = std::array::from_fn(|i| (0..3).map(|s| w[s] * grid[s][i]).sum());
        let limit = radius + slack * w.iter().map(|x| x.abs()).sum::<f32>() + 1.;
        let mut lo = p.iter().copied().fold(f32::INFINITY, f32::min) + limit;
        let mut hi = p.iter().copied().fold(f32::NEG_INFINITY, f32::max) - limit;
        if lo >= hi {
            continue;
        }
        let residual = |x: f32, center: f32| x - x.clamp(center - limit, center + limit);
        for _ in 0..16 {
            let mid = 0.5 * (lo + hi);
            if p.iter().map(|&x| residual(x, mid)).sum::<f32>() > 0. {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let mut normal = p.map(|x| residual(x, lo));
        let mean = normal.iter().sum::<f32>() / 64.;
        for x in &mut normal {
            *x -= mean;
        }
        let freq = fdct(&normal);
        let mut gap = 0.;
        for k in 0..64 {
            let uncertainty: f32 = (0..3).map(|s| w[s].abs() * (0.5 * q[s][k] + 0.25)).sum();
            gap += (p[k] - lo) * normal[k] - limit * normal[k].abs() - freq[k].abs() * uncertainty;
        }
        let norm = normal.iter().map(|x| x * x).sum::<f32>().sqrt();
        gap -= 3. * norm;
        if gap > 0. {
            return Some(Proof {
                weights: w,
                normal,
                gap,
            });
        }
    }
    None
}

pub(super) fn incompatible(scan: &ColorScan<'_>, frame: &[Block]) -> bool {
    if scan.h * scan.v == 1 {
        scan.conflict(frame)
    } else {
        separation(&sample_grid(frame, scan.h, scan.v), &scan.qt, true).is_some()
    }
}

fn full(scan: &ColorScan<'_>, m: usize) -> bool {
    let geo = scan.geo();
    (m % geo.mcux + 1) * scan.h * 8 <= geo.x && (m / geo.mcux + 1) * scan.v * 8 <= geo.y
}

fn suspect(scan: &ColorScan<'_>) -> Option<(usize, Proof)> {
    let mut peak = 16.;
    let mut index = None;
    for m in 0..scan.d.n {
        if !full(scan, m) {
            continue;
        }
        if feasible::conflicts(scan.source, m) {
            return None;
        }
        let over = scan.over(scan.frame(m));
        if over > peak {
            peak = over;
            index = Some(m);
        }
    }
    let m = index?;
    let grid = sample_grid(scan.frame(m), scan.h, scan.v);
    let proof = separation(&grid, &scan.qt, scan.h * scan.v > 1)?;
    if !scan.conflict(scan.frame(m)) {
        return None;
    }
    let mut budget = 96usize;
    for j in 0..scan.d.n {
        if j == m || !full(scan, j) {
            continue;
        }
        let frame = scan.frame(j);
        if scan.over(frame) > 0. {
            budget = budget.checked_sub(1)?;
            if scan.conflict(frame) {
                return None;
            }
        }
    }
    Some((m, proof))
}

fn unique(
    scan: &ColorScan<'_>,
    m: usize,
    proof: &Proof,
    tried: &mut i64,
) -> Option<(usize, u8, usize, Block)> {
    let mut found = None;
    let mut work = 0;
    let mut checks = 96usize;
    for slot in 0..scan.ns {
        let g = m * scan.ns + slot;
        let si = scan.geo().blk_comp[g];
        let w = proof.weights[si];
        if w == 0. {
            continue;
        }
        let (positions, coeffs, n) = scan.aligned_ac_options(g, scan.raw());
        work += n;
        *tried += n;
        if work > scan.max_tries.min(4096) {
            return None;
        }
        for ((offset, bit), c) in positions.into_iter().zip(coeffs) {
            let byte = scan.data[offset];
            if byte == 255 || byte ^ (128 >> bit) == 255 {
                continue;
            }
            let p = idct_block(&c, &scan.qt[si]);
            let delta: f32 = (0..64)
                .map(|i| proof.normal[i] * (p[i] - scan.pix[g][i]))
                .sum();
            if proof.gap + w * delta > 0. {
                continue;
            }
            checks = checks.checked_sub(1)?;
            if outside8(&p) && sample_conflicts(std::slice::from_ref(&p), &scan.qt[si])[0] {
                continue;
            }
            let trial = scan.trial(g, &p);
            let impossible = if scan.h * scan.v == 1 {
                scan.conflict(&trial)
            } else {
                separation(&sample_grid(&trial, scan.h, scan.v), &scan.qt, true).is_some()
            };
            if !impossible && found.replace((offset, bit, g, p)).is_some() {
                return None;
            }
        }
    }
    found
}

fn supported(scan: &ColorScan<'_>, g: usize, p: Block) -> bool {
    let geo = scan.geo();
    let si = geo.blk_comp[g];
    let (h, v) = geo.hv[si];
    let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
    if (x + 1 < geo.bw[si] && (8 * (x + 1) + 2) * geo.hmax > geo.x * h)
        || (y + 1 < geo.bh[si] && (8 * (y + 1) + 2) * geo.vmax > geo.y * v)
    {
        return false;
    }
    let before = scan.frame(g / scan.ns);
    let after = scan.trial(g, &p);
    if scan.over(before) - scan.over(&after) < 12. || scan.conflict(&after) {
        return false;
    }
    let (sides, seam, joint) = scan.local_costs(g, &[p]);
    let gain: [f32; 4] = std::array::from_fn(|k| sides[0][k] - sides[1][k]);
    gain.iter().all(|&v| v >= -0.5)
        && gain[..2].iter().any(|&v| v > 1.)
        && gain[2..].iter().any(|&v| v > 1.)
        && seam[0] - seam[1] > 5.
        && joint[0] > joint[1]
}

pub(in crate::jpeg) fn repair(r: &Repairer, tried: &mut i64) -> Option<Correction> {
    if !byte_repair::complete(r)
        || r.max_tries <= 0
        || r.d.n > 512
        || r.data.len() > 2 << 20
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !r.d.hdr().comps.iter().map(|c| c.id).eq([1, 2, 3])
        || r.qt.iter().flatten().any(|&v| !(1.0..=255.0).contains(&v))
    {
        return None;
    }
    let scan = r.color_scan()?;
    let (m, proof) = suspect(&scan)?;
    let (offset, bit, g, p) = unique(&scan, m, &proof, tried)?;
    if bit_consensus::amplitudes(r, offset)? & (128 >> bit) == 0 || !supported(&scan, g, p) {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.dc != r.d.dc
        || fixed.pix[g] != p
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&fixed)?;
    Some(Correction { bytes, offset, bit })
}
