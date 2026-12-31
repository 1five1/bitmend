use super::{
    repair::{Cand, Status},
    scan::Block,
    Repairer,
};

fn unpredictable<'a>(blocks: impl Iterator<Item = &'a Block>, floor: f64) -> bool {
    let mut product = [0.; 2];
    let mut energy = [0.; 2];
    let mut total = 0;
    let mut weak = 0;
    for b in blocks {
        let mean = b.iter().map(|&v| f64::from(v)).sum::<f64>() / 64.;
        let mut dot = [0.; 2];
        let mut squares = [0.; 2];
        for k in 0..64 {
            let a = f64::from(b[k]) - mean;
            for (axis, step) in [1, 8].into_iter().enumerate() {
                if (k / step) % 8 == 0 {
                    continue;
                }
                let v = f64::from(b[k - step]) - mean;
                dot[axis] += 2. * a * v;
                squares[axis] += a * a + v * v;
            }
        }
        total += 1;
        if (0..2).all(|s| squares[s] > 112. * floor * floor && dot[s].abs() <= 0.30 * squares[s]) {
            weak += 1;
        }
        for s in 0..2 {
            product[s] += dot[s];
            energy[s] += squares[s];
        }
    }
    total >= 12 && 4 * weak >= 3 * total && (0..2).all(|s| product[s].abs() <= 0.2 * energy[s])
}

fn related(a: &Block, base_a: &Block, b: &Block, base_b: &Block) -> bool {
    let mut dot = 0.;
    let mut aa = 0.;
    let mut bb = 0.;
    let mut sa = 0.;
    let mut sb = 0.;
    for k in 0..64 {
        let x = f64::from(a[k] - base_a[k]);
        let y = f64::from(b[k] - base_b[k]);
        aa += x * x;
        bb += y * y;
        dot += x * y;
        sa += x;
        sb += y;
    }
    aa -= sa * sa / 64.;
    bb -= sb * sb / 64.;
    dot -= sa * sb / 64.;
    aa > 1. && bb > 1. && dot * dot >= 0.25 * aa * bb
}

fn supported_detail(r: &Repairer, g: usize) -> bool {
    let geo = r.geo();
    if geo.ncomp != 3 || geo.hv != [(1, 1); 3] {
        return false;
    }
    let (width, height) = (geo.x / 8, geo.y / 8);
    let m = g / r.ns;
    if width.min(height) < 3 || m % geo.mcux >= width || m / geo.mcux >= height {
        return false;
    }
    let complete = (0..height).flat_map(|y| (0..width).map(move |x| y * geo.mcux + x));
    let tile = |i: usize| &r.pix[i * r.ns..(i + 1) * r.ns];
    let mut reference = 0;
    let mut votes = 0;
    for i in complete.clone() {
        if votes == 0 {
            reference = i;
        }
        if tile(reference) == tile(i) {
            votes += 1;
        } else {
            votes -= 1;
        }
    }
    let base = tile(reference);
    if complete.filter(|&i| tile(i) == base).count() * 5 < width * height * 4 {
        return false;
    }
    let here = tile(m);
    let target = g % r.ns;
    here == base
        || (0..r.ns)
            .any(|i| i != target && related(&here[target], &base[target], &here[i], &base[i]))
}

fn mirrored(k: usize, center: f32, mut value: impl FnMut(usize, usize) -> f32) -> bool {
    if k / 8 == 0 || k % 8 == 0 || center.abs() != 1. {
        return false;
    }
    for y in 0..3 {
        for x in 0..3 {
            if (x, y) == (1, 1) {
                continue;
            }
            let parity = (usize::from(x != 1) * (k % 8) + usize::from(y != 1) * (k / 8)) % 2;
            let expected = if parity == 0 { -center } else { center };
            if value(x, y) != expected {
                return false;
            }
        }
    }
    true
}

pub(super) fn phase_change(r: &Repairer, g: usize, k: usize) -> bool {
    let geo = r.geo();
    let component = geo.blk_comp[g];
    if component == 0 || geo.hv[component] != (1, 1) {
        return false;
    }
    let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
    if x == 0 || y == 0 || x + 2 > geo.x / (8 * geo.hmax) || y + 2 > geo.y / (8 * geo.vmax) {
        return false;
    }
    let base = g - (geo.mcux + 1) * r.ns;
    mirrored(k, r.d.coef_block(g)[k], |i, j| {
        r.d.coef_block(base + (i + j * geo.mcux) * r.ns)[k]
    })
}

fn only_phase(r: &Repairer, c: &Cand, g: usize) -> bool {
    if r.geo().blk_comp[g] == 0 {
        return false;
    }
    let old = r.d.coef_block(g);
    let mut new = [0.; 64];
    for &a in &c.rec.ra {
        new[super::scan::ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
    }
    let mut changed = (1..64).filter(|&k| old[k] != new[k]);
    changed
        .next()
        .is_some_and(|k| new[k] == -old[k] && changed.next().is_none() && phase_change(r, g, k))
}

pub(super) fn veto(r: &Repairer, c: &Cand) -> bool {
    let Some(start) = c.g0 else { return false };
    if !r.d.valid
        || c.status != Status::Valid
        || start < 0
        || c.g_sync != Some(start + 1)
        || c.shift != 0
        || c.any_delta()
        || c.nrec() != 1
    {
        return false;
    }
    let g = start as usize;
    if r.impossible_blocks(&[g], &r.pix[g..=g]) || super::feasible::conflicts(r, g / r.ns) {
        return false;
    }
    if supported_detail(r, g) || only_phase(r, c, g) {
        return true;
    }
    let geo = r.geo();
    let s = geo.blk_comp[g];
    let (h, v) = geo.hv[s];
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let (width, height) = (geo.x * h / (8 * hm), geo.y * v / (8 * vm));
    let sample = (width * height).div_ceil(256).max(1);
    let blocks = (0..r.pix.len())
        .filter(|&i| {
            i != g && geo.blk_comp[i] == s && geo.blk_bx[i] < width && geo.blk_by[i] < height
        })
        .step_by(sample)
        .take(256)
        .map(|i| &r.pix[i]);
    unpredictable(blocks, 4. * f64::from(r.noise_base(s)))
}
