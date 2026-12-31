use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair,
    color::{rgb_conflicts, rgb_overflow},
    detect::bit_length,
    edit_vote, feasible,
    scan::{ext, idct_block, outside8, sample_conflicts, Block, ZIGZAG},
    Repairer,
};

fn suspect(r: &Repairer) -> Option<usize> {
    let geo = r.geo();
    let mut found = None;
    let mut probes = 0;
    for (g, p) in r.pix.iter().enumerate() {
        if !outside8(p) {
            continue;
        }
        probes += 1;
        if probes > 1024 {
            return None;
        }
        let si = geo.blk_comp[g];
        if !sample_conflicts(std::slice::from_ref(p), &r.qt[si])[0] {
            continue;
        }
        let q = f64::from(r.qdc[si]);
        if (r.d.dc[g] as f64 * q + 0.5).abs() > 127.5 + q / 2. + 0.25 / 8.
            || found.replace(g).is_some()
        {
            return None;
        }
    }
    found
}

fn interior(r: &Repairer, g: usize) -> bool {
    let geo = r.geo();
    let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
    let (h, v) = geo.hv[geo.blk_comp[g]];
    let (mx, my) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    x > 0 && y > 0 && ((x + 1) * 8 + 2) * mx <= geo.x * h && ((y + 1) * 8 + 2) * my <= geo.y * v
}

fn color_support(r: &Repairer, g: usize, p: &Block) -> bool {
    let geo = r.geo();
    if geo.ncomp == 1 {
        return true;
    }
    let (h, v) = geo.hv[0];
    let m = g / r.ns;
    let conventional = r.d.hdr().allow_ycbcr
        && r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        && geo.hv[1..] == [(1, 1), (1, 1)]
        && matches!((h, v), (1, 1) | (2, 1) | (2, 2))
        && (m % geo.mcux + 1) * h * 8 <= geo.x
        && (m / geo.mcux + 1) * v * 8 <= geo.y;
    let chroma = geo.blk_comp[g] != 0;
    if !conventional {
        return !chroma;
    }
    let tables: Vec<_> = geo.slot_comp.iter().map(|&s| r.qt[s]).collect();
    let before = &r.pix[m * r.ns..(m + 1) * r.ns];
    let mut after = before.to_vec();
    after[g % r.ns] = *p;
    if rgb_conflicts(&after, &tables, h, v) {
        return false;
    }
    !chroma
        || (rgb_conflicts(before, &tables, h, v)
            && rgb_overflow(before, h, v) - rgb_overflow(&after, h, v) > 8.)
}

fn unique_amplitude(r: &Repairer, g: usize, at: usize) -> Option<(usize, u8, Block)> {
    let d = &r.d;
    let raw = r.raw_index();
    let table = &r.sh.ctx.acl[g % r.ns];
    let q = &r.qt[r.geo().blk_comp[g]];
    let mut coeff = d.coef_block(g);
    let (mut pos, _) = r.dc_amplitude(g);
    let mut k = 1usize;
    let mut found = None;
    while k < 64 {
        let peek = (d.w.get(pos / 8)? >> (16 - pos % 8)) & 65535;
        let e = table[peek as usize];
        if !e.some() {
            return None;
        }
        if e.run < 0 {
            break;
        }
        k += e.run as usize;
        let mode = *ZIGZAG.get(k)?;
        pos += e.n as usize + e.t as usize;
        let width = if e.t == 0 {
            bit_length(e.val as i64) as usize
        } else {
            e.t as usize
        };
        if width > 0 {
            let start = pos.checked_sub(width)?;
            let value = (d.w.get(start / 8)? >> (32 - start % 8 - width)) & ((1 << width) - 1);
            let old = coeff[mode];
            if ext(i64::from(value), width as u32) as f32 != old {
                return None;
            }
            for i in 0..width {
                let flip = start + i;
                let offset = d.start + *raw.get(flip / 8)?;
                let bit = (flip % 8) as u8;
                let b = *r.data.get(offset)?;
                if b == 255 || b ^ (128 >> bit) == 255 {
                    continue;
                }
                let magnitude = value ^ (1 << (width - 1 - i));
                coeff[mode] = ext(i64::from(magnitude), width as u32) as f32;
                let p = idct_block(&coeff, q);
                if outside8(&p) && sample_conflicts(std::slice::from_ref(&p), q)[0] {
                    continue;
                }
                if offset == at || found.is_some() {
                    return None;
                }
                found = Some((offset, bit, p));
            }
            coeff[mode] = old;
        }
        k += 1;
    }
    found
}

pub(super) fn second(r: &Repairer, at: usize, bit: u8) -> Option<Correction> {
    if !byte_repair::complete(r)
        || r.pix.len() > 8192
        || r.data.len() > 2 << 20
        || !matches!(r.geo().ncomp, 1 | 3)
        || bit > 7
        || at < r.d.start
        || at >= r.d.eoi?
        || r.data[at] == 255
        || r.data[at] ^ (128 >> bit) == 255
    {
        return None;
    }
    let pos = usize::try_from(r.d.u_of(at)).ok()? * 8 + bit as usize;
    let anchor = r.d.blk_pos[..r.pix.len()]
        .partition_point(|&p| p <= pos as i64)
        .checked_sub(1)?;
    let g = suspect(r)?;
    if !interior(r, g) || anchor / r.ns == g / r.ns {
        return None;
    }
    let (offset, bit, p) = unique_amplitude(r, g, at)?;
    let (sides, seam, joint) = r.local_costs(g, std::slice::from_ref(&p));
    let gain: [f32; 4] = std::array::from_fn(|i| sides[0][i] - sides[1][i]);
    if gain.iter().any(|&v| v < -0.25)
        || gain.iter().filter(|&&v| v > 1.).count() < 3
        || seam[0] - seam[1] < 6.
        || joint[0] - joint[1] < 6.
        || !color_support(r, g, &p)
    {
        return None;
    }

    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let checked = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&checked)
        || checked.d.dc != r.d.dc
        || checked.d.blk_pos != r.d.blk_pos
        || checked.pix[g] != p
        || checked.first_conflict().is_some()
        || (0..checked.d.n).any(|m| feasible::conflicts(&checked, m))
        || edit_vote::consistency(&checked) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&checked)?;
    Some(Correction { bytes, offset, bit })
}
