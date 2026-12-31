use super::*;

use crate::jpeg::driver::Verified as Fix;

struct Outlier {
    g: usize,
    expected: [f64; 64],
}

fn excess(expected: &[f64; 64], b: &Block, q: &Block) -> f64 {
    let mut energy = 0.;
    for k in 1..64 {
        let e = (expected[k] - f64::from(b[k] * q[k])).abs();
        energy += (e - 0.5 * f64::from(q[k]) - 0.375).max(0.).powi(2);
    }
    energy
}

fn inspect(
    r: &Repairer,
    si: usize,
    model: &Model,
    columns: usize,
    out: &mut Vec<Outlier>,
) -> Option<()> {
    let (stride, _, grid) = r.comp_grid(si);
    let id = |i: usize| grid[i / columns * stride + i % columns];
    let q = &r.qt[si];
    let count = model.terms.len();
    let blocks: Vec<_> = (0..count).map(|i| r.d.coef_block(id(i))).collect();
    let (fit, range) = model.fit_dc(&blocks, q);
    let mut dc = 0.;
    let mut background = 0.;
    for (t, b) in model.terms.iter().zip(&blocks) {
        let residual = dot(t[0], fit) / f64::from(q[0]) - f64::from(b[0]);
        dc += residual * residual;
        if residual.abs() > 2. || dc > 0.5 * count as f64 {
            return None;
        }
    }
    for (i, (t, b)) in model.terms.iter().zip(&blocks).enumerate() {
        let expected = std::array::from_fn(|k| dot(t[k], fit));
        let error = excess(&expected, b, q);
        if error > 16. {
            if out.len() == 2 || range < 8. {
                return None;
            }
            out.push(Outlier { g: id(i), expected });
        } else {
            background += error;
            if background > 0.5 * count as f64 {
                return None;
            }
        }
    }
    Some(())
}

fn predict(r: &Repairer) -> Option<Vec<Outlier>> {
    let geo = r.geo();
    if geo.ncomp != 3
        || !matches!(
            geo.hv.as_slice(),
            [(1, 1) | (2, 1) | (2, 2), (1, 1), (1, 1)]
        )
        || !r.d.hdr().allow_ycbcr
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !r.d.hdr().comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.data.get(2..4) != Some(&[255, 224])
        || r.max_tries <= 0
        || r.pix.len() > 2048
        || r.data.len() > 2 << 20
        || r.d.buf.len() > 8192
        || r.d.ac.is_empty()
        || r.d.ac.len() > 6 * r.pix.len()
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !byte_repair::complete(r)
        || r.qt.iter().flatten().any(|v| !(1.0..=255.0).contains(v))
    {
        return None;
    }
    let (w, h) = (geo.x, geo.y);
    let (cw, ch) = (w.div_ceil(geo.hmax), h.div_ceil(geo.vmax));
    if cw.min(ch) < 33
        || cw.div_ceil(8) * ch.div_ceil(8) < 36
        || w.div_ceil(8) * h.div_ceil(8) > 512
    {
        return None;
    }
    let mut out = Vec::new();
    let mut shape = Model::new(w, h)?;
    inspect(r, 0, &shape, w.div_ceil(8), &mut out)?;
    if (w, h) != (cw, ch) {
        shape = Model::new(cw, ch)?;
    }
    for si in 1..3 {
        inspect(r, si, &shape, cw.div_ceil(8), &mut out)?;
    }
    out.iter().any(|s| geo.blk_comp[s.g] != 0).then_some(out)
}

fn supported(r: &Repairer, suspects: &[Outlier], s: &Outlier, fixed: &Block) -> bool {
    let geo = r.geo();
    let si = geo.blk_comp[s.g];
    let b = r.d.coef_block(s.g);
    [1, 8].into_iter().any(|k| {
        if fixed[k] == 0.
            || b[k] == fixed[k]
            || (s.expected[k] / f64::from(r.qt[si][k])).round() != f64::from(fixed[k])
        {
            return false;
        }
        let mut witness = None;
        for (g, &plane) in geo.blk_comp.iter().enumerate() {
            if plane != si
                || (geo.blk_bx[g] + 1) * 8 * geo.hmax > geo.x * geo.hv[si].0
                || (geo.blk_by[g] + 1) * 8 * geo.vmax > geo.y * geo.hv[si].1
                || suspects.iter().any(|p| p.g / r.ns == g / r.ns)
                || r.d.coef_block(g)[k] != fixed[k]
            {
                continue;
            }
            if witness.is_some_and(|m| m != g / r.ns) {
                return true;
            }
            witness = Some(g / r.ns);
        }
        false
    })
}

pub(in crate::jpeg) fn assess(r: &mut Repairer, tries: &mut i64, can_pair: bool) -> Option<Fix> {
    let suspects = predict(r)?;
    if let [a, b] = suspects.as_slice() {
        if !can_pair {
            return None;
        }
        let geo = r.geo();
        if a.g / r.ns == b.g / r.ns
            || (geo.blk_comp[a.g] == geo.blk_comp[b.g]
                && geo.blk_bx[a.g].abs_diff(geo.blk_bx[b.g])
                    + geo.blk_by[a.g].abs_diff(geo.blk_by[b.g])
                    <= 1)
        {
            return None;
        }
    }
    r.blkpos_init();
    let mut bytes = r.data.as_ref().clone();
    let mut flips = Vec::new();
    let mut staged = r.d.coef_array();
    for s in &suspects {
        let nbits = r.ac_block_stop(s.g).checked_sub(r.d.blk_pos[s.g])?;
        if nbits <= 0 || tries.checked_add(nbits)? > r.max_tries {
            return None;
        }
        let (pool, blocks, used) = r.aligned_ac_options(s.g, r.raw_index());
        *tries += used;
        if *tries > r.max_tries {
            return None;
        }
        let q = &r.qt[r.geo().blk_comp[s.g]];
        let mut winner = None;
        for (flip, b) in pool.into_iter().zip(blocks) {
            let cost = excess(&s.expected, &b, q);
            if cost <= 16. && (cost > 4. || winner.replace((flip, b)).is_some()) {
                return None;
            }
        }
        let ((at, bit), b) = winner?;
        if (1..64).any(|k| {
            b[k] != staged[s.g][k] && (s.expected[k] / f64::from(q[k])).round() != f64::from(b[k])
        }) || !supported(r, &suspects, s, &b)
            || r.data[at] == 255
            || r.data[at] ^ (128 >> bit) == 255
            || flips.iter().any(|&(p, _)| p == at)
        {
            return None;
        }
        bytes[at] ^= 128 >> bit;
        flips.push((at, bit));
        staged[s.g] = b;
    }
    if motifs::encode(r, &r.d.coef_array())?.as_slice() != r.data.as_slice() {
        return None;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.coef_array() != staged
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
        || motifs::encode(&fixed, &staged)? != bytes
    {
        return None;
    }
    let full = byte_repair::Interval {
        offset: r.d.start,
        end: r.d.eoi?,
        mcu: 0,
        count: r.d.n,
    };
    let before = edit_vote::boundaries(r, &full, &r.pix)?;
    let mut sample = r.pix.clone();
    for s in &suspects {
        let m = s.g / r.ns;
        let cost = byte_evidence::score_range(&fixed, m, m + 1)?;
        if !r.impossible_blocks(&[s.g], &r.pix[s.g..=s.g])
            && cost >= byte_evidence::score_range(r, m, m + 1)?
        {
            return None;
        }
        sample[s.g] = fixed.pix[s.g];
        let after = edit_vote::boundaries(r, &full, &sample)?;
        sample[s.g] = r.pix[s.g];
        if [0, 3, 4].into_iter().any(|k| after[k] >= before[k]) {
            return None;
        }
    }
    Some(Fix {
        bytes,
        flips,
        why: "block means and visible seams predict the missing color slopes",
    })
}
