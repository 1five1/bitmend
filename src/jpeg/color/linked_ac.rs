use crate::jpeg::{
    byte_evidence, byte_repair, driver::Verified as Fix, edit_vote, feasible, motifs, scan::Block,
    Repairer,
};

#[derive(Clone, Copy)]
struct Relation {
    x: usize,
    y: usize,
    slopes: [f64; 2],
}

impl Relation {
    fn fit(r: &Repairer, mut x: usize, mut y: usize) -> Option<Self> {
        let geo = r.geo();
        if geo.hv[x] != geo.hv[y] {
            return None;
        }
        let means =
            |m: usize, i: usize| r.d.dc[(m + 1) * r.ns - 3 + i] as f64 * f64::from(r.qt[i][0]);
        let center = |i: usize| (0..r.d.n).map(|m| means(m, i)).sum::<f64>() / r.d.n as f64;
        let var = |i: usize| {
            let c = center(i);
            (0..r.d.n).map(|m| (means(m, i) - c).powi(2)).sum::<f64>()
        };
        if var(x) < var(y) {
            std::mem::swap(&mut x, &mut y);
        }
        let mut slopes = [0.; 2];
        for (side, slope) in slopes.iter_mut().enumerate() {
            let mut n = 0.;
            let (mut a, mut b, mut aa, mut ab) = (0., 0., 0., 0.);
            for m in (side..r.d.n).step_by(2) {
                let u = means(m, x);
                let v = means(m, y);
                n += 1.;
                a += u;
                b += v;
                aa += u * u;
                ab += u * v;
            }
            let power = aa - a * a / n;
            if power < 36. * n * f64::from(r.qt[x][0]).powi(2) {
                return None;
            }
            *slope = (ab - a * b / n) / power;
            if !(0.12..=1.1).contains(&slope.abs()) {
                return None;
            }
            let bias = (b - *slope * a) / n;
            let noise =
                (0.5 * f64::from(r.qt[y][0]).hypot(*slope * f64::from(r.qt[x][0]))).max(1.5);
            let mut error = 0.;
            for m in 0..r.d.n {
                let e = means(m, y) - *slope * means(m, x) - bias;
                error += e * e;
                if e.abs() > 3. * noise || error > noise * noise * r.d.n as f64 {
                    return None;
                }
            }
        }
        if (slopes[0] - slopes[1]).abs() > 0.05 * slopes[0].abs() {
            return None;
        }
        Some(Self { x, y, slopes })
    }

    fn energy(&self, r: &Repairer, blocks: &[Block]) -> [f64; 2] {
        let mut loss = [0.; 2];
        let (x, y) = (self.x, self.y);
        for k in 1..64 {
            if blocks[x][k] == 0. && blocks[y][k] == 0. {
                continue;
            }
            let qx = f64::from(r.qt[x][k]);
            let qy = f64::from(r.qt[y][k]);
            for (sum, m) in loss.iter_mut().zip(self.slopes) {
                let err = (qy * f64::from(blocks[y][k]) - m * qx * f64::from(blocks[x][k])).abs();
                let radius = 0.5 * (qy + m.abs() * qx) + 0.75;
                *sum += (err - radius).max(0.).powi(2);
            }
        }
        loss
    }

    fn supported(&self, r: &Repairer, blocks: &[Block], exclude: &[usize]) -> bool {
        blocks
            .chunks_exact(r.ns)
            .enumerate()
            .filter(|(m, group)| {
                if exclude.contains(m) {
                    return false;
                }
                let b = &group[r.ns - 3..];
                (1..64).any(|k| f64::from(b[self.x][k] * b[self.y][k]) * self.slopes[0] > 0.)
            })
            .take(12)
            .count()
            == 12
    }
}

fn groups(r: &Repairer) -> Option<Vec<Relation>> {
    if r.geo().ncomp != 3
        || !(32..=512).contains(&r.d.n)
        || r.pix.len() > 2048
        || r.data.len() > 2 << 20
        || r.d.buf.len() > 16384
        || r.d.ac.len() < 24
        || !r.d.hdr().allow_ycbcr
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !r.d.hdr().comps.iter().map(|s| s.id).eq([1, 2, 3])
        || !matches!(
            r.geo().hv.as_slice(),
            [(1, 1) | (2, 1) | (2, 2), (1, 1), (1, 1)]
        )
        || !byte_repair::complete(r)
        || r.max_tries <= 0
        || r.qt.iter().flatten().any(|v| !(1.0..=255.).contains(v))
    {
        return None;
    }
    let fits: Vec<_> = [(1, 2), (0, 1), (0, 2)]
        .into_iter()
        .filter_map(|(i, j)| Relation::fit(r, i, j))
        .collect();
    (!fits.is_empty()).then_some(fits)
}

fn locate(r: &Repairer, blocks: &[Block], fits: &[Relation]) -> Option<Vec<usize>> {
    let mut suspects = Vec::new();
    let mut background = 0.;
    for (m, group) in blocks.chunks_exact(r.ns).enumerate() {
        let mut worst = 0f64;
        for fit in fits {
            let [u, v] = fit.energy(r, &group[r.ns - 3..]);
            if u.max(v) > 4. && u.min(v) < 25. {
                return None;
            }
            worst = worst.max(u.max(v));
        }
        if worst >= 25. {
            if suspects.len() >= 2 {
                return None;
            }
            suspects.push(m);
        } else {
            background += worst;
            if background > r.d.n as f64 {
                return None;
            }
        }
    }
    if let [a, b] = suspects.as_slice() {
        let nx = r.geo().mcux;
        if (a % nx).abs_diff(b % nx) + (a / nx).abs_diff(b / nx) <= 1 {
            return None;
        }
    }
    (!suspects.is_empty()).then_some(suspects)
}

fn choose(
    r: &Repairer,
    m: usize,
    blocks: &[Block],
    fits: &[Relation],
    tries: &mut i64,
) -> Option<(usize, u8, usize, Block)> {
    let start = (m + 1) * r.ns - 3;
    let original = &blocks[start..start + 3];
    let mut winner = None;
    let mut work = 4096i64;
    for i in 0..3 {
        if !fits.iter().any(|f| f.x == i || f.y == i)
            || fits
                .iter()
                .any(|f| f.x != i && f.y != i && f.energy(r, original)[0] > 4.)
        {
            continue;
        }
        let g = start + i;
        let bits = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
        work = work.checked_sub(bits)?;
        if bits <= 0 || work < 0 || tries.checked_add(bits)? > r.max_tries {
            return None;
        }
        let (pool, candidates, n) = r.aligned_ac_options(g, r.raw_index());
        *tries += n;
        if *tries > r.max_tries {
            return None;
        }
        let mut trial = [original[0], original[1], original[2]];
        for ((at, bit), b) in pool.into_iter().zip(candidates) {
            trial[i] = b;
            if fits
                .iter()
                .any(|f| f.energy(r, &trial).iter().any(|&e| e > 4.))
            {
                continue;
            }
            if winner.replace((at, bit, g, b)).is_some() {
                return None;
            }
        }
    }
    let (at, bit, g, b) = winner?;
    if r.data[at] == 255
        || r.data[at] ^ (128 >> bit) == 255
        || !(1..64).any(|k| {
            b[k] != 0.
                && blocks[g][k] != b[k]
                && fits.iter().any(|f| {
                    let i = g - start;
                    let other = if f.x == i {
                        f.y
                    } else if f.y == i {
                        f.x
                    } else {
                        return false;
                    };
                    original[other][k] != 0.
                })
        })
    {
        return None;
    }
    Some((at, bit, g, b))
}

pub(in crate::jpeg) fn assess(r: &mut Repairer, tries: &mut i64, can_pair: bool) -> Option<Fix> {
    let mut fits = groups(r)?;
    let mut blocks = r.d.coef_array();
    fits.retain(|f| f.supported(r, &blocks, &[]));
    if fits.is_empty() {
        return None;
    }
    let suspects = locate(r, &blocks, &fits)?;
    if (!can_pair && suspects.len() > 1) || fits.iter().any(|f| !f.supported(r, &blocks, &suspects))
    {
        return None;
    }
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    r.blkpos_init();
    let mut flips = Vec::new();
    let mut changed = Vec::new();
    let mut bytes = r.data.as_ref().clone();
    for m in suspects {
        let (at, bit, g, b) = choose(r, m, &blocks, &fits, tries)?;
        if flips.iter().any(|&(p, _)| p == at) {
            return None;
        }
        changed.push(g);
        flips.push((at, bit));
        bytes[at] ^= 128 >> bit;
        blocks[g] = b;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.coef_array() != blocks
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || edit_vote::contradiction(&fixed)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
        || motifs::encode(&fixed, &blocks)? != bytes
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
    let mut scratch = r.pix.clone();
    for g in changed {
        let m = g / r.ns;
        let cost = byte_evidence::score_range(&fixed, m, m + 1)?;
        if r.impossible_blocks(&[g], &r.pix[g..=g]) {
            continue;
        }
        if byte_evidence::score_range(r, m, m + 1)? <= cost {
            return None;
        }
        scratch[g] = fixed.pix[g];
        let after = edit_vote::boundaries(r, &full, &scratch)?;
        scratch[g] = r.pix[g];
        if before.iter().zip(after).filter(|(a, b)| **a > *b).count() < 4 {
            return None;
        }
    }
    Some(Fix{bytes,flips,why:"correlated color detail and independent sample evidence identify the damaged coefficients"})
}
