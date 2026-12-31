use super::{
    bit_consensus, byte_evidence, byte_repair, driver::Verified, edge_extension::containing_block,
    edit_vote, feasible, motifs, scan::Block, Repairer,
};

type Flip = (usize, u8);

fn predict(r: &Repairer, g: usize, blocks: &[Block]) -> Option<Block> {
    let geo = r.geo();
    let (h, v) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let (w, rows) = (geo.x / (8 * h), geo.y / (8 * v));
    let m = g / r.ns;
    let (x, y) = (m % geo.mcux, m / geo.mcux);
    if x >= w || y >= rows {
        return None;
    }
    let mut prediction = None;
    for (along, length, step, across, width, stride) in
        [(y, rows, geo.mcux, x, w, 1), (x, w, 1, y, rows, geo.mcux)]
    {
        if across == 0 || across + 1 >= width {
            continue;
        }
        let at = |i: usize| m - along * step + i * step;
        for pitch in 1..=32.min((length - 1) / 3) {
            let mut peers = (along % pitch..length)
                .step_by(pitch)
                .filter(|&i| i != along);
            let donor = at(peers.next()?);
            let expected = blocks[donor * r.ns + g % r.ns];
            if expected[0] != blocks[g][0] || peers.clone().count() < 2 {
                continue;
            }
            let agrees = |j: usize| {
                for d in 0..3 {
                    let start = (m - stride + d * stride) * r.ns;
                    let other = (j - stride + d * stride) * r.ns;
                    for slot in 0..r.ns {
                        let reference = if start + slot == g {
                            &expected
                        } else {
                            &blocks[start + slot]
                        };
                        if &blocks[other + slot] != reference {
                            return false;
                        }
                    }
                }
                true
            };
            if !agrees(donor) || !peers.all(|i| agrees(at(i))) {
                continue;
            }
            if prediction
                .replace(expected)
                .is_some_and(|old| old != expected)
            {
                return None;
            }
        }
    }
    let expected = prediction?;
    let different = expected[1..]
        .iter()
        .zip(&blocks[g][1..])
        .filter(|(a, b)| a != b)
        .count();
    (different >= 8 && expected[1..].iter().filter(|&&v| v != 0.).count() >= 8).then_some(expected)
}

fn in_ac(r: &Repairer, g: usize, (at, bit): Flip) -> bool {
    if containing_block(r, at, bit) != Some(g) {
        return false;
    }
    let p = 8 * r.d.u_of(at) + i64::from(bit);
    p >= r.dc_amplitude(g).0 as i64 && p < r.ac_block_stop(g)
}

pub(super) fn alternative(
    r: &Repairer,
    original: &[u8],
    prior: Flip,
    tries: &mut i64,
) -> Option<Verified> {
    if !byte_repair::complete(r)
        || original.len() != r.data.len()
        || r.data.len() > 2 << 20
        || r.d.buf.len() > 65536
        || !matches!(r.geo().ncomp, 1 | 3)
        || r.d.n > 512
        || r.pix.len() > 2048
        || r.d.ac.len() < 32
        || r.max_tries.saturating_sub(*tries) < 2
    {
        return None;
    }
    let (at, bit) = prior;
    let g = containing_block(r, at, bit)?;
    if !in_ac(r, g, prior)
        || original[at] == 255
        || r.data[at] == 255
        || original[at] ^ r.data[at] != 128 >> bit
        || original[..at] != r.data[..at]
        || original[at + 1..] != r.data[at + 1..]
    {
        return None;
    }
    let mut blocks = r.d.coef_array();
    let expected = predict(r, g, &blocks)?;
    *tries += 1;
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    blocks[g] = expected;
    let bytes = motifs::encode(r, &blocks)?;
    if bytes.len() != original.len() || bytes[at] != original[at] {
        return None;
    }
    let mut flips = Vec::with_capacity(2);
    for (i, (&x, &y)) in original.iter().zip(&bytes).enumerate() {
        let mask = x ^ y;
        if mask == 0 {
            continue;
        }
        if !mask.is_power_of_two() || flips.len() >= 2 || x == 255 || y == 255 {
            return None;
        }
        let change = (i, mask.leading_zeros() as u8);
        if !in_ac(r, g, change) {
            return None;
        }
        flips.push(change);
    }
    if flips.len() != 2 {
        return None;
    }
    *tries += 1;
    let broken = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    if broken.d.valid {
        return None;
    }
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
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
    for &(i, b) in &flips {
        if !in_ac(&fixed, g, (i, b)) || bit_consensus::amplitudes(&fixed, i)? & (128 >> b) != 0 {
            return None;
        }
    }
    let m = g / r.ns;
    let old = byte_evidence::score_range(r, m, m + 1)?;
    let new = byte_evidence::score_range(&fixed, m, m + 1)?;
    if !new.is_finite() || new > old + byte_evidence::MIN_MARGIN {
        return None;
    }
    Some(Verified {
        bytes,
        flips,
        why: "three repeated strips restore two AC code bits in the misaligned block",
    })
}
