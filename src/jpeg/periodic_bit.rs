use super::{
    ac_repeat::Correction, byte_evidence, byte_repair, color, edit_vote, feasible, motifs,
    scan::Block, Repairer,
};

struct Grid<'a> {
    r: &'a Repairer,
    blocks: Vec<Block>,
    width: usize,
    height: usize,
}

impl Grid<'_> {
    fn tile(&self, m: usize) -> &[Block] {
        &self.blocks[m * self.r.ns..(m + 1) * self.r.ns]
    }

    fn period(&self, vertical: bool) -> Option<usize> {
        let stride = self.r.geo().mcux;
        let (len, across, step, row) = if vertical {
            (self.height, self.width, stride, 1)
        } else {
            (self.width, self.height, 1, stride)
        };
        'search: for p in 1..=((len - 1) / 2).min(16) {
            let comparisons = (len - p) * across;
            let mut mismatches = 0;
            for i in 0..across {
                for j in 0..len - p {
                    let a = i * row + j * step;
                    if self.tile(a) != self.tile(a + p * step) {
                        mismatches += 1;
                        if mismatches * 8 > comparisons {
                            continue 'search;
                        }
                    }
                }
            }
            return (mismatches != 0).then_some(p);
        }
        None
    }

    fn reference(&self, x: usize, y: usize, dx: usize, dy: usize) -> Option<usize> {
        let start = |i: usize, n: usize, p: usize| {
            let before = i / p;
            let after = (n - 1 - i) / p;
            if before + after < 2 {
                return None;
            }
            Some(
                i - if after == 0 {
                    2 * p
                } else if before == 0 {
                    0
                } else {
                    p
                },
            )
        };
        let stride = self.r.geo().mcux;
        let first = start(y, self.height, dy)? * stride + start(x, self.width, dx)?;
        let m = y * stride + x;
        let witness = if m == first { first + dx } else { first };
        let expected = self.tile(witness);
        if self.tile(m) == expected || !expected.iter().any(|b| b[1..].iter().any(|&v| v != 0.)) {
            return None;
        }
        for row in 0..3 {
            for col in 0..3 {
                let j = first + row * dy * stride + col * dx;
                if j != m && self.tile(j) != expected {
                    return None;
                }
            }
        }
        Some(witness)
    }
}

fn color_conflict(r: &Repairer, m: usize) -> bool {
    let hdr = r.d.hdr();
    if r.geo().hv != [(1, 1); 3]
        || !hdr.allow_ycbcr
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
    {
        return false;
    }
    color::rgb_conflicts(&r.pix[m * 3..m * 3 + 3], &r.qt, 1, 1)
}

fn one_bit(r: &Repairer, bytes: Vec<u8>, m: usize) -> Option<Correction> {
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
    let bit = mask.leading_zeros() as u8;
    let p = usize::try_from(r.d.u_of(offset)).ok()? * 8 + bit as usize;
    let g = r.d.blk_pos[..r.pix.len()]
        .partition_point(|&v| v <= p as i64)
        .checked_sub(1)?;
    if g / r.ns != m {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}

pub(super) fn repair(r: &Repairer) -> Option<Correction> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || r.max_tries <= 0
        || !matches!(geo.ncomp, 1 | 3)
        || r.d.ac.is_empty()
        || r.pix.len() > 4096
        || r.data.len() > 2 << 20
    {
        return None;
    }
    let (h, v) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let (width, height) = (geo.x / (8 * h), geo.y / (8 * v));
    if width.min(height) < 4 || width * height < 25 {
        return None;
    }
    let mut grid = Grid {
        r,
        blocks: r.d.coef_array(),
        width,
        height,
    };
    let (dx, dy) = (grid.period(false)?, grid.period(true)?);
    let mut choices = Vec::new();
    for y in 0..height {
        for x in 0..width {
            if let Some(donor) = grid.reference(x, y, dx, dy) {
                if choices.len() >= 4 {
                    return None;
                }
                choices.push((y * geo.mcux + x, donor));
            }
        }
    }
    if choices.is_empty() || choices.len() > r.max_tries as usize {
        return None;
    }
    let codes = edit_vote::consistency(r);
    let mut found = None;
    let mut canonical = false;
    for (m, donor) in choices {
        let range = m * r.ns..(m + 1) * r.ns;
        let physical = range
            .clone()
            .any(|g| r.impossible_blocks(&[g], &r.pix[g..=g]))
            || color_conflict(r, m);
        if !physical && codes != Some(false) {
            continue;
        }
        if !canonical {
            if motifs::encode(r, &grid.blocks)?.as_slice() != r.data.as_slice() {
                return None;
            }
            canonical = true;
        }
        let saved = grid.tile(m).to_vec();
        grid.blocks
            .copy_within(donor * r.ns..(donor + 1) * r.ns, range.start);
        let trial = motifs::encode(r, &grid.blocks);
        grid.blocks[range.clone()].copy_from_slice(&saved);
        let Some(fix) = trial.and_then(|b| one_bit(r, b, m)) else {
            continue;
        };
        let check = byte_repair::decode(&fix.bytes).ok()??;
        if !byte_repair::complete(&check) {
            continue;
        }
        let mut observed = check.d.coef_array();
        if &observed[range.clone()] != grid.tile(donor) {
            continue;
        }
        observed[range].copy_from_slice(&saved);
        if observed != grid.blocks
            || check.first_conflict().is_some()
            || color_conflict(&check, m)
            || (0..check.d.n).any(|j| feasible::conflicts(&check, j))
        {
            continue;
        }
        match edit_vote::consistency(&check) {
            Some(false) => continue,
            None if !physical => continue,
            _ => {}
        }
        if byte_evidence::score(&check).is_none() {
            continue;
        }
        if found.replace(fix).is_some() {
            return None;
        }
    }
    found
}
