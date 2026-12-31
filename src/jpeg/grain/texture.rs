use super::{edges, Pick, Spectrum};
use crate::jpeg::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair,
    edge_extension::containing_block,
    edit_vote, motifs,
    scan::{idct_block, Block},
    Repairer,
};

fn restored(r: &Repairer, original: &[u8], (at, bit): (usize, u8)) -> Option<usize> {
    let step = r.d.hdr().ri;
    let first = containing_block(r, at, bit)?;
    if step == 0
        || original.len() != r.data.len()
        || r.data[at] ^ original[at] != 128 >> bit
        || r.data[..at] != original[..at]
        || r.data[at + 1..] != original[at + 1..]
    {
        return None;
    }
    let held = first / step;
    let raw = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    if raw.d.valid
        || raw.d.eoi != r.d.eoi
        || raw.d.iv.len() != r.d.iv.len()
        || raw.d.intervals.len() != r.d.iv.len()
        || raw.d.iv.iter().filter(|v| !v.valid).map(|v| v.k).ne([held])
    {
        return None;
    }
    let before = motifs::restart_runs(&raw)?;
    let after = motifs::restart_runs(r)?;
    (before.len() == after.len()
        && before
            .iter()
            .zip(after)
            .enumerate()
            .all(|(j, (a, b))| j == held || *a == b))
    .then_some(held)
}

struct Evidence {
    g: usize,
    all: Spectrum,
    folds: [Spectrum; 2],
    training: Vec<usize>,
}

fn locate(r: &Repairer, blocks: &[Block], held: usize) -> Option<Evidence> {
    let geo = r.geo();
    let step = r.d.hdr().ri;
    let complete = (0..r.d.n)
        .filter(|&g| g % geo.mcux < geo.x / 8 && g / geo.mcux < geo.y / 8 && g / step != held);
    let mut site = None;
    for (index, iv) in r.d.iv.iter().enumerate() {
        if index == held {
            continue;
        }
        let fit = Spectrum::fit(blocks, complete.clone().filter(|g| g / step != index))?;
        for g in complete
            .clone()
            .filter(|&g| (iv.m0 as usize..iv.m1 as usize).contains(&g))
        {
            if fit.cost(&blocks[g]).0 >= 49. && site.replace(g).is_some() {
                return None;
            }
        }
    }
    let g = site?;
    let training: Vec<_> = complete.clone().filter(|j| j / step != g / step).collect();
    let fit = |side: usize| {
        Spectrum::fit(
            blocks,
            training.iter().copied().filter(|i| (i / step) % 2 == side),
        )
    };
    let folds = [fit(0)?, fit(1)?];
    let all = Spectrum::fit(blocks, training.iter().copied())?;
    for f in [&all, &folds[0], &folds[1]] {
        let (peak, total) = f.cost(&blocks[g]);
        if peak < 100.
            || total < 128.
            || complete
                .clone()
                .any(|j| j != g && f.cost(&blocks[j]).0 > 25.)
        {
            return None;
        }
    }
    let w = geo.mcux;
    let (x, y) = (g % w, g / w);
    if (x > 0 && (g - 1) / step == held)
        || (x + 1 < geo.mcux && (g + 1) / step == held)
        || (y > 0 && (g - w) / step == held)
        || (y + 1 < geo.mcuy && (g + w) / step == held)
    {
        return None;
    }
    Some(Evidence {
        g,
        all,
        folds,
        training,
    })
}

fn preferred(a: &Pick, b: &Pick) -> bool {
    let delta = [b.energy[0] - a.energy[0], b.energy[1] - a.energy[1]];
    let ratio = if delta[0] + delta[1] < 6. { 1.5 } else { 1.1 };
    delta.iter().all(|&d| d >= 1.) && a.seam[2] * ratio < b.seam[2]
}

fn select(pool: &[Pick]) -> Option<&Pick> {
    let best = pool
        .iter()
        .min_by(|a, b| (a.energy[0] + a.energy[1]).total_cmp(&(b.energy[0] + b.energy[1])))?;
    pool.iter()
        .all(|p| std::ptr::eq(p, best) || preferred(best, p))
        .then_some(best)
}

fn stable(pool: &[Pick], pick: &Pick, blocks: &[Block], e: &Evidence, step: usize) -> bool {
    let mut previous = None;
    for &j in &e.training {
        let interval = j / step;
        if previous == Some(interval) {
            continue;
        }
        previous = Some(interval);
        let Some(fit) = Spectrum::fit(
            blocks,
            e.training.iter().copied().filter(|g| g / step != interval),
        ) else {
            return false;
        };
        let cost = fit.cost(&pick.block).1;
        if pool
            .iter()
            .any(|p| p.bit != pick.bit && fit.cost(&p.block).1 <= cost)
        {
            return false;
        }
    }
    true
}

pub(in crate::jpeg) fn second(
    r: &mut Repairer,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    if !byte_repair::complete(r)
        || r.ns != 1
        || r.geo().ncomp != 1
        || !(64..=384).contains(&r.d.n)
        || !(6..=32).contains(&r.d.iv.len())
        || r.d.hdr().ri == 0
        || r.d.buf.len() > 32768
        || r.data.len() > 1 << 20
        || r.d.ac.len() < 12 * r.d.n
        || r.d.ac.len() > 48 * r.d.n
        || *tries >= r.max_tries
        || edit_vote::consistency(r) != Some(true)
    {
        return None;
    }
    *tries += 1;
    let held = restored(r, original, prior)?;
    let mut blocks = r.d.coef_array();
    let e = locate(r, &blocks, held)?;
    let g = e.g;
    let before = edges(r, g, &r.pix[g])?;
    let len = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
    if !(1..=768).contains(&len)
        || tries.checked_add(len)? > r.max_tries
        || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    r.blkpos_init();
    let (bits, options, n) = r.aligned_ac_options(g, r.raw_index());
    *tries += n;
    if *tries >= r.max_tries || options.len() > 768 {
        return None;
    }
    let mut pool = Vec::with_capacity(bits.len());
    for (bit, block) in bits.into_iter().zip(options) {
        let seam = edges(r, g, &idct_block(&block, &r.qt[0]))?;
        let energy = e.folds.each_ref().map(|f| f.cost(&block).1);
        pool.push(Pick {
            bit,
            block,
            energy,
            seam,
        });
    }
    let best = select(&pool)?;
    let (offset, bit) = best.bit;
    let mask = 128u8 >> bit;
    if offset == prior.0
        || r.data[offset] == 255
        || r.data[offset] ^ mask == 255
        || containing_block(r, offset, bit) != Some(g)
        || bit_consensus::amplitudes(r, offset)? & mask != 0
        || best.block[0] != blocks[g][0]
        || (1..64).filter(|&k| best.block[k] != blocks[g][k]).count() < 16
        || (0..2).any(|i| best.seam[i] > 0.6 * before[i])
        || best.seam[2] * 3. > before[2]
    {
        return None;
    }
    for f in [&e.all, &e.folds[0], &e.folds[1]] {
        let (peak, energy) = f.cost(&best.block);
        if peak > 16.
            || energy > 72.
            || 2. * energy > f.cost(&blocks[g]).1
            || pool.iter().filter(|p| p.bit != best.bit).any(|p| {
                let (other_peak, other_energy) = f.cost(&p.block);
                other_peak < peak || other_energy <= energy
            })
        {
            return None;
        }
    }
    if !stable(&pool, best, &blocks, &e, r.d.hdr().ri) {
        return None;
    }
    blocks[g] = best.block;
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= mask;
    *tries += 1;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.dc != r.d.dc
        || fixed.d.coef_array() != blocks
        || bit_consensus::amplitudes(&fixed, offset)? & mask != 0
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) != Some(true)
        || motifs::encode(&fixed, &blocks)? != bytes
        || byte_evidence::score_range(&fixed, g, g + 1)? >= byte_evidence::score_range(r, g, g + 1)?
    {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}
