use super::{
    bit_consensus, byte_repair, containing_block, edit_vote, motifs, normal, readings, surface_fit,
    Grid, Omit, Repairer,
};
use crate::jpeg::{ac_repeat::Correction, edit_review, feasible};

fn confirms(ranking: &readings::Ranking, prediction: surface_fit::Prediction, q: f64) -> bool {
    let best = ranking.best;
    best.changes == 1
        && best.amplitude
        && best.k != 0
        && best.gain >= 128f64.ln()
        && best.gain - ranking.next.gain > 5f64.ln()
        && normal::log_probability(best.value as f64, q, prediction.mean, prediction.sd)
            > 0.99f64.ln()
}

fn supported(errors: [f64; 2], precision: [f64; 3], old: f32, q: f64) -> bool {
    if old.abs() < 2. {
        return false;
    }
    let d = f64::from(old) - low_bit(old);
    let mut central = false;
    for i in 0..2 {
        let w = precision[i];
        if !w.is_finite() || w <= 0. {
            return false;
        }
        let delta = (errors[i] / (q * w) - d).abs();
        if !delta.is_finite() || delta >= 1. {
            return false;
        }
        central |= w >= 0.5 && delta <= 0.25;
    }
    central
}

fn low_bit(value: f32) -> f64 {
    ((value.abs() as i64) ^ 1) as f64 * f64::from(value.signum())
}

fn possible(value: f32, q: f64, prediction: surface_fit::Prediction) -> bool {
    if value.abs() < 2. {
        return false;
    }
    let candidate = low_bit(value);
    let mass = |v| normal::log_probability(v, q, prediction.mean, prediction.sd);
    let new = mass(candidate);
    new > 0.99f64.ln() && new - mass(f64::from(value)) >= 128f64.ln()
}

pub(in crate::jpeg) fn second(
    r: &Repairer,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    let geo = r.geo();
    let (at, bit) = prior;
    if bit >= 8
        || geo.ncomp != 1
        || r.ns != 1
        || r.d.hdr().ri != 0
        || !byte_repair::complete(r)
        || !(48..=128).contains(&geo.x)
        || !(48..=128).contains(&geo.y)
        || r.d.n > 128
        || r.data.len() > 512 << 10
        || r.d.ac.len() < 6 * r.d.n
        || r.d.ac.len() > 32 * r.d.n
        || [0, 1, 2, 8, 9, 16].iter().any(|&k| r.qt[0][k] > 2.)
        || original.len() != r.data.len()
        || bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0
        || edit_vote::consistency(r) != Some(true)
    {
        return None;
    }
    let count = r.d.eoi?.checked_sub(r.d.start)?.checked_mul(8)?;
    if count > 32768 || tries.checked_add(count as i64 + 3)? > r.max_tries {
        return None;
    }
    let prior_g = containing_block(r, at, bit)?;
    let mut received = r.data.as_ref().clone();
    received[at] ^= 128 >> bit;
    if received != original || r.data[at] == 255 || received[at] == 255 {
        return None;
    }
    *tries += 1;
    let source = Repairer::from_shared(received, r.sh.clone(), false);
    if !byte_repair::complete(&source)
        || source.d.blk_pos != r.d.blk_pos
        || source.d.dc != r.d.dc
        || bit_consensus::amplitudes(&source, at)? & (128 >> bit) != 0
    {
        return None;
    }
    let blocks = r.d.coef_array();
    let old = source.d.coef_array();
    if old[..prior_g] != blocks[..prior_g]
        || old[prior_g + 1..] != blocks[prior_g + 1..]
        || (1..64)
            .filter(|&k| old[prior_g][k] != blocks[prior_g][k])
            .count()
            < 4
        || motifs::encode(&source, &old)? != original
    {
        return None;
    }
    let grid = Grid::fit(r, &blocks, Omit::None, Some(prior_g))?;
    let nx = grid.x.cols.len().checked_sub(2)?;
    let ny = grid.y.cols.len().checked_sub(2)?;
    let mut eligible = Vec::new();
    for (g, block) in blocks.iter().enumerate() {
        if g / geo.mcux == prior_g / geo.mcux
            || g % geo.mcux == prior_g % geo.mcux
            || g % geo.mcux >= geo.x / 8
            || g / geo.mcux >= geo.y / 8
        {
            continue;
        }
        let e = &grid.errors[g];
        for k in 1..64 {
            if supported(
                [e.x[k], e.y[k]],
                grid.precision(g, k),
                block[k],
                f64::from(r.qt[0][k]),
            ) {
                eligible.push((g, k));
            }
        }
    }
    if eligible.is_empty() {
        return None;
    }
    let a = surface_fit::fit(r, nx, ny, false, None)?;
    if !eligible
        .iter()
        .any(|&(g, k)| possible(blocks[g][k], f64::from(r.qt[0][k]), a[64 * g + k]))
    {
        return None;
    }
    let b = surface_fit::fit(r, nx, ny, true, Some(prior_g))?;
    let ranks = readings::rank(r, [&a, &b], Some(prior), tries)?;
    let p = ranks[0].best;
    if (p.offset, p.bit) != (ranks[1].best.offset, ranks[1].best.bit)
        || !eligible.contains(&(p.g, p.k))
    {
        return None;
    }
    let k = p.k;
    let j = p.g * 64 + k;
    let q = f64::from(r.qt[0][k]);
    if !confirms(&ranks[0], a[j], q)
        || !confirms(&ranks[1], b[j], q)
        || (blocks[p.g][k] - p.value as f32).abs() != 1.
        || blocks[p.g][k] * p.value as f32 <= 0.
    {
        return None;
    }
    let change = edit_review::Change {
        g: p.g,
        k,
        value: p.value as f32,
    };
    let fix = edit_review::replay(r, blocks, change, false, tries)?;
    if (fix.offset, fix.bit) != (p.offset, p.bit) || *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let restored = Repairer::from_shared(fix.bytes.clone(), r.sh.clone(), false);
    if edit_vote::consistency(&restored) != Some(true) || feasible::conflicts(&restored, p.g) {
        return None;
    }
    Some(fix)
}
