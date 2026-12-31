use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair,
    channel_outlier::Model,
    edge_extension::containing_block,
    edit_review::{self, Change},
    feasible,
    scan::Block,
    Repairer,
};

fn conditional(blocks: &[Block], cells: &[usize], k: usize, active: usize, x: f64) -> Option<f64> {
    let mut xx = 0.;
    let mut xy = 0.;
    let mut yy = 0.;
    let mut signs = [0usize; 2];
    let mut quiet = 0;
    let mut measured = Vec::new();
    for &m in cells {
        if blocks[m * 3 + 3 - active][k] != 0. {
            continue;
        }
        quiet += 1;
        let a = f64::from(blocks[m * 3 + active][k]);
        let b = f64::from(blocks[m * 3][k]);
        measured.push((a, b));
        if a != 0. {
            signs[usize::from(a > 0.)] += 1;
        }
        xx += a * a;
        xy += a * b;
        yy += b * b;
    }
    if quiet < 20
        || quiet * 10 < cells.len() * 9
        || signs.iter().any(|&count| count < 4)
        || signs.iter().sum::<usize>() < 12
        || xx <= 0.
        || yy <= 0.
        || xy * xy < 0.81 * xx * yy
    {
        return None;
    }
    let slope = xy / xx;
    let value = slope * x;
    if value.abs() < 1.75
        || (value - value.round()).abs() > 0.35
        || measured.iter().any(|&(a, b)| (slope * a - b).abs() > 1.25)
        || !measured.iter().any(|&(a, b)| a == x && b == value.round())
    {
        return None;
    }
    Some(value)
}

struct Fold {
    model: Model,
    value: f64,
}

fn residual(model: &Model, tile: &[Block], k: usize) -> f64 {
    model.weights[k]
        .iter()
        .zip(tile)
        .map(|(w, b)| w * f64::from(b[k]))
        .sum::<f64>()
        - model.bias[k]
}

fn fold(
    blocks: &[Block],
    qt: &[Block],
    m: usize,
    k: usize,
    active: usize,
    cells: &[usize],
) -> Option<Fold> {
    let model = Model::fit(blocks, qt, cells.iter().copied())?;
    let tile = &blocks[m * 3..m * 3 + 3];
    let (peak, key) = model.peak(tile);
    if key != k || peak < 4. {
        return None;
    }
    let value = conditional(blocks, cells, k, active, f64::from(tile[active][k]))?;
    let y = f64::from(tile[0][k]);
    if y * value >= 0. || (y - value).abs() < 3.5 {
        return None;
    }
    let fixed = residual(&model, tile, k) + (value.round() - y) * model.weights[k][0];
    if fixed.abs() > model.radius[k] {
        return None;
    }
    Some(Fold { model, value })
}

fn gain(model: &Model, tile: &[Block], c: usize, replacement: &Block) -> f64 {
    let mut total = 0.;
    for k in 1..64 {
        if replacement[k] == tile[c][k] {
            continue;
        }
        let w = model.weights[k];
        let before = residual(model, tile, k);
        let delta = w[c] * f64::from(replacement[k] - tile[c][k]);
        let variance = 1. + w.iter().map(|v| v * v).sum::<f64>() / 12.;
        total -= delta * (2. * before + delta) / variance;
    }
    total
}

fn unique(
    r: &mut Repairer,
    blocks: &[Block],
    folds: &[Fold; 2],
    change: Change,
    tries: &mut i64,
) -> Option<()> {
    let m = change.g / 3;
    let tile = &blocks[m * 3..m * 3 + 3];
    let mut expected = tile[0];
    expected[change.k] = change.value;
    let improvement = folds.each_ref().map(|f| gain(&f.model, tile, 0, &expected));
    if improvement.iter().any(|&d| d < 16.) {
        return None;
    }
    r.blkpos_init();
    let mut work = 4096i64;
    let mut found = false;
    for c in 0..3 {
        let g = change.g + c;
        let len = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
        work = work.checked_sub(len)?;
        if len <= 0 || work < 0 || tries.checked_add(len)? > r.max_tries {
            return None;
        }
        let (_, options, n) = r.aligned_ac_options(g, r.raw_index());
        *tries += n;
        for b in options {
            if c == 0 && b == expected {
                if found {
                    return None;
                }
                found = true;
            } else if folds
                .iter()
                .enumerate()
                .any(|(i, f)| gain(&f.model, tile, c, &b) >= improvement[i] - 2.)
            {
                return None;
            }
        }
    }
    found.then_some(())
}

pub(super) fn second(
    r: &mut Repairer,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    let geo = r.geo();
    let hdr = r.d.hdr();
    if *tries >= r.max_tries
        || !byte_repair::complete(r)
        || r.ns != 3
        || geo.hv != [(1, 1); 3]
        || !(48..=384).contains(&r.d.n)
        || !(1..=16).contains(&hdr.ri)
        || r.d.iv.len() < 8
        || r.data.len() > 2 << 20
        || r.d.buf.len() > 32768
        || r.d.ac.len() < 6 * r.d.n
        || !hdr.allow_ycbcr
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.qt.iter().flatten().any(|v| !(1.0..=255.).contains(v))
    {
        return None;
    }
    let (at, bit) = prior;
    let held = containing_block(r, at, bit)? / 3 / hdr.ri;
    if r.data.len() != original.len()
        || original[at] == 255
        || r.data[at] == 255
        || original[at - 1] == 255
        || r.data[at] ^ original[at] != 128 >> bit
        || r.data[..at] != original[..at]
        || r.data[at + 1..] != original[at + 1..]
    {
        return None;
    }
    let full = (0..r.d.n).filter(|&m| m % geo.mcux < geo.x / 8 && m / geo.mcux < geo.y / 8);
    let training = full.clone().filter(|&m| m / hdr.ri != held);
    let blocks = r.d.coef_array();
    let coarse = Model::fit(&blocks, &r.qt, training.clone())?;
    let tile = |m: usize| &blocks[3 * m..3 * m + 3];
    let mut candidate = None;
    for m in full.clone() {
        let (peak, k) = coarse.peak(tile(m));
        if peak <= 1.5 {
            continue;
        }
        if peak < 4.
            || m / hdr.ri == held
            || k < 9
            || k % 8 == 0
            || candidate.replace((m, k)).is_some()
        {
            return None;
        }
    }
    let (m, k) = candidate?;
    let active = match (tile(m)[1][k] != 0., tile(m)[2][k] != 0.) {
        (true, false) => 1,
        (false, true) => 2,
        _ => return None,
    };
    let learn = |side| {
        let cells: Vec<_> = training
            .clone()
            .filter(|&j| j / hdr.ri != m / hdr.ri && j / geo.mcux % 2 == side)
            .collect();
        fold(&blocks, &r.qt, m, k, active, &cells)
    };
    let folds = [learn(0)?, learn(1)?];
    if folds[0].value.round() != folds[1].value.round()
        || (folds[0].value - folds[1].value).abs() > 0.4
    {
        return None;
    }
    for c in 1..3 {
        let a = folds[0].model.weights[k][c];
        let b = folds[1].model.weights[k][c];
        if (a - b).abs() > 0.1 * a.abs().min(b.abs()) {
            return None;
        }
    }
    let change = Change {
        g: m * 3,
        k,
        value: folds[0].value.round() as f32,
    };
    for f in &folds {
        for j in full.clone() {
            let mut t = [tile(j)[0], tile(j)[1], tile(j)[2]];
            if j == m {
                t[0][k] = change.value;
            }
            if f.model.peak(&t).0 > 1.5 {
                return None;
            }
        }
    }
    unique(r, &blocks, &folds, change, tries)?;
    let result = edit_review::replay(r, blocks, change, false, tries)?;
    if result.offset == at || *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let fixed = Repairer::from_shared(result.bytes.clone(), r.sh.clone(), false);
    if (0..r.d.n).any(|j| feasible::conflicts(&fixed, j))
        || byte_evidence::score_range(&fixed, m, m + 1)?
            > byte_evidence::score_range(r, m, m + 1)? + byte_evidence::MIN_MARGIN / 8.
    {
        return None;
    }
    Some(result)
}
