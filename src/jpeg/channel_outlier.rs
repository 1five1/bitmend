use super::{
    ac_repeat::Correction, byte_evidence, byte_repair, edge_extension::containing_block, edit_vote,
    feasible, motifs, scan::Block, Repairer,
};

pub(super) mod interval;
pub(super) mod isolated;
pub(super) mod saturation;

pub(super) struct Model {
    pub(super) weights: [[f64; 3]; 64],
    pub(super) bias: [f64; 64],
    pub(super) radius: [f64; 64],
}

fn axial(k: usize) -> bool {
    k < 8 || k % 8 == 0
}

impl Model {
    pub(super) fn fit(
        blocks: &[Block],
        q: &[Block],
        sites: impl Iterator<Item = usize>,
    ) -> Option<Self> {
        let (mut aa, mut ab, mut bb, mut ay, mut by) = (0., 0., 0., 0., 0.);
        let mut sums = [[0.; 3]; 64];
        let mut count = 0;
        let mut support = [0; 2];
        for m in sites {
            let group = &blocks[3 * m..3 * m + 3];
            let mut seen = [false; 2];
            count += 1;
            for k in 1..64 {
                if axial(k) {
                    for c in 0..3 {
                        sums[k][c] += f64::from(group[c][k]);
                    }
                    continue;
                }
                let y = f64::from(group[0][k]);
                let a = f64::from(group[1][k] * q[1][k]) / f64::from(q[0][k]);
                let b = f64::from(group[2][k] * q[2][k]) / f64::from(q[0][k]);
                aa += a * a;
                bb += b * b;
                ab += a * b;
                ay += a * y;
                by += b * y;
                seen[0] |= a != 0. && y != 0.;
                seen[1] |= b != 0. && y != 0.;
            }
            for c in 0..2 {
                support[c] += usize::from(seen[c]);
            }
        }
        let det = aa * bb - ab * ab;
        let n = count as f64;
        if count < 16 || support.iter().any(|&s| s < 12) || det <= 0.15 * aa * bb {
            return None;
        }
        let a = (bb * ay - ab * by) / det;
        let b = (aa * by - ab * ay) / det;
        if ![a, b].iter().all(|x| (0.02..=2.).contains(&x.abs()))
            || a * a * det < 4. * bb * n
            || b * b * det < 4. * aa * n
        {
            return None;
        }
        let weights = std::array::from_fn(|k| {
            [
                f64::from(q[0][k]),
                -a * f64::from(q[1][k]),
                -b * f64::from(q[2][k]),
            ]
        });
        let bias =
            std::array::from_fn(|k| (0..3).map(|i| sums[k][i] * weights[k][i]).sum::<f64>() / n);
        let radius = weights.map(|w| 0.5 * w.into_iter().map(f64::abs).sum::<f64>());
        Some(Self {
            weights,
            bias,
            radius,
        })
    }

    pub(super) fn peak(&self, group: &[Block]) -> (f64, usize) {
        let mut best = (0., 0);
        for k in 1..64 {
            let w = self.weights[k];
            let e = (w[0] * f64::from(group[0][k])
                + w[1] * f64::from(group[1][k])
                + w[2] * f64::from(group[2][k])
                - self.bias[k])
                .abs()
                - self.radius[k];
            if e > best.0 {
                best = (e, k);
            }
        }
        best
    }
}

fn eligible(r: &Repairer, tries: i64) -> bool {
    let geo = r.geo();
    let hdr = r.d.hdr();
    if tries >= r.max_tries
        || !byte_repair::complete(r)
        || geo.hv != [(1, 1); 3]
        || !(48..=384).contains(&r.d.n)
        || !(1..=16).contains(&hdr.ri)
        || r.d.iv.len() < 8
        || r.d.buf.len() > 32768
        || r.data.len() > 2 << 20
        || r.d.ac.len() < 6 * r.d.n
        || !hdr.allow_ycbcr
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.qt.iter().flatten().any(|v| !(1.0..=255.).contains(v))
    {
        return false;
    }
    true
}

pub(super) fn repair(
    r: &mut Repairer,
    prior: Option<(usize, u8)>,
    tries: &mut i64,
) -> Option<Correction> {
    let (at, bit) = prior?;
    if !eligible(r, *tries) {
        return None;
    }
    let geo = r.geo();
    let hdr = r.d.hdr();
    let prior_m = containing_block(r, at, bit)? / 3;
    let width = geo.mcux;
    let full = (0..r.d.n).filter(|&m| m % width < geo.x / 8 && m / width < geo.y / 8);
    let held = prior_m / hdr.ri;
    let blocks = r.d.coef_array();
    let group = |m: usize| &blocks[m * 3..m * 3 + 3];
    let training = full.clone().filter(|&m| m / hdr.ri != held);
    let first = Model::fit(&blocks, &r.qt, training.clone())?;
    let mut suspect = None;
    for m in full.clone() {
        let (peak, k) = first.peak(group(m));
        if peak > 3. && (peak < 4. || suspect.replace((m, k)).is_some()) {
            return None;
        }
    }
    let (m, k) = suspect?;
    if m / hdr.ri == held && m >= prior_m {
        return None;
    }
    let fold = |side: usize| {
        Model::fit(
            &blocks,
            &r.qt,
            training
                .clone()
                .filter(|&i| i / hdr.ri != m / hdr.ri && i / width % 2 == side),
        )
    };
    let models = [fold(0)?, fold(1)?];
    for c in 1..3 {
        let a = models[0].weights[k][c];
        let b = models[1].weights[k][c];
        if (a - b).abs() > 0.1 * a.abs().min(b.abs()) {
            return None;
        }
    }
    let mut limits = [0.; 2];
    for (i, model) in models.iter().enumerate() {
        let (peak, key) = model.peak(group(m));
        if key != k || peak < 4. {
            return None;
        }
        let background = full
            .clone()
            .filter(|&j| j != m)
            .map(|j| model.peak(group(j)).0)
            .fold(0., f64::max);
        if background > 2.5 || peak < 3. * background {
            return None;
        }
        limits[i] = training
            .clone()
            .filter(|&j| j / hdr.ri != m / hdr.ri)
            .map(|j| model.peak(group(j)).0)
            .fold(0.75, f64::max);
    }
    r.blkpos_init();
    let mut choice = None;
    let mut budget = 4096i64;
    for c in 0..3 {
        let g = m * 3 + c;
        let count = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
        budget = budget.checked_sub(count)?;
        if count <= 0 || budget < 0 || tries.checked_add(count)? > r.max_tries {
            return None;
        }
        let (where_, options, n) = r.aligned_ac_options(g, r.raw_index());
        *tries += n;
        if *tries > r.max_tries {
            return None;
        }
        let mut trial = [blocks[m * 3], blocks[m * 3 + 1], blocks[m * 3 + 2]];
        for ((offset, shift), b) in where_.into_iter().zip(options) {
            trial[c] = b;
            if models
                .iter()
                .zip(limits)
                .all(|(model, limit)| model.peak(&trial).0 <= limit)
            {
                if choice.replace((offset, shift, g, b)).is_some() {
                    return None;
                }
            }
        }
    }
    let (offset, bit, g, b) = choice?;
    if offset == at
        || b[k] == 0.
        || b[k] == blocks[g][k]
        || (0..3).all(|s| s == g % 3 || group(m)[s][k] == 0.)
        || r.data[offset] == 255
        || r.data[offset] ^ (128 >> bit) == 255
        || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let fixed = byte_repair::decode(&bytes).ok()??;
    let mut expected = blocks;
    expected[g] = b;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.coef_array() != expected
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..fixed.d.n).any(|j| feasible::conflicts(&fixed, j))
        || motifs::encode(&fixed, &expected)? != bytes
    {
        return None;
    }
    let gain =
        byte_evidence::score_range(r, m, m + 1)? - byte_evidence::score_range(&fixed, m, m + 1)?;
    if !gain.is_finite() || gain <= 0. {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}
