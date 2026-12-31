use super::{
    bit_consensus, byte_repair,
    driver::Verified,
    edit_vote, motifs,
    scan::{idct_block, Block},
    Repairer,
};

mod overlap;
pub(in crate::jpeg) mod texture;

struct Spectrum {
    weight: [f64; 64],
}
impl Spectrum {
    fn fit(blocks: &[Block], indices: impl Iterator<Item = usize>) -> Option<Self> {
        let mut energy = [0.; 64];
        let mut n = 0;
        for g in indices {
            n += 1;
            for (k, &v) in blocks[g].iter().enumerate().skip(1) {
                energy[k] += f64::from(v).powi(2);
            }
        }
        if n < 24 || energy[1..].iter().filter(|&&v| v >= 0.1 * n as f64).count() < 32 {
            return None;
        }
        let weight = energy.map(|v| 1. / (v / n as f64).max(0.25));
        Some(Self { weight })
    }
    fn cost(&self, b: &Block) -> (f64, f64) {
        let mut peak = 0f64;
        let mut total = 0.;
        for (k, &v) in b.iter().enumerate().skip(1) {
            let q = f64::from(v).powi(2) * self.weight[k];
            peak = peak.max(q);
            total += q;
        }
        (peak, total)
    }
}

fn locate(blocks: &[Block]) -> Option<Vec<usize>> {
    let mut power = [0.; 64];
    for b in blocks {
        for k in 1..64 {
            power[k] += b[k] * b[k];
        }
    }
    let mut sites = Vec::new();
    for (g, b) in blocks.iter().enumerate() {
        if (1..64).any(|k| {
            let own = b[k] * b[k];
            own >= 49. * ((power[k] - own) / (blocks.len() - 1) as f32).max(0.25)
        }) {
            if sites.len() >= 2 {
                return None;
            }
            sites.push(g);
        }
    }
    (!sites.is_empty()).then_some(sites)
}

fn edges(r: &Repairer, g: usize, t: &Block) -> Option<[f64; 3]> {
    let geo = r.geo();
    let (x, y) = (g % geo.mcux, g / geo.mcux);
    let (w, h) = (geo.x / 8, geo.y / 8);
    if x >= w || y >= h {
        return None;
    }
    let mut cost = [0.; 3];
    let mut count = 0;
    for (ok, stride, begin, advance, other, step) in [
        (x > 0, 1, 0, 8, g.saturating_sub(1), 1),
        (x + 1 < w, 1, 7, 8, g + 1, -1),
        (y > 0, 8, 0, 1, g.saturating_sub(geo.mcux), 8),
        (y + 1 < h, 8, 56, 1, g + geo.mcux, -8),
    ] {
        if !ok {
            continue;
        }
        let adj = &r.pix[other];
        for k in 0..8 {
            let i = begin + advance * k;
            let j = i ^ (7 * stride);
            let jump = f64::from(t[i] - adj[j]);
            let a = f64::from(t[(i as i32 + step) as usize] - t[i]);
            let b = f64::from(adj[j] - adj[(j as i32 - step) as usize]);
            cost[0] += jump * jump;
            cost[1] += (jump - 0.5 * (a + b)).powi(2);
            cost[2] += (a - b).powi(2);
        }
        count += 1;
    }
    (count >= 3).then_some(cost)
}

struct Pick {
    bit: (usize, u8),
    block: Block,
    energy: [f64; 2],
    seam: [f64; 3],
}

fn choose(options: Vec<Pick>, pair: bool) -> Option<Pick> {
    let rank = |p: &Pick| {
        if pair {
            p.seam[0]
        } else {
            p.energy[0] + p.energy[1]
        }
    };
    let best = options.iter().min_by(|a, b| rank(a).total_cmp(&rank(b)))?;
    for other in &options {
        if best.bit == other.bit {
            continue;
        }
        if pair {
            if best.seam[0] * 1.06 >= other.seam[0]
                || best.seam[1] * 1.08 >= other.seam[1]
                || (0..2).any(|i| best.energy[i] > other.energy[i] + 3.)
            {
                return None;
            }
        } else if (0..2).any(|i| best.energy[i] >= other.energy[i])
            || rank(best) + 6. >= rank(other)
            || best.seam[2] * 1.1 >= other.seam[2]
        {
            return None;
        }
    }
    let bit = best.bit;
    options.into_iter().find(|v| v.bit == bit)
}

fn resolve(
    r: &Repairer,
    blocks: &[Block],
    g: usize,
    models: &[Spectrum; 3],
    pair: bool,
    tries: &mut i64,
) -> Option<Pick> {
    let (peak, total) = models[0].cost(&blocks[g]);
    if peak < 49. || total < 96. || (!pair && peak < 81.) {
        return None;
    }
    let before = edges(r, g, &r.pix[g])?;
    let count = r.ac_block_stop(g) - r.d.blk_pos[g];
    if !(1..=768).contains(&count) || tries.checked_add(count)? > r.max_tries {
        return None;
    }
    let (bits, options, n) = r.aligned_ac_options(g, r.raw_index());
    *tries += n;
    if *tries > r.max_tries {
        return None;
    }
    let mut picks = Vec::new();
    for ((at, bit), block) in bits.into_iter().zip(options) {
        if r.data[at] == 255 || r.data[at] ^ (128 >> bit) == 255 || block[0] != blocks[g][0] {
            continue;
        }
        let (high, e) = models[0].cost(&block);
        if high > 30. || e > 88. {
            continue;
        }
        let pixels = idct_block(&block, &r.qt[0]);
        let seam = edges(r, g, &pixels)?;
        let energy = [models[1].cost(&block).1, models[2].cost(&block).1];
        picks.push(Pick {
            bit: (at, bit),
            block,
            energy,
            seam,
        });
    }
    let pick = choose(picks, pair)?;
    let (peak, e) = models[0].cost(&pick.block);
    let (at, bit) = pick.bit;
    if peak > 16.
        || e > 72.
        || total - e < 32.
        || (0..2).any(|i| pick.seam[i] > 0.85 * before[i])
        || (!pair && pick.seam[2] > 0.6 * before[2])
        || (1..64).filter(|&k| blocks[g][k] != pick.block[k]).count() < 8
        || bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0
        || r.impossible_blocks(&[g], &[idct_block(&pick.block, &r.qt[0])])
    {
        return None;
    }
    Some(pick)
}

pub(super) fn disputed(r: &Repairer, g: usize, pool: &[Block], pick: usize) -> bool {
    let step = r.d.hdr().ri;
    if r.ns != 1
        || step == 0
        || r.d.iv.len() < 4
        || !(64..=384).contains(&r.d.n)
        || pool.len() > 768
        || r.d.ac.len() < 12 * r.d.n
        || r.d.ac.len() > 48 * r.d.n
    {
        return false;
    }
    let blocks = r.d.coef_array();
    let sites = (0..blocks.len()).filter(|i| i / step != g / step);
    let Some(a) = Spectrum::fit(&blocks, sites.clone().filter(|i| i / step % 2 == 0)) else {
        return false;
    };
    let Some(b) = Spectrum::fit(&blocks, sites.filter(|i| i / step % 2 == 1)) else {
        return false;
    };
    competing([a, b], pool, pick)
}

fn competing(fits: [Spectrum; 2], pool: &[Block], pick: usize) -> bool {
    let current = &pool[pick];
    let initial = fits.each_ref().map(|f| f.cost(current));
    pool.iter().any(|rival| {
        rival[0] == current[0]
            && fits.iter().enumerate().all(|(j, f)| {
                let (peak, energy) = f.cost(rival);
                energy + 6. < initial[j].1 && peak * 1.5 < initial[j].0 && peak <= 16.
            })
    })
}

pub(super) fn assess(r: &mut Repairer, two: bool, tries: &mut i64) -> Option<Verified> {
    if r.ns != 1
        || r.geo().ncomp != 1
        || !byte_repair::complete(r)
        || r.d.iv.len() < 4
        || !(64..=384).contains(&r.d.n)
        || r.d.buf.len() > 32768
        || r.data.len() > 1 << 20
        || r.d.ac.len() < 12 * r.d.n
        || r.d.ac.len() > 48 * r.d.n
        || *tries >= r.max_tries
        || r.d.hdr().ri == 0
    {
        return None;
    }
    let mut blocks = r.d.coef_array();
    let sites = locate(&blocks)?;
    let pair = sites.len() == 2;
    if pair
        && (!two
            || sites[0] % r.geo().mcux == sites[1] % r.geo().mcux
            || sites[0] / r.geo().mcux == sites[1] / r.geo().mcux)
    {
        return None;
    }
    if edit_vote::consistency(r) != Some(true) {
        return None;
    }
    let keep = (0..blocks.len()).filter(|g| !sites.contains(g));
    let fits = [
        Spectrum::fit(&blocks, keep.clone())?,
        Spectrum::fit(&blocks, keep.clone().filter(|g| g % 2 == 0))?,
        Spectrum::fit(&blocks, keep.clone().filter(|g| g % 2 == 1))?,
    ];
    if keep.clone().any(|g| fits[0].cost(&blocks[g]).0 > 25.) {
        return None;
    }
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    r.blkpos_init();
    if two && !pair {
        let g = sites[0];
        if let Some(evidence) = overlap::identify(r, &blocks, g) {
            if resolve(r, &blocks, g, &fits, false, tries).is_some() {
                return None;
            }
            return overlap::resolve(r, &blocks, g, evidence, tries);
        }
    }
    let mut bytes = r.data.as_ref().clone();
    let mut flips = Vec::new();
    for &g in &sites {
        let pick = resolve(r, &blocks, g, &fits, pair, tries)?;
        let (at, bit) = pick.bit;
        bytes[at] ^= 128 >> bit;
        blocks[g] = pick.block;
        flips.push(pick.bit);
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.coef_array() != blocks
        || fixed.d.dc != r.d.dc
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) != Some(true)
        || edit_vote::contradiction(&fixed)
        || motifs::encode(&fixed, &blocks)? != bytes
    {
        return None;
    }
    Some(Verified {
        bytes,
        flips,
        why: "an isolated code error explains both the frequency outlier and the surrounding seams",
    })
}
