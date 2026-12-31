use super::{eligible, full, models, sites, verified, Palette};
use crate::jpeg::{
    ac_repeat::Correction,
    bit_consensus,
    edge_extension::containing_block,
    motifs,
    scan::{idct_block, Block},
    Repairer,
};

fn band(p: &Block, palette: Palette) -> Option<bool> {
    let mid = (palette.low + palette.high) * 0.5;
    let upper = f64::from(p[0]) > mid;
    p.iter()
        .all(|&v| (f64::from(v) > mid) == upper)
        .then_some(upper)
}

fn loss(p: &Block, palette: Palette) -> f64 {
    p.iter().map(|&v| palette.loss(f64::from(v))).sum::<f64>() / 64.
}

fn locate(r: &Repairer) -> Option<usize> {
    let pilot = Palette::fit(r, sites(r, &[], None))?;
    let (mut top, mut next) = (0., 0f64);
    let mut suspect = None;
    let mut count = 0;
    for m in sites(r, &[], None) {
        let p = &r.pix[(m + 1) * r.ns - 1];
        if band(p, pilot).is_none() {
            continue;
        }
        count += 1;
        let e = loss(p, pilot);
        if e > top {
            next = top;
            top = e;
            suspect = Some(m);
        } else {
            next = next.max(e);
        }
    }
    (count >= 16 && top > 0.03 * pilot.gap2() && top > 1.5 * next).then_some(suspect?)
}

struct Spectrum {
    weight: [f64; 64],
}

impl Spectrum {
    fn learn(r: &Repairer, b: &[Block], omit: &[usize]) -> Option<Self> {
        let fit = Palette::fit(r, sites(r, omit, None))?;
        let mid = 0.5 * (fit.low + fit.high);
        let mut power = [0.; 64];
        let mut n = 0usize;
        for m in sites(r, omit, None) {
            let g = (m + 1) * r.ns - 1;
            let low = r.pix[g].iter().filter(|&&v| f64::from(v) < mid).count();
            if (3..=61).contains(&low) {
                continue;
            }
            for k in 1..64 {
                power[k] += f64::from(b[g][k]).powi(2);
            }
            n += 1;
        }
        if n < 16 || power[1..].iter().filter(|&&e| e > 0.).count() < 12 {
            return None;
        }
        Some(Self {
            weight: power.map(|p| 1. / (p / n as f64).max(0.25)),
        })
    }

    fn measure(&self, b: &Block) -> (f64, f64) {
        let (mut energy, mut peak) = (0., 0f64);
        for k in 1..64 {
            let score = f64::from(b[k]).powi(2) * self.weight[k];
            energy += score;
            peak = peak.max(score);
        }
        (energy, peak)
    }
}

struct Context<'a> {
    spectrum: Spectrum,
    levels: [Palette; 2],
    edges: [&'a Block; 4],
}

#[derive(Clone, Copy)]
struct Cost {
    energy: f64,
    peak: f64,
    levels: [f64; 2],
    seam: f64,
}

impl Context<'_> {
    fn score(&self, block: &Block, p: &Block) -> Cost {
        let (energy, peak) = self.spectrum.measure(block);
        let [left, right, above, below] = self.edges;
        let mut seam = 0.;
        for i in 0..8 {
            for (a, b) in [
                (p[i * 8], left[i * 8 + 7]),
                (p[i * 8 + 7], right[i * 8]),
                (p[i], above[56 + i]),
                (p[56 + i], below[i]),
            ] {
                seam += (f64::from(a) - f64::from(b)).powi(2);
            }
        }
        Cost {
            energy,
            peak,
            levels: self.levels.map(|f| loss(p, f)),
            seam,
        }
    }
}

fn select(before: Cost, options: &[Cost]) -> Option<usize> {
    let (j, win) = options
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| a.energy.total_cmp(&b.energy))?;
    if before.peak < 25.
        || win.peak > 9.
        || 4. * win.peak >= before.peak
        || 2. * win.energy >= before.energy
        || 2. * win.seam >= before.seam
        || (0..2).any(|s| 2. * win.levels[s] >= before.levels[s])
    {
        return None;
    }
    for (i, other) in options.iter().enumerate() {
        if i != j
            && (other.energy <= 1.06 * win.energy
                || other.seam <= 1.03 * win.seam
                || (0..2).any(|s| other.levels[s] <= 1.10 * win.levels[s]))
        {
            return None;
        }
    }
    Some(j)
}

pub(in crate::jpeg) fn repair(r: &mut Repairer, tries: &mut i64) -> Option<Correction> {
    if !eligible(r, *tries) || r.qt.iter().flatten().any(|q| !(1.0..=255.).contains(q)) {
        return None;
    }
    let m = locate(r)?;
    let w = r.geo().mcux;
    if m < w || m % w == 0 || m % w + 1 >= w || m + w >= r.d.n {
        return None;
    }
    let adjacent = [m - 1, m + 1, m - w, m + w];
    if !adjacent.iter().all(|&j| full(r, j)) {
        return None;
    }
    let omit = [m / r.d.hdr().ri];
    let levels = models(r, &omit)?;
    let g = (m + 1) * r.ns - 1;
    let phase = band(&r.pix[g], levels[0])?;
    if band(&r.pix[g], levels[1]) != Some(phase) {
        return None;
    }
    let length = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
    if !(1..=768).contains(&length) || tries.checked_add(length + 1)? > r.max_tries {
        return None;
    }
    let mut all = r.d.coef_array();
    let spectrum = Spectrum::learn(r, &all, &omit)?;
    let (energy, peak) = spectrum.measure(&all[g]);
    if peak < 25. || energy < 48. {
        return None;
    }
    let mut count = 0;
    let mut upper = [0f64; 2];
    for j in sites(r, &omit, None) {
        let p = (j + 1) * r.ns - 1;
        if band(&r.pix[p], levels[0]).is_none() || band(&r.pix[p], levels[1]).is_none() {
            continue;
        }
        let (total, spike) = spectrum.measure(&all[p]);
        if 2. * spike >= peak || total * 1.25 >= energy {
            return None;
        }
        for i in 0..2 {
            upper[i] = upper[i].max(loss(&r.pix[p], levels[i]));
        }
        count += 1;
    }
    if count < 12 || (0..2).any(|i| loss(&r.pix[g], levels[i]) < 1.4 * upper[i]) {
        return None;
    }
    r.blkpos_init();
    let (positions, options, cost) = r.aligned_ac_options(g, r.raw_index());
    *tries += cost;
    if *tries >= r.max_tries || positions.len() != options.len() {
        return None;
    }
    let ctx = Context {
        spectrum,
        levels,
        edges: adjacent.map(|j| &r.pix[(j + 1) * r.ns - 1]),
    };
    let before = ctx.score(&all[g], &r.pix[g]);
    let costs: Vec<_> = options
        .iter()
        .map(|b| ctx.score(b, &idct_block(b, &r.qt[2])))
        .collect();
    let pick = select(before, &costs)?;
    let (offset, bit) = positions[pick];
    let b = options[pick];
    let pixels = idct_block(&b, &r.qt[2]);
    let mask = 128 >> bit;
    if (0..2).any(|i| band(&pixels, levels[i]) != Some(phase) || costs[pick].levels[i] > upper[i])
        || b[0] != all[g][0]
        || (1..64).filter(|&k| b[k] != all[g][k]).count() < 6
        || (1..64).filter(|&k| b[k] != 0.).count() < 4
        || r.data[offset] == 255
        || r.data[offset] ^ mask == 255
        || containing_block(r, offset, bit) != Some(g)
        || bit_consensus::amplitudes(r, offset)? & mask != 0
        || motifs::encode(r, &all)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    *tries += 1;
    all[g] = b;
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= mask;
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !verified(&fixed) || fixed.d.blk_pos != r.d.blk_pos || fixed.d.coef_array() != all {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}
