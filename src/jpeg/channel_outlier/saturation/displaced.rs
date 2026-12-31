use super::*;
use crate::jpeg::{byte_restarts, normal::log_probability};

pub(in crate::jpeg) mod amplitude;
mod intervals;
mod nominate;
mod options;
mod screen;
mod surface;

type Row = [f64; 64];

struct Surface {
    mean: Row,
    cov: Vec<Row>,
    loading: f64,
    center: Row,
    gamma: f64,
    scatter: f64,
}

pub(in crate::jpeg) const REASON: &str =
    "color limits and the joint likelihood of the block identify a displaced red chroma code";

fn disputed(a: &Block, b: &Block) -> Option<usize> {
    let mut differing = (0..64).filter(|&k| a[k] != b[k]);
    let k = differing.next()?;
    (differing.next().is_none() && k != 0 && a[k] * b[k] == -2.).then_some(k)
}

fn supported(values: [f64; 2], step: f64, stats: (f64, f64, f64, f64)) -> Option<usize> {
    let (mean, sd, prior, prior_sd) = stats;
    if ![mean, sd, prior, prior_sd].iter().all(|v| v.is_finite()) || !(sd > 0. && sd < prior_sd) {
        return None;
    }
    let gain = |mu: f64, width: f64| {
        log_probability(values[1], step, mu, width) - log_probability(values[0], step, mu, width)
    };
    let odds = gain(mean, sd);
    let added = odds - gain(prior, prior_sd);
    if !odds.is_finite()
        || !added.is_finite()
        || odds.abs() <= 0.5
        || odds.signum() * added <= 2f64.ln()
    {
        return None;
    }
    let choice = usize::from(odds > 0.);
    let value = values[choice];
    let center = value * step - value.signum() / 16.;
    ((center - mean).abs() < 0.5 * step).then_some(choice)
}

fn replay(
    r: &Repairer,
    blocks: &[Block],
    m: usize,
    choice: &nominate::Choice,
    tries: &mut i64,
) -> Option<Vec<u8>> {
    let (at, bit) = choice.bit;
    let g = 3 * m + 2;
    if *tries >= r.max_tries
        || bit >= 8
        || r.data.get(at) == Some(&255)
        || containing_block(r, at, bit) != Some(g)
        || bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0
    {
        return None;
    }
    let mut raw = r.data.as_ref().clone();
    raw[at] ^= 128 >> bit;
    let mut expected = blocks.to_vec();
    expected[g] = choice.cr;
    if raw[at] == 255 || motifs::encode(r, &expected)? != raw {
        return None;
    }
    *tries += 1;
    let test = Repairer::from_shared(raw.clone(), r.sh.clone(), false);
    if !byte_repair::complete(&test)
        || test.d.blk_pos != r.d.blk_pos
        || test.d.dc != r.d.dc
        || test.d.coef_array() != expected
        || test.first_conflict().is_some()
        || edit_vote::contradiction(&test)
        || edit_vote::consistency(&test) != Some(true)
        || (0..test.d.n).any(|i| feasible::conflicts(&test, i))
    {
        return None;
    }
    Some(raw)
}

fn choose(r: &Repairer, omit: Option<usize>, tries: &mut i64) -> Option<Correction> {
    if r.ns != 3
        || !layout(r, *tries)
        || r.d.n > 180
        || r.geo().x.max(r.geo().y) > 128
        || r.d.hdr().ri > 12
        || r.d.iv.len() != r.d.n.div_ceil(r.d.hdr().ri)
        || tries.checked_add(2)? > r.max_tries
    {
        return None;
    }
    let noise = Noise::new(&r.qt);
    let cells = sites(r);
    let s = nominate::locate(r, &noise, &cells)?;
    if omit == Some(s.interval) || edit_vote::consistency(r) != Some(true) {
        return None;
    }
    let train: Vec<_> = cells
        .iter()
        .copied()
        .filter(|site| site.interval != s.interval && Some(site.interval) != omit)
        .collect();
    let blocks = r.d.coef_array();
    if motifs::encode(r, &blocks)? != *r.data {
        return None;
    }
    let coef: Vec<Block> = blocks
        .iter()
        .enumerate()
        .map(|(g, b)| std::array::from_fn(|k| b[k] * r.qt[g % 3][k]))
        .collect();
    let fits = models(&noise, &coef, &train, None)?;
    let options = nominate::choices(r, s, &noise, &fits, &blocks, tries)?;
    if options.is_empty() || !options.iter().any(|o| o.eligible) {
        return None;
    }
    let (x, y) = field::training_basis(r, &noise, &coef, &train)?;
    let start = 3 * s.m;
    let received: [Block; 3] = std::array::from_fn(|c| coef[start + c]);
    let variants: Vec<[Block; 3]> = options
        .iter()
        .map(|v| {
            let mut tile = received;
            tile[2] = std::array::from_fn(|k| v.cr[k] * r.qt[2][k]);
            tile
        })
        .collect();
    let mut winner = None;
    let mut close = None;
    for (side, fit) in fits.iter().enumerate() {
        let plane = fit.plane;
        let trend = std::array::from_fn(|k| dot(plane.tilt, noise.coord(s, k)));
        for model in surface::fit(r, &noise, &coef, &train, s, plane, side, &x, &y)? {
            let score = |tile: &[Block; 3]| intervals::evidence(&model, plane, trend, tile, &r.qt);
            let mut values = Vec::with_capacity(options.len());
            for tile in &variants {
                values.push(score(tile)?);
            }
            let (i, rival) = leading(&values, score(&received)?)?;
            if !options[i].eligible || winner.replace(i).is_some_and(|j| j != i) {
                return None;
            }
            if let Some(j) = rival {
                let (a, b) = (options[i], options[j]);
                if !b.eligible || a.bit.0 != b.bit.0 || close.replace(j).is_some_and(|p| p != j) {
                    return None;
                }
                let k = disputed(&a.cr, &b.cr)?;
                if k / 8 + k % 8 < 6 || received[0][k] != 0. || received[1][k] != 0. {
                    return None;
                }
                let mut withheld = variants[i];
                withheld[2][k] = 0.;
                let fit = intervals::prediction(&model, plane, trend, &withheld, &r.qt, k)?;
                if supported(
                    [f64::from(a.cr[k]), f64::from(b.cr[k])],
                    f64::from(r.qt[2][k]),
                    fit,
                )? != 0
                {
                    return None;
                }
            }
        }
    }
    if let Some(j) = close {
        replay(r, &blocks, s.m, &options[j], tries)?;
    }
    let pick = options[winner?];
    let bytes = replay(r, &blocks, s.m, &pick, tries)?;
    Some(Correction {
        bytes,
        offset: pick.bit.0,
        bit: pick.bit.1,
    })
}

fn leading(scores: &[f64], baseline: f64) -> Option<(usize, Option<usize>)> {
    if !baseline.is_finite() || scores.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let (i, &best) = scores
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))?;
    if best - baseline < 16. {
        return None;
    }
    let mut close = None;
    for (j, &score) in scores.iter().enumerate() {
        if i == j {
            continue;
        }
        let lead = best - score;
        if lead <= 0.5 || (lead < 100f64.ln() && close.replace(j).is_some()) {
            return None;
        }
    }
    Some((i, close))
}

pub(in crate::jpeg) fn single(r: &Repairer, tries: &mut i64) -> Option<Correction> {
    choose(r, None, tries)
}

pub(in crate::jpeg) fn revisit(
    r: &Repairer,
    original: &[u8],
    prior: Flip,
    tries: &mut i64,
) -> Option<Correction> {
    let (at, bit) = prior;
    if r.ns != 3
        || !layout(r, *tries)
        || bit >= 8
        || at >= original.len()
        || original.len() != r.data.len()
        || *tries >= r.max_tries
        || original[at] == 255
        || r.data[at] == 255
    {
        return None;
    }
    let mut data = r.data.as_ref().clone();
    data[at] ^= 128 >> bit;
    if data != original {
        return None;
    }
    let interval = containing_block(r, at, bit)? / 3 / r.d.hdr().ri;
    let fix = choose(r, Some(interval), tries)?;
    if fix.offset == at || *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let received = Repairer::from_shared(data, r.sh.clone(), false);
    if received.d.valid
        || !received.d.bogus.is_empty()
        || received.d.iv.len() != r.d.iv.len()
        || byte_restarts::valid_with_fill(original, &r.sh)
    {
        return None;
    }
    let mut invalid = received.d.iv.iter().enumerate().filter(|(_, v)| !v.valid);
    if invalid.next()?.0 != interval || invalid.next().is_some() {
        return None;
    }
    Some(fix)
}
