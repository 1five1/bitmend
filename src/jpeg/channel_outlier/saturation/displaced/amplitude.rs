use super::super::*;
use super::{intervals, options, screen, surface, Row, Surface};
use crate::jpeg::{
    driver::Verified,
    edit_review::{self, Change},
    normal::log_probability,
};

type Tile = [Block; 3];

fn inside(bin: f64, step: f64, mean: f64) -> bool {
    let center = bin * step - bin.signum() / 16.;
    if bin == 0. {
        mean.abs() < step * 0.5 - 1. / 16.
    } else {
        (center - mean).abs() < step * 0.5
    }
}

fn predicts(old: f64, new: f64, step: f64, stats: (f64, f64, f64, f64)) -> bool {
    let (mu, sd, _, prior_sd) = stats;
    if !(sd > 0. && sd < prior_sd && inside(new, step, mu)) {
        return false;
    }
    let mass = |v| log_probability(v, step, mu, sd);
    let gain = mass(new) - mass(old);
    gain.is_finite() && gain > 1000f64.ln()
}

struct Fit {
    model: Surface,
    plane: Plane,
    trend: Row,
}

impl Fit {
    fn score(&self, tile: &Tile, q: &[Block]) -> Option<f64> {
        intervals::evidence(&self.model, self.plane, self.trend, tile, q)
    }

    fn coherent(&self, original: &Tile, alternative: &Tile, q: &[Block]) -> Option<bool> {
        let mut budget = 8usize;
        for c in 0..3 {
            for k in 0..64 {
                if original[c][k] == alternative[c][k] {
                    continue;
                }
                budget = budget.checked_sub(1)?;
                let (mu, _, _, _) = intervals::omit(
                    &self.model,
                    self.plane,
                    self.trend,
                    alternative,
                    q,
                    64 * c + k,
                )?;
                let step = f64::from(q[c][k]);
                if !inside((f64::from(alternative[c][k]) / step).round(), step, mu) {
                    return Some(false);
                }
            }
        }
        Some(true)
    }
}

fn verify(
    fits: &[Fit],
    baseline: &[f64],
    before: &Tile,
    after: &Tile,
    rivals: &[Tile],
    q: &[Block],
) -> Option<()> {
    if fits.len() != 4 || baseline.len() != fits.len() {
        return None;
    }
    for (f, &initial) in fits.iter().zip(baseline) {
        let score = f.score(after, q)?;
        if score - initial < 16. {
            return None;
        }
        for alternative in rivals {
            let other: Tile =
                std::array::from_fn(|c| std::array::from_fn(|k| alternative[c][k] * q[c][k]));
            let gap = score - f.score(&other, q)?;
            if gap < -100f64.ln() || (gap < 100f64.ln() && f.coherent(before, &other, q)?) {
                return None;
            }
        }
    }
    Some(())
}

fn room_for_replay(tries: i64, limit: i64) -> bool {
    tries.checked_add(3).is_some_and(|v| v <= limit)
}

pub(in crate::jpeg) fn repair(r: &Repairer, tries: &mut i64) -> Option<Verified> {
    if r.ns != 3
        || !layout(r, *tries)
        || r.d.n > 180
        || r.geo().x.max(r.geo().y) > 128
        || r.d.hdr().ri > 12
        || r.d.iv.len() != r.d.n.div_ceil(r.d.hdr().ri)
        || !room_for_replay(*tries, r.max_tries)
        || edit_vote::consistency(r) != Some(true)
    {
        return None;
    }
    let cells = sites(r);
    if cells.len() < 80 {
        return None;
    }
    let blocks = r.d.coef_array();
    let coef: Vec<Block> = blocks
        .iter()
        .enumerate()
        .map(|(g, b)| std::array::from_fn(|k| b[k] * r.qt[g % 3][k]))
        .collect();
    let noise = Noise::new(&r.qt);
    let hit = screen::nominate(r, &noise, &coef, &cells)?;
    let target = *cells.iter().find(|s| s.m == hit.m)?;
    let train: Vec<_> = cells
        .iter()
        .copied()
        .filter(|s| s.interval != target.interval)
        .collect();
    let planes = models(&noise, &coef, &train, None)?;
    let (x, y) = field::training_basis(r, &noise, &coef, &train)?;
    let old = hit.from;
    let step = r.qt[2][hit.k];
    let tile: Tile = std::array::from_fn(|c| coef[3 * hit.m + c]);
    let mut new = tile;
    new[2][hit.k] = hit.to * step;
    let mut fits = Vec::with_capacity(4);
    for (side, fit) in planes.iter().enumerate() {
        let plane = fit.plane;
        let trend = std::array::from_fn(|k| dot(plane.tilt, noise.coord(target, k)));
        for model in surface::fit(r, &noise, &coef, &train, target, plane, side, &x, &y)? {
            let stats = intervals::prediction(&model, plane, trend, &tile, &r.qt, hit.k)?;
            if !predicts(f64::from(old), f64::from(hit.to), f64::from(step), stats) {
                return None;
            }
            fits.push(Fit {
                model,
                plane,
                trend,
            });
        }
    }
    let mut forecasts = Vec::with_capacity(4);
    let mut baseline = Vec::with_capacity(4);
    for f in &fits {
        let (values, score) = intervals::cavities(&f.model, f.plane, f.trend, &tile, &r.qt)?;
        forecasts.push(values);
        baseline.push(score);
    }
    let rank = options::rank(r, &blocks, hit.m, hit, &forecasts, tries)?;
    if rank.gain < 1000f64.ln() || rank.gain - rank.rival < 4f64.ln() {
        return None;
    }
    if !room_for_replay(*tries, r.max_tries) {
        return None;
    }
    verify(&fits, &baseline, &tile, &new, &rank.contenders, &r.qt)?;
    let fix = edit_review::replay(
        r,
        blocks,
        Change {
            g: hit.m * 3 + 2,
            k: hit.k,
            value: hit.to,
        },
        false,
        tries,
    )?;
    if rank.bit != (fix.offset, fix.bit) || *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let tested = Repairer::from_shared(fix.bytes.clone(), r.sh.clone(), false);
    if edit_vote::consistency(&tested) != Some(true)
        || (0..r.d.n).any(|m| feasible::conflicts(&tested, m))
    {
        return None;
    }
    Some(Verified {
        bytes:fix.bytes,
        flips:vec![rank.bit],
        why:"the other color channels and a held-out brightness model predict a red chroma sign reversal",
    })
}
