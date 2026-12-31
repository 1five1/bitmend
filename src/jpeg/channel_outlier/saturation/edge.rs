use super::*;
use crate::jpeg::edit_review::{self, Change};

#[derive(Clone, Copy)]
struct Edge {
    cell: Site,
    axis: usize,
    length: usize,
    offset: usize,
}

impl Edge {
    fn new(r: &Repairer, m: usize) -> Option<Self> {
        let geo = r.geo();
        let (x, y) = (m % geo.mcux, m / geo.mcux);
        let (axis, length, offset) =
            if geo.y % 8 >= 4 && y == geo.y / 8 && x > 0 && x + 1 < geo.x / 8 {
                (1, geo.y % 8, 3)
            } else if geo.x % 8 >= 4 && x == geo.x / 8 && y > 0 && y + 1 < geo.y / 8 {
                (8, geo.x % 8, geo.mcux * 3)
            } else {
                return None;
            };
        Some(Self {
            cell: Site {
                m,
                interval: m / r.d.hdr().ri,
                x: 8. * x as f64 + 4. - geo.x as f64 * 0.5,
                y: 8. * y as f64 + 4. - geo.y as f64 * 0.5,
                weight: 1.,
            },
            axis,
            length,
            offset,
        })
    }

    fn slopes(self, r: &Repairer, g: usize, b: &Block) -> [f64; 2] {
        [g - self.offset, g + self.offset].map(|adj| {
            let t = &r.pix[adj];
            (0..self.length)
                .map(|p| {
                    let i = p * (8 / self.axis);
                    let (a, z) = if adj < g { (t, b) } else { (b, t) };
                    let left = a[i + 7 * self.axis] - a[i + 6 * self.axis];
                    let right = z[i + self.axis] - z[i];
                    f64::from(left - right).powi(2)
                })
                .sum()
        })
    }

    fn visible(self, model: &Model, pixels: &[Block]) -> Cost {
        model.score_on(self.cell, pixels, |i| {
            (i / (8 / self.axis)) % 8 < self.length
        })
    }
}

fn error(model: &Model, noise: &Noise, site: Site, blocks: &[Block], k: usize) -> f64 {
    let normal = model.plane.normal;
    let residual = dot(normal, sample(blocks, k)) - dot(model.plane.tilt, noise.coord(site, k));
    residual / dot(noise.freq[k], normal.map(|x| x * x)).sqrt()
}

fn locate(
    r: &Repairer,
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    fits: &[Model; 2],
) -> Option<(Edge, usize)> {
    let mut answer = None;
    for m in 0..r.d.n {
        let Some(edge) = Edge::new(r, m) else {
            continue;
        };
        for j in 1..8 {
            let k = j * edge.axis;
            let z = fits
                .each_ref()
                .map(|f| error(f, noise, edge.cell, &coef[3 * m..], k).abs());
            if z.iter().all(|v| *v > 6.) && answer.replace((edge, k)).is_some() {
                return None;
            }
        }
    }
    let (edge, k) = answer?;
    for &s in cells {
        let outside = &fits[1 - s.interval % 2];
        if (1..64).any(|k| error(outside, noise, s, &coef[3 * s.m..], k).abs() >= 5.) {
            return None;
        }
    }
    Some((edge, k))
}

pub(super) fn detected(
    r: &Repairer,
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    fits: &[Model; 2],
) -> bool {
    locate(r, noise, coef, cells, fits).is_some()
}

struct Reading {
    site: Flip,
    change: Change,
    deviation: [f64; 2],
    visible: [f64; 2],
    slopes: [f64; 2],
}

fn select(choices: &[Reading]) -> Option<&Reading> {
    let [a, b] = choices else {
        return None;
    };
    let (y, other) = if a.change.g % 3 == 0 { (a, b) } else { (b, a) };
    if y.change.g % 3 != 0
        || other.change.g % 3 == 0
        || y.slopes.iter().sum::<f64>() >= 2.
        || y.slopes.iter().all(|v| *v >= 0.75)
        || (0..2).any(|i| {
            y.deviation[i] >= 1.
                || y.deviation[i] >= other.deviation[i]
                || y.visible[i] * 1.05 >= other.visible[i]
                || y.slopes[i] >= 1.5
                || other.slopes[i] < 2.5
        })
    {
        return None;
    }
    Some(y)
}

pub(super) fn repair(
    r: &mut Repairer,
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    mut fits: [Model; 2],
    blocks: Vec<Block>,
    tries: &mut i64,
) -> Option<Correction> {
    let (edge, k) = locate(r, noise, coef, cells, &fits)?;
    let site = edge.cell;
    refit(noise, coef, cells, &mut fits, site.interval)?;
    let (confirmed, frequency) = locate(r, noise, coef, cells, &fits)?;
    if confirmed.cell.m != site.m || frequency != k {
        return None;
    }
    let start = site.m * 3;
    let original = fits
        .each_ref()
        .map(|f| error(f, noise, site, &coef[start..], k));
    if original.iter().any(|v| v.abs() < 6.) {
        return None;
    }
    let mut tile = [r.pix[start], r.pix[start + 1], r.pix[start + 2]];
    let before = fits.each_ref().map(|f| edge.visible(f, &tile));
    let mut choices = Vec::new();
    r.blkpos_init();
    for s in 0..3 {
        let g = start + s;
        let span = r.ac_block_stop(g) - r.d.blk_pos[g];
        if !(1..=768).contains(&span) || tries.checked_add(span)? > r.max_tries {
            return None;
        }
        let (bits, readings, n) = r.aligned_ac_options(g, r.raw_index());
        *tries += n;
        if *tries >= r.max_tries || bits.len() != readings.len() {
            return None;
        }
        let prior = edge.slopes(r, g, &r.pix[g]);
        for (at, b) in bits.into_iter().zip(readings) {
            if b[k] == blocks[g][k] {
                continue;
            }
            let deviation = std::array::from_fn(|i| {
                let w = fits[i].plane.normal;
                let scale = dot(noise.freq[k], w.map(|v| v * v)).sqrt();
                (original[i] + w[s] * f64::from((b[k] - blocks[g][k]) * r.qt[s][k]) / scale).abs()
            });
            if deviation.iter().all(|v| *v > 2.) {
                continue;
            }
            tile[s] = idct_block(&b, &r.qt[s]);
            let costs = fits.each_ref().map(|f| edge.visible(f, &tile));
            let visible = costs.map(|v| v.joint);
            if (0..2).all(|i| visible[i] >= before[i].joint) {
                continue;
            }
            if choices.len() >= 2
                || b[k] * blocks[g][k] >= 0.
                || (0..64).any(|j| j != k && b[j] != blocks[g][j])
                || r.data[at.0] == 255
                || r.data[at.0] ^ (128 >> at.1) == 255
                || bit_consensus::amplitudes(r, at.0)? & (128 >> at.1) == 0
            {
                return None;
            }
            let later = edge.slopes(r, g, &tile[s]);
            if s == 0
                && (later.iter().sum::<f64>() > 1.1 * prior.iter().sum::<f64>()
                    || (0..2).any(|i| {
                        costs[i].joint + 4. > before[i].joint
                            || costs[i].peak > before[i].peak
                            || costs[i].overflow > before[i].overflow
                    }))
            {
                return None;
            }
            let floor = edge.length as f64 * f64::from(r.noise_base(s)).powi(2);
            let slopes = std::array::from_fn(|i| (later[i] + floor) / (prior[i] + floor));
            choices.push(Reading {
                site: at,
                change: Change { g, k, value: b[k] },
                deviation,
                visible,
                slopes,
            });
        }
        tile[s] = r.pix[g];
    }
    let winner = select(&choices)?;
    if (0..2).any(|i| winner.visible[i] * 1.25 >= before[i].joint) {
        return None;
    }
    let answer = edit_review::replay(r, blocks, winner.change, false, tries)?;
    if (answer.offset, answer.bit) != winner.site || *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let fixed = Repairer::from_shared(answer.bytes.clone(), r.sh.clone(), false);
    if edit_vote::consistency(&fixed) != Some(true)
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
        || byte_evidence::score_range(&fixed, site.m, site.m + 1)?
            > byte_evidence::score_range(r, site.m, site.m + 1)? + byte_evidence::MIN_MARGIN / 8.
    {
        return None;
    }
    Some(answer)
}
