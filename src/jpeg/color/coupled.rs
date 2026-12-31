use super::{fdct, sample_grid, Block, Channels, ColorScan};
use crate::jpeg::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible,
    scan::{idct_block, outside8, sample_conflicts},
    Repairer,
};

const MAX_MCUS: usize = 512;

struct Tile {
    m: usize,
    ac: Channels,
}
struct Sample {
    tiles: Vec<Tile>,
    center: Channels,
    q: Channels,
}
#[derive(Clone, Copy)]
struct Fit {
    x: usize,
    y: usize,
    slope: f64,
}

impl Sample {
    fn new(tiles: Vec<Tile>, q: Channels) -> Option<Self> {
        if tiles.len() < 16 {
            return None;
        }
        let mut values = Vec::with_capacity(tiles.len());
        let center = std::array::from_fn(|plane| {
            std::array::from_fn(|k| {
                values.clear();
                values.extend(tiles.iter().map(|t| t.ac[plane][k]));
                let n = values.len() / 2;
                *values.select_nth_unstable_by(n, f32::total_cmp).1
            })
        });
        Some(Self { tiles, center, q })
    }

    fn fit(&self, x: usize, y: usize, skip: Option<usize>, part: Option<usize>) -> Option<Fit> {
        let mut slope = 0.;
        let observations = || {
            self.tiles
                .iter()
                .enumerate()
                .filter(|(j, t)| Some(t.m) != skip && part.is_none_or(|p| j % 2 == p))
        };
        for _ in 0..4 {
            let (mut xx, mut xy) = (0., 0.);
            for (_, tile) in observations() {
                for k in 1..64 {
                    let noise = f64::from(self.q[y][k].max(4.));
                    let a = f64::from(tile.ac[x][k] - self.center[x][k]) / noise;
                    let b = f64::from(tile.ac[y][k] - self.center[y][k]) / noise;
                    let weight = 4. / (b - a * slope).abs().max(4.);
                    xx += a * a * weight;
                    xy += a * b * weight;
                }
            }
            if xx < 1.0 {
                return None;
            }
            slope = xy / xx;
        }
        let fit = Fit { x, y, slope };
        let (mut total, mut residual, mut support) = (0., 0., 0);
        for (_, tile) in observations() {
            let mut present = false;
            for k in 1..64 {
                let (a, b, variance) = fit.terms(self, &tile.ac, k);
                residual += ((b - a * slope).powi(2) / variance).min(64.);
                total += (b * b / variance).min(64.);
                present |= b * b > 4. * variance && (a * slope).abs() > variance.sqrt();
            }
            support += usize::from(present);
        }
        (support >= 4 && total >= 64. && residual < 0.5 * total).then_some(fit)
    }

    fn suspects(&self) -> Option<(usize, Vec<Fit>)> {
        let mut which = None;
        let mut models = Vec::new();
        for x in 0..3 {
            for y in 0..3 {
                if x == y {
                    continue;
                }
                let Some(initial) = self.fit(x, y, None, None) else {
                    continue;
                };
                let (mut peak, mut next, mut m) = (0., 0., 0);
                for tile in &self.tiles {
                    let e = initial.error(self, &tile.ac);
                    if e > peak {
                        next = peak;
                        peak = e;
                        m = tile.m;
                    } else if e > next {
                        next = e;
                    }
                }
                if peak < 36. || peak < 6. * (next + 1.) {
                    continue;
                }
                let (Some(a), Some(b)) = (
                    self.fit(x, y, Some(m), Some(0)),
                    self.fit(x, y, Some(m), Some(1)),
                ) else {
                    continue;
                };
                if (a.slope - b.slope).abs() > 0.25 * a.slope.abs().max(b.slope.abs()) {
                    continue;
                }
                if which.replace(m).is_some_and(|other| other != m) {
                    return None;
                }
                models.extend([a, b]);
            }
        }
        Some((which?, models))
    }
}

impl Fit {
    fn terms(self, set: &Sample, ac: &Channels, k: usize) -> (f64, f64, f64) {
        let a = f64::from(ac[self.x][k] - set.center[self.x][k]);
        let b = f64::from(ac[self.y][k] - set.center[self.y][k]);
        let variance = 1.
            + (f64::from(set.q[self.y][k]).powi(2)
                + (self.slope * f64::from(set.q[self.x][k])).powi(2))
                / 12.;
        (a, b, variance)
    }
    fn error(self, set: &Sample, ac: &Channels) -> f64 {
        (1..64)
            .map(|k| {
                let (a, b, v) = self.terms(set, ac, k);
                ((b - a * self.slope).abs() / v.sqrt() - 2.).max(0.).powi(2)
            })
            .sum()
    }
}

fn coefficients(frame: &[Block], scan: &ColorScan<'_>) -> Channels {
    sample_grid(frame, scan.h, scan.v).map(|p| fdct(&p))
}

pub(in crate::jpeg) fn second(r: &Repairer, at: usize, bit: u8) -> Option<Correction> {
    if !byte_repair::complete(r)
        || !(17..=MAX_MCUS).contains(&r.d.n)
        || r.data.len() > 2 << 20
        || at < r.d.start
        || at >= r.d.eoi?
        || bit > 7
    {
        return None;
    }
    let scan = r.color_scan()?;
    let pos = usize::try_from(r.d.u_of(at)).ok()? * 8 + usize::from(bit);
    let anchor = r.d.blk_pos[..r.pix.len()]
        .partition_point(|&p| p <= pos as i64)
        .checked_sub(1)?
        / r.ns;
    let geo = r.geo();
    let samples = (0..r.d.n)
        .filter(|&m| {
            m != anchor
                && (m % geo.mcux + 1) * 8 * scan.h <= geo.x
                && (m / geo.mcux + 1) * 8 * scan.v <= geo.y
        })
        .map(|m| Tile {
            m,
            ac: coefficients(scan.frame(m), &scan),
        })
        .collect();
    let set = Sample::new(samples, [r.qt[0], r.qt[1], r.qt[2]])?;
    let (m, fits) = set.suspects()?;
    let original = set.tiles.iter().find(|t| t.m == m)?;
    let mut bounds = Vec::new();
    for fit in &fits {
        let peak = fit.error(&set, &original.ac);
        let rest = set
            .tiles
            .iter()
            .filter(|t| t.m != m)
            .map(|t| fit.error(&set, &t.ac))
            .fold(0., f64::max);
        if peak < 36. || peak < 4. * (1. + rest) {
            return None;
        }
        bounds.push((1.5 * rest).max(4.));
    }
    let mut choices = None;
    let mut work = 0;
    for g in m * r.ns..(m + 1) * r.ns {
        let si = geo.blk_comp[g];
        if fits.iter().any(|f| si != f.x && si != f.y) {
            continue;
        }
        let (positions, blocks, n) = r.aligned_ac_options(g, r.raw_index());
        work += n;
        if work > 8192 {
            return None;
        }
        for ((offset, shift), b) in positions.into_iter().zip(blocks) {
            let byte = r.data[offset];
            if byte == 255 || byte ^ (128 >> shift) == 255 {
                continue;
            }
            let p = idct_block(&b, &r.qt[si]);
            let frame = scan.trial(g, &p);
            let trial = coefficients(&frame, &scan);
            if fits
                .iter()
                .zip(&bounds)
                .any(|(f, &bound)| f.error(&set, &trial) > bound)
            {
                continue;
            }
            if outside8(&p) && sample_conflicts(std::slice::from_ref(&p), &r.qt[si])[0] {
                continue;
            }
            if scan.conflict(&frame) {
                continue;
            }
            if choices.replace((offset, shift, g, p)).is_some() {
                return None;
            }
        }
    }
    let (offset, bit, g, p) = choices?;
    if offset == at {
        return None;
    }
    let (sides, seam, joint) = r.local_costs(g, &[p]);
    if seam[0] - seam[1] < 2.
        || joint[0] <= joint[1]
        || (0..4).filter(|&k| sides[0][k] - sides[1][k] > 0.5).count() < 2
    {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.dc != r.d.dc
        || fixed.first_conflict().is_some()
        || fixed.pix[g] != p
        || (0..fixed.d.n).any(|u| feasible::conflicts(&fixed, u))
        || edit_vote::consistency(&fixed) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&fixed)?;
    Some(Correction { bytes, offset, bit })
}
