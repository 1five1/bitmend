use super::*;
use crate::jpeg::scan::ext;

fn deviation(fit: &Model, noise: &Noise, coef: &[Block], cell: Site) -> f64 {
    let n = fit.plane.normal;
    let bias = dot(n, sample(&coef[3 * cell.m..], 0)) - dot(fit.plane.tilt, noise.coord(cell, 0));
    bias / dot(noise.freq[0], n.map(|x| x * x)).sqrt()
}

pub(super) fn suspect(
    r: &Repairer,
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    pilot: &[Model; 2],
) -> Option<usize> {
    let mut hit = None;
    for sites in cells.chunk_by(|a, b| a.interval == b.interval) {
        let iv = sites[0].interval;
        let bounds = &r.d.iv[iv];
        if sites.len() < 4 || sites.len() != (bounds.m1 - bounds.m0) as usize {
            continue;
        }
        let f = &pilot[1 - iv % 2];
        let mut signs = sites
            .iter()
            .rev()
            .take(3)
            .map(|&s| deviation(f, noise, coef, s));
        let a = signs.next()?;
        if a.abs() > 3. && signs.all(|v| v.abs() > 3. && a * v > 0.) && hit.replace(iv).is_some() {
            return None;
        }
    }
    hit
}

#[derive(Clone, Copy)]
struct Step {
    flip: Flip,
    first: usize,
    channel: usize,
    delta: i64,
}

#[derive(Default)]
struct Vote {
    pick: Option<Step>,
    best: f64,
    next: f64,
}

impl Vote {
    fn add(&mut self, step: Step, gain: f64) {
        if gain > self.best {
            self.next = self.best;
            self.best = gain;
            self.pick = Some(step);
        } else {
            self.next = self.next.max(gain);
        }
    }
    fn winner(&self) -> Option<Step> {
        (self.best > 64. && self.best - self.next > 12.).then_some(self.pick?)
    }
}

fn rank(
    r: &Repairer,
    noise: &Noise,
    coef: &[Block],
    sites: &[Site],
    fits: &[Model; 2],
    tries: &mut i64,
) -> Option<Step> {
    let scale = fits.each_ref().map(|f| {
        let n = f.plane.normal;
        let sd = dot(noise.freq[0], n.map(|x| x * x)).sqrt();
        n.map(|v| v / sd)
    });
    let mut votes = [Vote::default(), Vote::default()];
    let mut sum = [0.; 2];
    for (j, &cell) in sites.iter().enumerate().rev() {
        for side in 0..2 {
            sum[side] += deviation(&fits[side], noise, coef, cell);
        }
        for c in 0..3 {
            let g = 3 * cell.m + c;
            let (stop, bits) = r.dc_amplitude(g);
            if bits > 11 || tries.checked_add(bits as i64)? > r.max_tries {
                return None;
            }
            let begin = stop.checked_sub(bits)?;
            let word = (begin..stop).fold(0i64, |a, p| {
                (a << 1) + i64::from(r.d.buf[p / 8] >> (7 - p % 8) & 1)
            });
            for p in begin..stop {
                let at = r.d.start + *r.raw_index().get(p / 8)?;
                let bit = (p % 8) as u8;
                if r.data[at] == 255 || r.data[at] ^ (128 >> bit) == 255 {
                    continue;
                }
                *tries += 1;
                let delta = ext(word ^ (1 << (stop - p - 1)), bits as u32) - ext(word, bits as u32);
                let proposal = Step {
                    flip: (at, bit),
                    first: j,
                    channel: c,
                    delta,
                };
                for side in 0..2 {
                    let d = delta as f64 * f64::from(r.qt[c][0]) * scale[side][c];
                    let gain = -d * (2. * sum[side] + (sites.len() - j) as f64 * d);
                    if !gain.is_finite() {
                        return None;
                    }
                    votes[side].add(proposal, gain);
                }
            }
        }
    }
    let step = votes[0].winner()?;
    (votes[1].winner()?.flip == step.flip).then_some(step)
}

fn interior(f: &Model, site: Site, tile: &[Block], shift: f64) -> bool {
    let mut sum = [0.; 4];
    let mut count = [0; 4];
    for i in 0..64 {
        let v = sample(tile, i);
        if rgb(v).iter().any(|x| (x + 0.5).abs() >= 120.) {
            continue;
        }
        let point = [
            site.x + (i % 8) as f64 - 3.5,
            site.y + (i / 8) as f64 - 3.5,
            1.,
        ];
        let error = dot(f.plane.normal, v) - dot(f.plane.tilt, point);
        for half in [usize::from(i < 32), 2 + usize::from(i % 8 < 4)] {
            sum[half] += error;
            count[half] += 1;
        }
    }
    let gain = |s: f64, n: usize| s.abs() - (s + shift * (n as f64 / 8.)).abs();
    (0..4).all(|j| count[j] >= 24 && gain(sum[j], count[j]) > 0.)
        && gain(sum[0] + sum[1], count[0] + count[1]) > (sum[0] + sum[1]).abs() / 3.
}

fn subtle(delta: i64, qdc: f32, channel: usize) -> bool {
    let bins = (delta as f64).abs();
    let q = f64::from(qdc);
    bins >= 2.
        && bins < (8. / q).floor()
        && RGB.iter().all(|row| bins * q * row[channel].abs() < 8.)
}

fn normal_reset(fits: &[Model; 2], noise: &Noise, coef: &[Block], next: Site) -> bool {
    deviation(&fits[1 - next.interval % 2], noise, coef, next).abs() <= 2.
}

fn bracketed(start: usize, end: usize, stride: usize) -> bool {
    start > 0 && end >= start + 3 && (start - 1) / stride == end / stride
}

pub(super) fn repair(
    r: &Repairer,
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    fits: &[Model; 2],
    index: usize,
    tries: &mut i64,
) -> Option<Correction> {
    let iv = &r.d.iv[index];
    let (a, z) = (iv.m0 as usize, iv.m1 as usize);
    let sites: Vec<_> = cells
        .iter()
        .copied()
        .filter(|s| s.interval == index)
        .collect();
    let step = rank(r, noise, coef, &sites, fits, tries)?;
    let start = a + step.first;
    let (at, bit) = step.flip;
    if step.first == 0
        || !bracketed(start, z, r.geo().mcux)
        || !subtle(step.delta, r.qt[step.channel][0], step.channel)
        || *tries >= r.max_tries
        || containing_block(r, at, bit) != Some(start * 3 + step.channel)
    {
        return None;
    }
    let &next = cells.iter().find(|s| s.m == z)?;
    if !normal_reset(fits, noise, coef, next) {
        return None;
    }
    let mut blocks = r.d.coef_array();
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    *tries += 1;
    for m in start..z {
        blocks[m * 3 + step.channel][0] += step.delta as f32;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[at] ^= 128 >> bit;
    if motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.ac != r.d.ac
        || fixed.d.coef_array() != blocks
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) != Some(true)
        || edit_vote::contradiction(&fixed)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    for f in fits {
        let n = f.plane.normal;
        let d = step.delta as f64 * f64::from(r.qt[step.channel][0]) * n[step.channel]
            / dot(noise.freq[0], n.map(|v| v * v)).sqrt();
        let mut joint = 0.;
        for &s in &sites {
            let err = deviation(f, noise, coef, s);
            if s.m < start {
                if err.abs() > 2. {
                    return None;
                }
            } else {
                if err * d >= 0.
                    || err.abs() < 3.
                    || (err + d).abs() > 4.
                    || err.abs() <= 1.5 * (err + d).abs()
                {
                    return None;
                }
                let pixels = &r.pix[3 * s.m..];
                let raw = step.delta as f64 * f64::from(r.qt[step.channel][0]) * n[step.channel];
                let gain = f.score(s, pixels).joint - f.score(s, &fixed.pix[3 * s.m..]).joint;
                if gain <= 0. || !interior(f, s, pixels, raw) {
                    return None;
                }
                joint += gain;
            }
        }
        if !joint.is_finite() || joint <= 4. {
            return None;
        }
    }
    let after = byte_evidence::score_range(&fixed, a, z)?;
    if !after.is_finite()
        || after > byte_evidence::score_range(r, a, z)? + byte_evidence::MIN_MARGIN / 8.
    {
        return None;
    }
    Some(Correction {
        bytes,
        offset: at,
        bit,
    })
}
