use super::*;
use crate::jpeg::{byte_restarts, driver::Verified, noisy_restart};

struct Projection {
    weights: [Triple; 64],
    plane: Plane,
    inv: [f64; 64],
}

impl Projection {
    fn new(plane: Plane, noise: &Noise, q: &[Block]) -> Self {
        let inv = noise
            .freq
            .map(|v| dot(v, plane.normal.map(|x| x * x)).sqrt().recip());
        let weights = std::array::from_fn(|k| {
            std::array::from_fn(|c| plane.normal[c] * inv[k] * f64::from(q[c][k]))
        });
        Self {
            weights,
            plane,
            inv,
        }
    }

    fn tile(&self, cell: Site, noise: &Noise, data: &[Block]) -> Error {
        let mut out = Error::default();
        for k in 0..64 {
            let z = dot(self.weights[k], sample(data, k))
                - self.inv[k] * dot(self.plane.tilt, noise.coord(cell, k));
            out.cost += z * z;
            out.peak = out.peak.max(z.abs());
        }
        out
    }
}

#[derive(Default, Copy, Clone, Debug)]
struct Error {
    cost: f64,
    peak: f64,
}

#[derive(Default, Debug)]
struct Vote {
    best: Option<(Flip, Error)>,
    next: Option<f64>,
}
impl Vote {
    fn add(&mut self, bit: Flip, value: Error) -> Option<()> {
        if !value.cost.is_finite() || !value.peak.is_finite() {
            return None;
        }
        if self.best.is_none_or(|(_, v)| value.cost < v.cost) {
            self.next = self.best.replace((bit, value)).map(|v| v.1.cost);
        } else if self.next.is_none_or(|other| value.cost < other) {
            self.next = Some(value.cost);
        }
        Some(())
    }
    fn winner(&self, reference: Option<f64>, margin: f64) -> Option<Flip> {
        let (bit, e) = self.best?;
        if e.peak >= 5. || reference.is_some_and(|v| !v.is_finite() || v - e.cost < 16.) {
            return None;
        }
        let lead = self.next.unwrap_or(f64::INFINITY) - e.cost;
        (lead >= margin).then_some(bit)
    }
}

pub(super) fn density(error: f64, widths: Triple, sd: f64) -> Option<f64> {
    let h = 0.5 * widths.iter().sum::<f64>() - error.abs();
    let mut sum = 0.;
    for mask in 0..8u32 {
        let mut x = h;
        for (j, w) in widths.iter().enumerate() {
            if mask & (1 << j) != 0 {
                x -= w;
            }
        }
        let z = x / sd;
        let moment = (x * x + sd * sd) * crate::jpeg::normal::log_tail(-z).exp()
            + x * sd * (-0.5 * z * z).exp() / (2. * std::f64::consts::PI).sqrt();
        sum += if mask.count_ones() % 2 == 0 {
            moment
        } else {
            -moment
        };
    }
    let p = sum / (2. * widths.iter().product::<f64>());
    (p.is_normal() && p > 0.).then_some(p)
}

impl Projection {
    fn likelihood(&self, noise: &Noise, cells: &[Site], data: &[Block]) -> Option<[f64; 2]> {
        let mut result = [0.; 2];
        for (&s, tile) in cells.iter().zip(data.chunks_exact(3)) {
            for k in 0..64 {
                let err = dot(self.weights[k], sample(tile, k)) / self.inv[k]
                    - dot(self.plane.tilt, noise.coord(s, k));
                let widths = self.weights[k].map(|v| v.abs() / self.inv[k]);
                for (j, sd) in [0.125_f64.sqrt(), (1. / 3_f64).sqrt()]
                    .into_iter()
                    .enumerate()
                {
                    result[j] -= density(err, widths, sd)?.ln();
                }
            }
        }
        Some(result)
    }
}

#[derive(Default)]
struct Contenders {
    retained: Vec<(Flip, Vec<Block>)>,
    omitted: Option<[f64; 2]>,
}
impl Contenders {
    fn add(&mut self, bit: Flip, errors: [Error; 2], data: &[Block]) {
        if self.retained.len() < 16 && errors.iter().all(|e| e.peak <= 6.) {
            self.retained.push((bit, data.to_vec()));
        } else {
            let v = self.omitted.get_or_insert([f64::INFINITY; 2]);
            for i in 0..2 {
                v[i] = v[i].min(errors[i].cost);
            }
        }
    }
    fn complete(&self, votes: &[Vote; 2]) -> bool {
        self.retained.len() >= 2
            && votes.iter().enumerate().all(|(i, v)| {
                v.best.is_some_and(|(_, e)| {
                    e.peak <= 3.5 && self.omitted.is_none_or(|o| o[i] - e.cost >= 8.)
                })
            })
    }
    fn confirms(
        &self,
        pick: Flip,
        fits: &[Projection; 2],
        noise: &Noise,
        cells: &[Site],
    ) -> Option<()> {
        let (_, winner) = self.retained.iter().find(|(bit, _)| *bit == pick)?;
        for model in fits {
            let cost = model.likelihood(noise, cells, winner)?;
            for (bit, rival) in &self.retained {
                if *bit == pick {
                    continue;
                }
                let other = model.likelihood(noise, cells, rival)?;
                if !(0..2).all(|k| other[k] - cost[k] > 10f64.ln()) {
                    return None;
                }
            }
        }
        Some(())
    }
}

struct Review<'a> {
    r: &'a Repairer,
    runs: Vec<&'a [u8]>,
    noise: Noise,
    cells: Vec<Site>,
    fits: [Projection; 2],
    blocks: Vec<Block>,
}

impl Review<'_> {
    fn choose(
        &self,
        index: usize,
        hidden: bool,
        corroborate: bool,
        tries: &mut i64,
    ) -> Option<Flip> {
        let iv = &self.r.d.iv[index];
        let (lo, hi) = (iv.m0 as usize, iv.m1 as usize);
        let cells: Vec<_> = self
            .cells
            .iter()
            .filter(|s| s.interval == index)
            .copied()
            .collect();
        if cells.len() != hi - lo || cells.is_empty() {
            return None;
        }
        let start = self.r.d.start
            + self.runs[..index]
                .iter()
                .map(|v| v.len() + 2)
                .sum::<usize>();
        let current = &self.blocks[3 * lo..3 * hi];
        let previous: Vec<_> = cells
            .iter()
            .zip(current.chunks_exact(3))
            .map(|(&s, tile)| self.fits.each_ref().map(|f| f.tile(s, &self.noise, tile)))
            .collect();
        let mut votes = [Vote::default(), Vote::default()];
        let mut contenders = Contenders::default();
        noisy_restart::candidates(
            self.r,
            hi - lo,
            start,
            self.runs[index],
            tries,
            hidden,
            |bit, data| {
                let mut sums = [Error::default(); 2];
                for (j, tile) in data.chunks_exact(3).enumerate() {
                    let losses = if tile == &current[3 * j..3 * j + 3] {
                        previous[j]
                    } else {
                        self.fits
                            .each_ref()
                            .map(|f| f.tile(cells[j], &self.noise, tile))
                    };
                    for i in 0..2 {
                        sums[i].cost += losses[i].cost;
                        sums[i].peak = sums[i].peak.max(losses[i].peak);
                    }
                }
                if corroborate && !hidden {
                    contenders.add(bit, sums, data);
                }
                for i in 0..2 {
                    votes[i].add(bit, sums[i])?;
                }
                Some(())
            },
        )?;
        let pick_side = |side: usize, margin: f64| {
            let unchanged = hidden.then(|| previous.iter().map(|v| v[side].cost).sum());
            votes[side].winner(unchanged, margin)
        };
        if let [Some(a), Some(b)] = [pick_side(0, 8.), pick_side(1, 8.)] {
            return (a == b).then_some(a);
        }
        if !corroborate || hidden || !contenders.complete(&votes) {
            return None;
        }
        let pick = pick_side(0, 2.)?;
        if pick != pick_side(1, 2.)? {
            return None;
        }
        contenders.confirms(pick, &self.fits, &self.noise, &cells)?;
        Some(pick)
    }
}

fn spatial_gain(before: f64, after: f64) -> bool {
    before.is_finite() && after.is_finite() && after + 2. < before
}

fn verified(fixed: &Repairer) -> bool {
    byte_repair::complete(fixed)
        && fixed.first_conflict().is_none()
        && edit_vote::consistency(fixed) == Some(true)
        && !edit_vote::contradiction(fixed)
        && !(0..fixed.d.n).any(|m| feasible::conflicts(fixed, m))
}

pub(in crate::jpeg) fn revisit(
    r: &Repairer,
    original: &[u8],
    edits: &[Flip],
    tries: &mut i64,
) -> Option<Verified> {
    if !(1..=2).contains(&edits.len())
        || !layout(r, *tries)
        || r.d.hdr().ri > 12
        || r.data.len() != original.len()
        || tries.checked_add(3)? > r.max_tries
    {
        return None;
    }
    *tries += 1;
    let received = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    if received.d.valid
        || !received.d.bogus.is_empty()
        || received.d.iv.len() != r.d.iv.len()
        || byte_restarts::valid_with_fill(original, &r.sh)
    {
        return None;
    }
    let mut invalid = received.d.iv.iter().enumerate().filter(|(_, v)| !v.valid);
    let (broken, _) = invalid.next()?;
    if invalid.next().is_some() {
        return None;
    }
    let runs = motifs::restart_runs(&received)?;
    let mut provisional = None;
    let mut remote = None;
    let mut bytes = original.to_vec();
    for &(at, bit) in edits {
        if bit >= 8 || *original.get(at)? == 255 || r.data[at] == 255 {
            return None;
        }
        let index = containing_block(r, at, bit)? / 3 / r.d.hdr().ri;
        let slot = if index == broken {
            &mut provisional
        } else {
            &mut remote
        };
        if slot.replace((at, bit)).is_some() {
            return None;
        }
        bytes[at] ^= 128 >> bit;
    }
    if bytes != *r.data {
        return None;
    }
    let provisional = provisional?;
    let base;
    let scan = if let Some((at, bit)) = remote {
        bytes[at] ^= 128 >> bit;
        *tries += 1;
        base = Repairer::from_shared(bytes, r.sh.clone(), false);
        if !byte_repair::complete(&base) {
            return None;
        }
        &base
    } else {
        r
    };
    let cells = sites(scan);
    let usable: Vec<_> = cells
        .iter()
        .copied()
        .filter(|s| s.interval != broken)
        .collect();
    let noise = Noise::new(&r.qt);
    let blocks = scan.d.coef_array();
    let coeff: Vec<_> = blocks
        .iter()
        .enumerate()
        .map(|(g, b)| std::array::from_fn(|k| b[k] * r.qt[g % 3][k]))
        .collect();
    let mut models = models(&noise, &coeff, &usable, None)?;
    let suspect = locate(scan, &usable, &models);
    if let Some(s) = suspect {
        refit(&noise, &coeff, &usable, &mut models, s.interval)?;
        if locate(scan, &usable, &models)?.m != s.m {
            return None;
        }
    } else if remote.is_some() {
        return None;
    }
    let fits = models
        .each_ref()
        .map(|m| Projection::new(m.plane, &noise, &r.qt));
    for f in &fits {
        if suspect.is_some_and(|s| f.tile(s, &noise, &blocks[3 * s.m..]).peak < 8.) {
            return None;
        }
        for s in &usable {
            if suspect.is_none_or(|t| s.interval != t.interval)
                && f.tile(*s, &noise, &blocks[3 * s.m..]).peak > 5.
            {
                return None;
            }
        }
    }
    let review = Review {
        r: scan,
        runs,
        noise,
        cells,
        fits,
        blocks,
    };
    let first = review.choose(broken, false, remote.is_some() || suspect.is_none(), tries)?;
    let Some(suspect) = suspect else {
        if provisional == first || *tries >= r.max_tries {
            return None;
        }
        let mut data = original.to_vec();
        data[first.0] ^= 128 >> first.1;
        *tries += 1;
        let fixed = Repairer::from_shared(data.clone(), r.sh.clone(), false);
        if !verified(&fixed) || motifs::encode(&fixed, &fixed.d.coef_array())? != data {
            return None;
        }
        for model in &models {
            let scores = |image: &Repairer| {
                review
                    .cells
                    .iter()
                    .filter(|s| s.interval == broken)
                    .map(|&s| model.score(s, &image.pix[s.m * 3..]).joint)
                    .sum::<f64>()
            };
            if !spatial_gain(scores(scan), scores(&fixed)) {
                return None;
            }
        }
        return Some(Verified {
            bytes: data,
            flips: vec![first],
            why:
                "two color estimates and the original entropy tables agree on a restart correction",
        });
    };
    let hidden = suspect.interval;
    if first == provisional && remote.is_some() {
        return None;
    }
    let second = review.choose(hidden, true, false, tries)?;
    let g = 3 * suspect.m;
    if remote.is_some_and(|v| v != second)
        || containing_block(scan, second.0, second.1) != Some(g)
        || bit_consensus::amplitudes(scan, second.0)? & (128 >> second.1) != 0
        || tries.checked_add(2)? > r.max_tries
    {
        return None;
    }
    let mut result = original.to_vec();
    result[first.0] ^= 128 >> first.1;
    *tries += 1;
    let single = Repairer::from_shared(result.clone(), r.sh.clone(), false);
    if !byte_repair::complete(&single) {
        return None;
    }
    result[second.0] ^= 128 >> second.1;
    *tries += 1;
    let fixed = Repairer::from_shared(result.clone(), r.sh.clone(), false);
    if !verified(&fixed) || single.d.blk_pos != fixed.d.blk_pos || single.d.dc != fixed.d.dc {
        return None;
    }
    for model in &models {
        let old = model.score(suspect, &scan.pix[g..]);
        let new = model.score(suspect, &fixed.pix[g..]);
        if !new.joint.is_finite()
            || new.joint > 0.5 * old.joint
            || new.joint >= 96.
            || new.overflow > old.overflow
        {
            return None;
        }
    }
    let before = single.d.coef_array();
    let after = fixed.d.coef_array();
    if before[..g] != after[..g]
        || before[g + 1..] != after[g + 1..]
        || (1..64).filter(|&k| before[g][k] != after[g][k]).count() < 6
        || motifs::encode(&fixed, &after)? != result
    {
        return None;
    }
    Some(Verified {
        bytes: result,
        flips: vec![first, second],
        why: "two color fits identify a broken restart and a separate displaced brightness code",
    })
}
