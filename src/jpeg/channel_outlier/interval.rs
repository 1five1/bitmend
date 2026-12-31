mod sweep;
use super::*;
use crate::jpeg::{driver::Verified, repair::Status, scan::ZIGZAG};

fn full(r: &Repairer, m: usize) -> bool {
    let g = r.geo();
    m % g.mcux < g.x / 8 && m / g.mcux < g.y / 8
}

fn peak(r: &Repairer, b: &[Block], f: &Model, iv: usize) -> Option<(f64, usize)> {
    let row = &r.d.iv[iv];
    (row.m0 as usize..row.m1 as usize)
        .filter(|&m| full(r, m))
        .map(|m| (f.peak(&b[3 * m..3 * m + 3]).0, m))
        .max_by(|a, b| a.0.total_cmp(&b.0))
}

fn extreme_pair(r: &Repairer, b: &[Block]) -> Option<[usize; 2]> {
    let tiles: Vec<_> = (0..r.d.n).filter(|&m| full(r, m)).collect();
    if tiles.len() < 32 {
        return None;
    }
    let mut sites = Vec::new();
    for c in 0..3 {
        for k in 1..64 {
            let mut sum = 0.;
            let mut top = [(0., 0); 2];
            for &m in &tiles {
                let power = f64::from(b[3 * m + c][k]).powi(2);
                sum += power;
                if power > top[1].0 {
                    top[1] = (power, m);
                    if power > top[0].0 {
                        top.swap(0, 1);
                    }
                }
            }
            let background = ((sum - top[0].0 - top[1].0) / (tiles.len() - 2) as f64).max(0.25);
            for (power, m) in top {
                if power < 12. * 12. * background {
                    continue;
                }
                let iv = m / r.d.hdr().ri;
                if !sites.contains(&iv) {
                    if sites.len() == 2 {
                        return None;
                    }
                    sites.push(iv);
                }
            }
        }
    }
    sites.sort_unstable();
    sites.try_into().ok()
}

struct Evidence {
    models: [Model; 2],
    limits: [f64; 2],
}

impl Evidence {
    fn agrees(&self, group: &[Block]) -> bool {
        self.models
            .iter()
            .zip(self.limits)
            .all(|(f, v)| f.peak(group).0 <= v)
    }

    fn losses(&self, group: &[Block]) -> [f64; 2] {
        std::array::from_fn(|i| {
            let model = &self.models[i];
            (1..64)
                .map(|k| {
                    let w = model.weights[k];
                    let residual =
                        (0..3).map(|j| w[j] * f64::from(group[j][k])).sum::<f64>() - model.bias[k];
                    let variance = 1. + w.iter().map(|v| v * v).sum::<f64>() / 12.;
                    residual * residual / variance
                })
                .sum()
        })
    }

    fn options(
        &self,
        r: &Repairer,
        b: &[Block],
        index: usize,
        tries: &mut i64,
    ) -> Option<Vec<Candidate>> {
        let iv = &r.d.iv[index];
        let (begin, end) = (iv.m0 as usize, iv.m1 as usize);
        for f in &self.models {
            if peak(r, b, f, index)?.0 < 8. {
                return None;
            }
        }
        let mut disputed =
            (begin..end).filter(|&m| full(r, m) && !self.agrees(&b[3 * m..3 * m + 3]));
        let first = disputed.next()?;
        let last = disputed.next_back().unwrap_or(first);
        let start = usize::try_from(r.d.blk_pos[3 * begin]).ok()?;
        let stop = usize::try_from(r.ac_block_stop(first * 3 + 2)).ok()?;
        let n = stop.checked_sub(start)?;
        if n > 8192 || tries.checked_add(n as i64)? > r.max_tries {
            return None;
        }
        let mut work = 1usize << 17;
        let mut trial = None;
        let mut choices = Vec::new();
        let previous: Vec<_> = (begin..end)
            .map(|m| self.losses(&b[3 * m..3 * m + 3]))
            .collect();
        let mut group = [[0.; 64]; 3];
        for p in start..stop {
            let at = r.d.start + *r.raw_index().get(p / 8)?;
            let bit = (p % 8) as u8;
            if r.data[at] == 255 || r.data[at] ^ (128 >> bit) == 255 {
                continue;
            }
            *tries += 1;
            let c = r.trial_flip(&mut trial, at, bit, (iv.m0, iv.m1));
            work = work.checked_sub(1 + c.nrec())?;
            if c.status == Status::Pending {
                return None;
            }
            if c.status != Status::Valid {
                continue;
            }
            if c.shift != 0 {
                return None;
            }
            let a = usize::try_from(c.g0()).ok()?;
            let z = a + c.nrec();
            if z <= last * 3 || a > first * 3 + 2 {
                continue;
            }
            if a < begin * 3 || z > end * 3 {
                return None;
            }
            let mut ok = true;
            let mut gain = [0.; 2];
            let mut ac = c.rec.ra.iter().copied().peekable();
            for m in a / 3..z.div_ceil(3) {
                if !full(r, m) {
                    continue;
                }
                let lo = m * 3;
                group.copy_from_slice(&b[lo..lo + 3]);
                if z > lo && a < lo + 3 {
                    for g in a.max(lo)..z.min(lo + 3) {
                        group[g - lo] = [0.; 64];
                    }
                    while let Some(&v) = ac.peek() {
                        let g = (v >> 17) as usize;
                        if g >= lo + 3 {
                            break;
                        }
                        ac.next();
                        if g >= lo {
                            group[g - lo][ZIGZAG[(v as usize >> 11) & 63]] =
                                ((v & 2047) - 1024) as f32;
                        }
                    }
                }
                if !self.agrees(&group) {
                    ok = false;
                    break;
                }
                let next = self.losses(&group);
                for side in 0..2 {
                    gain[side] += previous[m - begin][side] - next[side];
                }
            }
            if ok {
                if choices.len() >= 16 {
                    return None;
                }
                choices.push(((at, bit), gain));
            }
        }
        let mut supported = Vec::with_capacity(choices.len());
        for (choice, gain) in choices {
            if *tries >= r.max_tries {
                return None;
            }
            *tries += 1;
            let mut bytes = r.data.as_ref().clone();
            bytes[choice.0] ^= 128 >> choice.1;
            let check = Repairer::from_shared(bytes, r.sh.clone(), false);
            if !byte_repair::complete(&check) {
                return None;
            }
            let score = byte_evidence::score_range(&check, begin, end)?;
            supported.push((choice, gain, score));
        }
        Some(supported)
    }

    fn choose(&self, r: &Repairer, b: &[Block], index: usize, tries: &mut i64) -> Option<Flip> {
        select(&mut self.options(r, b, index, tries)?)
    }
}

type Flip = (usize, u8);
type Candidate = (Flip, [f64; 2], f64);

fn select(choices: &mut [Candidate]) -> Option<(usize, u8)> {
    choices.sort_by(|a, b| b.1[0].total_cmp(&a.1[0]));
    let &(choice, gain, score) = choices.first()?;
    if !score.is_finite()
        || gain.iter().any(|&v| !v.is_finite() || v < 16.)
        || choices[1..].iter().any(|(_, other, s)| {
            (0..2).any(|i| !other[i].is_finite() || gain[i] - other[i] < 2.)
                || !s.is_finite()
                || *s <= score
        })
    {
        return None;
    }
    Some(choice)
}

struct Spectrum {
    precision: [f64; 64],
    maximum: Block,
}

impl Spectrum {
    fn train<'a>(examples: impl Iterator<Item = &'a Block>) -> Option<Self> {
        let mut energy = [0.; 64];
        let mut maximum = [0f32; 64];
        let mut n = 0;
        for b in examples {
            n += 1;
            for k in 1..64 {
                energy[k] += f64::from(b[k]).powi(2);
                maximum[k] = maximum[k].max(b[k].abs());
            }
        }
        if n < 24 || energy[1..].iter().filter(|&&v| v >= n as f64 / 4.).count() < 48 {
            return None;
        }
        Some(Self {
            precision: energy.map(|v| 1. / (v / (n as f64)).max(0.25)),
            maximum,
        })
    }

    fn measure(&self, b: &Block) -> (f64, f64, usize) {
        let mut peak = 0.;
        let mut energy = 0.;
        let mut mode = 0;
        for k in 1..64 {
            let v = f64::from(b[k]).powi(2) * self.precision[k];
            energy += v;
            if v > peak {
                peak = v;
                mode = k;
            }
        }
        (peak, energy, mode)
    }

    fn rejects(&self, received: &Block, winner: &Block, rival: &Block) -> Option<(usize, usize)> {
        let (p, a, i) = self.measure(received);
        let (q, b, _) = self.measure(winner);
        let (s, c, j) = self.measure(rival);
        (p >= 25.
            && a >= 96.
            && received[i].abs() >= self.maximum[i] + 2.
            && q <= 9.
            && b <= 80.
            && a - b >= 24.
            && s >= 3.5 * 3.5
            && c - b >= 4.
            && rival[j].abs() >= self.maximum[j] + 2.
            && (winner[j] - rival[j]).abs() >= 2.
            && (1..64).filter(|&k| winner[k] != rival[k]).take(4).count() == 4)
            .then_some((i, j))
    }
}

fn spectral_veto(
    r: &Repairer,
    b: &[Block],
    iv: usize,
    choices: &[Candidate],
    tries: &mut i64,
) -> Option<(Flip, usize)> {
    let &(winner, gain, score) = choices.first()?;
    if !score.is_finite()
        || gain.iter().any(|&g| !g.is_finite() || g < 128.)
        || tries.checked_add(2)? > r.max_tries
        || edit_vote::consistency(r) != Some(true)
    {
        return None;
    }
    let mut close = None;
    for &(flip, other, spatial) in &choices[1..] {
        if !spatial.is_finite()
            || spatial - score < 2.
            || (0..2).any(|j| !other[j].is_finite() || gain[j] - other[j] < 0.25)
        {
            return None;
        }
        if (0..2).any(|j| gain[j] - other[j] < 2.) && close.replace(flip).is_some() {
            return None;
        }
    }
    let rival = close?;
    let g = containing_block(r, winner.0, winner.1)?;
    let step = r.d.hdr().ri;
    if g % 3 == 0
        || !full(r, g / 3)
        || g / 3 / step != iv
        || containing_block(r, rival.0, rival.1) != Some(g)
    {
        return None;
    }
    let train = |parity| {
        Spectrum::train(
            (0..r.d.n)
                .filter(|&m| m / step != iv && m / step % 2 == parity && full(r, m))
                .map(|m| &b[3 * m + g % 3]),
        )
    };
    let folds = [train(0)?, train(1)?];
    let replay = |(at, bit): Flip| {
        let mut bytes = r.data.as_ref().clone();
        bytes[at] ^= 128 >> bit;
        Repairer::from_shared(bytes, r.sh.clone(), false)
    };
    *tries += 2;
    let a = replay(winner);
    let z = replay(rival);
    if !byte_repair::complete(&a)
        || !byte_repair::complete(&z)
        || a.d.blk_pos != z.d.blk_pos
        || a.d.blk_pos == r.d.blk_pos
        || a.d.dc != z.d.dc
        || a.d.dc[g] != r.d.dc[g]
        || edit_vote::consistency(&a) != Some(true)
    {
        return None;
    }
    let x = a.d.coef_array();
    let y = z.d.coef_array();
    if x[..g] != y[..g]
        || x[g + 1..] != y[g + 1..]
        || folds[0].rejects(&b[g], &x[g], &y[g])? != folds[1].rejects(&b[g], &x[g], &y[g])?
    {
        return None;
    }
    Some((winner, g))
}

fn baseline(
    r: &Repairer,
    a: usize,
    z: usize,
    extreme_pair: bool,
    spectral_block: Option<usize>,
) -> Option<f64> {
    byte_evidence::score_range(r, a, z).or_else(|| {
        let g = r.first_conflict()?;
        ((a * 3..z * 3).contains(&g) && (extreme_pair || spectral_block == Some(g)))
            .then_some(f64::INFINITY)
    })
}

fn select_pair(
    a: &[Candidate],
    b: &[Candidate],
    mut eligible: impl FnMut(Flip, Flip) -> Option<bool>,
) -> Option<[Flip; 2]> {
    let mut left = Vec::new();
    let mut right = Vec::new();
    let mut pairs = Vec::new();
    for &x in a {
        for &y in b {
            if eligible(x.0, y.0)? {
                if !left.contains(&x) {
                    left.push(x);
                }
                if !right.contains(&y) {
                    right.push(y);
                }
                pairs.push([x.0, y.0]);
            }
        }
    }
    let selected = [select(&mut left)?, select(&mut right)?];
    pairs.contains(&selected).then_some(selected)
}

fn joint(
    r: &Repairer,
    a: &[Candidate],
    b: &[Candidate],
    sites: [usize; 2],
    tries: &mut i64,
) -> Option<[Flip; 2]> {
    let checks = a.len().checked_mul(b.len())?;
    if checks == 0
        || checks > 32
        || checks * r.data.len() > 8 << 20
        || checks * r.pix.len() > 16384
        || tries.checked_add(checks as i64)? > r.max_tries
    {
        return None;
    }
    let means = crate::jpeg::color::affine::MeanCheck::learn(r, sites);
    let mut costs = Vec::new();
    let answer = select_pair(a, b, |x, y| {
        *tries += 1;
        let mut bytes = r.data.as_ref().clone();
        bytes[x.0] ^= 128 >> x.1;
        bytes[y.0] ^= 128 >> y.1;
        let fixed = Repairer::from_shared(bytes, r.sh.clone(), false);
        if !byte_repair::complete(&fixed) {
            return None;
        }
        if !edit_vote::consistency(&fixed)? {
            return Some(false);
        }
        let mut row = [0.; 2];
        for (i, &site) in sites.iter().enumerate() {
            let iv = &fixed.d.iv[site];
            row[i] = byte_evidence::score_range(&fixed, iv.m0 as usize, iv.m1 as usize)?;
        }
        costs.push(([x, y], row));
        Some(means.as_ref().is_none_or(|fit| !fit.rejects(&fixed, sites)))
    })?;
    let (_, winner) = costs.iter().find(|(pair, _)| *pair == answer)?;
    if costs
        .iter()
        .any(|(pair, other)| (0..2).any(|i| pair[i] != answer[i] && other[i] <= winner[i]))
    {
        return None;
    }
    Some(answer)
}

pub(in crate::jpeg) fn assess(
    r: &mut Repairer,
    prior: Option<(usize, u8)>,
    two: bool,
    tries: &mut i64,
) -> Option<Verified> {
    let hdr = r.d.hdr();
    if !byte_repair::complete(r)
        || r.geo().hv != [(1, 1); 3]
        || r.ns != 3
        || !hdr.allow_ycbcr
        || !(48..=256).contains(&r.d.n)
        || !(2..=12).contains(&hdr.ri)
        || r.d.iv.len() < 8
        || r.data.len() > 1 << 20
        || r.d.buf.len() > 24576
        || r.d.ac.len() < 24 * r.d.n
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || *tries >= r.max_tries
    {
        return None;
    }
    let step = hdr.ri;
    let skip = match prior {
        Some((at, bit)) => Some(containing_block(r, at, bit)? / 3 / step),
        None => None,
    };
    let blocks = r.d.coef_array();
    let training = (0..r.d.n).filter(|&m| full(r, m) && Some(m / step) != skip);
    let extreme = if two && skip.is_none() && edit_vote::eligible(r) {
        extreme_pair(r, &blocks)
    } else {
        None
    };
    let rough = Model::fit(
        &blocks,
        &r.qt,
        training
            .clone()
            .filter(|m| extreme.is_none_or(|pair| !pair.contains(&(m / step)))),
    )?;
    let mut sites = Vec::new();
    for iv in 0..r.d.iv.len() {
        let Some((p, _)) = peak(r, &blocks, &rough, iv) else {
            continue;
        };
        if p > 6. {
            if Some(iv) == skip || sites.len() >= if two { 2 } else { 1 } {
                return None;
            }
            sites.push(iv);
        }
    }
    if sites.is_empty() || extreme.is_some_and(|pair| sites.as_slice() != pair) {
        return None;
    }
    let fit = |side: usize| {
        Model::fit(
            &blocks,
            &r.qt,
            training
                .clone()
                .filter(|m| !sites.contains(&(m / step)) && m / step % 2 == side),
        )
    };
    let models = [fit(0)?, fit(1)?];
    let mut limits = [0.; 2];
    for (f, limit) in models.iter().zip(&mut limits) {
        let bg = training
            .clone()
            .filter(|m| !sites.contains(&(m / step)))
            .map(|m| f.peak(&blocks[m * 3..m * 3 + 3]).0)
            .fold(0., f64::max);
        if bg > 3.5 {
            return None;
        }
        *limit = bg.max(1.);
        if skip
            .and_then(|i| peak(r, &blocks, f, i))
            .is_some_and(|v| v.0 > 3.5)
        {
            return None;
        }
    }
    let evidence = Evidence { models, limits };
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    r.blkpos_init();
    let mut spectral_block = None;
    let mut texture = false;
    let flips = if let Some([a, b]) = extreme {
        let left = evidence.options(r, &blocks, a, tries)?;
        let right = evidence.options(r, &blocks, b, tries)?;
        joint(r, &left, &right, [a, b], tries)?.to_vec()
    } else if let (&[site], None) = (sites.as_slice(), prior) {
        let mut choices = evidence.options(r, &blocks, site, tries)?;
        if let Some(flip) = select(&mut choices) {
            vec![flip]
        } else {
            let (flip, g) = spectral_veto(r, &blocks, site, &choices, tries)?;
            spectral_block = Some(g);
            vec![flip]
        }
    } else if let (&[site], Some(held)) = (sites.as_slice(), skip) {
        let mut choices = evidence.options(r, &blocks, site, tries)?;
        if let Some(flip) = select(&mut choices) {
            vec![flip]
        } else {
            texture = true;
            vec![sweep::resolve(r, &blocks, held, site, &choices, tries)?]
        }
    } else {
        sites
            .iter()
            .map(|&site| evidence.choose(r, &blocks, site, tries))
            .collect::<Option<Vec<_>>>()?
    };
    let mut bytes = r.data.as_ref().clone();
    for &(at, bit) in &flips {
        bytes[at] ^= 128 >> bit;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.iv.len() != r.d.iv.len()
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || edit_vote::contradiction(&fixed)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    let repaired = fixed.d.coef_array();
    if motifs::encode(&fixed, &repaired)? != bytes {
        return None;
    }
    for &site in &sites {
        let iv = &r.d.iv[site];
        let (a, z) = (iv.m0 as usize, iv.m1 as usize);
        if (a..z).any(|m| full(r, m) && !evidence.agrees(&repaired[3 * m..3 * m + 3])) {
            return None;
        }
        let changes = (a * 3..z * 3)
            .filter(|&g| full(r, g / 3))
            .map(|g| (1..64).filter(|&k| blocks[g][k] != repaired[g][k]).count())
            .sum::<usize>();
        let before = baseline(r, a, z, extreme.is_some(), spectral_block)?;
        if changes < 4
            || byte_evidence::score_range(&fixed, a, z)? >= before
            || (sites.len() > 1
                && byte_evidence::score_patch(
                    r,
                    a,
                    &fixed.d.dc[3 * a..3 * z],
                    &fixed.pix[3 * a..3 * z],
                )? >= before)
        {
            return None;
        }
    }
    Some(Verified {
        bytes,
        flips,
        why: if texture {
            "color fits and the remaining brightness pattern resolve competing luma codes"
        } else {
            "independent color fits and seam scores agree within each displaced restart interval"
        },
    })
}
