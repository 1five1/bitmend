use super::{fdct, sample_grid, Channels, Repairer};
use crate::jpeg::{
    ac_repeat::Correction, byte_evidence, byte_repair, byte_restarts, edit_vote, motifs,
};
use std::ops::Range;

type Flip = (usize, u8);

struct Span {
    index: usize,
    raw: Range<usize>,
    mcus: Range<usize>,
    applied: Flip,
}

fn damaged(input: &Repairer, edits: [Flip; 2]) -> Option<[Span; 2]> {
    let d = &input.d;
    if d.valid
        || d.hdr().ri == 0
        || d.intervals.len() != d.iv.len()
        || !d.bogus.is_empty()
        || byte_restarts::valid_with_fill(&input.data, &input.sh)
    {
        return None;
    }
    let mut start = d.start;
    let mut result = Vec::new();
    for (index, run) in motifs::restart_runs(input)?.iter().enumerate() {
        let raw = start..start + run.len();
        start = raw.end + 2;
        let iv = &d.iv[index];
        if !iv.valid {
            let applied = edits.iter().copied().find(|&(p, _)| raw.contains(&p))?;
            result.push(Span {
                index,
                raw,
                mcus: iv.m0 as usize..iv.m1 as usize,
                applied,
            });
        }
    }
    result.try_into().ok()
}

fn median(values: &mut [f64]) -> f64 {
    let n = values.len() / 2;
    *values.select_nth_unstable_by(n, f64::total_cmp).1
}

struct Spread {
    center: f64,
    scale: f64,
}

impl Spread {
    fn fit(mut values: Vec<f64>) -> Self {
        let center = median(&mut values);
        for v in &mut values {
            *v = (*v - center).abs();
        }
        Self {
            center,
            scale: 1.4826 * median(&mut values),
        }
    }

    fn z(&self, x: f64) -> f64 {
        (x - self.center) / self.scale
    }
}

fn high() -> impl Iterator<Item = usize> {
    (0..64).filter(|&k| k / 8 + k % 8 >= 3)
}

fn power(ac: &Channels, plane: usize) -> f64 {
    high().map(|k| f64::from(ac[plane][k]).powi(2)).sum()
}

struct Relation {
    source: usize,
    target: usize,
    slope: f64,
    variance: [f64; 64],
}

impl Relation {
    fn fit(
        samples: &[Channels],
        q: &Channels,
        source: usize,
        target: usize,
    ) -> Option<(Self, f64)> {
        let (mut xx, mut xy, mut yy) = (0., 0., 0.);
        for sample in samples {
            for k in high() {
                let x = f64::from(sample[source][k]);
                let y = f64::from(sample[target][k]);
                let w = 1. / (1. + f64::from(q[target][k]).powi(2) / 12.);
                xx += w * x * x;
                xy += w * x * y;
                yy += w * y * y;
            }
        }
        if xx <= 0. || yy <= 0. {
            return None;
        }
        let strength = xy * xy / (xx * yy);
        let slope = xy / xx;
        let variance = std::array::from_fn(|k| {
            1. + (f64::from(q[target][k]).powi(2) + (slope * f64::from(q[source][k])).powi(2)) / 12.
        });
        Some((
            Self {
                source,
                target,
                slope,
                variance,
            },
            strength,
        ))
    }

    fn error(&self, ac: &Channels) -> f64 {
        high()
            .map(|k| {
                let e = f64::from(ac[self.target][k]) - self.slope * f64::from(ac[self.source][k]);
                (e * e / self.variance[k]).ln_1p()
            })
            .sum()
    }
}

struct Fold {
    relation: Relation,
    energy: Spread,
    error: Spread,
}

#[derive(Clone, Copy)]
struct Score {
    energy: f64,
    error: f64,
}

impl Score {
    fn outlier(self) -> bool {
        self.energy.max(self.error) >= 3.
    }

    fn ordinary(self) -> bool {
        self.energy.max(self.error) <= 2.
    }

    fn loss(self) -> f64 {
        self.energy * self.energy + self.error * self.error
    }
}

impl Fold {
    fn fit(samples: &[Channels], q: &Channels) -> Option<Self> {
        if samples.len() < 12 {
            return None;
        }
        let powers = |s| samples.iter().map(|a| power(a, s)).collect::<Vec<_>>();
        let mut sorted = [0, 1, 2].map(|s| (s, median(&mut powers(s))));
        sorted.sort_by(|a, b| b.1.total_cmp(&a.1));
        let (source, level) = sorted[0];
        let quantization: f64 = high().map(|k| f64::from(q[source][k]).powi(2) / 12.).sum();
        if level <= 4. * sorted[1].1.max(quantization) {
            return None;
        }
        let (relation, strength) = (0..3)
            .filter(|&s| s != source)
            .filter_map(|s| Relation::fit(samples, q, source, s))
            .max_by(|a, b| a.1.total_cmp(&b.1))?;
        if strength < 0.15 {
            return None;
        }
        let mut energy = Spread::fit(powers(source).into_iter().map(f64::ln_1p).collect());
        if energy.scale > 0.5 {
            return None;
        }
        energy.scale = energy.scale.max((2. / high().count() as f64).sqrt());
        let mut error = Spread::fit(samples.iter().map(|a| relation.error(a)).collect());
        error.scale = error.scale.max(1.);
        Some(Self {
            relation,
            energy,
            error,
        })
    }

    fn score(&self, ac: &Channels) -> Score {
        Score {
            energy: self.energy.z(power(ac, self.relation.source).ln_1p()).abs(),
            error: self.error.z(self.relation.error(ac)).max(0.),
        }
    }
}

fn full(r: &Repairer, m: usize) -> bool {
    let geo = r.geo();
    let (h, v) = geo.hv[0];
    (m % geo.mcux + 1) * 8 * h <= geo.x && (m / geo.mcux + 1) * 8 * v <= geo.y
}

fn coefficients(r: &Repairer, m: usize) -> Channels {
    let (h, v) = r.geo().hv[0];
    sample_grid(&r.pix[m * r.ns..(m + 1) * r.ns], h, v).map(|b| fdct(&b))
}

struct Check {
    folds: [Fold; 2],
    m: usize,
    old: [Score; 2],
}

impl Check {
    fn new(r: &Repairer, spans: &[Span; 2]) -> Option<Self> {
        let _ = r.color_scan()?;
        let mut sample = [vec![], vec![]];
        for iv in &r.d.iv {
            if spans.iter().any(|s| s.index == iv.k) {
                continue;
            }
            for m in iv.m0 as usize..iv.m1 as usize {
                if full(r, m) {
                    sample[iv.k % 2].push(coefficients(r, m));
                }
            }
        }
        let q = [r.qt[0], r.qt[1], r.qt[2]];
        let folds = [Fold::fit(&sample[0], &q)?, Fold::fit(&sample[1], &q)?];
        let (a, b) = (&folds[0].relation, &folds[1].relation);
        if a.source != b.source
            || a.target != b.target
            || (a.slope - b.slope).abs() > 0.25 * a.slope.abs().max(b.slope.abs())
        {
            return None;
        }
        let mut found = None;
        for m in spans
            .iter()
            .flat_map(|s| s.mcus.clone())
            .filter(|&m| full(r, m))
        {
            let ac = coefficients(r, m);
            let old = folds.each_ref().map(|f| f.score(&ac));
            if old.iter().all(|s| s.outlier()) && found.replace((m, old)).is_some() {
                return None;
            }
        }
        let (m, old) = found?;
        Some(Self { folds, m, old })
    }

    fn improvement(&self, trial: &Repairer, incumbent: &Repairer, span: &Span) -> Option<bool> {
        let new = coefficients(trial, self.m);
        let mut strong = true;
        for (i, fold) in self.folds.iter().enumerate() {
            let before = self.old[i];
            let after = fold.score(&new);
            if after.loss() >= before.loss() {
                return None;
            }
            strong &= after.ordinary()
                && after.energy < before.energy
                && after.error < before.error
                && before.loss() - after.loss() > 6.;
        }
        let plane = self.folds[0].relation.source;
        let mut changes = 0;
        for g in span.mcus.start * trial.ns..span.mcus.end * trial.ns {
            changes += usize::from(trial.pix[g] != incumbent.pix[g]);
            if trial.d.dc[g] != incumbent.d.dc[g]
                || (trial.pix[g] != incumbent.pix[g]
                    && (g / trial.ns != self.m || trial.geo().blk_comp[g] != plane))
            {
                strong = false;
            }
        }
        Some(strong && changes == 1)
    }
}

pub(in crate::jpeg) fn alternative(
    received: &[u8],
    incumbent: &Repairer,
    edits: [Flip; 2],
    tries: &mut i64,
) -> Option<Correction> {
    if !byte_repair::complete(incumbent)
        || received.len() != incumbent.data.len()
        || received.len() > 512 << 10
        || incumbent.d.n > 512
        || incumbent.d.hdr().ri == 0
        || !matches!(incumbent.geo().ncomp, 1 | 3)
        || edits[0].0 == edits[1].0
        || incumbent.max_tries <= 0
    {
        return None;
    }
    let mut replay = received.to_vec();
    for (p, bit) in edits {
        if bit > 7 || p < incumbent.d.start || p >= incumbent.d.eoi? {
            return None;
        }
        replay[p] ^= 128 >> bit;
    }
    if replay != *incumbent.data
        || edit_vote::consistency(incumbent) != Some(true)
        || motifs::encode(incumbent, &incumbent.d.coef_array())? != replay
    {
        return None;
    }
    let mut trial = byte_repair::decode(received).ok()??;
    let spans = damaged(&trial, edits)?;
    let hard = incumbent.first_conflict().map(|g| g / incumbent.ns);
    let color = if received.get(2..4) == Some(&[255, 224]) && received.get(6..11) == Some(b"JFIF\0")
    {
        incumbent.color_scan()
    } else {
        None
    };
    let impossible = hard.or_else(|| {
        let scan = color.as_ref()?;
        spans.iter().flat_map(|s| s.mcus.clone()).find(|&m| {
            full(incumbent, m) && super::contradiction::incompatible(scan, scan.frame(m))
        })
    });
    let check = if impossible.is_none() {
        Some(Check::new(incumbent, &spans)?)
    } else {
        None
    };
    let m = impossible.or_else(|| check.as_ref().map(|c| c.m))?;
    if !full(incumbent, m) {
        return None;
    }
    let span = spans.iter().find(|s| s.mcus.contains(&m))?;
    if color.as_ref().is_some_and(|scan| {
        (0..incumbent.d.n).any(|j| {
            !span.mcus.contains(&j)
                && full(incumbent, j)
                && super::contradiction::incompatible(scan, scan.frame(j))
        })
    }) {
        return None;
    }
    let mut raw = received[span.raw.clone()].to_vec();
    let n = span.mcus.len();
    let attempts = 8 * raw.len();
    if attempts as i64 > incumbent.max_tries
        || attempts > 8192
        || (raw.len() + 64 * n * incumbent.ns) * attempts > 48 << 20
    {
        return None;
    }
    let mut reader = byte_restarts::Interval::default();
    if reader.boundary(&raw, &incumbent.sh, n) == Some(raw.len()) {
        return None;
    }
    let (old, oldbit) = span.applied;
    replay[old] ^= 128 >> oldbit;
    let mut quota = 64;
    let mut winner = None;
    for i in 0..raw.len() {
        for bit in 0..8u8 {
            let offset = span.raw.start + i;
            if (offset, bit) == (old, oldbit) {
                continue;
            }
            *tries = tries.checked_add(1)?;
            raw[i] ^= 128 >> bit;
            let ok = reader.boundary(&raw, &incumbent.sh, n) == Some(raw.len());
            raw[i] ^= 128 >> bit;
            if !ok {
                continue;
            }
            if quota == 0 {
                return None;
            }
            quota -= 1;
            let mut bytes = replay.clone();
            bytes[offset] ^= 128 >> bit;
            trial.load(bytes);
            if !byte_repair::complete(&trial)
                || trial.first_conflict().is_some()
                || edit_vote::consistency(&trial) != Some(true)
                || motifs::encode(&trial, &trial.d.coef_array())? != *trial.data
                || byte_evidence::score(&trial).is_none()
                || color.as_ref().is_some_and(|scan| {
                    span.mcus.clone().any(|j| {
                        full(&trial, j)
                            && super::contradiction::incompatible(
                                scan,
                                &trial.pix[j * trial.ns..(j + 1) * trial.ns],
                            )
                    })
                })
            {
                continue;
            }
            let supported = if let Some(model) = &check {
                let Some(strong) = model.improvement(&trial, incumbent, span) else {
                    continue;
                };
                strong
            } else {
                true
            };
            if winner.is_some() {
                return None;
            }
            winner = Some((
                Correction {
                    bytes: trial.data.as_ref().clone(),
                    offset,
                    bit,
                },
                supported,
            ));
        }
    }
    let (result, supported) = winner?;
    supported.then_some(result)
}
