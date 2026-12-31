use super::{
    ac_repeat::Correction, byte_evidence, byte_repair, byte_restarts, edit_vote, motifs,
    scan::Block, Repairer,
};
use std::ops::Range;

type Flip = (usize, u8);
type Scores = [f64; 4];
const MODES: f64 = 54.;

struct Span {
    index: usize,
    raw: Range<usize>,
    mcus: Range<usize>,
    applied: Flip,
}

fn spans(r: &Repairer, edits: [Flip; 2]) -> Option<[Span; 2]> {
    let d = &r.d;
    if d.valid
        || !d.bogus.is_empty()
        || d.intervals.len() != d.iv.len()
        || byte_restarts::valid_with_fill(&r.data, &r.sh)
    {
        return None;
    }
    let mut offset = d.start;
    let mut failed = Vec::new();
    for (iv, bytes) in d.iv.iter().zip(motifs::restart_runs(r)?) {
        let raw = offset..offset + bytes.len();
        offset = raw.end + 2;
        if !iv.valid {
            let applied = edits.iter().copied().find(|&(p, _)| raw.contains(&p))?;
            failed.push(Span {
                index: iv.k,
                raw,
                mcus: iv.m0 as usize..iv.m1 as usize,
                applied,
            });
        }
    }
    failed.try_into().ok()
}

fn full(r: &Repairer, m: usize) -> bool {
    let geo = r.geo();
    (m % geo.mcux + 1) * 8 <= geo.x && (m / geo.mcux + 1) * 8 <= geo.y
}

fn modes() -> impl Iterator<Item = (usize, usize)> {
    (0..64).filter_map(|k| {
        let order = k / 8 + k % 8;
        (order >= 4).then_some((k, if order < 8 { 1 } else { 2 }))
    })
}

#[derive(Clone, Copy, Default)]
struct Moments {
    n: usize,
    sum: [[f64; 3]; 3],
    overlap: [[usize; 3]; 3],
    witnesses: [[usize; 3]; 3],
    last: [[Option<usize>; 3]; 3],
}

impl Moments {
    fn add(&mut self, m: usize, v: [f64; 3]) {
        self.n += 1;
        for i in 0..3 {
            for j in 0..3 {
                self.sum[i][j] += v[i] * v[j];
                if v[i] != 0. && v[j] != 0. {
                    self.overlap[i][j] += 1;
                    if self.last[i][j].replace(m) != Some(m) {
                        self.witnesses[i][j] += 1;
                    }
                }
            }
        }
    }

    fn fit(&self, x: usize, y: usize) -> Option<Line> {
        let (xx, xy, yy) = (self.sum[x][x], self.sum[x][y], self.sum[y][y]);
        if xx <= 0. || yy <= 0. || self.overlap[x][y] < 16 || self.witnesses[x][y] < 4 {
            return None;
        }
        let slope = xy / xx;
        Some(Line {
            slope,
            variance: ((yy - slope * xy) / self.n as f64).max(1.),
            strength: slope * xy / yy,
        })
    }
}

#[derive(Clone, Copy)]
struct Line {
    slope: f64,
    variance: f64,
    strength: f64,
}

impl Line {
    fn loss(self, x: f64, y: f64) -> f64 {
        (y - self.slope * x).powi(2) / self.variance
    }
}

struct Model {
    source: usize,
    target: usize,
    fits: [[Line; 3]; 2],
}

impl Model {
    fn fit(r: &Repairer, blocks: &[Block], bad: &[Span; 2]) -> Option<Self> {
        let mut train = [[Moments::default(); 3]; 2];
        for iv in &r.d.iv {
            if bad.iter().any(|s| s.index == iv.k) {
                continue;
            }
            let stats = &mut train[iv.k % 2];
            for m in iv.m0 as usize..iv.m1 as usize {
                if !full(r, m) {
                    continue;
                }
                for (k, band) in modes() {
                    let v = std::array::from_fn(|c| f64::from(blocks[3 * m + c][k] * r.qt[c][k]));
                    stats[0].add(m, v);
                    stats[band].add(m, v);
                }
            }
        }
        let fit = |stats: &[Moments; 3]| {
            let all = &stats[0];
            if all.n < 16 * MODES as usize {
                return None;
            }
            let mut planes = [0usize, 1, 2];
            planes.sort_by(|&i, &j| all.sum[j][j].total_cmp(&all.sum[i][i]));
            let [x, a, b] = planes;
            if all.sum[x][x] < 4. * all.sum[a][a] {
                return None;
            }
            let (y, pooled) = [a, b]
                .into_iter()
                .filter_map(|y| Some((y, all.fit(x, y)?)))
                .max_by(|a, b| a.1.strength.total_cmp(&b.1.strength))?;
            let lines = [pooled, stats[1].fit(x, y)?, stats[2].fit(x, y)?];
            if pooled.strength < 0.25
                || lines
                    .iter()
                    .any(|l| l.strength < 0.0625 || l.slope * pooled.slope <= 0.)
            {
                return None;
            }
            Some((x, y, lines))
        };
        let (source, target, a) = fit(&train[0])?;
        let (x, y, b) = fit(&train[1])?;
        if (x, y) != (source, target)
            || a.iter()
                .zip(b)
                .any(|(u, v)| (u.slope - v.slope).abs() > 0.5 * u.slope.abs().max(v.slope.abs()))
        {
            return None;
        }
        Some(Self {
            source,
            target,
            fits: [a, b],
        })
    }

    fn score(&self, r: &Repairer, blocks: &[Block]) -> Scores {
        let mut loss = [0.; 4];
        for (k, band) in modes() {
            let value = |c: usize| f64::from(blocks[c][k] * r.qt[c][k]);
            let (x, y) = (value(self.source), value(self.target));
            for (i, lines) in self.fits.iter().enumerate() {
                loss[2 * i] += lines[0].loss(x, y);
                loss[2 * i + 1] += lines[band].loss(x, y);
            }
        }
        loss
    }

    fn suspect(&self, r: &Repairer, blocks: &[Block], m: usize) -> bool {
        if !full(r, m) {
            return false;
        }
        let s = self.score(r, &blocks[m * 3..m * 3 + 3]);
        s[1].min(s[3]) >= 1.5 * MODES
    }
}

struct Choice {
    flip: Flip,
    gain: Scores,
    supported: bool,
}

fn compare(
    model: &Model,
    r: &Repairer,
    old: &[Block],
    new: &[Block],
    span: &Span,
    flip: Flip,
) -> Choice {
    let mut gain = [0.; 4];
    let mut changes = 0;
    let mut supported = false;
    for m in span.mcus.clone() {
        let (a, b) = (&old[3 * m..3 * m + 3], &new[3 * m..3 * m + 3]);
        if a == b {
            continue;
        }
        changes += a.iter().zip(b).filter(|(u, v)| u != v).count();
        if !full(r, m) {
            continue;
        }
        let before = model.score(r, a);
        let after = model.score(r, b);
        for j in 0..4 {
            gain[j] += before[j] - after[j];
        }
        let x = model.source;
        let witnesses = modes()
            .filter(|&(k, _)| {
                let y = model.target;
                let observed = f64::from(a[y][k] * r.qt[y][k]);
                let prior = f64::from(a[x][k] * r.qt[x][k]);
                let proposed = f64::from(b[x][k] * r.qt[x][k]);
                model.fits.iter().all(|lines| {
                    let line = lines[0];
                    proposed * observed * line.slope > 0.
                        && line.loss(proposed, observed) < line.loss(prior, observed)
                })
            })
            .take(2)
            .count();
        supported = witnesses == 2
            && a[x][0] == b[x][0]
            && before[1].min(before[3]) >= 1.5 * MODES
            && after.iter().all(|&e| e <= 1.25 * MODES);
    }
    Choice {
        flip,
        gain,
        supported: supported && changes == 1,
    }
}

fn select(choices: &[Choice]) -> Option<Flip> {
    let pick = choices.iter().find(|p| {
        p.supported
            && p.gain.iter().all(|&g| g >= 16.)
            && choices.iter().all(|other| {
                other.flip == p.flip || p.gain.iter().zip(other.gain).all(|(&a, b)| a - b >= 4.)
            })
    })?;
    Some(pick.flip)
}

fn local_cost_ok(incumbent: &Repairer, trial: &Repairer, mcus: Range<usize>) -> bool {
    let score = |r| byte_evidence::score_range(r, mcus.start, mcus.end);
    matches!((score(incumbent), score(trial)), (Some(a), Some(b)) if b - a < byte_evidence::MIN_MARGIN)
}

pub(super) fn alternative(
    received: &[u8],
    incumbent: &Repairer,
    edits: [Flip; 2],
    tries: &mut i64,
) -> Option<Correction> {
    if !byte_repair::complete(incumbent)
        || incumbent.max_tries <= 0
        || received.len() != incumbent.data.len()
        || received.len() > 512 << 10
        || incumbent.d.hdr().ri == 0
        || incumbent.d.n > 512
        || incumbent.geo().hv.as_slice() != [(1, 1); 3]
        || !incumbent.d.hdr().allow_ycbcr
        || !incumbent.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !incumbent.d.hdr().comps.iter().map(|s| s.id).eq([1, 2, 3])
        || received.get(2..4) != Some(&[255, 224])
        || received.get(6..11) != Some(b"JFIF\0")
        || edits[0].0 == edits[1].0
        || edit_vote::consistency(incumbent) != Some(true)
    {
        return None;
    }
    let mut replay = received.to_vec();
    for (at, bit) in edits {
        if bit >= 8 || at < incumbent.d.start || at >= incumbent.d.eoi? {
            return None;
        }
        replay[at] ^= 128 >> bit;
    }
    let old = incumbent.d.coef_array();
    if replay != *incumbent.data || motifs::encode(incumbent, &old)? != replay {
        return None;
    }
    let mut trial = byte_repair::decode(received).ok()??;
    let spans = spans(&trial, edits)?;
    let model = Model::fit(incumbent, &old, &spans)?;
    let mut reader = byte_restarts::Interval::default();
    let mut probes = (65536 / old.len())
        .min(192)
        .min((32 << 20) / received.len());
    let mut work = 48usize << 20;
    let mut answer = None;
    for span in &spans {
        if !span.mcus.clone().any(|m| model.suspect(incumbent, &old, m)) {
            continue;
        }
        let mut raw = received[span.raw.clone()].to_vec();
        let count = span.mcus.len();
        let attempts = 8 * raw.len();
        if attempts > 8192
            || tries.checked_add(attempts as i64)? > incumbent.max_tries
            || reader.boundary(&raw, &incumbent.sh, count) == Some(raw.len())
        {
            return None;
        }
        work = work.checked_sub((raw.len() + 64 * count * 3) * attempts)?;
        let (at, bit) = span.applied;
        let mut base = replay.clone();
        base[at] ^= 128 >> bit;
        let mut choices = Vec::new();
        for i in 0..raw.len() {
            for bit in 0..8 {
                *tries += 1;
                let flip = (span.raw.start + i, bit);
                raw[i] ^= 128 >> bit;
                let complete = reader.boundary(&raw, &incumbent.sh, count) == Some(raw.len());
                raw[i] ^= 128 >> bit;
                if !complete || flip == span.applied {
                    continue;
                }
                probes = probes.checked_sub(1)?;
                let mut bytes = base.clone();
                bytes[flip.0] ^= 128 >> bit;
                trial.load(bytes);
                if !byte_repair::complete(&trial) {
                    return None;
                }
                choices.push(compare(
                    &model,
                    incumbent,
                    &old,
                    &trial.d.coef_array(),
                    span,
                    flip,
                ));
            }
        }
        let Some((offset, bit)) = select(&choices) else {
            continue;
        };
        let mut bytes = base;
        bytes[offset] ^= 128 >> bit;
        trial.load(bytes);
        if answer.is_some()
            || !byte_repair::complete(&trial)
            || trial.d.dc != incumbent.d.dc
            || trial.d.blk_pos != incumbent.d.blk_pos
            || trial.first_conflict().is_some()
            || edit_vote::contradiction(&trial)
            || edit_vote::consistency(&trial) != Some(true)
            || !local_cost_ok(incumbent, &trial, span.mcus.clone())
            || motifs::encode(&trial, &trial.d.coef_array())? != *trial.data
        {
            return None;
        }
        byte_evidence::score(&trial)?;
        answer = Some(Correction {
            bytes: trial.data.as_ref().clone(),
            offset,
            bit,
        });
    }
    answer
}
