use super::*;
use crate::jpeg::{
    edit_review::{self, Change},
    normal::log_probability,
};

mod grid;
mod profile;

pub(super) fn training_basis(
    r: &Repairer,
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
) -> Option<(Vec<Vec<f64>>, Vec<Vec<f64>>)> {
    let obs: Vec<_> = cells.iter().map(|&s| observe(r, noise, coef, s)).collect();
    grid::basis(&obs, r.geo().x, r.geo().y, &r.qt)
}

struct Observation {
    m: usize,
    coeff: [Block; 3],
    ids: Vec<usize>,
    cols: Vec<[f64; 64]>,
    coords: [[f64; 64]; 3],
    clipped: Vec<(usize, f64)>,
}
struct Prediction {
    mean: [[f64; 64]; 2],
    sd: [[f64; 64]; 2],
}

fn observe(r: &Repairer, noise: &Noise, coef: &[Block], s: Site) -> Observation {
    let mut clipped = Vec::new();
    let start = 3 * s.m;
    for i in 0..64 {
        let value = rgb(sample(&r.pix[start..], i));
        let dist = (0..3)
            .map(|c| {
                let sd = dot(noise.spatial[i], RGB[c].map(|v| v * v)).sqrt();
                (127.5 - (value[c] + 0.5).abs()) / sd
            })
            .fold(f64::INFINITY, f64::min);
        if dist < 1.5 {
            clipped.push((i, dist));
        }
    }
    Observation {
        m: s.m,
        coeff: std::array::from_fn(|i| coef[start + i]),
        ids: Vec::new(),
        cols: Vec::new(),
        coords: std::array::from_fn(|i| std::array::from_fn(|k| noise.coord(s, k)[i])),
        clipped,
    }
}

fn populate(
    sites: &mut [Observation],
    stride: usize,
    x: &[Vec<f64>],
    y: &[Vec<f64>],
) -> Option<usize> {
    let nx = x.first()?.len();
    let ny = y.first()?.len();
    if nx.checked_mul(ny)? > 256 {
        return None;
    }
    for s in sites {
        let a = 8 * (s.m % stride);
        let b = 8 * (s.m / stride);
        let xx = x.get(a..a + 8)?;
        let yy = y.get(b..b + 8)?;
        for v in 0..ny {
            if yy.iter().all(|row| row[v] == 0.) {
                continue;
            }
            for u in 0..nx {
                if xx.iter().all(|row| row[u] == 0.) {
                    continue;
                }
                if s.ids.len() >= 64 {
                    return None;
                }
                s.ids.push(v * nx + u);
                s.cols
                    .push(std::array::from_fn(|k| yy[k / 8][v] * xx[k % 8][u]));
            }
        }
    }
    Some(nx * ny)
}

#[derive(Default)]
struct Board {
    best: f64,
    next: f64,
    pick: Option<(Flip, ChangeRecord)>,
}
#[derive(Clone, Copy)]
struct ChangeRecord {
    g: usize,
    k: usize,
    value: f32,
}
impl Board {
    fn add(&mut self, score: f64, bit: Flip, mode: Option<ChangeRecord>) {
        if score > self.best {
            self.next = self.best;
            self.best = score;
            self.pick = mode.map(|m| (bit, m));
        } else {
            self.next = self.next.max(score);
        }
    }
    fn winner(self) -> Option<(Flip, ChangeRecord)> {
        (self.best > 32f64.ln() && self.best - self.next > 3f64.ln()).then_some(self.pick?)
    }
}

fn evidence(model: &Prediction, c: usize, k: usize, step: f64, old: f32, new: f32) -> Option<f64> {
    let prob = |v: f32| log_probability(f64::from(v), step, model.mean[c][k], model.sd[c][k]);
    let a = prob(old);
    let b = prob(new);
    if !a.is_finite() || !b.is_finite() || b > 0. {
        return None;
    }
    Some((b - a).min(b - (-b.exp_m1()).ln()))
}

struct Crossing {
    gain: f64,
    guarded: bool,
}

fn crossing(
    plane: Plane,
    qt: &[Block],
    s: &Observation,
    c: usize,
    k: usize,
    delta: f32,
) -> Option<Option<Crossing>> {
    let n = plane.normal;
    let sd = (dot(n, n) / 12.).sqrt();
    let err =
        dot(n, sample(&s.coeff, k)) - (0..3).map(|j| plane.tilt[j] * s.coords[j][k]).sum::<f64>();
    let widths: Triple = std::array::from_fn(|j| n[j].abs() * f64::from(qt[j][k]));
    let edge = 0.5 * widths.iter().sum::<f64>();
    let after = err + n[c] * f64::from(qt[c][k]) * f64::from(delta);
    if err.abs() <= edge || after.abs() >= edge {
        return Some(None);
    }
    let gain = mixed::density(after, widths, sd)?.ln() - mixed::density(err, widths, sd)?.ln();
    Some(Some(Crossing {
        gain,
        guarded: err.abs() > edge + sd && after.abs() + sd < edge && gain > 100f64.ln(),
    }))
}

fn possible(
    r: &Repairer,
    b: &[Block],
    obs: &[Observation],
    plane: Plane,
    model: Option<&[Prediction]>,
) -> bool {
    for (i, s) in obs.iter().enumerate() {
        for c in 0..2 {
            for k in 1..64 {
                let old = b[3 * s.m + c][k];
                if old.abs() < 2. {
                    continue;
                }
                let new = old.signum() * ((old.abs() as u32 ^ 1) as f32);
                if !crossing(plane, &r.qt, s, c, k, new - old)
                    .flatten()
                    .is_some_and(|v| v.guarded)
                {
                    continue;
                }
                if let Some(pred) = model {
                    if !evidence(&pred[i], c, k, f64::from(r.qt[c][k]), old, new)
                        .is_some_and(|v| v > 32f64.ln())
                    {
                        continue;
                    }
                }
                return true;
            }
        }
    }
    false
}

fn rank(
    r: &Repairer,
    b: &[Block],
    obs: &[Observation],
    plane: Plane,
    models: [&[Prediction]; 2],
    tries: &mut i64,
) -> Option<(Flip, ChangeRecord)> {
    let mut best = Board::default();
    let mut work = 1_500_000usize;
    for (i, s) in obs.iter().enumerate() {
        for c in 0..2 {
            let g = s.m * 3 + c;
            let span = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
            if !(1..=1024).contains(&span) || tries.checked_add(span)? > r.max_tries {
                return None;
            }
            let (flips, values, cost) = r.aligned_ac_options(g, r.raw_index());
            *tries = tries.checked_add(cost)?;
            if *tries > r.max_tries || flips.len() != values.len() {
                return None;
            }
            for (bit, alt) in flips.into_iter().zip(values) {
                work = work.checked_sub(64)?;
                if alt[0] != b[g][0] {
                    return None;
                }
                let mut count = 0;
                let mut score = f64::INFINITY;
                let mut pick = None;
                let mut crossed = false;
                for k in 1..64 {
                    let old = b[g][k];
                    let new = alt[k];
                    if new == old {
                        continue;
                    }
                    count += 1;
                    let q = f64::from(r.qt[c][k]);
                    for model in models {
                        score = score.min(evidence(&model[i], c, k, q, old, new)?);
                    }
                    if score <= best.next {
                        break;
                    }
                    if let Some(hit) = crossing(plane, &r.qt, s, c, k, new - old)? {
                        crossed = true;
                        score = score.min(hit.gain);
                        if (old - new).abs() == 1. && old * new > 0. && hit.guarded {
                            pick = Some(ChangeRecord { g, k, value: new });
                        }
                    }
                }
                if count > 0 && crossed && score > best.next {
                    best.add(score, bit, if count == 1 { pick } else { None });
                }
            }
        }
    }
    best.winner()
}

pub(in crate::jpeg) fn second(
    r: &mut Repairer,
    original: &[u8],
    prior: Flip,
    tries: &mut i64,
) -> Option<Correction> {
    let (at, bit) = prior;
    if bit >= 8
        || at >= original.len()
        || original.len() != r.data.len()
        || !eligible(r, *tries)
        || r.geo().x.max(r.geo().y) > 128
        || r.d.n > 180
        || *tries >= r.max_tries
        || bit_consensus::amplitudes(r, at)? & (128 >> bit) == 0
    {
        return None;
    }
    let first = containing_block(r, at, bit)?;
    if first % 3 == 2 {
        return None;
    }
    let mut old = r.data.as_ref().clone();
    old[at] ^= 128 >> bit;
    if old != original || original[at] == 255 || r.data[at] == 255 {
        return None;
    }
    *tries += 1;
    let src = Repairer::from_shared(old, r.sh.clone(), false);
    if !byte_repair::complete(&src) || src.d.blk_pos != r.d.blk_pos || src.d.dc != r.d.dc {
        return None;
    }
    let b = r.d.coef_array();
    let previous = src.d.coef_block(first);
    let mut modes = (1..64).filter(|&k| previous[k] != b[first][k]);
    let k = modes.next()?;
    if modes.next().is_some()
        || (k >= 8 && k % 8 != 0)
        || previous[k].abs() != 1.
        || previous[k] != -b[first][k]
        || b[3 * (first / 3) + 1 - first % 3][k].abs() != 1.
    {
        return None;
    }
    let iv = first / 3 / r.d.hdr().ri;
    let noise = Noise::new(&r.qt);
    let cells: Vec<_> = sites(r).into_iter().filter(|s| s.interval != iv).collect();
    let coef: Vec<Block> = b
        .iter()
        .enumerate()
        .map(|(j, t)| std::array::from_fn(|k| t[k] * r.qt[j % 3][k]))
        .collect();
    let plane = Plane::learn(&noise, &coef, cells.clone())?;
    let mut data: Vec<_> = cells
        .iter()
        .map(|&s| observe(r, &noise, &coef, s))
        .collect();
    if !possible(r, &b, &data, plane, None) {
        return None;
    }
    let (x, y) = grid::basis(&data, r.geo().x, r.geo().y, &r.qt)?;
    let knots = populate(&mut data, r.geo().mcux, &x, &y)?;
    let mut model = profile::prepare(&data, knots, &r.qt, plane.normal[1])?;
    let broad = model.fit(0.40)?;
    if !possible(r, &b, &data, plane, Some(&broad)) {
        return None;
    }
    let small = model.fit(0.30)?;
    r.blkpos_init();
    let (p, m) = rank(r, &b, &data, plane, [&small, &broad], tries)?;
    if p.0 == at || m.g / 3 / r.d.hdr().ri == iv || tries.checked_add(2)? > r.max_tries {
        return None;
    }
    let held = m.g / 3 / r.d.hdr().ri;
    let clean = cells.into_iter().filter(|s| s.interval != held).collect();
    let control = Plane::learn(&noise, &coef, clean)?;
    let target = data.iter().find(|s| s.m == m.g / 3)?;
    if !crossing(control, &r.qt, target, m.g % 3, m.k, m.value - b[m.g][m.k])??.guarded {
        return None;
    }
    let fix = edit_review::replay(
        r,
        b,
        Change {
            g: m.g,
            k: m.k,
            value: m.value,
        },
        false,
        tries,
    )?;
    if (fix.offset, fix.bit) != p {
        return None;
    }
    *tries += 1;
    let mut bytes = fix.bytes.clone();
    bytes[at] ^= 128 >> bit;
    let mut separate = Repairer::from_shared(bytes, r.sh.clone(), false);
    separate.max_tries = r.max_tries;
    if !byte_repair::complete(&separate)
        || separate.d.blk_pos != src.d.blk_pos
        || separate.d.dc != src.d.dc
    {
        return None;
    }
    let reverse = super::repair(&mut separate, tries)?;
    (reverse.bytes == fix.bytes && (reverse.offset, reverse.bit) == prior).then_some(fix)
}
