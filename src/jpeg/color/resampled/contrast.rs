use super::*;
use crate::jpeg::{ac_repeat::Correction, scan::ext};

#[derive(Default)]
struct Contrast {
    weight: f64,
    mean: f64,
    loss: f64,
}
impl Contrast {
    fn add(&mut self, raw: f64, precision: f64) {
        let w = precision * precision;
        let d = raw - self.mean;
        self.weight += w;
        self.mean += d * w / self.weight;
        self.loss += w * d * (raw - self.mean);
    }
}

#[derive(Clone, Copy, Debug)]
struct Step {
    g: usize,
    offset: usize,
    bit: u8,
    delta: i64,
}

struct Vote {
    winner: Option<Step>,
    loss: [f64; 2],
    rivals: [f64; 2],
}
impl Vote {
    fn new() -> Self {
        Self {
            winner: None,
            loss: [f64::INFINITY; 2],
            rivals: [f64::INFINITY; 2],
        }
    }
    fn add(&mut self, step: Step, loss: [f64; 2]) {
        let replace = loss[0] < self.loss[0];
        let rival = if replace { self.loss } else { loss };
        for (x, y) in self.rivals.iter_mut().zip(rival) {
            *x = x.min(y);
        }
        if replace {
            self.winner = Some(step);
            self.loss = loss;
        }
    }
    fn pick(self, initial: [f64; 2]) -> Option<Step> {
        let total = self.loss.iter().sum::<f64>();
        let next = self.rivals.iter().sum::<f64>();
        if total + 8. >= next || total * 1.2 >= next {
            return None;
        }
        for i in 0..2 {
            let s = self.loss[i];
            if !s.is_finite()
                || s > 25.
                || initial[i] < 64.
                || s * 3. >= initial[i]
                || s >= self.rivals[i]
            {
                return None;
            }
        }
        self.winner
    }
}

struct Sample {
    residual: [f64; 2],
    precision: [f64; 2],
    luma: [f64; 4],
}

fn sample(field: &Field, fits: &[Model; 2], m: usize) -> Sample {
    let t = &field.tiles[m];
    let mut luma = [0.; 4];
    let mut sum = 0.;
    for (s, (a, b)) in field.maps[t.map].kernels.iter().enumerate().rev() {
        sum += f64::from(a[0]) * f64::from(b[0]);
        luma[s] = sum;
    }
    Sample {
        residual: fits
            .each_ref()
            .map(|f| dot(t.observation(&t.data, 0), f.beta)),
        precision: fits.each_ref().map(|f| f.precision[t.map][0]),
        luma,
    }
}

fn cost(samples: &[Sample], start: usize, onset: [f64; 2], suffix: [f64; 2]) -> [f64; 2] {
    std::array::from_fn(|i| {
        let mut x = Contrast::default();
        for (m, t) in samples.iter().enumerate() {
            let delta = if m < start {
                0.
            } else if m == start {
                onset[i]
            } else {
                suffix[i]
            };
            x.add(t.residual[i] + delta, t.precision[i]);
        }
        x.loss
    })
}

fn choose(
    r: &Repairer,
    field: &Field,
    fits: &[Model; 2],
    lo: usize,
    hi: usize,
    tries: &mut i64,
) -> Option<Step> {
    let samples: Vec<_> = (lo..hi).map(|m| sample(field, fits, m)).collect();
    let initial = cost(&samples, samples.len(), [0.; 2], [0.; 2]);
    if initial.iter().any(|&v| v < 64.) {
        return None;
    }
    let mut rank = Vote::new();
    for g in lo * r.ns..hi * r.ns {
        let (stop, n) = r.dc_amplitude(g);
        if n == 0 {
            continue;
        }
        if n > 11 || tries.checked_add(n as i64)? > r.max_tries {
            return None;
        }
        let start = stop.checked_sub(n)?;
        let word = (start..stop).fold(0i64, |a, p| {
            2 * a + i64::from((r.d.buf[p / 8] >> (7 - p % 8)) & 1)
        });
        let m = g / r.ns - lo;
        let s = r.geo().blk_comp[g];
        for p in start..stop {
            *tries += 1;
            let offset = r.d.start + *r.raw_index().get(p / 8)?;
            let bit = (p % 8) as u8;
            if r.data[offset] == 255 || r.data[offset] ^ (128 >> bit) == 255 {
                continue;
            }
            let delta = ext(word ^ (1 << (stop - p - 1)), n as u32) - ext(word, n as u32);
            let unit = delta as f64 * f64::from(r.qt[s][0]);
            let suffix = fits.each_ref().map(|f| match s {
                0 => unit,
                1 => unit * f.beta[3],
                _ => unit * f.beta[4],
            });
            let onset = if s == 0 {
                suffix.map(|v| v * samples[m].luma[g % r.ns])
            } else {
                suffix
            };
            let loss = cost(&samples, m, onset, suffix);
            if loss.iter().any(|v| !v.is_finite()) {
                return None;
            }
            rank.add(
                Step {
                    g,
                    offset,
                    bit,
                    delta,
                },
                loss,
            );
        }
    }
    rank.pick(initial)
}

fn support(t: &Tile, after: &Components, f: &Model) -> (f64, f64) {
    let mut gain = 0.;
    let mut power = 0.;
    for k in 1..64 {
        let z = f.precision[t.map][k];
        let a = dot(t.observation(&t.data, k), f.beta) * z;
        let b = dot(t.observation(after, k), f.beta) * z;
        gain += a * a - b * b;
        power += (b - a).powi(2);
    }
    (gain, power)
}

pub(in crate::jpeg) fn repair(r: &mut Repairer, tries: &mut i64) -> Option<Correction> {
    if unsupported(r, *tries) || r.ns != 6 || r.d.hdr().ri < 6 {
        return None;
    }
    let mut blocks = r.d.coef_array();
    let field = Field::new(r, &blocks);
    let suspects = field.locate(false, None)?;
    let &[site] = suspects.as_slice() else {
        return None;
    };
    let w = r.geo().mcux;
    let fits = field.learn_grid(&[site], None, (w % 2 == 0).then_some(w))?;
    let iv = &r.d.iv[site];
    let (lo, hi) = (iv.m0 as usize, iv.m1 as usize);
    if hi - lo < 6 {
        return None;
    }
    let Step {
        g,
        offset,
        bit,
        delta,
    } = choose(r, &field, &fits, lo, hi, tries)?;
    let m = g / r.ns;
    let geo = r.geo();
    if geo.blk_comp[g] != 0
        || g % r.ns == 0
        || m < lo + 2
        || hi - m < 3
        || delta.abs() < 2
        || 8 * geo.blk_bx[g] >= geo.x
        || 8 * geo.blk_by[g] >= geo.y
        || *tries >= r.max_tries
        || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    *tries += 1;
    for j in g..hi * r.ns {
        if geo.blk_comp[j] == 0 {
            blocks[j][0] += delta as f32;
        }
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    if motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    let repaired = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&repaired)
        || repaired.d.blk_pos != r.d.blk_pos
        || repaired.d.ac != r.d.ac
        || repaired.d.coef_array() != blocks
        || repaired.first_conflict().is_some()
        || edit_vote::contradiction(&repaired)
        || edit_vote::consistency(&repaired) == Some(false)
        || (0..r.d.n).any(|i| feasible::conflicts(&repaired, i))
    {
        return None;
    }
    let projected =
        |j: usize| field.maps[field.tiles[j].map].project(&blocks[j * r.ns..(j + 1) * r.ns], &r.qt);
    let onset = projected(m);
    let mut residual = 0.;
    for f in &fits {
        let (gain, power) = support(&field.tiles[m], &onset, f);
        if !gain.is_finite() || gain <= 1. || power < 2. {
            return None;
        }
        let mut changed = 0.;
        for j in lo..hi {
            let loss = f.loss(&field.tiles[j], &projected(j), f64::INFINITY);
            residual += loss;
            if j >= m {
                changed += loss;
            }
        }
        if !changed.is_finite() || changed > 25. {
            return None;
        }
    }
    if !residual.is_finite() || residual > 25. * fits.len() as f64 {
        return None;
    }
    let before = byte_evidence::score_range(r, lo, hi)?;
    let after = byte_evidence::score_range(&repaired, lo, hi)?;
    if !after.is_finite() || after >= before {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}
