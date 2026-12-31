use super::*;
use crate::jpeg::{
    edit_review::{self, Change},
    resize,
};

type Row = [f64; 64];

fn inner(a: &Row, b: &Row) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn locate(
    r: &Repairer,
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    fits: &[Model; 2],
) -> Option<(Site, usize)> {
    let mut candidate = None;
    for &s in cells.iter().filter(|s| s.weight == 1.) {
        let f = fits[1 - s.interval % 2].plane;
        let start = 3 * s.m;
        for k in 1..64 {
            if k >= 8 && k % 8 != 0 {
                continue;
            }
            let err = dot(f.normal, sample(&coef[start..], k)) - dot(f.tilt, noise.coord(s, k));
            if err * err <= 25. * dot(noise.freq[k], f.normal.map(|v| v * v)) {
                continue;
            }
            if (0..2).any(|c| coef[start + c][k].abs() != r.qt[c][k])
                || candidate.replace((s, k)).is_some()
            {
                return None;
            }
        }
    }
    candidate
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

struct Projection {
    scale: Row,
    error: Row,
    omit: Vec<Row>,
}

impl Projection {
    fn new(
        r: &Repairer,
        noise: &Noise,
        coef: &[Block],
        s: Site,
        f: Plane,
        k: usize,
        band: f64,
    ) -> Option<Self> {
        let scale: Row = noise
            .freq
            .map(|v| dot(v, f.normal.map(|x| x * x)).sqrt().recip());
        let start = s.m * 3;
        let mut error: Row = std::array::from_fn(|j| {
            scale[j] * (dot(f.normal, sample(&coef[start..], j)) - dot(f.tilt, noise.coord(s, j)))
        });
        let d = dct_basis();
        let mut omit = Vec::<Row>::new();
        let mut diagonal = 1.;
        for i in 0..64 {
            let p = rgb(sample(&r.pix[start..], i));
            if (0..3).all(|c| {
                let sd = dot(noise.spatial[i], RGB[c].map(|x| x * x)).sqrt();
                (p[c] + 0.5).abs() + band * sd < 127.5
            }) {
                continue;
            }
            if omit.len() >= 16 {
                return None;
            }
            let mut u = std::array::from_fn(|j| {
                f64::from(d[i / 8 * 8 + j / 8]) * f64::from(d[i % 8 * 8 + j % 8]) * scale[j]
            });
            for v in &omit {
                let t = inner(&u, v);
                for j in 0..64 {
                    u[j] -= t * v[j];
                }
            }
            let norm = inner(&u, &u).sqrt();
            if !norm.is_finite() || norm < 1e-8 {
                return None;
            }
            u.iter_mut().for_each(|v| *v /= norm);
            diagonal -= u[k] * u[k];
            let t = inner(&error, &u);
            for j in 0..64 {
                error[j] -= t * u[j];
            }
            omit.push(u);
        }
        (diagonal > 0.5 && error[k].abs() > 5. * diagonal.sqrt()).then_some(Self {
            scale,
            error,
            omit,
        })
    }

    fn gain(&self, delta: &Row) -> f64 {
        let d: Row = std::array::from_fn(|k| self.scale[k] * delta[k]);
        -2. * inner(&self.error, &d) - inner(&d, &d)
            + self.omit.iter().map(|u| inner(u, &d).powi(2)).sum::<f64>()
    }
}

fn difference<const N: usize>(order: usize) -> Vec<[f64; N]> {
    let d = dct_basis();
    let weights: &[f64] = if order == 2 {
        &[1., -2., 1.]
    } else {
        &[-1., 3., -3., 1.]
    };
    (0..N - order)
        .map(|i| {
            let mut row = [0.; N];
            for (j, &weight) in weights.iter().enumerate() {
                let a = i + j;
                for k in 0..8 {
                    row[a / 8 * 8 + k] += weight * f64::from(d[a % 8 * 8 + k]);
                }
            }
            row
        })
        .collect()
}

fn covariance<const N: usize>(rows: &[[f64; N]], q: &[f64; 8]) -> Vec<Vec<f64>> {
    rows.iter()
        .map(|a| {
            rows.iter()
                .map(|b| (0..N).map(|j| a[j] * b[j] * q[j % 8]).sum())
                .collect()
        })
        .collect()
}

fn roughness(train: &[[f64; 8]], q: &[f64; 8], order: usize) -> Option<f64> {
    let rows = difference::<8>(order);
    let n = rows.len();
    let cov = covariance(&rows, q);
    let residuals: Vec<[f64; 6]> = train
        .iter()
        .map(|x| {
            let mut v = [0.; 6];
            for i in 0..n {
                v[i] = (0..8).map(|k| x[k] * rows[i][k]).sum();
            }
            v
        })
        .collect();
    let mut best = f64::INFINITY;
    let mut variance = None;
    for step in -57..56 {
        let var = if step == -57 {
            0.
        } else {
            2f64.powf(f64::from(step) * 0.25)
        };
        let mut factor = [[0.; 6]; 6];
        let mut objective = 0.;
        for i in 0..n {
            for j in 0..=i {
                let value = cov[i][j] - (0..j).map(|k| factor[i][k] * factor[j][k]).sum::<f64>();
                if i == j {
                    let a = value + var;
                    if a <= 0. || !a.is_finite() {
                        return None;
                    }
                    objective += a.ln() * train.len() as f64;
                    factor[i][i] = a.sqrt();
                } else {
                    factor[i][j] = value / factor[j][j];
                }
            }
        }
        for &mut_row in &residuals {
            let mut v = mut_row;
            for i in 0..n {
                let low = (0..i).map(|j| v[j] * factor[i][j]).sum::<f64>();
                v[i] = (v[i] - low) / factor[i][i];
                objective += v[i] * v[i];
            }
        }
        if objective < best {
            best = objective;
            variance = Some(var);
        }
    }
    variance
}

fn weights(q: &[f64; 8], order: usize, var: f64, mode: usize) -> Option<([f64; 24], f64)> {
    let rows = difference::<24>(order);
    let mut cov = covariance(&rows, q);
    for (i, row) in cov.iter_mut().enumerate() {
        row[i] += var;
    }
    let col = resize::solve(cov, rows.iter().map(|x| [x[mode]]).collect())?;
    let mut w: [f64; 24] =
        std::array::from_fn(|j| rows.iter().zip(&col).map(|(r, x)| x[0] * r[j]).sum());
    let h = w[mode];
    if !h.is_finite() || h <= 0. {
        return None;
    }
    w[mode] = 0.;
    Some((w.map(|v| -v / h), h.recip().sqrt()))
}

fn strip(r: &Repairer, m: usize, axis: usize) -> Option<[usize; 3]> {
    let geo = r.geo();
    let (x, y) = (m % geo.mcux, m / geo.mcux);
    let step = match axis {
        1 if x > 0 && x + 2 <= geo.x / 8 => 1,
        8 if y > 0 && y + 2 <= geo.y / 8 => geo.mcux,
        _ => return None,
    };
    Some([m - step, m, m + step])
}

fn predict(
    r: &Repairer,
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    s: Site,
    k: usize,
    c: usize,
    side: usize,
    reverse: bool,
) -> Option<()> {
    let axis = if k < 8 { 1 } else { 8 };
    let center = 8 + k / axis;
    let target = strip(r, s.m, axis)?;
    let train: Vec<_> = cells
        .iter()
        .filter(|v| v.interval != s.interval && v.interval % 2 == side)
        .map(|v| v.m)
        .collect();
    if train.len() < 20 {
        return None;
    }
    let (mut cross, mut power, mut background) = (0., 0., 0.);
    for &m in &train {
        for j in (1..64).filter(|j| j / 8 + j % 8 >= 5) {
            let t = f64::from(coef[m * 3 + 2][j]);
            let v = f64::from(coef[m * 3 + c][j]);
            cross += t * v;
            power += t * t;
            background += v * v;
        }
    }
    if power <= 4. * background || power <= 0. {
        return None;
    }
    let a = cross / power;
    let signal = |m: usize| -> [f64; 8] {
        std::array::from_fn(|j| {
            f64::from(coef[m * 3 + c][axis * j]) - a * f64::from(coef[m * 3 + 2][axis * j])
        })
    };
    let training: Vec<_> = train.iter().copied().map(signal).collect();
    let q = std::array::from_fn(|j| noise.freq[axis * j][c] + a * a * noise.freq[axis * j][2]);
    let old = f64::from(coef[3 * s.m + c][k]);
    let expected = if reverse { -old } else { old };
    let bin = f64::from(r.qt[c][k]);
    for order in [2, 3] {
        let var = roughness(&training, &q, order)?;
        let (w, sd) = weights(&q, order, var, center)?;
        let forecast = |ids: [usize; 3]| {
            let mut estimate = a * f64::from(coef[3 * ids[1] + 2][k]);
            for (i, m) in ids.into_iter().enumerate() {
                let v = signal(m);
                estimate += (0..8).map(|j| w[8 * i + j] * v[j]).sum::<f64>();
            }
            estimate
        };
        let mut count = 0;
        let mut loss = 0.;
        for v in cells.iter().filter(|v| v.interval % 2 != side) {
            let Some(ids) = strip(r, v.m, axis) else {
                continue;
            };
            if ids.iter().any(|m| m / r.d.hdr().ri == s.interval) {
                continue;
            }
            let value = f64::from(coef[3 * v.m + c][k]);
            loss += (value - forecast(ids)).powi(2);
            count += 1;
        }
        if count < 8
            || !agrees(
                forecast(target),
                expected,
                bin,
                sd.max((loss / count as f64).sqrt()),
            )
        {
            return None;
        }
    }
    Some(())
}

fn agrees(prediction: f64, expected: f64, bin: f64, sd: f64) -> bool {
    sd < 2. * bin && prediction.abs() > sd / 4. && (prediction - expected).abs() < 0.75 * bin
}

fn select(signs: &[[f64; 4]; 2], other: &[f64; 4]) -> Option<usize> {
    (0..2).find(|&c| {
        (0..4).all(|j| {
            let value = signs[c][j];
            let rival = signs[1 - c][j];
            value > 24. && value > rival + 1. && rival > 16. && value > other[j] + 4.
        })
    })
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
    let (s, k) = locate(r, noise, coef, cells, &fits)?;
    refit(noise, coef, cells, &mut fits, s.interval)?;
    let (confirmed, mode) = locate(r, noise, coef, cells, &fits)?;
    if confirmed.m != s.m || mode != k {
        return None;
    }
    let start = 3 * s.m;
    let mut metrics = Vec::new();
    let mut controls = Vec::new();
    for (side, f) in fits.iter().enumerate() {
        let background = cells
            .iter()
            .filter(|t| t.interval != s.interval && t.interval % 2 != side)
            .map(|&t| f.score(t, &r.pix[3 * t.m..]))
            .collect();
        controls.push(Control::learn(background)?);
        for band in [2., 4.] {
            metrics.push(Projection::new(r, noise, coef, s, f.plane, k, band)?);
        }
    }
    r.blkpos_init();
    let mut signs = [[0.; 4]; 2];
    let mut offsets = [None; 2];
    let mut other = [0f64; 4];
    let mut work = 2048i64;
    for c in 0..3 {
        let g = start + c;
        let span = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
        work = work.checked_sub(span)?;
        if !(1..=1024).contains(&span) || work < 0 || tries.checked_add(span + 2)? > r.max_tries {
            return None;
        }
        let (bits, options, n) = r.aligned_ac_options(g, r.raw_index());
        *tries += n;
        if *tries > r.max_tries - 2 || bits.len() != options.len() {
            return None;
        }
        for (p, b) in bits.into_iter().zip(options) {
            if b[0] != blocks[g][0] {
                return None;
            }
            let sign =
                c < 2 && b[k] == -blocks[g][k] && (1..64).all(|j| j == k || b[j] == blocks[g][j]);
            if sign && offsets[c].replace(p).is_some() {
                return None;
            }
            for (side, f) in fits.iter().enumerate() {
                let delta = std::array::from_fn(|j| {
                    f.plane.normal[c] * f64::from((b[j] - blocks[g][j]) * r.qt[c][j])
                });
                for i in 2 * side..2 * side + 2 {
                    let gain = metrics[i].gain(&delta);
                    if !gain.is_finite() {
                        return None;
                    }
                    if sign {
                        signs[c][i] = gain;
                    } else {
                        other[i] = other[i].max(gain);
                    }
                }
            }
        }
    }
    let c = select(&signs, &other)?;
    for side in 0..2 {
        for channel in 0..2 {
            predict(r, noise, coef, cells, s, k, channel, side, channel == c)?;
        }
    }
    let g = start + c;
    let change = Change {
        g,
        k,
        value: -blocks[g][k],
    };
    let fix = edit_review::replay(r, blocks, change, false, tries)?;
    if Some((fix.offset, fix.bit)) != offsets[c] || *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let fixed = Repairer::from_shared(fix.bytes.clone(), r.sh.clone(), false);
    let mut corrected = sample(&coef[start..], k);
    corrected[c] = -corrected[c];
    for (f, control) in fits.iter().zip(controls) {
        let n = f.plane.normal;
        let error = dot(n, corrected) - dot(f.plane.tilt, noise.coord(s, k));
        let variance = dot(noise.freq[k], n.map(|v| v * v));
        if error * error > 4. * variance {
            return None;
        }
        let before = f.score(s, &r.pix[start..]);
        let after = f.score(s, &fixed.pix[start..]);
        if !ordinary(control, before, after) {
            return None;
        }
    }
    if edit_vote::consistency(&fixed) != Some(true)
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
        || byte_evidence::score_range(&fixed, s.m, s.m + 1)?
            > byte_evidence::score_range(r, s.m, s.m + 1)? + byte_evidence::MIN_MARGIN / 8.
    {
        return None;
    }
    Some(fix)
}

fn ordinary(control: Control, before: Cost, after: Cost) -> bool {
    after.joint < before.joint
        && after.overflow <= before.overflow
        && after.joint <= control.upper
        && after.peak <= control.peak
}
