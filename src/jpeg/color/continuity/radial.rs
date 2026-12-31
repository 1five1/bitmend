use super::{Block, Budget, Correction, Repairer};
use crate::jpeg::{byte_evidence, byte_repair, color::fdct, edit_review, feasible, resize};

mod edge;

#[derive(Clone, Copy)]
struct Point {
    x: f64,
    y: f64,
    u: f64,
    v: f64,
    z: f64,
    cr: f64,
}

fn solve<const N: usize>(
    samples: impl Iterator<Item = ([f64; N], f64)>,
    damp: f64,
) -> Option<[f64; N]> {
    let mut matrix = [[0.; N]; N];
    let mut rhs = [[0.; 1]; N];
    for (row, b) in samples {
        for i in 0..N {
            rhs[i][0] += row[i] * b;
            for j in 0..=i {
                matrix[i][j] += row[i] * row[j];
            }
        }
    }
    for i in 0..N {
        matrix[i][i] += damp * (1. + matrix[i][i]);
        for j in 0..i {
            matrix[j][i] = matrix[i][j];
        }
    }
    let answer = resize::solve(matrix.iter().map(|a| a.to_vec()).collect(), rhs.to_vec())?;
    Some(std::array::from_fn(|i| answer[i][0]))
}

fn ellipse(samples: &[f64], w: usize) -> Option<[f64; 3]> {
    let h = samples.len() / w;
    let mut gram = [[0.; 4]; 4];
    let mut count = 0;
    for y in 1..h - 1 {
        for x in 1..w - 1 {
            let i = y * w + x;
            let dx = samples[i + 1] - samples[i - 1];
            let dy = samples[i + w] - samples[i - w];
            if !(samples[i] + dx + dy).is_finite() {
                continue;
            }
            count += 1;
            let a = [-dy, dx, dy * x as f64, -dx * y as f64];
            for j in 0..4 {
                for k in 0..4 {
                    gram[j][k] += a[j] * a[k];
                }
            }
        }
    }
    let (a, b, c) = (gram[0][0], gram[0][1], gram[1][1]);
    let det = a * c - b * b;
    if count < 640 || det < 0.045 * (a + c).powi(2) || a + c < 200. * count as f64 {
        return None;
    }
    let offset = |j: usize| {
        [
            (b * gram[1][j] - c * gram[0][j]) / det,
            (b * gram[0][j] - a * gram[1][j]) / det,
        ]
    };
    let (p, q) = (offset(2), offset(3));
    let rem = |i: usize, j: usize, t: [f64; 2]| gram[i][j] + gram[i][0] * t[0] + gram[i][1] * t[1];
    let (l, m, n) = (rem(2, 2, p), rem(2, 3, q), rem(3, 3, q));
    let small = 0.5 * (l + n - (l - n).hypot(2. * m));
    let ratio = (small - l) / m;
    let (cx, cy) = (p[0] + q[0] * ratio, q[1] + p[1] / ratio);
    (small < 0.16 * (l + n)
        && (0.16..=6.25).contains(&ratio)
        && (0.05..0.95).contains(&(cx / w as f64))
        && (0.05..0.95).contains(&(cy / h as f64)))
    .then_some([cx, cy, ratio.sqrt()])
}

type Parameters = [f64; 15];

fn model(p: &Parameters, t: Point) -> (f64, Parameters) {
    let (x, y) = (t.x - p[0], t.y - p[1]);
    let (a, b) = (p[2] * x, p[3] * y);
    let radius = (a * a + b * b).sqrt().max(1e-7);
    let (s, c) = (radius + p[4] * t.z + p[5] * t.u + p[6] * t.v).sin_cos();
    let (cc, ss) = (c * c - s * s, 2. * s * c);
    let value = p[7]
        + p[8] * t.u
        + p[9] * t.v
        + p[10] * t.z
        + p[11] * c
        + p[12] * s
        + p[13] * cc
        + p[14] * ss;
    let slope = p[12] * c - p[11] * s + 2. * (p[14] * cc - p[13] * ss);
    let f = slope / radius;
    (
        value,
        [
            -a * p[2] * f,
            -b * p[3] * f,
            a * x * f,
            b * y * f,
            slope * t.z,
            slope * t.u,
            slope * t.v,
            1.,
            t.u,
            t.v,
            t.z,
            c,
            s,
            cc,
            ss,
        ],
    )
}

fn refine(mut p: Parameters, train: &[Point], steps: usize) -> Option<Parameters> {
    let linear: [f64; 8] = solve(
        train.iter().map(|&t| {
            let (_, row) = model(&p, t);
            (std::array::from_fn(|i| row[i + 7]), t.cr)
        }),
        0.,
    )?;
    p[7..].copy_from_slice(&linear);
    let cost = |v: &Parameters| {
        train
            .iter()
            .map(|&t| (t.cr - model(v, t).0).powi(2))
            .sum::<f64>()
            / train.len() as f64
    };
    let mut last = cost(&p);
    let mut damp = 0.01_f64;
    for _ in 0..steps {
        let step = solve(
            train.iter().map(|&t| {
                let (value, row) = model(&p, t);
                (row, t.cr - value)
            }),
            damp,
        )?;
        let next = std::array::from_fn(|j| p[j] + step[j]);
        let loss = cost(&next);
        if loss < last {
            p = next;
            if last - loss < 0.0001 {
                break;
            }
            last = loss;
            damp = (damp * 0.3).max(1e-6);
        } else {
            damp *= 8.;
        }
    }
    let amplitude = p[11].hypot(p[12]);
    (cost(&p) < 25.
        && (24.0..=92.).contains(&amplitude)
        && p[13].hypot(p[14]) < 0.2 * amplitude
        && (0.1..=2.5).contains(&p[2])
        && (0.1..=2.5).contains(&p[3])
        && p[4].abs() < 3.
        && p[5].abs() < 4.
        && p[6].abs() < 4.)
        .then_some(p)
}

fn seed(pilot: [f64; 3], samples: &[(Point, f64)], outer: bool) -> Vec<Parameters> {
    let mut pool = Vec::new();
    let power = samples.iter().map(|(_, v)| v * v).sum::<f64>() * samples.len() as f64;
    let terms: Vec<_> = samples
        .iter()
        .map(|&(t, v)| {
            let (s, c) = t.z.sin_cos();
            (t, [v, c * v, s * v])
        })
        .collect();
    for dx in -2_i32..=2 {
        for dy in -2_i32..=2 {
            if (dx.abs().max(dy.abs()) == 2) != outer {
                continue;
            }
            let (cx, cy) = (pilot[0] + 3. * dx as f64, pilot[1] + 3. * dy as f64);
            let mut best = 0.;
            let mut pick = [0.; 15];
            for shape in -3..=3 {
                let ratio = pilot[2] * (0.09 * shape as f64).exp();
                let mut bins = [[0.; 6]; 49];
                for &(t, [v, a, b]) in &terms {
                    let r = (t.x - cx).hypot((t.y - cy) * ratio);
                    let (mut s, mut c) = (0.12 * r).sin_cos();
                    let (ds, dc) = (0.045 * r).sin_cos();
                    for sums in &mut bins {
                        sums[0] += c * v;
                        sums[1] += s * v;
                        sums[2] += c * a;
                        sums[3] += s * a;
                        sums[4] += c * b;
                        sums[5] += s * b;
                        (c, s) = (c * dc - s * ds, s * dc + c * ds);
                    }
                }
                for (j, [u, v, a, b, c, d]) in bins.into_iter().enumerate() {
                    let freq = 0.12 + 0.045 * j as f64;
                    for (g, re, im) in [(0., u, v), (1., a - d, b + c), (-1., a + d, b - c)] {
                        let score = re * re + im * im;
                        if score > best {
                            best = score;
                            pick[..5].copy_from_slice(&[cx, cy, freq, freq * ratio, g]);
                        }
                    }
                }
            }
            if best > 0.07 * power {
                pool.push((best, pick));
            }
        }
    }
    pool.sort_by(|a, b| b.0.total_cmp(&a.0));
    pool.into_iter().take(2).map(|v| v.1).collect()
}

struct Estimate {
    p: Parameters,
    block: usize,
    mode: usize,
    predicted: Block,
}

fn phase(
    r: &Repairer,
    side: Option<usize>,
    held: &[usize],
) -> Option<(Parameters, [f64; 3], f64, Vec<Point>)> {
    let geo = r.geo();
    let (w, h) = (geo.x / 8 * 8, geo.y / 8 * 8);
    let mut train = Vec::new();
    let mut grid = Vec::with_capacity(w * h);
    for y in 0..h {
        for x in 0..w {
            let m = y / 8 * geo.mcux + x / 8;
            let k = y % 8 * 8 + x % 8;
            let iv = m / r.d.hdr().ri;
            if !held.contains(&iv) && side.is_none_or(|s| (iv ^ (iv >> 1)) & 1 == s) {
                train.push(grid.len());
            }
            grid.push(Point {
                x: x as f64,
                y: y as f64,
                u: (x as f64 + 0.5) / geo.x as f64 - 0.5,
                v: (y as f64 + 0.5) / geo.y as f64 - 0.5,
                z: r.pix[3 * m + 1][k] as f64,
                cr: r.pix[3 * m + 2][k] as f64,
            });
        }
    }
    if train.len() < 1024 {
        return None;
    }
    let trend = solve(
        train.iter().map(|&i| {
            let t = grid[i];
            ([1., t.u, t.v], t.z)
        }),
        0.,
    )?;
    for t in &mut grid {
        t.z -= trend[0] + trend[1] * t.u + trend[2] * t.v;
    }
    let scale = (train.iter().map(|&i| grid[i].z.powi(2)).sum::<f64>() / train.len() as f64).sqrt();
    if !(2.0..=40.).contains(&scale) {
        return None;
    }
    for t in &mut grid {
        t.z /= scale;
    }
    let base = solve(
        train.iter().map(|&i| {
            let t = grid[i];
            ([1., t.u, t.v, t.z], t.cr)
        }),
        0.,
    )?;
    let mut signal = vec![f64::NAN; grid.len()];
    for &i in &train {
        let t = grid[i];
        signal[i] = t.cr - base[0] - base[1] * t.u - base[2] * t.v - base[3] * t.z;
    }
    let pilot = ellipse(&signal, w)?;
    let sample = |j: usize, n: usize| train[j * (train.len() - 1) / (n - 1)];
    let coarse: Vec<_> = (0..192)
        .map(|j| {
            let i = sample(j, 192);
            (grid[i], signal[i])
        })
        .collect();
    let small: Vec<_> = (0..480).map(|j| grid[sample(j, 480)]).collect();
    let p = [false, true].into_iter().find_map(|outer| {
        seed(pilot, &coarse, outer)
            .into_iter()
            .find_map(|start| refine(start, &small, 14))
    })?;
    let p = if side.is_some() {
        let retained: Vec<_> = train.into_iter().map(|i| grid[i]).collect();
        refine(p, &retained, 5)?
    } else {
        p
    };
    if !(0.05..0.95).contains(&(p[0] / w as f64)) || !(0.05..0.95).contains(&(p[1] / h as f64)) {
        return None;
    }
    if let Some(side) = side {
        let mut count = 0;
        let mut loss = 0.;
        for (i, &t) in grid.iter().enumerate() {
            let m = (i / w / 8) * geo.mcux + (i % w) / 8;
            let iv = m / r.d.hdr().ri;
            if held.contains(&iv) || ((iv ^ (iv >> 1)) & 1) == side {
                continue;
            }
            loss += (model(&p, t).0 - t.cr).powi(2);
            count += 1;
        }
        if count < 1024 || !loss.is_finite() || loss >= 25. * count as f64 {
            return None;
        }
    }
    Some((p, trend, scale, grid))
}

fn fit(r: &Repairer, side: Option<usize>, held: &[usize]) -> Option<Estimate> {
    let (p, _, _, grid) = phase(r, side, held)?;
    let geo = r.geo();
    let (w, h) = (geo.x / 8 * 8, geo.y / 8 * 8);
    let mut best = 0_f32;
    let mut next = 0_f32;
    let mut pick = None;
    let mut loss = 0.;
    for y in 0..h / 8 {
        for x in 0..w / 8 {
            let m = y * geo.mcux + x;
            let pixels = std::array::from_fn(|i| {
                model(&p, grid[(8 * y + i / 8) * w + 8 * x + i % 8]).0 as f32
            });
            let predicted = fdct(&pixels);
            let old = r.d.coef_block(3 * m + 2);
            for k in 0..64 {
                let d = (predicted[k] - old[k] * r.qt[2][k]).abs();
                loss += f64::from(d * d);
                if k != 0 && d > best {
                    next = best;
                    best = d;
                    pick = Some(Estimate {
                        p,
                        block: m,
                        mode: k,
                        predicted,
                    });
                } else if k != 0 {
                    next = next.max(d);
                }
            }
        }
    }
    (loss < 25. * grid.len() as f64 && best > 23. && best > 1.25 * next).then_some(pick?)
}

fn choose(est: &Estimate, old: &Block, qt: &Block, blocks: &[Block]) -> Option<usize> {
    let score = |b: &Block| {
        (0..64)
            .map(|i| (b[i] * qt[i] - est.predicted[i]).powi(2))
            .sum::<f32>()
    };
    let before = score(old);
    let mut best = before;
    let mut next = before;
    let mut pick = None;
    for (i, b) in blocks.iter().enumerate() {
        let cost = score(b);
        if cost < best {
            next = best;
            best = cost;
            pick = Some(i);
        } else {
            next = next.min(cost);
        }
    }
    let i = pick?;
    let k = est.mode;
    let value = blocks[i][k];
    let bins = (value - old[k]).abs();
    (best < 1.25e3
        && best * 1.5 < next
        && before - best > 500.
        && old[k] * value > 0.
        && bins >= 4.
        && (value - est.predicted[k] / qt[k]).abs() < 0.8
        && (0..64).all(|j| j == k || blocks[i][j] == old[j]))
    .then_some(i)
}

pub(super) fn repair(r: &mut Repairer, budget: &mut Budget) -> Option<Correction> {
    let geo = r.geo();
    let ri = r.d.hdr().ri;
    if !byte_repair::complete(r)
        || r.ns != 3
        || geo.hv != [(1, 1); 3]
        || r.qt[2][63] > 24.
        || !(64..=224).contains(&r.d.n)
        || !(1..=16).contains(&ri)
        || geo.x < 48
        || geo.y < 48
    {
        return None;
    }
    let mut strong = 0;
    for tile in r.pix.chunks_exact(3) {
        let energy = |b: &Block| {
            let mean = b.iter().sum::<f32>() / 64.;
            b.iter().map(|v| (v - mean).powi(2)).sum::<f32>()
        };
        let cr = energy(&tile[2]);
        strong += usize::from(cr > 64. * 20. * 20. && cr > 3. * energy(&tile[1]));
    }
    if 3 * strong < 2 * r.d.n {
        return None;
    }
    budget.fits(1)?;
    let full = interior(r, budget);
    if budget.incomplete {
        return None;
    }
    let border = edge::repair(r, budget);
    if full.is_some() && border.is_some() {
        budget.incomplete = true;
        return None;
    }
    full.or(border)
}

fn interior(r: &mut Repairer, budget: &mut Budget) -> Option<Correction> {
    let geo = r.geo();
    let ri = r.d.hdr().ri;
    let pilot = fit(r, None, &[])?;
    let (m, k) = (pilot.block, pilot.mode);
    let (x, y) = (m % geo.mcux, m / geo.mcux);
    if x == 0 || y == 0 || x + 1 >= geo.x / 8 || y + 1 >= geo.y / 8 {
        return None;
    }
    let held: [usize; 9] =
        std::array::from_fn(|i| ((y - 1 + i / 3) * geo.mcux + x - 1 + i % 3) / ri);
    let g = 3 * m + 2;
    let old = r.d.coef_block(g);
    if old[k].abs() < 8. {
        return None;
    }
    let a = fit(r, Some(0), &held)?;
    if a.block != m || a.mode != k {
        return None;
    }
    let b = fit(r, Some(1), &held)?;
    if b.block != m
        || b.mode != k
        || (0..2).any(|j| (a.p[j] - b.p[j]).abs() > 0.5 || (a.p[j + 2] - b.p[j + 2]).abs() > 0.015)
    {
        return None;
    }
    let (bits, blocks) = budget.options(r, g)?;
    let i = choose(&a, &old, &r.qt[2], &blocks)?;
    if choose(&b, &old, &r.qt[2], &blocks) != Some(i) {
        return None;
    }
    let change = edit_review::Change {
        g,
        k,
        value: blocks[i][k],
    };
    budget.fits(2)?;
    let fix = edit_review::replay(r, r.d.coef_array(), change, false, budget.tries)?;
    if bits[i] != (fix.offset, fix.bit) {
        return None;
    }
    *budget.tries += 1;
    let check = Repairer::from_shared(fix.bytes.clone(), r.sh.clone(), false);
    let before = byte_evidence::score_range(r, m, m + 1)?;
    let after = byte_evidence::score_range(&check, m, m + 1)?;
    if !before.is_finite()
        || !after.is_finite()
        || after > before + byte_evidence::MIN_MARGIN / 8.
        || super::crest::seam(r, g, &check.pix[g]) * 1.1 >= super::crest::seam(r, g, &r.pix[g])
        || feasible::conflicts(&check, m)
    {
        return None;
    }
    Some(fix)
}
