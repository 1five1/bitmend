use super::edges::px;
use super::place::Placed;
use super::stream::Path;

const LIGHT: [f32; 13] =
    [0.9018, 0.4747, -0.217, -0.8932, 5.9155, 0.8528, 0.6859, 0.7696, 0.5537, 2.2759, 1.7173, 0.7102, -0.4381];
const TINT: [f32; 13] = [0.8251, 1.1153, 0.6921, 0.0063, 1.0883, 0.604, 0.4022, 0.1715, 0.0362, -0.1204, 0.153, -0.0935, -0.516];
const SCALES: [f32; 4] = [0.8, 2., 5., 12.];

fn soft(x: f32, scale: f32) -> f32 {
    (x / scale).powi(2).ln_1p()
}

fn rank(sorted: &[f32], share: f32) -> f32 {
    sorted[((sorted.len() - 1) as f32 * share).round() as usize]
}

fn bounds(blocks: impl Iterator<Item = (f32, f32)>) -> (Vec<f32>, Vec<f32>) {
    let (mut lo, mut hi): (Vec<f32>, Vec<f32>) = blocks.unzip();
    lo.sort_by(f32::total_cmp);
    hi.sort_by(f32::total_cmp);
    (lo, hi)
}

fn seams(pl: &Placed, t: &Path, pt0: usize, c: usize) -> Vec<(f32, f32)> {
    let grid = pl.grid;
    let (h, v) = grid.hv[c];
    let (mcux, ns, q0) = (grid.mcux, grid.ns, grid.q0[c]);
    let p1 = pt0 + t.len();
    let mut out = Vec::new();
    for bx in 0..mcux * h {
        let r = pt0 / mcux + usize::from(bx / h < pt0 % mcux);
        let pos = r * mcux + bx / h;
        if pos >= p1 {
            continue;
        }
        let me = (pos - pt0) * ns + grid.slot_at[c][bx % h];
        for d in 1..=r * v {
            let (m, s) = grid.block_of(c, bx, r * v - d);
            let Some((p, pm)) = pl.at(m) else { continue };
            let there = pm * ns + s;
            for i in (0..8).step_by(2) {
                let side = |i: usize| px(p, there, 1, i, c, q0) - px(t, me, 0, i, c, q0);
                out.push(((side(i) + side(i + 1)) / 2., 1. / (d * d) as f32));
            }
            break;
        }
    }
    let rows = grid.mcuy * v;
    for bx in 0..mcux * h {
        let r = p1 / mcux + usize::from(bx / h < p1 % mcux);
        let Some(pos) = (r * mcux + bx / h).checked_sub(mcux).filter(|&x| x >= pt0) else { continue };
        let me = (pos - pt0) * ns + grid.slot_at[c][(v - 1) * h + bx % h];
        for d in 1..=(rows - r * v).min(12 * v) {
            let (m, s) = grid.block_of(c, bx, r * v - 1 + d);
            let Some((p, pm)) = pl.at(m) else { continue };
            let there = pm * ns + s;
            for i in (0..8).step_by(2) {
                let side = |i: usize| px(p, there, 0, i, c, q0) - px(t, me, 1, i, c, q0);
                out.push(((side(i) + side(i + 1)) / 2., 1. / (d * d) as f32));
            }
            break;
        }
    }
    let total: f32 = out.iter().map(|x| x.1).sum();
    out.iter_mut().for_each(|x| x.1 /= total);
    out
}

pub(super) fn guess(pl: &Placed, t: &Path, pt0: usize, c: usize) -> i32 {
    let grid = pl.grid;
    let ns = grid.ns;
    let q = grid.q0[c] / 8.;
    let slots: Vec<usize> = (0..ns).filter(|&s| grid.slot_comp[s] == c).collect();
    let range = |p: &Path, g: usize| {
        let mean = (p.dc[g] + p.off[c]) as f32 * q + 128.;
        (mean + p.span[g].0, mean + p.span[g].1)
    };
    let (lo, hi) = bounds((0..t.len()).flat_map(|m| slots.iter().map(move |s| m * ns + s)).map(|g| range(t, g)));
    if lo.is_empty() {
        return 0;
    }
    let (hlo, hhi) = bounds(
        (0..pl.canvas.len())
            .step_by(pl.canvas.len().div_ceil(5000))
            .filter_map(|m| pl.at(m))
            .flat_map(|(p, m)| slots.iter().map(move |s| (p, m * ns + s)))
            .map(|(p, g)| range(p, g)),
    );
    let seam = seams(pl, t, pt0, c);
    let slack = q / 2. + 3.;
    let bins = |v: &[f32]| {
        let mut b: Vec<(f32, f32)> = Vec::new();
        for &x in v {
            match b.last_mut() {
                Some(l) if l.0 == x.round() => l.1 += 1.,
                _ => b.push((x.round(), 1.)),
            }
        }
        b
    };
    let (blo, bhi) = (bins(&lo), bins(&hi));
    let n = lo.len() as f32;
    let weights = if c == 0 { &LIGHT } else { &TINT };
    let before = (0..pt0).rev().find(|&m| pl.at(m).is_some()).map_or(0, |m| m + 1);
    let p1 = pt0 + t.len();
    let after = (p1..pl.canvas.len()).find(|&m| pl.at(m).is_some());
    let apart = (pt0 - before).min(after.map_or(usize::MAX, |m| m - p1));
    let close = 1. / (1. + apart as f32 / grid.mcux as f32);
    let jump = (0.5 / q).ceil().max(1.) as i32;
    let mut means: Vec<f32> =
        (0..t.len()).flat_map(|m| slots.iter().map(move |s| m * ns + s)).map(|g| t.dc[g] as f32 * q + 128.).collect();
    means.sort_by(f32::total_cmp);
    let odd = (means.len() / 50).max(2 * slots.len()).min(means.len() / 4);
    let (low, high) = (means[odd], means[means.len() - 1 - odd]);
    let ends = (-slack - low, 255. + slack - high);
    let from = (ends.0.min(ends.1) / q).floor() as i32;
    let to = (ends.0.max(ends.1) / q).ceil() as i32;
    let score = |o: f32| {
        let mut f = [0f32; 13];
        for (k, &scale) in SCALES.iter().enumerate() {
            f[k] = -seam.iter().map(|&(d, w)| w * soft(d - o, scale)).sum::<f32>();
            f[9 + k] = f[k] * close;
        }
        let under: f32 = blo.iter().map(|&(x, k)| k * (-slack - x - o).clamp(0., 30.)).sum();
        let over: f32 = bhi.iter().map(|&(x, k)| k * (x + o - 255. - slack).clamp(0., 30.)).sum();
        let out = (under + over) / (30. * n);
        f[4] = -out;
        f[5] = -(1. + 1000. * out).log10();
        if !hlo.is_empty() {
            f[6] = -soft(rank(&hlo, 0.005) - rank(&lo, 0.005) - o, 8.);
            f[7] = -soft(rank(&hhi, 0.995) - rank(&hi, 0.995) - o, 8.);
        }
        f[8] = -soft(rank(&lo, 0.005) + o, 6.);
        f.iter().zip(weights).map(|(a, b)| a * b).sum::<f32>()
    };
    let scores: Vec<(i32, f32)> = (from..=to).step_by(jump as usize).map(|k| (k, score(k as f32 * q))).collect();
    let top = scores.iter().map(|s| s.1).fold(f32::MIN, f32::max);
    let odds: Vec<(i32, f32)> = scores.iter().map(|&(k, s)| (k, (s - top).exp())).collect();
    let total: f32 = odds.iter().map(|o| o.1).sum();
    let mut sum = 0.;
    let mut off = 0;
    for &(k, p) in &odds {
        sum += p;
        if sum >= total / 2. {
            off = k;
            break;
        }
    }
    if !seam.is_empty() {
        let fit = |k: i32| -> f32 {
            let o = k as f32 * q;
            seam.iter().map(|&(d, w)| w * (soft(d - o, 0.8) + soft(d - o, 2.))).sum()
        };
        let reach = (2. / q) as i32;
        off = (off - reach..=off + reach).min_by(|&a, &b| fit(a).total_cmp(&fit(b))).unwrap_or(off);
    }
    off
}
