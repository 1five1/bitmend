use super::edges::Grid;
use super::stream::Path;

const REAL: [f32; 5] = [-0.13, 2.538, -5.27, -0.711, -2.836];
const ALIGNED: [f32; 5] = [4.571, -5.532, 4.522, -0.526, -3.497];
const NEVER: f32 = -1e9;

pub(super) struct Signs {
    pub scale: Scale,
    pub beside: Vec<f32>,
    pub above: Vec<f32>,
    pub side: Vec<f32>,
    pub lead: Option<Vec<f32>>,
    pub trail: Vec<Vec<f32>>,
}

pub(super) type Around<'a> = &'a dyn Fn(usize) -> [Option<(&'a Path, usize)>; 2];

fn model(w: &[f32; 5], y: f32, c: f32) -> f32 {
    let (y, c) = (y.max(0.).ln_1p(), c.max(0.).ln_1p());
    (w[0] + w[1] * y + w[2] * (y - 1.2).max(0.) + w[3] * c + w[4] * (c - 1.2).max(0.)).clamp(-5., 3.)
}

pub(super) fn aligned(y: f32, c: f32) -> f32 {
    model(&ALIGNED, y, c)
}

fn jump(grid: &Grid, a: (&Path, usize), b: (&Path, usize), vertical: bool, c: usize) -> (f32, f32) {
    lifted(grid, a, b, vertical, c, 0.)
}

fn lifted(grid: &Grid, a: (&Path, usize), b: (&Path, usize), vertical: bool, c: usize, lift: f32) -> (f32, f32) {
    let (h, v) = grid.hv[c];
    let at = &grid.slot_at[c];
    let q = grid.q0[c] / 8.;
    let (n, sa, sb) = if vertical { (h, 1, 0) } else { (v, 3, 2) };
    let (mut sum, mut busy) = (0., 0.);
    for k in 0..n {
        let (x, y) = if vertical { (at[(v - 1) * h + k], at[k]) } else { (at[k * h + h - 1], at[k * h]) };
        let (g, f) = (a.1 * grid.ns + x, b.1 * grid.ns + y);
        let step = (a.0.dc[g] + a.0.off[c] - b.0.dc[f] - b.0.off[c]) as f32 * q + lift;
        let (e, d) = (&a.0.edges[g][sa], &b.0.edges[f][sb]);
        sum += (0..8).map(|i| (e[i] - d[i] + step).abs()).sum::<f32>();
        busy += (0..7).map(|i| (e[i + 1] - e[i]).abs() + (d[i + 1] - d[i]).abs()).sum::<f32>();
    }
    (sum / (8 * n) as f32, busy / (7 * n) as f32)
}

fn middle(mut v: Vec<f32>) -> f32 {
    if v.is_empty() {
        return 1.;
    }
    let m = v.len() / 2;
    *v.select_nth_unstable_by(m, f32::total_cmp).1
}

pub(super) type Scale = Vec<[f32; 2]>;

pub(super) fn usual<'a>(grid: &Grid, at: &dyn Fn(usize) -> Option<(&'a Path, usize)>, n: usize) -> Option<Scale> {
    let w = grid.mcux;
    let step = n.div_ceil(4000).max(1);
    let gaps = |c: usize, vertical: bool| {
        let d = if vertical { w } else { 1 };
        let v: Vec<f32> = (d..n)
            .step_by(step)
            .filter(|i| vertical || i % w > 0)
            .filter_map(|i| at(i - d).zip(at(i)))
            .map(|(a, b)| jump(grid, a, b, vertical, c).0)
            .collect();
        (v.len() >= 64).then(|| middle(v))
    };
    (0..grid.ncomp()).map(|c| Some([gaps(c, false)? + 1., gaps(c, true)?])).collect()
}

pub(super) fn signs(grid: &Grid, p: &Path, usual: Option<&Scale>) -> Signs {
    let (w, n, nc) = (grid.mcux, p.len(), grid.ncomp());
    let all = |vertical: bool| -> Vec<Vec<(f32, f32)>> {
        let d = if vertical { w } else { 1 };
        let one = |c: usize, i: usize| if i < d { (0., 0.) } else { jump(grid, (p, i - d), (p, i), vertical, c) };
        (0..nc).map(|c| (0..n).map(|i| one(c, i)).collect()).collect()
    };
    let (h, v) = (all(false), all(true));
    let common = |v: &[(f32, f32)], d: usize| middle(v.iter().skip(d).map(|x| x.0).collect());
    let scale: Scale = usual.cloned().unwrap_or_else(|| (0..nc).map(|c| [common(&h[c], 1) + 1., common(&v[c], w)]).collect());
    let lean = if usual.is_some() { 0.4 } else { 0. };
    let beside = |c: usize, i: usize| h[c][i].0 / scale[c][0];
    let above = |c: usize, i: usize| v[c][i].0 / (1. + 0.25 * scale[c][1] + v[c][i].1);
    let tint = |f: &dyn Fn(usize, usize) -> f32, i: usize| (1..nc).map(|c| f(c, i)).fold(0., f32::max);
    let garbled = |i: usize| {
        let wide = (0..grid.ns).map(|s| p.span[i * grid.ns + s]).map(|s| s.1 - s.0).fold(0., f32::max);
        if p.blank(i) {
            -8.
        } else {
            -((wide - 290.) / 15.).clamp(0., 5.)
        }
    };
    Signs {
        beside: (0..n)
            .map(|i| lean + garbled(i) + if i < 1 { 0. } else { model(&REAL, beside(0, i), tint(&beside, i)) })
            .collect(),
        above: (0..n).map(|i| if i < w { 0. } else { aligned(above(0, i), tint(&above, i)) }).collect(),
        side: (0..n).map(|i| (beside(0, i) + tint(&beside, i)).ln_1p().min(3.)).collect(),
        scale,
        lead: None,
        trail: Vec::new(),
    }
}

fn vouch(grid: &Grid, p: &Path, scale: &[[f32; 2]], around: Around, lift: &[f32]) -> Vec<f32> {
    let one = |a: (&Path, usize), b: (&Path, usize), sign: f32| {
        let part = |c: usize| {
            let x = lifted(grid, a, b, true, c, sign * lift[c]);
            x.0 / (1. + 0.25 * scale[c][1] + x.1)
        };
        aligned(part(0), (1..grid.ncomp()).map(part).fold(0., f32::max))
    };
    (0..p.len())
        .map(|i| {
            let [up, down] = around(i);
            up.map_or(0., |x| one(x, (p, i), -1.)) + down.map_or(0., |x| one((p, i), x, 1.))
        })
        .collect()
}

fn lifts(grid: &Grid, p: &Path, around: Around) -> Vec<Vec<f32>> {
    let n = p.len();
    let mean = |x: (&Path, usize), c: usize, bottom: bool| {
        let (h, v) = grid.hv[c];
        let row = if bottom { v - 1 } else { 0 };
        let q = grid.q0[c] / 8.;
        (0..h)
            .map(|k| {
                let g = x.1 * grid.ns + grid.slot_at[c][row * h + k];
                (x.0.dc[g] + x.0.off[c]) as f32 * q + x.0.edges[g][usize::from(bottom)].iter().sum::<f32>() / 8.
            })
            .sum::<f32>()
            / h as f32
    };
    let mut out: Vec<Vec<f32>> = Vec::new();
    for reach in [6, 12, 24, 48, 96, 192] {
        let level = |c: usize| {
            let gaps = (n.saturating_sub(reach)..n).flat_map(|i| {
                let [up, down] = around(i);
                [up.map(|x| mean(x, c, true) - mean((p, i), c, false)), down.map(|x| mean(x, c, false) - mean((p, i), c, true))]
            });
            let v: Vec<f32> = gaps.flatten().collect();
            (v.len() >= 3).then(|| middle(v))
        };
        if let Some(l) = (0..grid.ncomp()).map(level).collect() {
            out.push(l);
        }
        if reach >= n {
            break;
        }
    }
    out
}

impl Signs {
    pub fn know_start(&mut self, grid: &Grid, p: &Path, around: Around) {
        if (0..p.len()).any(|i| around(i).iter().any(Option::is_some)) {
            self.lead = Some(vouch(grid, p, &self.scale, around, &[0.; 4]));
        }
    }

    pub fn know_end(&mut self, grid: &Grid, p: &Path, around: Around) {
        self.trail = lifts(grid, p, around).iter().map(|l| vouch(grid, p, &self.scale, around, l)).collect();
    }
}

pub(super) fn join(grid: &Grid, p: &Path, s: &Signs, cuts: Vec<(usize, usize)>) -> Vec<(usize, usize)> {
    let w = grid.mcux;
    let step = (w / 48).max(1);
    let fit = |l: (usize, usize), a: usize, b: usize, shift: i64| -> Option<f32> {
        let (mut sum, mut n) = (0., 0);
        for i in (a..b.min(a + w)).step_by(step) {
            let k = (i + 1).saturating_sub(l.1).div_ceil(w).max(1);
            let up = i as i64 - (k * w) as i64 + shift;
            if k > 3 || up < l.0 as i64 || up >= l.1 as i64 {
                continue;
            }
            let part = |c: usize| {
                let x = jump(grid, (p, up as usize), (p, i), true, c);
                x.0 / ((1. + 0.25 * s.scale[c][1]) * k as f32 + x.1)
            };
            sum += aligned(part(0), (1..grid.ncomp()).map(part).fold(0., f32::max));
            n += 1;
        }
        (n >= 4).then(|| sum / n as f32)
    };
    let mut out: Vec<(usize, usize)> = Vec::new();
    for (a, b) in cuts {
        if let Some(&l) = out.last() {
            let here = if (l.1..a).any(|m| p.blank(m)) { None } else { fit(l, a, b, 0) };
            if let Some(here) = here {
                let mut other: Vec<f32> =
                    (1..=24).map(|k| k * w as i64 / 25).filter(|&x| x > 1).filter_map(|x| fit(l, a, b, -x)).collect();
                other.sort_by(f32::total_cmp);
                let stands_out = other.len() >= 8 && {
                    let (mid, high) = (other[other.len() / 2], other[other.len() * 9 / 10]);
                    here > high.max(mid + 0.35) && here > -2.2
                };
                if here > 0.3 || stands_out {
                    out.last_mut().unwrap().1 = b;
                    continue;
                }
            }
        }
        out.push((a, b));
    }
    out
}

pub(super) fn cut(s: &Signs, w: usize, piece: f32, starts: bool, ends: bool) -> Vec<(usize, usize)> {
    let n = s.beside.len();
    let sums = |v: &[f32]| {
        let mut t = vec![0f64; n + 1];
        for i in 0..n {
            t[i + 1] = t[i] + v[i] as f64;
        }
        t
    };
    let (h, v) = (sums(&s.beside), sums(&s.above));
    let price = |a: usize| if a == 0 && starts { 0. } else { piece as f64 };
    let lead = s.lead.as_ref().map(|v| sums(v));
    let mut best = vec![0f64; n + 1];
    let mut from = vec![usize::MAX; n + 1];
    let mut long = (NEVER as f64, 0usize);
    let mut near: std::collections::VecDeque<(f64, usize)> = Default::default();
    for e in 1..=n {
        let a = e - 1;
        let open = best[a] - h[(a + 1).min(n)] - price(a);
        if a > 0 || lead.is_none() {
            while near.back().is_some_and(|x| x.0 <= open) {
                near.pop_back();
            }
            near.push_back((open, a));
        }
        while near.front().is_some_and(|x| x.1 + w < e) {
            near.pop_front();
        }
        if e > w || e == w && lead.is_none() {
            let a = e - w;
            let open = best[a] - h[a + 1] - v[a + w] - price(a);
            if open > long.0 {
                long = (open, a);
            }
        }
        best[e] = best[e - 1];
        let bonus = if e == n && ends { piece as f64 * 0.8 } else { 0. };
        let mut offer = |got: f64, a: usize| {
            if got > best[e] {
                best[e] = got;
                from[e] = a;
            }
        };
        if e < n || !ends || s.trail.is_empty() {
            if let Some(x) = near.front() {
                offer(x.0 + h[e] + bonus, x.1);
            }
            offer(long.0 + h[e] + v[e] + bonus, long.1);
        }
        if let Some(l) = &lead {
            offer(h[e] - h[1] + l[e] + v[e] - v[w.min(e)] + bonus, 0);
        }
    }
    if ends {
        for t in &s.trail {
            let t = sums(t);
            for a in 0..n {
                let got = best[a] - price(a) + h[n] - h[a + 1] + t[n] - t[a] + v[n] - v[(a + w).min(n)] + piece as f64 * 0.8;
                if got > best[n] {
                    best[n] = got;
                    from[n] = a;
                }
            }
        }
    }
    let mut out = Vec::new();
    let mut e = n;
    while e > 0 {
        if from[e] == usize::MAX {
            e -= 1;
        } else {
            out.push((from[e], e));
            e = from[e];
        }
    }
    out.reverse();
    out
}
