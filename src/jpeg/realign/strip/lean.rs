use super::{blur, differ, share, Band, Picture};

pub(super) struct Lean {
    pub lean: Vec<f32>,
    pub cost: Vec<f32>,
}

struct Scan {
    step: f32,
    range: f32,
    wide: f32,
    deep: f32,
    bend: f32,
    tear: f32,
    upright: f32,
    loose: f32,
}

pub(super) fn soft(picture: &Picture, from: usize, to: usize, reach: usize) -> Picture {
    let (wide, high) = (picture.wide, to - from);
    let known: Vec<f32> = picture.hole[from * wide..to * wide].iter().map(|&h| if h { 0. } else { 1. }).collect();
    let planes = share((0..4).collect(), |c: usize| {
        let plane = match c {
            3 => known.clone(),
            _ => picture.pixels[from * wide..to * wide].iter().zip(&known).map(|(p, k)| p[c] * k).collect(),
        };
        blur(&blur(&plane, wide, high, reach), wide, high, reach)
    });
    let mut out = picture.clone();
    for (i, _) in known.iter().enumerate().filter(|k| *k.1 > 0.) {
        let n = planes[3][i].max(1e-3);
        out.pixels[from * wide + i] = [planes[0][i] / n, planes[1][i] / n, planes[2][i] / n];
    }
    out
}

pub(super) fn find(picture: &Picture, band: &Band) -> Lean {
    let n = band.wide();
    let tall = band.deepest() as f32;
    let above = band.top.iter().any(|&t| t > 0);
    let below = band.end.iter().any(|&e| e < picture.high);
    if !above || !below || n < 8 {
        return Lean { lean: vec![0.; n], cost: vec![0.; n] };
    }
    let (top, end) = band.rows();
    let reach = tall as usize + 24;
    let (from, to) = (top.saturating_sub(reach), (end + reach).min(picture.high));
    let shapes = Scan {
        step: (tall / 20.).max(1.),
        range: 1.5 * tall,
        wide: (tall * 0.28).max(4.),
        deep: (tall * 0.5).max(5.),
        bend: 1.1,
        tear: 16.,
        upright: 6.,
        loose: 22.,
    };
    let rough = soft(picture, from, to, ((tall / 14.).round() as usize).clamp(1, 8));
    let first = trace(&rough, band, tall, &shapes, None);
    let details = Scan {
        step: (tall / 60.).max(0.5),
        range: (tall / 9.).max(2.),
        wide: (tall * 0.1).clamp(2.5, 7.),
        deep: (tall * 0.2).clamp(4., 12.),
        bend: 0.35,
        tear: 10.,
        upright: 2.,
        loose: 4.,
    };
    trace(&soft(picture, from, to, 1), band, tall, &details, Some(&first.lean))
}

fn trace(picture: &Picture, band: &Band, tall: f32, scan: &Scan, near: Option<&[f32]>) -> Lean {
    let n = band.wide();
    let half = (scan.range / scan.step).ceil() as i32;
    let states = (2 * half + 1) as usize;
    let stride = (tall / 40.).round().max(1.) as usize;
    let columns: Vec<usize> = (0..n).step_by(stride).collect();
    let base = |c: usize| near.map_or(0., |v| v[columns[c]]);
    let lean = |c: usize, state: usize| base(c) + (state as i32 - half) as f32 * scan.step;
    let mut cost = vec![0f32; columns.len() * states];
    let each = columns.len().div_ceil(8).max(1);
    share(cost.chunks_mut(each * states).enumerate().collect(), |(part, out): (usize, &mut [f32])| {
        for (i, out) in out.iter_mut().enumerate() {
            let c = part * each + i / states;
            *out = judge(picture, band, tall, scan, columns[c] as f32, lean(c, i % states));
        }
    });
    let mut total = cost.clone();
    let mut from = vec![0u16; cost.len()];
    for c in 1..columns.len() {
        let slide = near.map_or(0, |v| ((v[columns[c]] - v[columns[c - 1]]) / scan.step).round() as i32);
        let (before, here) = total.split_at_mut(c * states);
        let before = &before[(c - 1) * states..];
        let best = before.iter().enumerate().fold((f32::MAX, 0), |m, (i, &v)| if v < m.0 { (v, i as u16) } else { m });
        let mut reach: Vec<(f32, u16)> = before.iter().enumerate().map(|(i, &v)| (v, i as u16)).collect();
        for i in 1..states {
            let v = reach[i - 1].0 + scan.bend;
            if v < reach[i].0 {
                reach[i] = (v, reach[i - 1].1);
            }
        }
        for i in (0..states - 1).rev() {
            let v = reach[i + 1].0 + scan.bend;
            if v < reach[i].0 {
                reach[i] = (v, reach[i + 1].1);
            }
        }
        for i in 0..states {
            let near = reach[(i as i32 + slide).clamp(0, states as i32 - 1) as usize];
            let (v, state) = if best.0 + scan.tear < near.0 { (best.0 + scan.tear, best.1) } else { near };
            here[i] += v;
            from[c * states + i] = state;
        }
    }
    let last = columns.len() - 1;
    let end = &total[last * states..];
    let mut state = (0..states).min_by(|&x, &y| end[x].total_cmp(&end[y])).unwrap_or(0);
    let mut found = vec![(0f32, 0f32); columns.len()];
    for c in (0..columns.len()).rev() {
        found[c] = (lean(c, state), cost[c * states + state]);
        state = usize::from(from[c * states + state]);
    }
    let between = |pick: &dyn Fn((f32, f32)) -> f32| -> Vec<f32> {
        (0..n)
            .map(|x| {
                let i = x / stride;
                let j = (i + 1).min(last);
                let (a, b) = (pick(found[i]), pick(found[j]));
                let t = if j > i { (x - columns[i]) as f32 / stride as f32 } else { 0. };
                if (b - a).abs() > tall * 0.5 {
                    return if t < 0.5 { a } else { b };
                }
                a + (b - a) * t
            })
            .collect()
    };
    Lean { lean: between(&|x| x.0), cost: between(&|x| x.1) }
}

fn judge(picture: &Picture, band: &Band, tall: f32, scan: &Scan, column: f32, lean: f32) -> f32 {
    let most = (band.wide() - 1) as f32;
    let (above, below) = (column - lean / 2., column + lean / 2.);
    if above < 0. || below < 0. || above > most || below > most {
        return 45. + lean.abs() * 0.05;
    }
    let (top, end) = (band.top[above as usize] as isize, band.end[below as usize] as isize);
    let slope = lean / (end - top).max(1) as f32;
    let (above, below) = (band.from as f32 + above, band.from as f32 + below);
    let mut meet = 0.;
    for u in -4..=4 {
        let u = u as f32 / 4. * scan.wide;
        meet += differ(picture.at(above + u, top - 1), picture.at(below + u, end)).min(60.);
    }
    meet /= 9.;
    let mut along = 0.;
    for u in [-0.6, 0., 0.6] {
        let u = u * scan.wide;
        let (p, q) = (picture.at(above + u, top - 1), picture.at(below + u, end));
        for v in 1..=5 {
            let v = (v as f32 * scan.deep / 5.).max(v as f32);
            along += differ(p, picture.at(above + u - slope * v, top - 1 - v as isize)).min(40.)
                + differ(q, picture.at(below + u + slope * v, end + v as isize)).min(40.);
        }
    }
    along /= 30.;
    let mut across = 0.;
    for u in [-0.5, 0., 0.5] {
        let u = u * scan.wide;
        let (p, q) = (picture.at(above + u, top - 1), picture.at(below + u, end));
        for f in [0.35f32, 0.8] {
            let v = f * scan.deep;
            let up = differ(p, picture.at(above + u + v, top - 1)) + differ(p, picture.at(above + u - v, top - 1));
            let down = differ(q, picture.at(below + u + v, end)) + differ(q, picture.at(below + u - v, end));
            across += up.min(80.) * 0.5 + down.min(80.) * 0.5;
        }
    }
    across /= 12.;
    let line = (1.35 - 1.35 * along / (across + 1.5)).clamp(0., 1.);
    let slant = (lean / tall).abs();
    1.4 * along + line * meet + (1. - line) * (9. + scan.loose * slant) + scan.upright * slant
}
