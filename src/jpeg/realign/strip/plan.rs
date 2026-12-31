use super::lean::{soft, Lean};
use super::{blur, differ, mix, share, Band, Colour, Picture};

pub(super) struct Plan {
    pub trust: Vec<f32>,
    pub calm: Vec<f32>,
}

struct Rims<'a> {
    views: &'a [Picture],
    band: &'a Band,
    deep: isize,
}

impl Rims<'_> {
    fn colour(&self, x: f32, top: bool, slope: f32, blurry: f32) -> Colour {
        let column = x.clamp(0., (self.band.wide() - 1) as f32) as usize;
        let start = self.band.from as f32 + x;
        let mean = |view: &Picture, deep: isize| {
            let mut sum = [0f32; 3];
            for d in 0..deep {
                let there = if top {
                    view.at(start - slope * d as f32, self.band.top[column] as isize - 1 - d)
                } else {
                    view.at(start + slope * d as f32, self.band.end[column] as isize + d)
                };
                sum.iter_mut().zip(there).for_each(|(s, t)| *s += t / deep as f32);
            }
            sum
        };
        let blurry = blurry.clamp(0., 2.99);
        let k = blurry as usize;
        let sharp = mean(&self.views[k], if k == 0 { self.deep } else { 1 });
        mix(sharp, mean(&self.views[k + 1], 1), blurry - k as f32)
    }
}

pub(super) fn draw(picture: &mut Picture, band: &Band, lean: &Lean) -> Plan {
    let n = band.wide();
    let (wide, high) = (picture.wide, picture.high);
    let (first, last) = band.rows();
    let tall = (last - first) as f32;
    let reach = tall as usize + 24;
    let (from, to) = (first.saturating_sub(reach), (last + reach).min(high));
    let blurs = [(24., 1), (9., 2), (4., 3)].map(|(part, least)| ((tall / part).round() as usize).max(least));
    let mut views = vec![picture.clone()];
    views.extend(share(blurs.to_vec(), |r| soft(picture, from, to, r)));
    let (above, below) = lines(&views[1], band, &lean.lean, tall);
    let rims = Rims { views: &views, band, deep: (tall * 0.1).clamp(1., 3.) as isize };
    let rows = (last - first).div_ceil(12).max(4);
    let done = share((first..last).step_by(rows).collect(), |start: usize| {
        let mut out = Vec::new();
        for y in start..(start + rows).min(last) {
            let sources = sources(band, lean, y);
            for x in (0..n).filter(|&x| y >= band.top[x] && y < band.end[x]) {
                let at = |v: &[f32], x: f32| v[x.clamp(0., (n - 1) as f32) as usize];
                let lean = at(&lean.lean, sources[x]);
                let (top, end) = (band.top[x], band.end[x]);
                let t = ((y - top) as f32 + 0.5) / (end - top) as f32;
                let slope = lean / (end - top) as f32;
                let (up, down) = (x as f32 - lean * t, x as f32 + lean * (1. - t));
                let (line_up, line_down) = (at(&above, up), at(&below, down));
                let blur_up = (1. - line_up) * ((t * 5. + 0.25).min(1.) * 2.7);
                let blur_down = (1. - line_down) * (((1. - t) * 5. + 0.25).min(1.) * 2.7);
                let colour_down = || rims.colour(down, false, slope, blur_down);
                let a = if top > 0 { rims.colour(up, true, slope, blur_up) } else { colour_down() };
                let b = if end < high { colour_down() } else { a };
                let far = differ(a, b);
                let gentle = t * t * (3. - 2. * t);
                let hard = ((t - 0.5) * 6. + 0.5).clamp(0., 1.);
                let part = gentle + (hard - gentle) * (far / 24.).clamp(0., 1.) * 0.7 * line_up.min(line_down);
                let calm = (-(far / 26.).powi(2)).exp();
                let trust = (-far / 24.).exp() * (line_up + (line_down - line_up) * t).powi(2);
                out.push((y * wide + band.from + x, mix(a, b, part), calm, trust));
            }
        }
        out
    });
    let mut plan = Plan { trust: vec![1.; picture.pixels.len()], calm: vec![0.; picture.pixels.len()] };
    for (i, colour, calm, trust) in done.into_iter().flatten() {
        picture.pixels[i] = colour;
        plan.calm[i] = calm;
        plan.trust[i] = trust;
    }
    plan
}

fn sources(band: &Band, lean: &Lean, y: usize) -> Vec<f32> {
    let n = band.wide();
    let mut found = vec![(f32::MAX, 0f32); n];
    let mut last: Option<(f32, usize)> = None;
    for c in 0..n {
        let (top, end) = (band.top[c] as f32, band.end[c] as f32);
        let t = ((y as f32 - top + 0.5) / (end - top).max(1.)).clamp(0., 1.);
        let x = c as f32 + (t - 0.5) * lean.lean[c];
        if let Some((before, k)) = last {
            let (low, high) = (before.min(x), before.max(x));
            if high - low < 40. {
                let cost = lean.cost[k] + if x < before { 25. } else { 0. };
                let from = low.ceil().max(0.) as usize;
                for q in (from..n).take_while(|&q| q as f32 <= high) {
                    let part = if high > low { (q as f32 - before) / (x - before) } else { 0. };
                    if cost < found[q].0 {
                        found[q] = (cost, k as f32 + part * (c - k) as f32);
                    }
                }
            }
        }
        last = Some((x, c));
    }
    let shift = |q: usize| (found[q].0 < f32::MAX).then(|| found[q].1 - q as f32);
    let mut left = vec![None; n];
    let mut seen = None;
    for q in 0..n {
        seen = shift(q).or(seen);
        left[q] = seen;
    }
    let mut out = vec![0f32; n];
    let mut next = None;
    for q in (0..n).rev() {
        next = shift(q).or(next);
        out[q] = if found[q].0 < f32::MAX { found[q].1 } else { q as f32 + left[q].or(next).unwrap_or(0.) };
    }
    out
}

fn lines(picture: &Picture, band: &Band, lean: &[f32], tall: f32) -> (Vec<f32>, Vec<f32>) {
    let n = band.wide();
    let deep = (tall * 0.4).clamp(5., 22.);
    let one = |x: usize, top: bool| -> f32 {
        let slope = lean[x] / (band.end[x] - band.top[x]).max(1) as f32;
        let (mut along, mut across, mut count) = (0., 0., 0.);
        for u in [-6f32, -3., 0., 3., 6.] {
            let x0 = (band.from + x) as f32 + u;
            let y = if top { band.top[x] as isize - 1 } else { band.end[x] as isize };
            let here = picture.at(x0, y);
            for f in [0.25f32, 0.5, 0.75, 1.] {
                let v = (f * deep).round();
                let there =
                    if top { picture.at(x0 - slope * v, y - v as isize) } else { picture.at(x0 + slope * v, y + v as isize) };
                along += differ(here, there);
                across += 0.5 * (differ(here, picture.at(x0 + v, y)) + differ(here, picture.at(x0 - v, y)));
                count += 1.;
            }
        }
        let (along, across) = (along / count, across / count);
        (1.25 - 1.15 * along / (across + 3.)).clamp(0., 1.)
    };
    let side = |top: bool| {
        let v: Vec<f32> = (0..n).map(|x| one(x, top)).collect();
        blur(&v, n, 1, (tall * 0.2).max(3.) as usize)
    };
    (side(true), side(false))
}

pub(super) fn agree(picture: &Picture, band: &Band, lean: &[f32]) -> Vec<f32> {
    let n = band.wide();
    let tall = band.deepest() as f32;
    let (first, last) = band.rows();
    if first == 0 || last >= picture.high {
        return vec![0.; n];
    }
    let (from, to) = (first.saturating_sub(24), (last + 24).min(picture.high));
    let view = soft(picture, from, to, ((tall / 26.).round() as usize).max(1));
    let rim = |x: f32, top: bool| {
        let x = x.clamp(0., (n - 1) as f32);
        let y = if top { band.top[x as usize] as isize - 1 } else { band.end[x as usize] as isize };
        view.at(band.from as f32 + x, y)
    };
    let above: Vec<Colour> = (0..n).map(|x| rim(x as f32 - lean[x] / 2., true)).collect();
    let below: Vec<Colour> = (0..n).map(|x| rim(x as f32 + lean[x] / 2., false)).collect();
    let reach = (tall * 0.55).clamp(10., 70.) as usize;
    let mean = |f: &dyn Fn(usize) -> f32| blur(&(0..n).map(f).collect::<Vec<f32>>(), n, 1, reach);
    let mut sums = vec![[0f32; 4]; n];
    for c in 0..3 {
        let (p, q) = (mean(&|x| above[x][c]), mean(&|x| below[x][c]));
        let pq = mean(&|x| above[x][c] * below[x][c]);
        let pp = mean(&|x| above[x][c] * above[x][c]);
        let qq = mean(&|x| below[x][c] * below[x][c]);
        for (x, s) in sums.iter_mut().enumerate() {
            s[0] += pq[x] - p[x] * q[x];
            s[1] += pp[x] - p[x] * p[x];
            s[2] += qq[x] - q[x] * q[x];
            s[3] += (p[x] - q[x]).abs();
        }
    }
    let alike = |s: &[f32; 4]| {
        let k = (s[0] + 6.) / ((s[1].max(0.) + 6.) * (s[2].max(0.) + 6.)).sqrt();
        ((k - 0.4) / 0.4).clamp(0., 1.) * (-(s[3] / 45.).powi(2)).exp()
    };
    sums.iter().map(alike).collect()
}

pub(super) fn follow(picture: &mut Picture, band: &Band, above: usize, hint: &dyn Fn(usize, usize) -> Colour) {
    let wide = picture.wide;
    let (first, last) = band.rows();
    let (top, end) = ((above + first) / 8, (above + last).div_ceil(8));
    let (columns, rows) = (wide.div_ceil(8), end - top);
    let mut off: Vec<Option<Colour>> = vec![None; columns * rows];
    for (cell, off) in off.iter_mut().enumerate() {
        let (cx, cy) = (cell % columns, top + cell / columns);
        let mut sum = [0f32; 3];
        let mut n = 0.;
        for y in (cy * 8).max(above + first)..((cy + 1) * 8).min(above + last) {
            for x in cx * 8..((cx + 1) * 8).min(wide) {
                let i = (y - above) * wide + x;
                if picture.hole[i] {
                    n += 1.;
                    sum.iter_mut().zip(picture.pixels[i]).for_each(|(s, p)| *s += p);
                }
            }
        }
        if n > 0. {
            let want = hint(cx, cy);
            *off = Some(std::array::from_fn(|c| want[c] - sum[c] / n));
        }
    }
    for (x, y) in band.spots() {
        let x = band.from + x;
        let fx = (x as f32 + 0.5) / 8. - 0.5;
        let fy = ((above + y) as f32 + 0.5) / 8. - 0.5 - top as f32;
        let mut sum = [0f32; 3];
        let mut total = 1e-6;
        for (dx, dy) in [(0., 0.), (1., 0.), (0., 1.), (1., 1.)] {
            let (cx, cy) = (fx.floor() + dx, fy.floor() + dy);
            if cx < 0. || cy < 0. || cx >= columns as f32 || cy >= rows as f32 {
                continue;
            }
            let Some(off) = off[cy as usize * columns + cx as usize] else { continue };
            let weight = (1. - (fx - cx).abs()).max(0.) * (1. - (fy - cy).abs()).max(0.);
            total += weight;
            sum.iter_mut().zip(off).for_each(|(s, o)| *s += weight * o);
        }
        picture.pixels[y * wide + x].iter_mut().zip(sum).for_each(|(p, s)| *p += s / total);
    }
}
