use super::plan::Plan;
use super::{blur, mix, share, Band, Colour, Picture};

const REACH: i32 = 3;
const NOWHERE: Spot = (0, 0);

type Spot = (i32, i32);

struct Level {
    wide: i32,
    high: i32,
    pixels: Vec<Colour>,
    hole: Vec<bool>,
    plan: Vec<Colour>,
    trust: Vec<f32>,
    calm: Vec<f32>,
}

impl Level {
    fn at(&self, x: i32, y: i32) -> usize {
        (y * self.wide + x) as usize
    }

    fn half(&self) -> Level {
        let (wide, high) = (self.wide / 2, self.high / 2);
        let n = (wide * high) as usize;
        let mut out = Level {
            wide,
            high,
            pixels: vec![[0.; 3]; n],
            hole: vec![false; n],
            plan: vec![[0.; 3]; n],
            trust: vec![0.; n],
            calm: vec![0.; n],
        };
        for i in 0..n {
            let (x, y) = (i as i32 % wide, i as i32 / wide);
            let mut known = 0.;
            for (dx, dy) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                let j = self.at(x * 2 + dx, y * 2 + dy);
                out.hole[i] |= self.hole[j];
                out.trust[i] += self.trust[j] / 4.;
                out.calm[i] += self.calm[j] / 4.;
                for c in 0..3 {
                    out.plan[i][c] += self.plan[j][c] / 4.;
                    if !self.hole[j] {
                        out.pixels[i][c] += self.pixels[j][c];
                    }
                }
                if !self.hole[j] {
                    known += 1.;
                }
            }
            if out.hole[i] {
                out.pixels[i] = out.plan[i];
            } else {
                out.pixels[i].iter_mut().for_each(|p| *p /= known);
            }
        }
        out
    }
}

struct View<'a> {
    level: &'a Level,
    tall: usize,
    fade: f32,
    long: bool,
    counts: Vec<i32>,
    weight: Vec<f32>,
    tone: Vec<f32>,
    aim: Vec<f32>,
    here: Vec<Vec<f32>>,
    goal: Vec<Vec<f32>>,
    cell: i32,
    palette: Vec<Vec<Colour>>,
}

fn busy(pixels: &[Colour], wide: usize, high: usize) -> Vec<f32> {
    let steps: Vec<f32> = (0..wide * high)
        .map(|i| {
            let right = if i % wide + 1 < wide { (pixels[i + 1][0] - pixels[i][0]).abs() } else { 0. };
            let down = if i / wide + 1 < high { (pixels[i + wide][0] - pixels[i][0]).abs() } else { 0. };
            right + down
        })
        .collect();
    blur(&steps, wide, high, REACH as usize)
}

fn apart(a: &Colour, b: &Colour) -> f32 {
    let (x, y, z) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    x * x + y * y + z * z
}

fn tinted(a: &Colour, b: &Colour) -> f32 {
    let (x, y, z) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    0.45 * x * x + 2.6 * (y * y + z * z)
}

impl<'a> View<'a> {
    fn new(level: &'a Level, tall: usize, fade: f32, long: bool) -> View<'a> {
        let (w, h) = (level.wide, level.high);
        let (wide, high) = (w as usize, h as usize);
        let real = busy(&level.pixels, wide, high);
        let mut want = real.clone();
        let mut depth = vec![0f32; real.len()];
        for x in 0..w {
            let mut y = 0;
            while y < h {
                let start = y;
                while y < h && level.hole[level.at(x, y)] {
                    y += 1;
                }
                if y == start {
                    y += 1;
                    continue;
                }
                let above = real[level.at(x, (start - REACH - 2).max(0))];
                let below = real[level.at(x, (y + REACH + 1).min(h - 1))];
                for t in start..y {
                    let part = (t - start + 1) as f32 / (y - start + 1) as f32;
                    let i = level.at(x, t);
                    want[i] = match (start == 0, y == h) {
                        (true, _) => below,
                        (_, true) => above,
                        _ => 0.35 * (above + (below - above) * part) + 0.65 * above.min(below),
                    };
                    let up = (t - start + 1) as f32 * if start > 0 { 1. } else { 9. };
                    depth[i] = up.min((y - t) as f32 * if y < h { 1. } else { 9. });
                }
            }
        }
        let want = blur(&want, wide, high, 6);
        let mut counts = vec![0i32; (wide + 1) * (high + 1)];
        for (i, &hole) in level.hole.iter().enumerate() {
            let k = (i / wide + 1) * (wide + 1) + i % wide + 1;
            counts[k] = counts[k - 1] + counts[k - wide - 1] - counts[k - wide - 2] + i32::from(hole);
        }
        let mut here = share((0..6).collect(), |c: usize| {
            let from = if c < 3 { &level.pixels } else { &level.plan };
            let plane: Vec<f32> = from.iter().map(|p| p[c % 3]).collect();
            blur(&plane, wide, high, REACH as usize)
        });
        let goal = here.split_off(3);
        let log = |v: &[f32]| v.iter().map(|v| (v + 2.).ln()).collect();
        let mut view = View {
            level,
            tall,
            fade,
            long,
            counts,
            weight: depth.iter().map(|d| 1.05f32.powf(-d.min(20.))).collect(),
            tone: log(&real),
            aim: log(&want),
            here,
            goal,
            cell: (tall as i32 / 2).max(4),
            palette: Vec::new(),
        };
        view.palette = (0..=w / view.cell).map(|k| view.colours(k * view.cell + view.cell / 2)).collect();
        view
    }

    fn colours(&self, middle: i32) -> Vec<Colour> {
        let (level, tall) = (self.level, self.tall.max(4) as i32);
        let mut out: Vec<Colour> = Vec::new();
        for u in -2..=2 {
            let x = (middle + u * tall / 5).clamp(REACH, level.wide - 1 - REACH);
            let gone = |y: &i32| level.hole[level.at(x, *y)];
            let Some(top) = (0..level.high).find(gone) else { continue };
            let end = (0..level.high).rev().find(gone).map_or(top, |y| y + 1);
            for away in [0, tall / 5, tall / 2] {
                for y in [top - REACH - 1 - away, end + REACH + away] {
                    if self.whole((x, y)) {
                        let colour = self.mean(level.at(x, y));
                        if out.iter().all(|c| tinted(c, &colour) > 60.) {
                            out.push(colour);
                        }
                    }
                }
            }
        }
        out
    }

    fn mean(&self, i: usize) -> Colour {
        [self.here[0][i], self.here[1][i], self.here[2][i]]
    }

    fn gone(&self, x0: i32, y0: i32, x1: i32, y1: i32) -> i32 {
        let at = |x: i32, y: i32| self.counts[(y * (self.level.wide + 1) + x) as usize];
        at(x1, y1) - at(x0, y1) - at(x1, y0) + at(x0, y0)
    }

    fn whole(&self, (x, y): Spot) -> bool {
        let (w, h) = (self.level.wide, self.level.high);
        x >= REACH
            && y >= REACH
            && x < w - REACH
            && y < h - REACH
            && self.gone(x - REACH, y - REACH, x + REACH + 1, y + REACH + 1) == 0
    }

    fn near(&self, x: i32, y: i32) -> bool {
        let (w, h) = (self.level.wide, self.level.high);
        self.gone((x - REACH).max(0), (y - REACH).max(0), (x + REACH + 1).min(w), (y + REACH + 1).min(h)) > 0
    }

    fn foreign(&self, x: i32, j: usize) -> f32 {
        let palette = &self.palette[(x / self.cell) as usize];
        if palette.is_empty() {
            return 0.;
        }
        let here = self.mean(j);
        (palette.iter().fold(f32::MAX, |m, c| m.min(tinted(c, &here))) - 170.).max(0.)
    }

    fn miss(&self, i: usize, j: usize) -> (f32, f32) {
        let (a, b, c) = (self.goal[0][i] - self.here[0][j], self.goal[1][i] - self.here[1][j], self.goal[2][i] - self.here[2][j]);
        (a * a + b * b + c * c, a * a + 3. * (b * b + c * c))
    }

    fn suits(&self, i: usize, at: Spot, from: Spot, j: usize) -> f32 {
        let level = self.level;
        let (miss, tint) = self.miss(i, j);
        let (deep, strict) =
            if level.hole[i] { (1., (tint - 500.).max(0.) * 60. * level.calm[i] * level.calm[i]) } else { (0.3, 0.) };
        let tone = self.tone[j] - self.aim[i];
        let tone = tone * tone * if tone > 0. { 500. } else { 5000. };
        let far = ((from.1 - at.1).abs() + (from.0 - at.0).abs() / 3) as f32 / self.tall.max(1) as f32;
        deep * (strict + miss * (25. * self.fade + 22. * level.trust[i]) + tone) + 300. * far.min(8.)
    }

    fn odd(&self, i: usize, x: i32, j: usize) -> f32 {
        self.foreign(x, j) * if self.level.hole[i] { 55. } else { 16.5 }
    }

    fn pull(&self, at: Spot, from: Spot) -> f32 {
        let (i, j) = (self.level.at(at.0, at.1), self.level.at(from.0, from.1));
        self.suits(i, at, from, j) + self.odd(i, at.0, j)
    }

    fn wrong(&self, i: usize, from: Spot) -> bool {
        if !self.level.hole[i] {
            return false;
        }
        let j = self.level.at(from.0, from.1);
        let calm = self.level.calm[i];
        self.foreign(i as i32 % self.level.wide, j) > 260. || calm > 0.45 && self.miss(i, j).1 * calm > 1500.
    }

    fn distance(&self, pixels: &[Colour], at: Spot, from: Spot, best: f32) -> f32 {
        let level = self.level;
        let (i, j) = (level.at(at.0, at.1), level.at(from.0, from.1));
        let mut sum = self.suits(i, at, from, j);
        if sum >= best {
            return f32::MAX;
        }
        sum += self.odd(i, at.0, j);
        if sum >= best {
            return f32::MAX;
        }
        let (step, scale) = if self.long { (1, 1.) } else { (2, 3.) };
        for dy in (-REACH..=REACH).step_by(step) {
            let y = at.1 + dy;
            if y < 0 || y >= level.high {
                continue;
            }
            for dx in (-REACH..=REACH).step_by(step) {
                let x = at.0 + dx;
                if x < 0 || x >= level.wide {
                    continue;
                }
                let (i, j) = (level.at(x, y), level.at(from.0 + dx, from.1 + dy));
                sum += scale * self.weight[i] * apart(&pixels[i], &pixels[j]);
            }
            if sum >= best {
                return f32::MAX;
            }
        }
        sum
    }

    fn average(&self, old: &[Colour], pixels: &mut [Colour], from: &[Spot], cost: Option<&[f32]>, last: bool) {
        let level = self.level;
        let (w, h) = (level.wide, level.high);
        let wide = w as usize;
        let rows = (h as usize).div_ceil(12).max(4) * wide;
        let mut source = vec![usize::MAX; from.len()];
        share(source.chunks_mut(rows).enumerate().collect(), |(k, out): (usize, &mut [usize])| {
            for (o, source) in out.iter_mut().enumerate() {
                let i = k * rows + o;
                let spot = from[i];
                if spot != NOWHERE && self.near((i % wide) as i32, (i / wide) as i32) && !self.wrong(i, spot) {
                    *source = level.at(spot.0, spot.1);
                }
            }
        });
        let (reach, fall, narrow) = if last { (2, 0.5, 0.25) } else { (REACH, 3., 0.4) };
        let around: Vec<(i32, i32, f32)> = (-reach..=reach)
            .flat_map(|dy| (-reach..=reach).map(move |dx| (dx, dy, (-((dx * dx + dy * dy) as f32) / fall).exp())))
            .collect();
        share(pixels.chunks_mut(rows).enumerate().collect(), |(k, out): (usize, &mut [Colour])| {
            for (o, pixel) in out.iter_mut().enumerate() {
                let i = k * rows + o;
                if !level.hole[i] {
                    continue;
                }
                let (x, y) = ((i % wide) as i32, (i / wide) as i32);
                let voters = || {
                    around
                        .iter()
                        .filter(|a| x + a.0 >= 0 && y + a.1 >= 0 && x + a.0 < w && y + a.1 < h)
                        .map(|a| (a, level.at(x + a.0, y + a.1)))
                        .filter(|v| source[v.1] != usize::MAX)
                };
                let low = cost.map_or(0., |c| voters().fold(f32::MAX, |m, v| m.min(c[v.1])));
                let width = low * narrow + 300.;
                let mut sum = [0f32; 3];
                let mut total = 0.;
                for (&(dx, dy, weight), j) in voters() {
                    let weight = weight * cost.map_or(1., |c| (-(c[j] - low) / width).exp());
                    let there = old[(source[j] as i32 - dy * w - dx) as usize];
                    total += weight;
                    sum.iter_mut().zip(there).for_each(|(s, t)| *s += weight * t);
                }
                *pixel = if total > 0. { sum.map(|s| s / total) } else { level.plan[i] };
            }
        });
    }
}

fn dice(mut seed: u64) -> impl FnMut() -> usize {
    move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 20) as usize
    }
}

struct Guess {
    from: Vec<Spot>,
    anew: Vec<bool>,
}

struct Turn {
    round: usize,
    depth: usize,
    first: bool,
}

struct Stretch<'a> {
    number: usize,
    spots: &'a [Spot],
    columns: (i32, i32),
}

fn guess(view: &View, stretches: &[Vec<Spot>], before: Option<&(i32, Vec<Spot>)>, depth: usize) -> Option<Guess> {
    let level = view.level;
    let n = level.pixels.len();
    let good: Vec<Spot> = (0..level.high).flat_map(|y| (0..level.wide).map(move |x| (x, y))).filter(|&s| view.whole(s)).collect();
    if good.is_empty() {
        return None;
    }
    let mut out = Guess { from: vec![NOWHERE; n], anew: vec![false; n] };
    let mut roll = dice(0x9E37_79B9_7F4A_7C15 ^ (depth as u64) << 7);
    for &(x, y) in stretches.iter().flatten() {
        let i = level.at(x, y);
        let mut best = good[roll() % good.len()];
        if let Some((wide, from)) = before {
            let high = from.len() as i32 / wide;
            let parent = from[((y / 2).min(high - 1) * wide + (x / 2).min(wide - 1)) as usize];
            let spot = (parent.0 * 2 + (x & 1), parent.1 * 2 + (y & 1));
            if parent != NOWHERE && view.whole(spot) && !view.wrong(i, spot) {
                best = spot;
            } else {
                out.anew[i] = true;
            }
        }
        if out.anew[i] && depth == 0 && !view.long {
            continue;
        }
        if before.is_none() || out.anew[i] {
            for _ in 0..if out.anew[i] { 24 } else { 6 } {
                let spot = good[roll() % good.len()];
                if view.pull((x, y), spot) < view.pull((x, y), best) {
                    best = spot;
                }
            }
        }
        out.from[i] = best;
    }
    Some(out)
}

fn improve(view: &View, pixels: &[Colour], guess: &Guess, stretch: &Stretch, turn: &Turn) -> Vec<(usize, Spot, f32)> {
    let level = view.level;
    let Stretch { number, spots, columns } = *stretch;
    let (Some(&(_, top)), Some(&(_, end))) = (spots.first(), spots.last()) else { return Vec::new() };
    let wide = columns.1 - columns.0;
    let seat = |x: i32, y: i32| ((y - top) * wide + x - columns.0) as usize;
    let mut roll =
        dice(0xD1B5_4A32_D192_ED03 ^ ((number as u64 + 1) * 7919 + turn.round as u64 * 104_729 + turn.depth as u64 * 31));
    let mut found = vec![(NOWHERE, 0f32); (wide * (end - top + 1)) as usize];
    for &(x, y) in spots {
        let from = guess.from[level.at(x, y)];
        found[seat(x, y)] = (from, view.distance(pixels, (x, y), from, f32::MAX));
    }
    for sweep in 0..2 {
        let forward = (turn.round + sweep) % 2 == 0;
        let count = spots.len();
        let step = if forward { -1 } else { 1 };
        for u in 0..count {
            let (x, y) = spots[if forward { u } else { count - 1 - u }];
            let (mut best, mut cost) = found[seat(x, y)];
            for (dx, dy) in [(step, 0), (0, step)] {
                let (a, b) = (x + dx, y + dy);
                if a < 0 || b < 0 || a >= level.wide || b >= level.high || !view.near(a, b) {
                    continue;
                }
                let mine = a >= columns.0 && a < columns.1 && b >= top && b <= end;
                let from = if mine { found[seat(a, b)].0 } else { guess.from[level.at(a, b)] };
                let spot = (from.0 - dx, from.1 - dy);
                if spot != best && view.whole(spot) {
                    let v = view.distance(pixels, (x, y), spot, cost * 1.08);
                    if v < cost * 1.08 {
                        (best, cost) = (spot, v);
                    }
                }
            }
            let wide_open = turn.first || guess.anew[level.at(x, y)];
            let mut reach = if wide_open { level.wide.max(level.high) } else { (view.tall as i32).max(12) };
            while reach >= 1 {
                let mut jump = || (roll() as i32 & 0x3fff_ffff) % (2 * reach + 1) - reach;
                let spot = (best.0 + jump(), best.1 + jump());
                if view.whole(spot) {
                    let v = view.distance(pixels, (x, y), spot, cost);
                    if v < cost {
                        (best, cost) = (spot, v);
                    }
                }
                reach = reach * 2 / 5;
            }
            found[seat(x, y)] = (best, cost);
        }
    }
    spots.iter().map(|&(x, y)| (level.at(x, y), found[seat(x, y)].0, found[seat(x, y)].1)).collect()
}

pub(super) fn weave(picture: &mut Picture, band: &Band, plan: &Plan, long: bool) {
    let wide = picture.wide;
    let (top, end) = band.rows();
    let tall = end - top;
    let keep = if long { (tall * 5 / 2 + 48).min(420) } else { (tall * 3 / 2 + 40).min(260) };
    let (from, to) = (top.saturating_sub(keep), (end + keep).min(picture.high));
    let near = from * wide..to * wide;
    let mut levels = vec![Level {
        wide: wide as i32,
        high: (to - from) as i32,
        pixels: picture.pixels[near.clone()].to_vec(),
        hole: picture.hole[near.clone()].to_vec(),
        plan: picture.pixels[near.clone()].to_vec(),
        trust: plan.trust[near.clone()].to_vec(),
        calm: plan.calm[near].to_vec(),
    }];
    while levels.len() < 5 && tall >> (levels.len() - 1) > 9 && levels[levels.len() - 1].wide > 80 {
        levels.push(levels[levels.len() - 1].half());
    }
    let mut before: Option<(i32, Vec<Spot>)> = None;
    for (depth, level) in levels.iter().enumerate().rev() {
        let first = depth + 1 == levels.len();
        let view = View::new(level, tall >> depth, 0.6f32.powi((levels.len() - 1 - depth) as i32), long);
        let each = (level.wide / 8).max(24);
        let mut stretches: Vec<Vec<Spot>> = vec![Vec::new(); (level.wide as usize).div_ceil(each as usize)];
        for y in 0..level.high {
            for x in (0..level.wide).filter(|&x| view.near(x, y)) {
                stretches[(x / each) as usize].push((x, y));
            }
        }
        let Some(mut guess) = guess(&view, &stretches, before.as_ref(), depth) else { return };
        let mut pixels = level.pixels.clone();
        if !first {
            view.average(&level.pixels, &mut pixels, &guess.from, None, true);
        }
        let rounds = match (long, first, depth) {
            (true, true, _) => 14,
            (true, _, 0) => 4,
            (true, ..) => 6,
            (_, true, 0) => 5,
            (_, true, _) => 6,
            (_, _, 0) => 0,
            _ if tall >> depth > 56 => 0,
            _ => 2,
        };
        for round in 0..rounds {
            let found = share(stretches.iter().enumerate().collect(), |(k, spots): (usize, &Vec<Spot>)| {
                let columns = (k as i32 * each, ((k as i32 + 1) * each).min(level.wide));
                improve(&view, &pixels, &guess, &Stretch { number: k, spots, columns }, &Turn { round, depth, first })
            });
            let mut cost = vec![0f32; pixels.len()];
            for (i, spot, v) in found.into_iter().flatten() {
                guess.from[i] = spot;
                cost[i] = v;
            }
            let old = pixels.clone();
            view.average(&old, &mut pixels, &guess.from, Some(&cost), depth == 0 && round + 1 == rounds);
        }
        if depth == 0 {
            settle(&mut picture.pixels[from * wide..to * wide], &pixels, level, tall);
        }
        before = Some((level.wide, guess.from));
    }
}

fn settle(out: &mut [Colour], pixels: &[Colour], level: &Level, tall: usize) {
    let (wide, high) = (level.wide as usize, level.high as usize);
    let off = share((0..3).collect(), |c: usize| {
        let plane: Vec<f32> = pixels.iter().zip(&level.plan).map(|(p, q)| p[c] - q[c]).collect();
        blur(&plane, wide, high, (tall / 5).max(3))
    });
    let far = (0..pixels.len()).map(|i| off[0][i].abs() + 1.6 * (off[1][i].abs() + off[2][i].abs()));
    let odd: Vec<f32> = far.map(|d| ((d - 34.) / 26.).clamp(0., 1.)).collect();
    let odd = blur(&odd, wide, high, (tall / 8).max(2));
    for (i, out) in out.iter_mut().enumerate().filter(|x| level.hole[x.0]) {
        let back = (odd[i] * 1.5).min(1.) * ((level.calm[i] - 0.4) * 2.5).clamp(0., 1.);
        *out = mix(pixels[i], level.plan[i], back);
    }
}
