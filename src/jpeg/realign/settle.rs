use super::edges::Grid;
use super::pieces::Signs;
use super::stream::Path;

pub(super) const ROWS: usize = 10;
const DOUBT: f32 = 24.;
const NATURAL: f32 = 24.;
const DEPTH: usize = 8;
const WORK: usize = 600_000_000;

pub(super) struct Part {
    pub path: usize,
    pub from: usize,
    pub to: usize,
    pub seg: usize,
    pub bits: (i64, i64),
    pub fresh: bool,
    pub number: Option<u8>,
    pub ends: bool,
    pub rest: usize,
    pub lead: bool,
    pub top: Columns,
    pub bottom: Columns,
    pub weight: (f32, f32),
    pub after_blank: bool,
    pub levels: [(f32, f32); 3],
}

impl Part {
    pub fn len(&self) -> usize {
        self.to - self.from
    }
}

pub(super) struct Columns {
    at: Vec<f32>,
    rows: f32,
}

pub(super) fn columns(s: &Signs, from: usize, to: usize, w: usize, top: bool) -> Columns {
    let (a, b) = if top { (from, to.min(from + DEPTH * w)) } else { (from.max(to.saturating_sub(DEPTH * w)), to) };
    let mut sum = vec![0f32; w];
    let mut n = vec![0f32; w];
    for m in a + 1..b {
        sum[m % w] += s.side[m];
        n[m % w] += 1.;
    }
    let mut at: Vec<f32> = sum.iter().zip(&n).map(|(s, n)| if *n > 0. { s / n } else { 0. }).collect();
    let mean = at.iter().sum::<f32>() / w as f32;
    let size = (at.iter().map(|x| (x - mean).powi(2)).sum::<f32>() / w as f32).sqrt().max(1e-3);
    at.iter_mut().for_each(|x| *x = (*x - mean) / size);
    Columns { at, rows: (b - a) as f32 / w as f32 }
}

pub(super) struct Rim {
    top: Vec<[f32; 16]>,
    bottom: Vec<[f32; 16]>,
}

pub(super) fn rim(grid: &Grid, p: &Path) -> Rim {
    let edge = |m: usize, side: usize| {
        let mut out = [0f32; 16];
        for c in 0..grid.ncomp().min(3) {
            let (h, v) = grid.hv[c];
            let row = if side == 0 { 0 } else { v - 1 };
            let (at, bins) = [(0, 8), (8, 4), (12, 4)][c];
            for x in 0..h {
                let g = m * grid.ns + grid.slot_at[c][row * h + x];
                let base = p.dc[g] as f32 * grid.q0[c] / 8.;
                for i in 0..8 {
                    out[at + (x * 8 + i) * bins / (8 * h)] += (base + p.edges[g][side][i]) * bins as f32 / (8 * h) as f32;
                }
            }
        }
        out
    };
    Rim { top: (0..p.len()).map(|m| edge(m, 0)).collect(), bottom: (0..p.len()).map(|m| edge(m, 1)).collect() }
}

pub(super) struct Reach {
    near: [[f32; 2]; ROWS + 1],
    any: [f32; 2],
}

fn middle(v: &mut [f32]) -> f32 {
    if v.is_empty() {
        return 0.;
    }
    let m = v.len() / 2;
    *v.select_nth_unstable_by(m, f32::total_cmp).1
}

const BANDS: [std::ops::Range<usize>; 3] = [0..8, 8..12, 12..16];

fn busy(a: &[f32; 16], c: usize) -> f32 {
    let r = &BANDS[c];
    (r.start..r.end - 1).map(|i| (a[i + 1] - a[i]).abs()).sum::<f32>() / (r.len() - 1) as f32
}

fn far(a: &[f32; 16], b: &[f32; 16], c: usize, level: f32) -> f32 {
    let r = &BANDS[c];
    let d = r.clone().map(|i| (a[i] - b[i] - level).abs()).sum::<f32>() / r.len() as f32;
    d / (1.5 + busy(a, c) + busy(b, c))
}

fn gap(a: &[f32; 16], b: &[f32; 16]) -> [f32; 2] {
    [far(a, b, 0, 0.), far(a, b, 1, 0.).max(far(a, b, 2, 0.))]
}

pub(super) fn reach(grid: &Grid, r: &Rim, part: &Part) -> Reach {
    let w = grid.mcux;
    let mut near = [[0.5f32; 2]; ROWS + 1];
    let mut other: [Vec<f32>; 2] = Default::default();
    let mut last = [0.5f32; 2];
    for k in 1..=ROWS {
        let mut mine: [Vec<f32>; 2] = Default::default();
        let span = part.len().saturating_sub(k * w + w);
        if span > w / 2 {
            let step = (span / 1200).max(1);
            for m in (part.from..part.from + span).step_by(step) {
                let g = gap(&r.bottom[m], &r.top[m + k * w]);
                let shift = w / 5 + (m * 7919) % (3 * w / 5).max(1);
                let u = gap(&r.bottom[m], &r.top[m + (k - 1) * w + shift]);
                for c in 0..2 {
                    mine[c].push(g[c]);
                    other[c].push(u[c]);
                }
            }
            last = [middle(&mut mine[0]) + 0.15, middle(&mut mine[1]) + 0.15];
        }
        near[k] = last;
    }
    let any = [(middle(&mut other[0]) + 0.15).max(0.7), (middle(&mut other[1]) + 0.15).max(0.7)];
    for k in 1..=ROWS {
        for c in 0..2 {
            near[k][c] = near[k][c].min(any[c]);
        }
    }
    Reach { near, any }
}

fn odds(x: f32, near: f32, any: f32) -> f32 {
    ((any / near).ln() + x / any - x / near).clamp(-4., 3.)
}

pub(super) struct Room<'a> {
    pub grid: &'a Grid,
    pub parts: &'a [Part],
    pub hints: Vec<Vec<f32>>,
    pub rims: &'a [Option<Rim>],
    pub reach: &'a Reach,
    pub outside: &'a dyn Fn(usize) -> Option<(usize, usize)>,
    pub p0: usize,
    pub p1: usize,
    pub first: bool,
    pub last: bool,
    pub step: usize,
}

const NEVER: f32 = -1e9;

fn lost(want: f32, gone: f32) -> f32 {
    if want < 2.5 {
        return if gone <= 3. { 0. } else { -12. - 0.5 * gone.ln() };
    }
    let x = ((gone + 3.) / (want + 3.)).ln() / (0.07 + 0.35 / (want + 3.).sqrt());
    (-0.5 * x * x).max(if x > 0. { -26. - want.min(400.) * 0.03 } else { -60. })
}

pub(super) fn want(before: &Part, part: &Part) -> f32 {
    let bits = (part.bits.0 - before.bits.1).max(0) as f32;
    bits / ((before.weight.1 + part.weight.0) / 2.).max(1.)
}

#[derive(Clone, Copy)]
struct Spot {
    score: f32,
    from: Option<(usize, usize)>,
}

fn best_few(spots: &[Spot], limit: usize) -> f32 {
    if spots.len() <= limit {
        return NEVER;
    }
    let mut v: Vec<f32> = spots.iter().map(|s| s.score).collect();
    (*v.select_nth_unstable_by(limit, |a, b| b.total_cmp(a)).1).max(NEVER)
}

type Row = (usize, (usize, usize), (usize, usize));

impl Room<'_> {
    fn above(&self, j: Option<usize>, gone: usize, t: usize) -> Option<(usize, usize, usize)> {
        let w = self.grid.mcux;
        match j {
            Some(j) => {
                let p = &self.parts[j];
                let k = (gone + t) / w + 1;
                if k > ROWS {
                    return None;
                }
                match (p.len() + gone + t).checked_sub(k * w) {
                    Some(at) => Some((k, p.path, p.from + at)),
                    None if j == 0 && self.first && p.fresh => {
                        let pos = (self.p0 + p.len() + gone + t).checked_sub(k * w)?;
                        (self.outside)(pos).map(|(path, m)| (k, path, m))
                    }
                    None => None,
                }
            }
            None => {
                let pos = self.p0 + gone + t;
                (1..=ROWS.min(pos / w)).find_map(|k| {
                    let up = pos - k * w;
                    (up < self.p0).then(|| (self.outside)(up)).flatten().map(|(path, m)| (k, path, m))
                })
            }
        }
    }

    fn mine(&self, i: usize, t: usize) -> Option<(usize, usize)> {
        let part = &self.parts[i];
        if t < part.len() {
            return Some((part.path, part.from + t));
        }
        let past = t.checked_sub(part.len() + part.rest).filter(|_| self.last && i + 1 == self.parts.len())?;
        (self.outside)(self.p1 + past)
    }

    fn fits(
        &self,
        j: Option<usize>,
        i: usize,
        gone: usize,
        step: usize,
        d: &mut Vec<f32>,
        rows: &mut Vec<Row>,
    ) -> (f32, [f32; 3]) {
        let w = self.grid.mcux;
        rows.clear();
        for t in (0..w).step_by(step) {
            if let Some(((k, path, m), me)) = self.above(j, gone, t).zip(self.mine(i, t)) {
                rows.push((k, (path, m), me));
            }
        }
        let bottom = |x: (usize, usize)| &self.rims[x.0].as_ref().unwrap().bottom[x.1];
        let top = |x: (usize, usize)| &self.rims[x.0].as_ref().unwrap().top[x.1];
        let mut score = 0.;
        let mut levels = [0f32; 3];
        for c in 0..self.grid.ncomp().min(3) {
            d.clear();
            for &(_, up, me) in rows.iter() {
                d.extend(BANDS[c].clone().map(|x| bottom(up)[x] - top(me)[x]));
            }
            let level = middle(d);
            levels[c] = level;
            let kind = c.min(1);
            for &(k, up, me) in rows.iter() {
                let r = far(bottom(up), top(me), c, level);
                score += odds(r, self.reach.near[k][kind], self.reach.any[kind]) * if c == 0 { 1. } else { 0.4 };
            }
        }
        (score * step as f32 * 0.6, levels)
    }

    fn sides(&self, j: Option<usize>, i: usize) -> Vec<f32> {
        let w = self.grid.mcux;
        let part = &self.parts[i];
        let mine = &part.top;
        if mine.rows < 1.2 {
            return vec![0.; w];
        }
        let before = j.map(|j| &self.parts[j]).filter(|p| p.bottom.rows >= 1.2);
        let raw: Vec<f32> = match before {
            Some(p) => (0..w)
                .map(|gone| {
                    let (a, b) = (p.to % w + gone, part.from % w);
                    (0..w).map(|x| p.bottom.at[(a + x) % w] * mine.at[(b + x) % w]).sum::<f32>() / w as f32
                })
                .collect(),
            None => (0..w).map(|gone| mine.at[(part.from + 2 * w - (self.p0 + gone) % w) % w]).collect(),
        };
        let mean = raw.iter().sum::<f32>() / w as f32;
        let size = (raw.iter().map(|x| (x - mean).powi(2)).sum::<f32>() / w as f32).sqrt().max(1e-3);
        let trust = if before.is_some() { 9. } else { 5. } * (mine.rows / 4.).min(1.).sqrt();
        raw.iter().map(|x| ((x - mean) / size).clamp(-2., 7.) * trust).collect()
    }

    fn lost(&self, j: usize, i: usize, gone: usize) -> f32 {
        lost(want(&self.parts[j], &self.parts[i]), gone as f32)
    }

    fn natural(&self, j: Option<usize>, i: usize, gone: usize) -> bool {
        let part = &self.parts[i];
        match j {
            Some(j) => {
                let before = &self.parts[j];
                before.path == part.path && gone == part.from - before.to && !part.after_blank && j + 1 == i
            }
            None => part.lead && self.first && gone == part.from,
        }
    }

    fn seats(&self, i: usize, from: usize) -> (usize, usize) {
        let part = &self.parts[i];
        if self.step < 2 || !part.fresh {
            return (0, 1);
        }
        let turn = 8 * self.step;
        let want = part.number.map_or(0, |n| (usize::from(n) + 1) % 8 * self.step);
        ((want + turn - from % turn) % turn, turn)
    }

    fn link(&self, j: Option<usize>, i: usize, most: usize) -> Vec<f32> {
        let w = self.grid.mcux;
        let (mut d, mut rows) = (Vec::new(), Vec::new());
        let step = w.div_ceil(48);
        let (mut a, mut b) = (0, most.min(ROWS * w - 1));
        if let Some(j) = j {
            let want = want(&self.parts[j], &self.parts[i]);
            if want >= 2.5 {
                a = b.min((want * 0.6 - 6.).max(0.) as usize);
                b = b.min((want * 1.6 + 12.) as usize);
            }
        }
        let mut raw = vec![f32::NAN; most + 1];
        for (g, r) in raw.iter_mut().enumerate().take(b + 1).skip(a) {
            *r = self.fits(j, i, g, step, &mut d, &mut rows).0;
        }
        let near = b.min(ROWS * w).saturating_sub(w);
        let mut v: Vec<f32> =
            (0..w).step_by((w / 60).max(1)).map(|k| self.fits(j, i, near + k, step, &mut d, &mut rows).0).collect();
        let (mid, high) = (v.len() / 2, v.len() * 9 / 10);
        let high = *v.select_nth_unstable_by(high, f32::total_cmp).1;
        let mid = *v.select_nth_unstable_by(mid, f32::total_cmp).1;
        let size = ((high - mid) / 1.28).max(5.);
        let sides = self.sides(j, i);
        let torn = j.is_some_and(|j| self.torn(j, i));
        raw.iter()
            .enumerate()
            .map(|(g, &r)| {
                let base = if r.is_nan() { 0. } else { ((r - mid) / size).clamp(-4., 10.) * 11. } + sides[g % w];
                if self.natural(j, i, g) && !torn {
                    let levels = self.fits(j, i, g, step, &mut d, &mut rows).1;
                    let still = |c: usize, s: f32| (2.3 - levels[c].abs() / s).clamp(-6., 2.);
                    base + NATURAL + still(0, 5.) + if self.grid.ncomp() > 2 { still(1, 2.5) + still(2, 2.5) } else { 0. }
                } else {
                    let start = if self.first && self.parts[i].lead {
                        lost(self.parts[i].bits.0 as f32 / self.parts[i].weight.0.max(1.), g as f32)
                    } else {
                        0.
                    };
                    base + j.map_or(start, |j| self.lost(j, i, g)) - DOUBT
                }
            })
            .collect()
    }

    pub fn steady(&self, j: usize, i: usize, gone: usize) -> bool {
        let part = &self.parts[i];
        part.path == self.parts[j].path && !part.after_blank && part.from == self.parts[j].to + gone && !self.torn(j, i)
    }

    fn torn(&self, j: usize, i: usize) -> bool {
        (0..self.grid.ncomp().min(3)).any(|c| {
            let (a, b) = (self.parts[j].levels[c], self.parts[i].levels[c]);
            a.1.max(b.1) - a.0.min(b.0) > 262. + self.grid.q0[c] / 8.
        })
    }

    pub fn settle(&self) -> (f32, Vec<(usize, usize)>) {
        let count = self.parts.len();
        let w = self.grid.mcux;
        let room = self.p1 - self.p0;
        let total: usize = self.parts.iter().map(Part::len).sum();
        let tight = total > room;
        let drop = |i: usize| -> Option<f32> {
            if i == 0 && self.first || i + 1 == count && self.last {
                return None;
            }
            let len = self.parts[i].len();
            (tight || len < 6 * w).then(|| (0.1 * len.saturating_sub(w / 2) as f32).min(150.))
        };
        let loose: usize = (0..count).filter(|&i| drop(i).is_some()).map(|i| self.parts[i].len()).sum();
        let spare = (room + loose).saturating_sub(total).min(room);
        let firm = |r: std::ops::Range<usize>| r.filter(|&i| drop(i).is_none()).map(|i| self.parts[i].len()).sum::<usize>();
        let mut low = Vec::with_capacity(count);
        let mut spots: Vec<Vec<Spot>> = Vec::with_capacity(count);
        for i in 0..count {
            let part = &self.parts[i];
            let lo = self.p0 + firm(0..i);
            let hi = (self.p1 + usize::from(drop(i).is_none()) * part.len())
                .saturating_sub(firm(i..count))
                .min(self.p1)
                .saturating_sub(part.len());
            low.push(lo);
            let mut all = vec![Spot { score: NEVER, from: None }; (hi + 1).saturating_sub(lo).max(1)];
            let end = (i + 1 == count && self.last).then(|| self.p1.saturating_sub(part.len() + part.rest));
            let hint = self.hints.get(i).filter(|h| !h.is_empty());
            let mut offer = |q: usize, score: f32, from: Option<(usize, usize)>| {
                let score = score + hint.map_or(0., |h| h.get(q - self.p0).copied().unwrap_or(-150.));
                if let Some(s) = q.checked_sub(lo).and_then(|k| all.get_mut(k)) {
                    if score > s.score {
                        *s = Spot { score, from };
                    }
                }
            };
            if i == 0 && self.first && part.fresh {
                offer(self.p0, 0., None);
                spots.push(all);
                continue;
            }
            let limit = (WORK / (count * 4 * (spare + 1))).max(200);
            let mut cost = Some(0.);
            for j in (i.saturating_sub(4)..i).rev() {
                let Some(c) = cost else { break };
                let link = self.link(Some(j), i, spare);
                let floor = link.iter().copied().fold(NEVER, f32::max) - 160.;
                let after = low[j] + self.parts[j].len();
                let bar = best_few(&spots[j], limit);
                for (n, s) in spots[j].iter().enumerate().filter(|x| x.1.score > bar) {
                    let from = after + n;
                    match end {
                        Some(e) => {
                            if let Some(x) = e.checked_sub(from).and_then(|g| link.get(g)) {
                                offer(e, s.score + x - c, Some((j, n)));
                            }
                        }
                        None => {
                            let (first, stride) = self.seats(i, from);
                            for (g, &x) in link.iter().enumerate().skip(first).step_by(stride) {
                                if x > floor {
                                    offer(from + g, s.score + x - c, Some((j, n)));
                                }
                            }
                        }
                    }
                }
                cost = drop(j).map(|x| x + c);
            }
            if i <= 4 && (0..i).all(|j| drop(j).is_some()) {
                let c: f32 = (0..i).filter_map(drop).sum();
                let link = self.link(None, i, spare);
                for (g, &x) in link.iter().enumerate() {
                    let q = self.p0 + g;
                    let (first, stride) = self.seats(i, self.p0);
                    if g >= first && (g - first) % stride == 0 && end.is_none_or(|e| e == q) {
                        offer(q, x - c, None);
                    }
                }
            }
            spots.push(all);
        }
        let mut best: Option<(f32, usize, usize)> = None;
        let mut cost = Some(0.);
        for i in (0..count).rev() {
            let Some(c) = cost else { break };
            for (n, s) in spots[i].iter().enumerate().filter(|x| x.1.score > NEVER) {
                if best.is_none_or(|b| s.score - c > b.0) {
                    best = Some((s.score - c, i, n));
                }
            }
            cost = drop(i).map(|x| x + c);
        }
        let Some((score, mut i, mut n)) = best else {
            let mut placed = Vec::new();
            if self.first && self.parts[0].fresh {
                placed.push((0, self.p0));
            }
            return (-1e3, placed);
        };
        let mut placed = Vec::new();
        loop {
            placed.push((i, low[i] + n));
            let Some((j, m)) = spots[i][n].from else { break };
            (i, n) = (j, m);
        }
        placed.reverse();
        (score, placed)
    }
}
