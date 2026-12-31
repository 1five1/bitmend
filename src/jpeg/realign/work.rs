use super::edges::{self, Grid};
use super::preview::Preview;
use super::settle::{self, Part, Rim, Room};
use super::stream::{self, Path, Segment, Stop, Tables};
use super::{level, pieces, place, preview};

const PIECES: [f32; 3] = [45., 18., 7.];

pub(super) type Canvas = Vec<Option<(u32, u32)>>;
type Placed = Vec<(usize, usize, bool)>;

pub(super) struct Gap {
    pub p0: usize,
    pub p1: usize,
    pub segs: std::ops::Range<usize>,
    pub head: bool,
    pub tail: bool,
}

struct Run {
    path: usize,
    from: usize,
    to: usize,
    at: usize,
    fresh: bool,
}

struct Answer {
    score: f32,
    parts: Vec<Part>,
    placed: Placed,
    paths: Vec<Path>,
}

pub(super) struct Work<'a> {
    pub t: Tables<'a>,
    pub grid: Grid,
    pub segs: Vec<Segment>,
    pub paths: Vec<Path>,
    pub canvas: Canvas,
    pub short: bool,
    pub preview: Option<Option<Preview>>,
    data: &'a [u8],
    budget: usize,
    usual: Option<pieces::Scale>,
}

impl<'a> Work<'a> {
    pub fn new(data: &'a [u8], t: Tables<'a>, grid: Grid, segs: Vec<Segment>, paths: Vec<Path>) -> Work<'a> {
        let canvas = vec![None; grid.n];
        Work { t, grid, segs, paths, canvas, short: false, preview: None, data, budget: 40_000_000, usual: None }
    }

    pub fn lay(&mut self, path: usize, at: usize) {
        self.ensure_edges(path);
        for m in 0..self.paths[path].len().min(self.canvas.len() - at) {
            self.canvas[at + m] = Some((path as u32, m as u32));
        }
    }

    pub fn learn(&mut self) {
        let at = |x: usize| self.known(x);
        self.usual = pieces::usual(&self.grid, &at, self.grid.n);
    }

    fn known(&self, pos: usize) -> Option<(&Path, usize)> {
        let (p, m) = self.canvas.get(pos).copied().flatten()?;
        Some((&self.paths[p as usize], m as usize))
    }

    fn ensure_edges(&mut self, i: usize) {
        if self.paths[i].edges.len() != self.paths[i].ac.len() {
            edges::compute(&mut self.paths[i], &self.t);
        }
    }

    fn harvest(&mut self, gap: &Gap, j: usize, piece: f32, need: usize, step: usize, parts: &mut Vec<Part>) {
        let w = self.grid.mcux;
        let mut idx = j;
        let mut starts = true;
        for _ in 0..4000 {
            self.ensure_edges(idx);
            let (p, seg) = (&self.paths[idx], &self.segs[j]);
            let clean = p.stop == Stop::Clean;
            let mut s = pieces::signs(&self.grid, p, self.usual.as_ref());
            let at = |pos: i64| usize::try_from(pos).ok().and_then(|x| self.known(x));
            let around = |pos: i64| [at(pos - w as i64), at(pos + w as i64)];
            if starts && gap.head && j == gap.segs.start {
                s.know_start(&self.grid, p, &|i| around((gap.p0 + i) as i64));
            }
            if clean && gap.tail && j + 1 == gap.segs.end {
                s.know_end(&self.grid, p, &|i| around((gap.p1 + i) as i64 - p.len() as i64));
            }
            let cuts = pieces::join(&self.grid, p, &s, pieces::cut(&s, w, piece, starts, clean));
            let sound = |to: usize| to == p.len() || (step < 2 || p.len() <= step) && !p.blanked(to, p.len());
            for (k, &(from, to)) in cuts.iter().enumerate() {
                let density = |a: usize, b: usize| (p.bits[b] - p.bits[a]) as f32 / (b - a).max(1) as f32;
                let short = |after: bool| self.density(j, after, step).filter(|_| to - from < w);
                parts.push(Part {
                    path: idx,
                    from,
                    to,
                    seg: j,
                    bits: (seg.raw(p.bits[from]), seg.raw(p.bits[to])),
                    fresh: starts && from == 0,
                    number: seg.rst,
                    ends: clean && k + 1 == cuts.len() && sound(to),
                    rest: p.len() - to,
                    lead: starts && k == 0,
                    top: settle::columns(&s, from, to, w, true),
                    bottom: settle::columns(&s, from, to, w, false),
                    levels: levels(&self.grid, p, from, to),
                    after_blank: p.blanked(if k > 0 { cuts[k - 1].1 } else { 0 }, from),
                    weight: (
                        short(true).unwrap_or_else(|| density(from, to.min(from + w))),
                        short(false).unwrap_or_else(|| density(from.max(to.saturating_sub(w)), to)),
                    ),
                });
            }
            if clean {
                return;
            }
            let from = cuts.last().map_or(p.fail, |c| p.bits[c.1]).max(p.bits[0] + 1);
            let Some((at, slot)) = stream::follow(seg, &self.t, from, need, &mut self.budget) else { return };
            self.paths.push(stream::decode(seg, &self.t, at, slot, 4 * self.grid.n + 64));
            idx = self.paths.len() - 1;
            starts = false;
        }
    }

    fn density(&self, j: usize, after: bool, step: usize) -> Option<f32> {
        let reach = self.grid.mcux.div_ceil(step.max(1)).max(2);
        let (a, b) = if after { (j + 1, (j + 1 + reach).min(self.segs.len() - 1)) } else { (j.saturating_sub(reach), j) };
        (step > 1 && b > a).then(|| (self.segs[b].base - self.segs[a].base) as f32 / ((b - a) * step) as f32)
    }

    fn bundle(&mut self, segs: std::ops::Range<usize>, step: usize, parts: &mut Vec<Part>) {
        for j in segs.clone() {
            self.ensure_edges(j);
        }
        let path = Path::chain(&self.paths[segs.clone()]);
        let (w, len) = (self.grid.mcux, path.len());
        let s = pieces::signs(&self.grid, &path, self.usual.as_ref());
        let density = |a: usize, b: usize| (path.bits[b] - path.bits[a]) as f32 / (b - a).max(1) as f32 + 20. / step as f32;
        let (first, last) = (&self.segs[segs.start], &self.segs[segs.end - 1]);
        parts.push(Part {
            path: self.paths.len(),
            from: 0,
            to: len,
            seg: segs.end - 1,
            bits: (first.base, last.raw(last.bits)),
            fresh: true,
            number: first.rst,
            ends: true,
            rest: 0,
            lead: true,
            top: settle::columns(&s, 0, len, w, true),
            bottom: settle::columns(&s, 0, len, w, false),
            weight: (density(0, len.min(w)), density(len.saturating_sub(w), len)),
            levels: levels(&self.grid, &path, 0, len),
            after_blank: false,
        });
        self.paths.push(path);
    }

    fn gather(&mut self, gap: &Gap, piece: f32, step: usize) -> Vec<Part> {
        let need = ((gap.p1 - gap.p0) / 8).clamp(6, 24);
        let mut parts = Vec::new();
        let mut j = gap.segs.start;
        while j < gap.segs.end {
            let sound = |j: usize| {
                let p = &self.paths[j];
                step > 1 && p.stop == Stop::Clean && p.len() == step && !p.blanked(0, p.len())
            };
            let follows = |j: usize| self.segs[j].rst == self.segs[j - 1].rst.map(|r| (r + 1) % 8);
            let mut end = j;
            while end < gap.segs.end && sound(end) && (end == j || follows(end)) {
                end += 1;
            }
            if end > j + 1 {
                self.bundle(j..end, step, &mut parts);
                j = end;
            } else {
                self.harvest(gap, j, piece, need, step, &mut parts);
                j += 1;
            }
        }
        parts
    }

    fn big_enough(&self, parts: &[Part]) -> Vec<bool> {
        let joined = |a: &Part, b: &Part| a.path == b.path && a.to == b.from && !b.after_blank;
        (0..parts.len())
            .map(|i| {
                i == 0
                    || i + 1 == parts.len()
                    || parts[i].len() * 5 >= self.grid.mcux * 4
                    || joined(&parts[i - 1], &parts[i])
                    || joined(&parts[i], &parts[i + 1])
            })
            .collect()
    }

    fn answer(&mut self, gap: &Gap, step: usize) -> Option<Answer> {
        let room = gap.p1 - gap.p0;
        let kept = self.paths.len();
        let mut best: Option<Answer> = None;
        for piece in PIECES {
            self.paths.truncate(kept);
            let mut parts = self.gather(gap, piece, step);
            let Some(first) = parts.first() else { continue };
            if self.preview.is_none() && first.fresh && first.seg == 0 {
                self.preview = Some(preview::find(self.data, self.t.sh, &self.grid, &self.paths[first.path], first.to));
            }
            let mut keep = self.big_enough(&parts).into_iter();
            parts.retain(|_| keep.next() == Some(true));
            let (score, placed) = self.arrange(gap, step, &parts);
            let used: usize = placed.iter().map(|x| parts[x.0].len()).sum();
            let all: usize = parts.iter().map(Part::len).sum();
            let only = &parts[0];
            let odd = parts.len() == 1 && only.fresh && only.ends && only.rest == 0 && gap.head && gap.tail && all != room;
            let tied = |i: usize| i > 0 && i + 1 == parts.len() && parts[i].ends && gap.tail;
            let anchored = step > 1 && placed.last().is_some_and(|x| tied(x.0));
            let score = score + if anchored { 40. } else { 0. };
            let score = if odd { score - 1e4 } else { score - 0.02 * room.saturating_sub(used) as f32 };
            let fine = !odd && score > 0. && (all - used) * 10 < all && used * 10 > room * 6;
            if best.as_ref().is_none_or(|b| score > b.score) {
                best = Some(Answer { score, parts, placed, paths: self.paths.split_off(kept) });
            }
            if fine {
                break;
            }
        }
        self.paths.truncate(kept);
        best
    }

    fn runs(&self, gap: &Gap, parts: &[Part], placed: &Placed) -> Vec<Run> {
        let mut runs: Vec<Run> = Vec::new();
        for &(i, at, joined) in placed {
            let part = &parts[i];
            match runs.last_mut().filter(|_| joined) {
                Some(l) => l.to = part.to,
                None => runs.push(Run { path: part.path, from: part.from, to: part.to, at, fresh: part.fresh }),
            }
        }
        if let Some(r) = runs.first_mut().filter(|r| r.from > 0 && r.at == gap.p0 + r.from) {
            if parts[placed[0].0].lead && gap.head && !self.paths[r.path].blanked(0, r.from) {
                *r = Run { from: 0, at: gap.p0, fresh: true, ..*r };
            }
        }
        if let Some(r) = runs.last_mut() {
            let p = &self.paths[r.path];
            let ends = p.stop == Stop::Clean && gap.tail && r.to < p.len() && r.at + p.len() - r.from == gap.p1;
            if ends && !p.blanked(r.to, p.len()) {
                r.to = p.len();
            }
        }
        runs.retain_mut(|r| {
            r.to = r.to.min(r.from + gap.p1.saturating_sub(r.at));
            r.to > r.from
        });
        runs
    }

    pub fn solve(&mut self, gap: &Gap, step: usize) {
        let kept = self.paths.len();
        let Some(Answer { parts, placed, paths, .. }) = self.answer(gap, step) else { return };
        self.paths.extend(paths);
        let used = gap.segs.clone().chain(kept..self.paths.len());
        for x in placed.windows(2) {
            let (a, b) = (&parts[x[0].0], &parts[x[1].0]);
            let gone = x[1].1 as f32 - (x[0].1 + a.len()) as f32;
            let missing = gone - settle::want(a, b);
            self.short |= missing >= 8. && missing >= 0.4 * gone;
        }
        let runs = self.runs(gap, &parts, &placed);
        for sure in [true, false] {
            for r in runs.iter().filter(|r| r.fresh == sure) {
                let mut part = self.paths[r.path].part(r.from, r.to, self.grid.ns);
                if !r.fresh {
                    part.off = self.fit(&part, r.at);
                }
                self.paths.push(part);
                self.lay(self.paths.len() - 1, r.at);
            }
        }
        used.for_each(|i| self.paths[i] = Path::default());
        let usual = self.steps();
        for r in &runs {
            let end = r.at + r.to - r.from;
            self.tidy(r.at, end, (gap.head && r.at == gap.p0, gap.tail && end == gap.p1), &usual);
        }
    }

    fn hints(&self, gap: &Gap, parts: &[Part]) -> Vec<Vec<f32>> {
        let Some(Some(preview)) = &self.preview else { return Vec::new() };
        let room = gap.p1 - gap.p0;
        let one = |(i, p): (usize, &Part)| {
            if i == 0 && gap.head && p.fresh || p.len() < 24 || p.len() > room {
                return Vec::new();
            }
            let step = p.len().div_ceil(if room - p.len() > 4000 { 60 } else { 110 });
            let path = &self.paths[p.path];
            let shift = |k: usize| preview.shift(&self.grid, path, (p.from, p.to), gap.p0 + k, 0, step).1;
            let off: Vec<f32> = (0..=room - p.len()).map(shift).collect();
            let best = off.iter().copied().fold(f32::MAX, f32::min);
            off.iter().map(|x| (-55. * ((x + 1.5) / (best + 1.5)).ln()).max(-150.)).collect()
        };
        parts.iter().enumerate().map(one).collect()
    }

    fn arrange(&self, gap: &Gap, step: usize, parts: &[Part]) -> (f32, Placed) {
        let first = gap.head && parts[0].seg == gap.segs.start && parts[0].lead;
        let alone = first && parts.len() == 1 && parts[0].rest == 0;
        let last = gap.tail && parts.last().is_some_and(|p| p.ends && p.seg + 1 == gap.segs.end) && !alone;
        let above = gap.p0.saturating_sub(settle::ROWS * self.grid.mcux)..gap.p0;
        let below = gap.p1..(gap.p1 + self.grid.mcux).min(self.canvas.len());
        let outside = self.canvas[above].iter().chain(&self.canvas[below]).flatten().map(|x| x.0 as usize);
        let mut rims: Vec<Option<Rim>> = (0..self.paths.len()).map(|_| None).collect();
        for path in parts.iter().map(|p| p.path).chain(outside) {
            rims[path].get_or_insert_with(|| settle::rim(&self.grid, &self.paths[path]));
        }
        let big = parts.iter().max_by_key(|p| p.len());
        let Some((big, rim)) = big.and_then(|p| Some((p, rims[p.path].as_ref()?))) else { return (0., Vec::new()) };
        let room = Room {
            grid: &self.grid,
            hints: self.hints(gap, parts),
            parts,
            reach: &settle::reach(&self.grid, rim, big),
            rims: &rims,
            outside: &|pos| self.canvas.get(pos).copied().flatten().map(|(p, m)| (p as usize, m as usize)),
            p0: gap.p0,
            p1: gap.p1,
            first,
            last,
            step,
        };
        let (score, placed) = room.settle();
        let joined = |k: usize| {
            let ((j, a), (i, q)) = (placed[k - 1], placed[k]);
            let end = a + parts[j].len();
            (end..=gap.p1).contains(&q) && room.steady(j, i, q - end)
        };
        (score, placed.iter().enumerate().map(|(k, &(i, q))| (i, q, k > 0 && joined(k))).collect())
    }

    fn fit(&self, part: &Path, at: usize) -> [i32; 4] {
        let mut off = [0i32; 4];
        let preview = self.preview.as_ref().and_then(Option::as_ref).filter(|_| part.len() * self.grid.ns >= 48);
        let placed = place::Placed { grid: &self.grid, paths: &self.paths, canvas: &self.canvas };
        for (c, off) in off.iter_mut().enumerate().take(self.grid.ncomp()) {
            *off = match preview {
                Some(p) => {
                    let level = p.shift(&self.grid, part, (0, part.len()), at, c, part.len().div_ceil(4000)).0;
                    (level * 8. / self.grid.q0[c]).round() as i32
                }
                None => level::guess(&placed, part, at, c),
            };
        }
        off
    }

    fn steps(&self) -> Vec<f32> {
        let (w, n) = (self.grid.mcux, self.canvas.len());
        let pairs = (w..n).step_by(n.div_ceil(3000)).filter_map(|x| self.known(x - w).zip(self.known(x)));
        let pairs: Vec<_> = pairs.collect();
        let middle = |c: usize| {
            let mut v: Vec<f32> = pairs.iter().map(|&(a, b)| edges::between(&self.grid, a, b, true, c)).collect();
            let m = v.len() / 2;
            if v.len() < 16 {
                return 4.;
            }
            *v.select_nth_unstable_by(m, f32::total_cmp).1
        };
        (0..self.grid.ncomp()).map(middle).collect()
    }

    fn tidy(&mut self, from: usize, to: usize, sure: (bool, bool), usual: &[f32]) {
        let Some((p, _)) = self.canvas[from] else { return };
        let scale = edges::scale(&self.grid, &self.paths[p as usize], 0, to - from).unwrap_or_else(|| usual.to_vec());
        let (mut a, mut b) = (from, to);
        while a < to && a < from + 4 && from > 0 && !sure.0 && self.odd(a, &scale) {
            self.canvas[a] = None;
            a += 1;
        }
        while b > a && b > to.saturating_sub(4) && to < self.grid.n && !sure.1 && self.odd(b - 1, &scale) {
            b -= 1;
            self.canvas[b] = None;
        }
    }

    fn odd(&self, pos: usize, scale: &[f32]) -> bool {
        let w = self.grid.mcux;
        let Some(me) = self.known(pos) else { return false };
        let near = [
            pos.checked_sub(w).and_then(|x| self.known(x)).map(|x| (x, me, true)),
            (pos % w > 0).then(|| self.known(pos - 1)).flatten().map(|x| (x, me, false)),
            self.known(pos + w).map(|x| (me, x, true)),
            (pos % w + 1 < w).then(|| self.known(pos + 1)).flatten().map(|x| (me, x, false)),
        ];
        let sign = |(a, b, vertical)| {
            let part = |c: usize| edges::between(&self.grid, a, b, vertical, c) / (scale[c] + 1.);
            pieces::aligned(part(0), (1..self.grid.ncomp()).map(part).fold(0., f32::max))
        };
        near.into_iter().flatten().map(sign).sum::<f32>() < -0.5
    }
}

fn levels(grid: &Grid, p: &Path, from: usize, to: usize) -> [(f32, f32); 3] {
    std::array::from_fn(|c| {
        let slots = (0..grid.ns).filter(|&s| grid.slot_comp[s] == c);
        let mut v: Vec<i32> = slots.flat_map(|s| (from..to).map(move |m| p.dc[m * grid.ns + s])).collect();
        if v.is_empty() {
            return (0., 0.);
        }
        let q = grid.q0[c] / 8.;
        let odd = v.len() / 500;
        let last = v.len() - 1 - odd;
        let high = *v.select_nth_unstable(last).1 as f32 * q;
        (*v.select_nth_unstable(odd).1 as f32 * q, high)
    })
}
