mod edges;
mod fill;
mod level;
mod pieces;
mod place;
mod preview;
mod settle;
mod stream;
mod strip;
mod work;
mod writer;

use crate::jpeg::scan::{Decoded, Shared};
use edges::Grid;
use std::cell::Cell;
use std::rc::Rc;
use stream::{Path, Segment, Stop, Tables};
use work::{Gap, Work};

pub(crate) struct Rebuilt {
    pub data: Vec<u8>,
    pub lost: usize,
    pub total: usize,
    pub runs: Vec<(usize, usize)>,
    pub rect: [usize; 4],
    pub tables: bool,
    pub torn: bool,
    pub boxes: Vec<[usize; 4]>,
}

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum Drawing {
    #[default]
    Off,
    Fast,
    Long,
}

thread_local! {
    static DRAWING: Cell<Drawing> = const { Cell::new(Drawing::Off) };
    static HELPING: Cell<bool> = const { Cell::new(false) };
}

pub(crate) fn drawing() -> Drawing {
    DRAWING.get()
}

pub(crate) fn draw_in(how: Drawing) {
    DRAWING.set(how);
}

fn share<T: Send, R: Send>(items: Vec<T>, f: impl Fn(T) -> R + Sync) -> Vec<R> {
    if cfg!(target_arch = "wasm32") || HELPING.get() || items.len() < 2 {
        return items.into_iter().map(f).collect();
    }
    std::thread::scope(|s| {
        let help = |x| {
            HELPING.set(true);
            f(x)
        };
        let hands: Vec<_> = items.into_iter().map(|x| s.spawn(move || help(x))).collect();
        hands.into_iter().map(|h| h.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
    })
}

struct Sections<'a> {
    grid: &'a Grid,
    every: usize,
    count: usize,
    segs: &'a [Segment],
    heads: &'a [Path],
    whole: Vec<bool>,
}

impl Sections<'_> {
    fn begin(&self, k: usize) -> usize {
        (k * self.every).min(self.grid.n)
    }

    fn len(&self, k: usize) -> usize {
        if self.every > 0 {
            self.begin(k + 1) - self.begin(k)
        } else {
            self.grid.n
        }
    }

    fn numbered(&self, j: usize, k: usize) -> bool {
        match k {
            0 => j == 0,
            _ => self.segs.get(j).is_some_and(|s| s.rst == Some(((k - 1) % 8) as u8)),
        }
    }

    fn healthy(&self, j: usize, k: usize) -> bool {
        self.heads[j].stop == Stop::Clean && self.heads[j].len() == self.len(k) && self.whole[j]
    }

    fn sure(&self, ended: bool) -> Vec<(usize, usize)> {
        let (segs, count, every) = (self.segs.len(), self.count, self.every);
        if segs == count && (0..count).all(|j| self.numbered(j, j)) {
            return (0..count).filter(|&j| self.healthy(j, j)).map(|j| (j, j)).collect();
        }
        let good = |j: usize, k: usize| self.numbered(j, k) && self.healthy(j, k);
        let front = (0..segs.min(count)).take_while(|&j| good(j, j)).count();
        let room = if ended { (segs - front).min(count - front) } else { 0 };
        let back = (0..room).take_while(|&b| good(segs - 1 - b, count - 1 - b)).count();
        let mut out: Vec<(usize, usize)> = (0..front).map(|j| (j, j)).collect();
        out.extend((0..back).map(|b| (segs - 1 - b, count - 1 - b)));
        let mut known: Vec<Option<(usize, usize)>> = vec![None; self.grid.n];
        for &(j, k) in &out {
            (0..self.len(k)).for_each(|i| known[self.begin(k) + i] = Some((j, i)));
        }
        let (last, top) = (segs - back, count - back);
        let (mut low, mut j) = (front + 1, front + 1);
        while j < last {
            let follows = |e: usize| e == j || self.segs[e].rst == self.segs[e - 1].rst.map(|r| (r + 1) % 8);
            let n = (j..last).take_while(|&e| self.healthy(e, e) && self.heads[e].len() == every && follows(e)).count();
            if n == 0 {
                j += 1;
                continue;
            }
            let fits: Vec<usize> = (low..top.saturating_sub(n))
                .filter(|&k| (0..n).all(|t| self.numbered(j + t, k + t) && self.len(k + t) == every))
                .collect();
            let seam = |k: usize| self.seam(&known, j, n, self.begin(k)).map(|c| (c, k));
            let mut scored: Vec<(f32, usize)> = fits.iter().filter_map(|&k| seam(k)).collect();
            scored.sort_by(|x, y| x.0.total_cmp(&y.0));
            let pick = match (fits.as_slice(), scored.as_slice()) {
                ([only], _) => Some(*only),
                (_, [best, next, ..]) if best.0 < 0.8 * next.0 => Some(best.1),
                _ => None,
            };
            if let Some(k) = pick {
                for t in 0..n {
                    out.push((j + t, k + t));
                    (0..every).for_each(|i| known[self.begin(k + t) + i] = Some((j + t, i)));
                }
                low = k + n + 1;
            }
            j += n;
        }
        out.sort_unstable();
        out
    }

    fn seam(&self, known: &[Option<(usize, usize)>], j: usize, count: usize, start: usize) -> Option<f32> {
        let grid = self.grid;
        let (w, ns) = (grid.mcux, grid.ns);
        let (h, v) = grid.hv[0];
        let at = &grid.slot_at[0];
        let end = start + count * self.every;
        let mean = |p: (usize, usize), slot: usize| self.heads[p.0].dc[p.1 * ns + slot] as f32 * grid.q0[0] / 8.;
        let (mut total, mut n) = (0., 0);
        for pos in (start..end).filter(|&p| p < start + w || p + w >= end) {
            let (row, column) = (pos / w, pos % w);
            let above = (1..=row).find_map(|d| Some((d, known[(row - d) * w + column]?)));
            let below = (1..grid.mcuy - row).find_map(|d| Some((d, known[(row + d) * w + column]?)));
            let me = (j + (pos - start) / self.every, (pos - start) % self.every);
            for x in 0..h {
                let (first, last) = (at[x], at[(v - 1) * h + x]);
                let (want, mine) = match (above, below) {
                    (Some((da, a)), Some((db, b))) => {
                        let (a, b) = (mean(a, last), mean(b, first));
                        (a + (b - a) * da as f32 / (da + db) as f32, mean(me, first))
                    }
                    (Some((_, a)), None) => (mean(a, last), mean(me, first)),
                    (None, Some((_, b))) => (mean(b, first), mean(me, last)),
                    _ => continue,
                };
                total += (want - mine).abs();
                n += 1;
            }
        }
        (n >= 4).then(|| total / n as f32)
    }

    fn gaps(&self, sure: &[(usize, usize)], ended: bool) -> Vec<Gap> {
        let mut gaps = Vec::new();
        let (mut next_j, mut next_k) = (0, 0);
        for &(end_j, end_k) in sure.iter().chain(&[(self.segs.len(), self.count)]) {
            let (mut j, mut k) = (next_j, next_k);
            let (mut last_j, mut last_k) = (end_j, end_k);
            (next_j, next_k) = (end_j + 1, end_k + 1);
            if end_k <= k {
                continue;
            }
            let tail = end_j < self.segs.len() || ended;
            let single = |j: usize, k: usize| Gap {
                p0: self.begin(k),
                p1: self.begin(k) + self.len(k),
                segs: j..j + 1,
                head: true,
                tail: true,
            };
            let split = self.every > 0 && tail && last_k - k < last_j.saturating_sub(j) + 8;
            while split && j + 1 < last_j && k + 1 < last_k && self.numbered(j, k) && self.numbered(j + 1, k + 1) {
                gaps.push(single(j, k));
                (j, k) = (j + 1, k + 1);
            }
            while split && j + 1 < last_j && k + 1 < last_k && self.numbered(last_j - 1, last_k - 1) {
                gaps.push(single(last_j - 1, last_k - 1));
                (last_j, last_k) = (last_j - 1, last_k - 1);
            }
            let p0 = self.begin(k);
            let p1 = if last_k >= self.count { self.grid.n } else { self.begin(last_k) };
            if p0 < p1 {
                gaps.push(Gap { p0, p1, segs: j..last_j.max(j), head: self.numbered(j, k), tail });
            }
        }
        gaps.sort_by_key(|g| g.p0);
        gaps
    }
}

pub(crate) fn rebuild(data: &[u8]) -> Option<Rebuilt> {
    if data.len() > 64 << 20 {
        return None;
    }
    let sh = Shared::new(data).ok()?;
    let (geo, hdr) = (&sh.geo, &sh.hdr);
    if geo.nslots > 10 || geo.scomp.len() > 4 || geo.nmcu > 1 << 20 {
        return None;
    }
    let t = Tables::new(&sh);
    let grid = Grid::new(&t);
    let (n, ns, every) = (geo.nmcu, geo.nslots, hdr.ri);
    let ent = stream::split(data, hdr.scan_start, every > 0, &t);
    let heads: Vec<Path> = ent.segments.iter().map(|s| stream::decode(s, &t, 0, 0, 4 * n + 64)).collect();
    let sections = Sections {
        grid: &grid,
        every,
        count: if every > 0 { n.div_ceil(every) } else { 1 },
        segs: &ent.segments,
        whole: heads.iter().map(|p| !p.blanked(0, p.len())).collect(),
        heads: &heads,
    };
    let empty = ent.segments.iter().any(Segment::empty);
    let sure = sections.sure(ent.eoi);
    let gaps = sections.gaps(&sure, ent.eoi);
    if gaps.is_empty() {
        return None;
    }
    let sure: Vec<(usize, usize)> = sure.iter().map(|&(j, k)| (j, sections.begin(k))).collect();
    let mut work = Work::new(data, t, grid, ent.segments, heads);
    for (j, at) in sure {
        work.lay(j, at);
    }
    if every > 0 {
        work.learn();
    }
    for gap in &gaps {
        work.solve(gap, every.max(1));
    }
    let mut dc = vec![0i32; n * ns];
    let mut ac = vec![[0i16; 64]; n * ns];
    let mut known = vec![false; n * ns];
    let mut lost = 0;
    for pos in 0..n {
        let there = work.canvas[pos].map(|(p, m)| (&work.paths[p as usize], m as usize)).filter(|(p, m)| !p.blank(*m));
        let Some((path, m)) = there else {
            work.canvas[pos] = None;
            lost += 1;
            continue;
        };
        for s in 0..ns {
            let (g, from) = (pos * ns + s, m * ns + s);
            dc[g] = (path.dc[from] + path.off[work.grid.slot_comp[s]]).clamp(-1023, 1023);
            ac[g] = path.ac[from].map(|x| x.clamp(-1023, 1023));
            known[g] = true;
        }
    }
    work.paths = Vec::new();
    if (n - lost) * 50 < n || n - lost < work.grid.mcux.min(n) {
        return None;
    }
    let preview = work.preview.as_ref().and_then(Option::as_ref);
    match preview {
        Some(p) => fill::shown(&work.grid, &mut dc, &known, p),
        None => fill::quiet(&work.grid, &mut dc, &known),
    }
    if drawing() != Drawing::Off {
        fill::drawn(&work.t, &work.grid, &mut dc, &mut ac, &known, preview, drawing() == Drawing::Long);
    }
    let written = writer::write(data, hdr, geo, &dc, &ac)?;
    let decoded = Decoded::new(Rc::new(written.data.clone()), Shared::new(&written.data).ok()?);
    if !decoded.valid || decoded.dc.len() != dc.len() || decoded.dc.iter().zip(&dc).any(|(&x, &y)| x != i64::from(y)) {
        return None;
    }
    let same = |&a: &i64| ac.get((a >> 17) as usize).is_some_and(|b| i64::from(b[(a >> 11 & 63) as usize]) == (a & 2047) - 1024);
    let count: usize = ac.iter().map(|b| b[1..].iter().filter(|&&x| x != 0).count()).sum();
    if decoded.ac.len() != count || !decoded.ac.iter().all(same) {
        return None;
    }
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for pos in (0..n).filter(|&pos| work.canvas[pos].is_none()) {
        match runs.last_mut().filter(|r| r.1 == pos) {
            Some(r) => r.1 = pos + 1,
            None => runs.push((pos, pos + 1)),
        }
    }
    let (mw, mh) = if geo.scomp.len() == 1 {
        let c = &hdr.comps[geo.scomp[0]];
        (8 * geo.hmax / c.h.max(1), 8 * geo.vmax / c.v.max(1))
    } else {
        (8 * geo.hmax, 8 * geo.vmax)
    };
    let mut boxes = Vec::new();
    for &(s, e) in runs.iter().take(32) {
        let mcux = geo.mcux;
        let (ra, rb) = (s / mcux, (e - 1) / mcux);
        let mut push = |x0: usize, x1: usize, y0: usize, y1: usize| {
            let (l, t) = ((x0 * mw).min(geo.x), (y0 * mh).min(geo.y));
            let (r, b) = ((x1 * mw).min(geo.x), (y1 * mh).min(geo.y));
            if r > l && b > t {
                boxes.push([l, t, r - l, b - t]);
            }
        };
        if ra == rb {
            push(s % mcux, (e - 1) % mcux + 1, ra, ra + 1);
            continue;
        }
        let top = ra + usize::from(s % mcux > 0);
        let bottom = rb + usize::from(e % mcux == 0);
        if top > ra {
            push(s % mcux, mcux, ra, ra + 1);
        }
        if bottom > top {
            push(0, mcux, top, bottom);
        }
        if e % mcux > 0 {
            push(0, e % mcux, rb, rb + 1);
        }
    }
    Some(Rebuilt {
        data: written.data,
        lost,
        total: n,
        rect: around(&runs, geo.mcux, (mw, mh), (geo.x, geo.y)),
        runs,
        tables: written.tables,
        boxes,
        torn: lost > 0 && (work.short || empty),
    })
}

fn around(runs: &[(usize, usize)], w: usize, size: (usize, usize), most: (usize, usize)) -> [usize; 4] {
    let (mut x0, mut y0, mut x1, mut y1) = (usize::MAX, usize::MAX, 0, 0);
    for &(start, end) in runs {
        let (first, last) = (start / w, (end - 1) / w);
        let columns = if first == last { (start % w, (end - 1) % w + 1) } else { (0, w) };
        (x0, x1) = (x0.min(columns.0), x1.max(columns.1));
        (y0, y1) = (y0.min(first), y1.max(last + 1));
    }
    if runs.is_empty() {
        return [0; 4];
    }
    let (left, top) = ((x0 * size.0).min(most.0), (y0 * size.1).min(most.1));
    [left, top, (x1 * size.0).min(most.0) - left, (y1 * size.1).min(most.1) - top]
}
