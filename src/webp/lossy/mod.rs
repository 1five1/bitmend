mod bits;
mod draw;
mod frame;
mod tables;

use crate::sums::shared;
use bits::{Bits, Writer};
use draw::Canvas;
use frame::{Frame, Near};

const LEFT: std::ops::RangeInclusive<isize> = 12..=34;
const AHEAD: usize = 14;
const CLOSE: usize = if cfg!(target_arch = "wasm32") { 10_000 } else { 24_000 };
const PROBE: usize = 24;
const PROBES: usize = 64;
const SAMPLES: usize = 30;
const SWIFT: &[(usize, f32)] = &[(3, 0.3), (8, 0.08), (16, 0.025), (48, 0.)];
const DEEP: &[(usize, f32)] = &[(60, 0.35), (250, 0.)];
const SLOW: &[(usize, f32)] = &[(12, 0.4), (24, 0.16), (48, 0.)];

#[derive(Clone)]
struct Row<'a> {
    parts: Vec<Bits<'a>>,
    top: Vec<Near>,
}

struct Spot<'a> {
    part: Bits<'a>,
    left: Near,
    top: Near,
}

struct Walk<'a> {
    rows: Vec<Row<'a>>,
    spots: Vec<Spot<'a>>,
    canvas: Option<Canvas>,
    ends: Vec<usize>,
    tears: Vec<f32>,
    left: Vec<isize>,
}

pub enum Found {
    Sound,
    Fixed(Vec<(usize, u8)>),
    Part { data: Vec<u8>, share: f64, made: Vec<[usize; 4]> },
    Open(f64),
    Lost,
}

fn sizes(f: &Frame, b: &[Bits]) -> Vec<isize> {
    f.parts.iter().zip(b).map(|(p, b)| (p.1 - p.0) as isize * 8 - b.used() as isize).collect()
}

fn walk<'a>(f: &Frame, d: &'a [u8], draw: bool) -> Walk<'a> {
    let mut row = Row { parts: f.parts.iter().map(|p| Bits::new(&d[p.0..p.1])).collect(), top: vec![[0; 9]; f.cols] };
    let mut w = Walk { rows: Vec::with_capacity(f.rows), spots: Vec::new(), canvas: None, ends: Vec::with_capacity(f.modes.len()), tears: Vec::new(), left: Vec::new() };
    let mut canvas = draw.then(|| Canvas::new(f));
    let mut out = [0; 400];
    let count = row.parts.len();
    for y in 0..f.rows {
        w.rows.push(row.clone());
        let mut left = [0; 9];
        for x in 0..f.cols {
            let m = &f.modes[y * f.cols + x];
            let (part, before) = (row.parts[y % count], left);
            f.tokens(&mut row.parts[y % count], m, &mut row.top[x], &mut left, &mut out);
            if draw {
                w.spots.push(Spot { part, left: before, top: row.top[x] });
            }
            w.ends.push(row.parts[y % count].used());
            if let Some(c) = &mut canvas {
                c.block(m, x, y, &mut out);
                w.tears.push(c.tear(x, y));
            }
        }
    }
    w.left = sizes(f, &row.parts);
    w.canvas = canvas;
    w
}

fn fits(f: &Frame, d: &[u8], row: &Row, from: usize) -> bool {
    let count = row.parts.len();
    let mut parts: Vec<Bits> = row.parts.iter().zip(&f.parts).map(|(b, p)| b.over(&d[p.0..p.1])).collect();
    let mut top = row.top.clone();
    let mut out = [0; 400];
    for y in from..f.rows {
        let mut left = [0; 9];
        for (x, t) in top.iter_mut().enumerate() {
            f.tokens(&mut parts[y % count], &f.modes[y * f.cols + x], t, &mut left, &mut out);
        }
        let p = f.parts[y % count];
        if parts[y % count].used() > (p.1 - p.0) * 8 {
            return false;
        }
    }
    let left = sizes(f, &parts);
    parts.iter_mut().zip(left).all(|(b, l)| LEFT.contains(&l) && (0..(l - 7).clamp(8, 20)).all(|_| !b.even()))
}

fn mean(v: &[f32]) -> f32 {
    v.iter().sum::<f32>() / v.len().max(1) as f32
}

fn usual(t: &[f32]) -> f32 {
    let mut level = t.to_vec();
    level.sort_by(f32::total_cmp);
    level[level.len() * 9 / 10] * 2. + 30.
}

fn onset(t: &[f32]) -> (usize, f32) {
    let n = t.len();
    let level: Vec<f64> = t.iter().map(|&v| (1. + v as f64).ln()).collect();
    let all: f64 = level.iter().sum();
    let mut best = (n, 0.);
    let mut sum = 0.;
    for (k, v) in level.iter().enumerate().take(n.saturating_sub(1)) {
        sum += v;
        let (a, b) = ((k + 1) as f64, (n - k - 1) as f64);
        let gain = ((all - sum) / b - sum / a) * (a * b / n as f64).sqrt();
        if gain > best.1 {
            best = (k + 1, gain);
        }
    }
    (best.0, best.1 as f32)
}

fn holes(d: &[u8]) -> Vec<(usize, usize)> {
    let (mut list, mut run) = (Vec::new(), 0);
    for (k, &b) in d.iter().chain([&1]).enumerate() {
        if b == 0 {
            run += 1;
            continue;
        }
        if run >= 24 {
            list.push((k - run, run));
        }
        run = 0;
    }
    list
}

fn hole(d: &[u8], f: Option<&Frame>) -> Option<usize> {
    let list = holes(d);
    let Some(f) = f.filter(|f| !list.is_empty() && LEFT.contains(&f.spare)) else { return list.first().map(|h| h.0) };
    let w = walk(f, d, true);
    let count = f.parts.len();
    list.into_iter()
        .find(|&(g, run)| {
            let k = (0..w.ends.len()).find(|k| { let p = f.parts[k / f.cols % count]; p.1 > g && p.0 * 8 + w.ends[*k] > g * 8 }).unwrap_or(0);
            let next = &w.tears[(k + 1).min(w.tears.len() - 1)..(k + 1 + 2 * f.cols).min(w.tears.len())];
            run >= 512 || k < 2 || mean(next) > 2.5 * mean(&w.tears[k.saturating_sub(2 * f.cols)..k]) + 8.
        })
        .map(|h| h.0)
}

fn first_part(d: &[u8], f: Option<&Frame>) -> Option<(usize, u8)> {
    let end = f.map_or_else(|| 10 + ((d[0] as usize | (d[1] as usize) << 8 | (d[2] as usize) << 16) >> 5), |f| f.first).min(d.len()).min(1 << 16);
    let hits = shared(end, |range| {
        let mut trial = d.to_vec();
        let mut found = Vec::new();
        for at in range {
            for bit in 0..8 {
                trial[at] ^= 1 << bit;
                if let Some(f) = Frame::read(&trial, false).filter(|f| LEFT.contains(&f.spare) && f.modes.len() <= 1 << 18) {
                    let row = Row { parts: f.parts.iter().map(|p| Bits::new(&trial[p.0..p.1])).collect(), top: vec![[0; 9]; f.cols] };
                    if fits(&f, &trial, &row, 0) {
                        found.push((mean(&walk(&f, &trial, true).tears), at, 1u8 << bit));
                    }
                }
                trial[at] ^= 1 << bit;
            }
        }
        found
    });
    choose(hits)
}

fn choose(mut hits: Vec<(f32, usize, u8)>) -> Option<(usize, u8)> {
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    hits.dedup_by_key(|h| (h.1, h.2));
    match hits[..] {
        [] => None,
        [one] => Some((one.1, one.2)),
        [a, b, ..] => (a.0 * 1.15 < b.0).then_some((a.1, a.2)),
    }
}

struct Guess<'a> {
    part: Bits<'a>,
    from: usize,
    at: usize,
    mask: u8,
}

fn follow(f: &Frame, d: &[u8], w: &Walk, g: &Guess, canvas: &mut Canvas, blocks: usize, most: f32) -> Option<f32> {
    let (count, all) = (f.parts.len(), f.modes.len());
    let y = g.from / f.cols;
    let mut parts: Vec<Bits> = w.rows[y].parts.clone();
    parts[y % count] = g.part;
    for (b, p) in parts.iter_mut().zip(&f.parts) {
        *b = b.over(&d[p.0..p.1]);
    }
    let mut left = w.spots[g.from].left;
    let mut top = w.rows[y].top.clone();
    for (x, t) in top.iter_mut().enumerate().take(g.from % f.cols) {
        *t = w.spots[y * f.cols + x].top;
    }
    let mut out = [0; 400];
    let mut sum = 0.;
    for k in g.from..(g.from + blocks).min(all) {
        let (x, y) = (k % f.cols, k / f.cols);
        if x == 0 {
            left = [0; 9];
        }
        f.tokens(&mut parts[y % count], &f.modes[k], &mut top[x], &mut left, &mut out);
        canvas.block(&f.modes[k], x, y, &mut out);
        sum += (1. + canvas.tear(x, y)).ln();
        if sum > most {
            return None;
        }
    }
    Some(sum)
}

struct Field<'a> {
    d: &'a [u8],
    f: &'a Frame,
    w: &'a Walk<'a>,
    start: usize,
    mine: Vec<usize>,
    groups: Vec<Vec<usize>>,
}

impl<'a> Field<'a> {
    fn new(d: &'a [u8], f: &'a Frame, w: &'a Walk<'a>, part: usize) -> Self {
        let (start, end) = f.parts[part];
        let mine: Vec<usize> = (0..f.modes.len()).filter(|k| k / f.cols % f.parts.len() == part).collect();
        let mut groups: Vec<Vec<usize>> = vec![Vec::new(); mine.len()];
        for bit in 0..(end - start) * 8 {
            let k = mine.partition_point(|&k| w.ends[k] + AHEAD <= bit);
            if k < mine.len() {
                groups[k].push(bit);
            }
        }
        Field { d, f, w, start, mine, groups }
    }

    fn place(&self, g: usize, bit: usize) -> Guess<'a> {
        let (at, mask) = (self.start + bit / 8, 128u8 >> (bit % 8));
        let near = self.w.spots[self.mine[g]].part.nudged(bit, self.d[at] & mask == 0).map(|b| (b, self.mine[g]));
        let (part, from) = near.unwrap_or_else(|| {
            let k = self.mine.partition_point(|&k| self.w.spots[k].part.loaded() * 8 <= bit).saturating_sub(1).min(g);
            (self.w.spots[self.mine[k]].part, self.mine[k])
        });
        Guess { part, from, at, mask }
    }

    fn special(&self, g: usize, canvas: &mut Canvas, trial: &mut [u8]) -> f32 {
        let bits = &self.groups[g];
        let from = self.mine[g];
        let own: f32 = self.w.tears[from..(from + PROBE).min(self.w.tears.len())].iter().map(|t| (1. + t).ln()).sum();
        let (mut worse, mut n) = (0, 0);
        for k in 0..SAMPLES.min(bits.len()) {
            let guess = self.place(g, bits[k * bits.len() / SAMPLES.min(bits.len())]);
            trial[guess.at] ^= guess.mask;
            let extra = from - guess.from;
            let before: f32 = self.w.tears[guess.from..from].iter().map(|t| (1. + t).ln()).sum();
            worse += usize::from(follow(self.f, trial, self.w, &guess, canvas, PROBE + extra, own + before).is_none());
            n += 1;
            trial[guess.at] ^= guess.mask;
            canvas.copy(self.w.canvas.as_ref(), guess.from, PROBE + extra + 1);
        }
        worse as f32 / n.max(1) as f32
    }

    fn locate(&self) -> usize {
        let full: Vec<usize> = (0..self.groups.len()).filter(|&k| !self.groups[k].is_empty()).collect();
        let (mut low, mut high) = (0, full.len());
        let mut best = 0;
        for _ in 0..3 {
            let step = (high - low).div_ceil(PROBES).max(1);
            let spots: Vec<usize> = (low..high).step_by(step).collect();
            let marks = crate::sums::shared_over(&spots, |&k| {
                self.w.canvas.clone().map_or(0., |mut c| self.special(full[k], &mut c, &mut self.d.to_vec()))
            });
            let (mut sum, mut top) = (0., (0., 0));
            for (k, m) in marks.iter().enumerate() {
                sum += m - 0.8;
                if sum > top.0 {
                    top = (sum, k + 1);
                }
            }
            best = spots.get(top.1).copied().unwrap_or(high.saturating_sub(1));
            if step == 1 {
                break;
            }
            (low, high) = (best.saturating_sub(4 * step), (best + 4 * step).min(full.len()));
        }
        full.get(best).copied().unwrap_or(0)
    }
}

fn compete(field: &Field, near: usize, reach: f32, limit: usize, stages: &[(usize, f32)], enough: f32) -> Vec<(f32, usize, u8)> {
    let Field { d, f, w, mine, groups, .. } = field;
    let mut list: Vec<usize> = (0..groups.len()).filter(|&k| !groups[k].is_empty()).collect();
    list.sort_by_key(|&k| k.abs_diff(near));
    let mut bits = 0;
    let least = list.iter().take_while(|&&k| { bits += groups[k].len(); bits < CLOSE }).count();
    let mut bits = 0;
    let most = list.iter().take_while(|&&k| { bits += groups[k].len(); bits < limit }).count();
    list.truncate(((list.len() as f32 * reach) as usize).max(least).min(most.max(1)));
    let work = |&g: &usize| {
        let mut trial = d.to_vec();
        let mut found = Vec::new();
        let Some(mut canvas) = w.canvas.clone() else { return found };
        let all = groups[g].len();
        let place = |bit: usize| field.place(g, bit);
        let mut left: Vec<usize> = groups[g].clone();
        for &(blocks, share) in stages {
            let keep = ((all as f32 * share) as usize).max(6);
            let mut best: Vec<(f32, usize)> = Vec::with_capacity(keep + 1);
            for &bit in &left {
                let guess = place(bit);
                trial[guess.at] ^= guess.mask;
                let long = blocks + mine[g] - guess.from;
                let most = if best.len() < keep { f32::MAX } else { best[keep - 1].0 };
                if let Some(sum) = follow(f, &trial, w, &guess, &mut canvas, long, most) {
                    let at = best.partition_point(|b| b.0 <= sum);
                    best.insert(at, (sum, bit));
                    best.truncate(keep);
                }
                trial[guess.at] ^= guess.mask;
                canvas.copy(w.canvas.as_ref(), guess.from, long + 1);
            }
            left = best.into_iter().map(|b| b.1).collect();
        }
        for bit in left {
            let guess = place(bit);
            trial[guess.at] ^= guess.mask;
            let y = guess.from / f.cols;
            if fits(f, &trial, &w.rows[y], y) {
                found.push((mean(&walk(f, &trial, true).tears), guess.at, guess.mask));
            }
            trial[guess.at] ^= guess.mask;
        }
        found
    };
    let mut all: Vec<(f32, usize, u8)> = Vec::new();
    let (mut from, mut long) = (0, 16);
    while from < list.len() {
        let ring = &list[from..(from + long).min(list.len())];
        all.extend(crate::sums::shared_over(ring, work).concat());
        if all.iter().any(|h| h.0 < enough) {
            break;
        }
        from += long;
        long *= 2;
    }
    all
}

fn single(d: &[u8], f: &Frame, w: &Walk) -> Option<(usize, u8)> {
    let bad: Vec<usize> = (0..f.parts.len()).filter(|&k| !LEFT.contains(&w.left[k])).collect();
    let turn = onset(&w.tears).0.min(f.modes.len() - 1);
    let part = if bad.len() == 1 { bad[0] } else { turn / f.cols % f.parts.len() };
    let now = mean(&w.tears);
    let field = Field::new(d, f, w, part);
    let spot = field.locate();
    let part = if cfg!(target_arch = "wasm32") { 4 } else { 1 };
    for (reach, limit, stages) in [(0.05, 200_000, SWIFT), (0.1, 60_000, SLOW), (0., 60_000, DEEP), (0.6, 400_000, SWIFT), (0.3, 60_000, SLOW)] {
        let mut hits = compete(&field, spot, reach, limit / part, stages, now * 0.7);
        hits.retain(|h| h.0 < now * 0.8);
        if let Some(hit) = choose(hits) {
            return Some(hit);
        }
    }
    None
}

fn keep(d: &[u8], f: &Frame, good: usize) -> Vec<u8> {
    let count = f.parts.len();
    let mut read: Vec<Bits> = f.parts.iter().map(|p| Bits::new(&d[p.0..p.1])).collect();
    let mut write: Vec<Writer> = (0..count).map(|_| Writer::new()).collect();
    let (mut a, mut b) = (vec![[0; 9]; f.cols], vec![[0; 9]; f.cols]);
    let mut out = [0; 400];
    for y in 0..f.rows {
        let (mut l, mut m) = ([0; 9], [0; 9]);
        for x in 0..f.cols {
            let k = y * f.cols + x;
            if k < good {
                f.tokens(&mut read[y % count], &f.modes[k], &mut a[x], &mut l, &mut out);
            } else {
                out.fill(0);
            }
            f.write(&mut write[y % count], &f.modes[k], &mut b[x], &mut m, &out);
        }
    }
    let parts: Vec<Vec<u8>> = write.into_iter().map(Writer::done).collect();
    let mut all = d[..f.first].to_vec();
    for p in &parts[..count - 1] {
        all.extend_from_slice(&(p.len() as u32).to_le_bytes()[..3]);
    }
    parts.iter().for_each(|p| all.extend_from_slice(p));
    all
}

fn light(f: &Frame, c: &Canvas, from: usize) -> f64 {
    let (mut sum, mut n) = (0., 0.);
    for k in from..f.modes.len() {
        let (x, y) = (k % f.cols * 16, k / f.cols * 16);
        for row in 0..16 {
            sum += c.y[(y + row) * c.wide + x..][..16].iter().map(|&v| v as f64).sum::<f64>();
        }
        n += 256.;
    }
    sum / f64::max(n, 1.)
}

fn plainer(f: &Frame, w: &Walk, plain: &[u8], good: usize) -> bool {
    let Some(g) = Frame::read(plain, false) else { return false };
    let p = walk(&g, plain, true);
    let (Some(a), Some(b)) = (&w.canvas, &p.canvas) else { return false };
    mean(&p.tears[good..]) < 0.85 * mean(&w.tears[good..]) && (light(f, a, good) - light(f, b, good)).abs() < 35.
}

pub fn sound(d: &[u8]) -> bool {
    Frame::read(d, false).is_some_and(|f| {
        LEFT.contains(&f.spare) && {
            let row = Row { parts: f.parts.iter().map(|p| Bits::new(&d[p.0..p.1])).collect(), top: vec![[0; 9]; f.cols] };
            fits(&f, d, &row, 0) || quiet(d, &f)
        }
    })
}

fn quiet(d: &[u8], f: &Frame) -> bool {
    let w = walk(f, d, false);
    f.parts.iter().zip(&w.left).all(|(p, &l)| l >= 0 && (LEFT.contains(&l) || {
        let used = ((p.1 - p.0) as isize * 8 - l) as usize / 8 + 3;
        d.get(p.0 + used..p.1).is_none_or(|rest| rest.iter().all(|&b| b == 0) && rest.len() < 16)
    }))
}

pub fn mend(d: &[u8], cut: bool) -> Found {
    if !cut && sound(d) {
        return Found::Sound;
    }
    let f = Frame::read(d, true);
    let gap = hole(d, f.as_ref());
    if gap.is_none() && !cut && d.len() > 16 {
        let first = f.as_ref().is_none_or(|f| !LEFT.contains(&f.spare));
        if first {
            if let Some(hit) = first_part(d, f.as_ref()) {
                return Found::Fixed(vec![hit]);
            }
        }
    }
    let Some(f) = f.filter(|f| f.modes.len() <= 1 << 20 && (LEFT.contains(&f.spare) || gap.is_none_or(|g| g > f.first))) else { return Found::Lost };
    if gap.is_some_and(|g| g < f.first) {
        return Found::Lost;
    }
    let w = walk(&f, d, true);
    if gap.is_none() && !cut {
        if let Some(hit) = single(d, &f, &w) {
            return Found::Fixed(vec![hit]);
        }
    }
    let count = f.parts.len();
    let mut good = f.modes.len();
    if let Some(g) = gap.or(cut.then_some(d.len())) {
        good = (0..good).find(|k| { let p = f.parts[k / f.cols % count]; p.1 >= g && p.0 * 8 + w.ends[*k] + 24 > g.max(p.0) * 8 || p.0 >= g }).unwrap_or(good);
    } else {
        let turn = onset(&w.tears).0;
        let limit = usual(&w.tears[..turn.max(1)]);
        let rest = &w.tears[turn.min(good - 1)..];
        if rest.iter().filter(|&&t| t > limit).count() * 4 < rest.len() || rest.len() < 3 {
            return Found::Lost;
        }
        good = turn.saturating_sub(2);
    }
    if good * 50 < f.modes.len() {
        return Found::Lost;
    }
    let share = good as f64 / f.modes.len() as f64;
    let mut data = keep(d, &f, good);
    if good < f.modes.len() && !plainer(&f, &w, &data, good) {
        if !cut && w.left.iter().all(|&l| l >= 0) {
            return Found::Open(share);
        }
        data = keep(d, &f, f.modes.len());
    }
    let (y, x) = (good / f.cols, good % f.cols);
    let mut made = Vec::new();
    let mut push = |x: usize, y: usize, right: usize, low: usize| {
        let (r, b) = (right.min(f.wide), low.min(f.high));
        if r > x && b > y {
            made.push([x, y, r - x, b - y]);
        }
    };
    if x > 0 {
        push(x * 16, y * 16, f.wide, y * 16 + 16);
    }
    push(0, (y + usize::from(x > 0)) * 16, f.wide, f.high);
    Found::Part { data, share, made }
}
