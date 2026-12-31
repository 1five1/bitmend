use super::{carrier, checked, Hold, Plane};
use crate::jpeg::{
    ac_repeat::Correction,
    edit_review::{replay, Change},
    scan::{dct_basis, Block},
    texture::JPEG_MATRIX,
    Repairer,
};

type Line = [i16; 8];

struct Layout {
    missing: usize,
    k: usize,
    phase: usize,
    blank: usize,
    strokes: Vec<(usize, usize)>,
    contrast: (i32, i32),
}

fn pulse(b: &Block, q: &Block) -> Option<(usize, i32, i32)> {
    if (1..8).filter(|v| b[8 * v] != 0.).count() < 4 {
        return None;
    }
    let mut out = None;
    for p in 0..8 {
        let (mut low, mut high) = (-2040, 2040);
        for v in 1..8 {
            let k = 8 * v;
            let gain = f64::from(dct_basis()[8 * p + v]) / 8f64.sqrt();
            let level = f64::from(b[k] * q[k]) / gain;
            let slack = (f64::from(q[k]) * 0.5 + 0.375) / gain.abs();
            low = low.max((level - slack).ceil() as i32);
            high = high.min((level + slack).floor() as i32);
        }
        if low <= high && out.replace((p, low, high)).is_some() {
            return None;
        }
    }
    out
}

fn layout(p: &Plane, blocks: &[Block], xs: &[usize]) -> Option<Layout> {
    let mut dispute = None;
    let mut blank = None;
    let mut strokes = Vec::new();
    let mut contrast = (-2040, 2040);
    let mut phases = [false; 8];
    for y in 0..p.h {
        let tile = |x| &blocks[p.g(x, y)];
        let anchor = tile(xs[0]);
        if xs
            .iter()
            .any(|&x| (1..8).any(|v| tile(x)[8 * v + 1..8 * v + 8].iter().any(|&a| a != 0.)))
        {
            return None;
        }
        let mut varied = false;
        for k in (8..64).step_by(8) {
            let a = anchor[k];
            let Some(b) = xs.iter().map(|&x| tile(x)[k]).find(|&z| z != a) else {
                continue;
            };
            let count = xs.iter().filter(|&&x| tile(x)[k] == a).count();
            if (a - b).abs() != 1.
                || a * b <= 0.
                || count < 2
                || xs.len() - count < 2
                || xs.iter().any(|&x| tile(x)[k] != a && tile(x)[k] != b)
                || dispute.replace((y, k)).is_some()
            {
                return None;
            }
            varied = true;
        }
        if varied {
            continue;
        }
        if anchor[8..].iter().all(|&v| v == 0.) {
            if let Some(old) = blank {
                if xs.iter().any(|&x| tile(x) != &blocks[p.g(x, old)]) {
                    return None;
                }
            }
            blank = Some(y);
        } else {
            let (pos, lo, hi) = pulse(anchor, &p.q)?;
            phases[pos] = true;
            contrast.0 = contrast.0.max(lo);
            contrast.1 = contrast.1.min(hi);
            strokes.push((y, pos));
        }
    }
    let (missing, k) = dispute?;
    if phases.iter().filter(|&&b| b).count() < 4
        || p.h < strokes.len() + 3
        || !(0..=24).contains(&(contrast.1 - contrast.0))
    {
        return None;
    }
    let &(first, start) = strokes.first()?;
    let &(last, end) = strokes.last()?;
    if first >= missing || last <= missing {
        return None;
    }
    let at = 8 * first + start;
    let pitch = (8 * last + end - at) / strokes.len();
    let index = strokes.partition_point(|&(y, _)| y < missing);
    let predicted = at + index * pitch;
    if pitch < 8
        || at >= pitch
        || 8 * last + end + pitch < 8 * p.h
        || predicted / 8 != missing
        || strokes
            .iter()
            .enumerate()
            .any(|(i, &(y, pos))| at + (i + usize::from(y > missing)) * pitch != 8 * y + pos)
    {
        return None;
    }
    Some(Layout {
        missing,
        k,
        phase: predicted % 8,
        blank: blank?,
        strokes,
        contrast,
    })
}

#[derive(Clone, Copy)]
struct Slopes {
    lo: f64,
    hi: f64,
    include_lo: bool,
    include_hi: bool,
}
impl Slopes {
    const FREE: Self = Self {
        lo: -1.,
        hi: 1.,
        include_lo: true,
        include_hi: true,
    };

    fn add(&mut self, a: i16, b: i16, near: usize, far: usize) -> bool {
        let delta = i32::from(b) - i32::from(a);
        let lo = f64::from(delta - 1) / if delta > 1 { near } else { far } as f64;
        let hi = f64::from(delta + 1) / if delta < -1 { near } else { far } as f64;
        let even = (a | b) & 1 == 0;
        if lo >= self.lo {
            self.include_lo = even && (lo > self.lo || self.include_lo);
            self.lo = lo;
        }
        if hi <= self.hi {
            self.include_hi = even && (hi < self.hi || self.include_hi);
            self.hi = hi;
        }
        self.lo < self.hi || (self.lo == self.hi && self.include_lo && self.include_hi)
    }

    fn join(&mut self, left: &Line, right: &Line, d: usize) -> bool {
        let mut i = 0;
        for a in left.chunk_by(|x, y| x == y) {
            let end = i + a.len() - 1;
            let mut j = d;
            for b in right.chunk_by(|x, y| x == y) {
                let last = j + b.len() - 1;
                let near = j.saturating_sub(end).max(1);
                if last > i && !self.add(a[0], b[0], near, last - i) {
                    return false;
                }
                j = last + 1;
            }
            i = end + 1;
        }
        true
    }
}

struct Profile {
    samples: [Line; 2],
    prediction: Block,
}

struct Work {
    transforms: usize,
    comparisons: usize,
}

impl Work {
    fn charge(&mut self) -> Option<()> {
        self.transforms = self.transforms.checked_sub(1)?;
        Some(())
    }
}

struct Template {
    shape: Line,
    sum: i32,
    coeff: [i64; 8],
}
impl Template {
    fn new(shape: Line) -> Self {
        let coeff = std::array::from_fn(|u| {
            let t: i64 = (0..8)
                .map(|i| i64::from(shape[i]) * JPEG_MATRIX[u][i])
                .sum();
            (t + 1024) >> 11
        });
        Self {
            shape,
            sum: sum(&shape),
            coeff,
        }
    }
    fn at(&self, level: i32) -> [i64; 8] {
        let mut c = self.coeff;
        c[0] += 32 * i64::from(level);
        c
    }
}

fn scaled(paper: &[i64; 8], ink: &[i64; 8], phase: usize, k: usize) -> i64 {
    let (v, u) = (k / 8, k % 8);
    let sum = if v == 0 { 65536 * paper[u] } else { 0 };
    (sum + JPEG_MATRIX[v][phase] * (ink[u] - paper[u]) + 16384) >> 15
}

fn project(paper: &[i64; 8], ink: &[i64; 8], phase: usize, q: &Block) -> Block {
    std::array::from_fn(|k| {
        let c = scaled(paper, ink, phase, k);
        let step = q[k] as i64;
        if step <= 0 {
            return 0.;
        }
        (c.signum() * ((c.abs() + 4 * step) / (8 * step))) as f32
    })
}

fn bins(reference: &Block, q: &Block) -> [(i64, i64); 64] {
    std::array::from_fn(|k| {
        let half = 4 * q[k] as i64;
        let value = reference[k] as i64;
        if half <= 0 {
            return if value == 0 {
                (i64::MIN, i64::MAX)
            } else {
                (1, 0)
            };
        }
        let center = 2 * value * half;
        (
            center - half + i64::from(value <= 0),
            center + half - i64::from(value >= 0),
        )
    })
}

fn matches(paper: &[i64; 8], ink: &[i64; 8], phase: usize, ranges: &[(i64, i64)]) -> bool {
    ranges.iter().enumerate().all(|(k, &(lo, hi))| {
        let v = scaled(paper, ink, phase, k);
        lo <= v && v <= hi
    })
}

fn translated(shape: &Line, base: i32) -> Option<Line> {
    if !(-128..=127).contains(&base) || !(-128..=127).contains(&(base + i32::from(shape[7]))) {
        return None;
    }
    Some(shape.map(|v| v + base as i16))
}

fn sum(s: &Line) -> i32 {
    s.iter().map(|&v| i32::from(v)).sum()
}

fn profiles(
    p: &Plane,
    blocks: &[Block],
    l: &Layout,
    x: usize,
    shapes: &[Template],
    work: &mut Work,
) -> Option<Vec<Profile>> {
    let reference = &blocks[p.g(x, l.blank)];
    let center = (reference[0] * p.q[0]) as i32;
    let blank = bins(reference, &p.q);
    let training: Vec<_> = l
        .strokes
        .iter()
        .map(|&(y, phase)| (phase, bins(&blocks[p.g(x, y)], &p.q)))
        .collect();
    let mut same = Vec::new();
    let mut other = Vec::new();
    for shape in shapes {
        let base = (center - shape.sum).div_euclid(8);
        for level in base..=base + 1 {
            let Some(paper) = translated(&shape.shape, level) else {
                continue;
            };
            work.charge()?;
            let a = shape.at(level);
            if !matches(&a, &a, 0, &blank[..8]) {
                continue;
            }
            let paper_sum = sum(&paper);
            for ink_shape in shapes {
                let diff = paper_sum - ink_shape.sum;
                let start = (diff + l.contrast.0 + 7).div_euclid(8);
                let end = (diff + l.contrast.1).div_euclid(8);
                'ink: for value in start..=end {
                    let Some(ink) = translated(&ink_shape.shape, value) else {
                        continue;
                    };
                    let b = ink_shape.at(value);
                    for (phase, ranges) in &training {
                        work.charge()?;
                        if !matches(&a, &b, *phase, ranges) {
                            continue 'ink;
                        }
                    }
                    if same.len() + other.len() >= 512 {
                        return None;
                    }
                    work.charge()?;
                    let prediction = project(&a, &b, l.phase, &p.q);
                    let out = if prediction == blocks[p.g(x, l.missing)] {
                        &mut same
                    } else {
                        &mut other
                    };
                    out.push(Profile {
                        samples: [paper, ink],
                        prediction,
                    });
                }
            }
        }
    }
    same.append(&mut other);
    (!same.is_empty()).then_some(same)
}

struct Fits<'a> {
    received: &'a [Block],
    k: usize,
    common: Vec<Option<Block>>,
    witness: Option<usize>,
}

impl Fits<'_> {
    fn record(&mut self, row: &[&Profile], strict: bool) -> Option<()> {
        if self.common.is_empty() {
            self.common = row.iter().map(|p| Some(p.prediction)).collect();
        }
        for (common, p) in self.common.iter_mut().zip(row) {
            if *common != Some(p.prediction) {
                *common = None;
            }
        }
        let mut changed = (0..row.len()).filter(|&i| row[i].prediction != self.received[i]);
        let i = changed.next()?;
        if strict
            && changed.next().is_none()
            && (0..64).all(|j| j == self.k || row[i].prediction[j] == self.received[i][j])
        {
            if self.witness.replace(i).is_some_and(|j| j != i) {
                return None;
            }
        }
        Some(())
    }
    fn winner(self) -> Option<(usize, f32)> {
        let i = self.witness?;
        Some((i, self.common[i]?[self.k]))
    }
}

fn search<'a>(
    xs: &[usize],
    choices: &'a [Vec<Profile>],
    row: &mut Vec<&'a Profile>,
    slopes: [Slopes; 2],
    work: &mut Work,
    fits: &mut Fits<'_>,
) -> Option<()> {
    let i = row.len();
    if i == xs.len() {
        return fits.record(row, slopes.iter().all(|s| s.lo < s.hi));
    }
    'next: for p in &choices[i] {
        let mut bounds = slopes;
        for (j, other) in row.iter().copied().chain(std::iter::once(p)).enumerate() {
            work.comparisons = work.comparisons.checked_sub(1)?;
            for (s, bound) in bounds.iter_mut().enumerate() {
                if !bound.join(&other.samples[s], &p.samples[s], 8 * (xs[i] - xs[j])) {
                    continue 'next;
                }
            }
        }
        row.push(p);
        search(xs, choices, row, bounds, work, fits)?;
        row.pop();
    }
    Some(())
}

fn shapes(direction: i16) -> Vec<Line> {
    let mut shapes = vec![
        [0, 0, 2, 2, 4, 4, 6, 6].map(|v| v * direction),
        [0, 2, 2, 4, 4, 6, 6, 8].map(|v| v * direction),
    ];
    for mask in 0..128 {
        let mut shape = [0; 8];
        for i in 1..8 {
            shape[i] = shape[i - 1]
                + if mask & (1 << (i - 1)) != 0 {
                    direction
                } else {
                    0
                };
        }
        if [shape, shape.map(|v| v + 1)].iter().any(|s| {
            let mut bounds = Slopes::FREE;
            bounds.join(s, s, 0)
        }) {
            shapes.push(shape);
        }
    }
    shapes
}

fn infer(p: &Plane, blocks: &[Block], xs: &[usize], l: &Layout, work: &mut Work) -> Option<Change> {
    let q = p.q[0] as i32;
    if !(1..=8).contains(&q) {
        return None;
    }
    let dc = |x| blocks[p.g(x, l.blank)][0] as i32;
    let span = (dc(*xs.last()?) - dc(xs[0])) * q;
    if span.abs() <= q + l.contrast.1 - l.contrast.0 {
        return None;
    }
    let steps: Vec<_> = shapes(span.signum() as i16)
        .into_iter()
        .map(Template::new)
        .collect();
    let choices: Vec<_> = xs
        .iter()
        .map(|&x| profiles(p, blocks, l, x, &steps, work))
        .collect::<Option<_>>()?;
    let received: Vec<_> = xs.iter().map(|&x| blocks[p.g(x, l.missing)]).collect();
    let mut fits = Fits {
        received: &received,
        k: l.k,
        common: Vec::new(),
        witness: None,
    };
    search(
        xs,
        &choices,
        &mut Vec::new(),
        [Slopes::FREE; 2],
        work,
        &mut fits,
    )?;
    let (i, value) = fits.winner()?;
    if received.iter().filter(|b| b[l.k] == value).count() < 2 {
        return None;
    }
    Some(Change {
        g: p.g(xs[i], l.missing),
        k: l.k,
        value,
    })
}

pub(in crate::jpeg) fn repair(r: &mut Repairer, tries: &mut i64) -> Option<Correction> {
    let main = carrier(r, Hold::default(), *tries)?;
    let p = Plane::learn(r, 0, Hold::default())?;
    let xs: Vec<_> = (0..p.w).filter(|&x| p.lines[x].is_none()).collect();
    if !(6..=10).contains(&xs.len()) {
        return None;
    }
    let blocks = r.d.coef_array();
    let l = layout(&p, &blocks, &xs)?;
    let first = l.missing / 2 * r.geo().mcux;
    let hold = Hold {
        first,
        end: first + r.geo().mcux,
        prior: None,
    };
    if carrier(r, hold, *tries) != Some(main)
        || Plane::learn(r, 0, hold)?.lines != p.lines
        || Plane::learn(r, main, hold)?.positions()
            != p.positions().into_iter().map(|v| v / 2).collect::<Vec<_>>()
    {
        return None;
    }
    let budget = usize::try_from(r.max_tries.checked_sub(*tries)?).ok()?;
    let mut work = Work {
        transforms: 32768.min(budget),
        comparisons: 262144.min(budget.saturating_mul(8)),
    };
    let change = infer(&p, &blocks, &xs, &l, &mut work)?;
    let m = change.g / r.ns;
    let target = Hold {
        first: m,
        end: m + 1,
        prior: None,
    };
    if !checked(r, main, target) {
        return None;
    }
    replay(r, blocks, change, false, tries)
}
