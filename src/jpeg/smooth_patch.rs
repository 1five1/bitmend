use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair,
    edge_extension::{self, Pair},
    edit_vote, motifs,
    repair::Status,
    scan::{dct_basis, Block, ZIGZAG},
    Repairer,
};
use std::ops::Range;

const PEAK: f64 = 49.;
const MAX_REST: f64 = 36.;
const MAX_WORK: usize = 250_000;

struct Axis {
    step: usize,
    scale: [f64; 5],
    variance: [f64; 3],
    mean: f64,
    bend: f64,
    slope: f64,
}

impl Axis {
    fn new(step: usize, q: &Block) -> Self {
        let moment = |k: usize, power: i32| {
            (0..8)
                .map(|i| {
                    let x = (i as f64 - 3.5) / 8.;
                    f64::from(dct_basis()[8 * i + k]) * x.powi(power)
                })
                .sum::<f64>()
        };
        let (s, c) = (moment(1, 1), moment(2, 2));
        let mean = moment(0, 0) / (2. * s);
        let slope = s / c;
        let bend = (0.25 * moment(0, 0) + 3. * moment(0, 2) - mean * (1.5 * s + 2. * moment(1, 3)))
            / (3. * c);
        let scale = [0, step, 2 * step, 8 / step, 9].map(|k| f64::from(q[k]));
        let [dc, a, b, cross, mixed] = scale.map(|v| (v * v + 1.) / 6.);
        let variance = [
            1. + dc + mean * mean * a + bend * bend * b,
            1. + a + slope * slope * b,
            1. + cross + mean * mean * mixed,
        ];
        Self {
            step,
            scale,
            variance,
            mean,
            bend,
            slope,
        }
    }

    fn error(&self, a: &Block, b: &Block) -> f64 {
        let [dc, p, q, t, u] = self.scale;
        let s = self.step;
        let residual = [
            dc * f64::from(b[0] - a[0])
                - self.mean * p * f64::from(a[s] + b[s])
                - self.bend * q * f64::from(b[2 * s] - a[2 * s]),
            p * f64::from(b[s] - a[s]) - self.slope * q * f64::from(a[2 * s] + b[2 * s]),
            t * f64::from(b[8 / s] - a[8 / s]) - self.mean * u * f64::from(a[9] + b[9]),
        ];
        (0..3)
            .map(|j| residual[j] * residual[j] / self.variance[j])
            .sum()
    }
}

struct Edge {
    left: usize,
    right: usize,
    axis: usize,
    cost: f64,
}

impl Edge {
    fn touches(&self, span: &Range<usize>) -> bool {
        span.contains(&self.left) || span.contains(&self.right)
    }
}

struct Field {
    axes: [Axis; 2],
    edges: Vec<Edge>,
    blocks: Vec<Block>,
}

fn smooth(r: &Repairer, blocks: &[Block], excluded: Option<usize>, picks: &[Pick]) -> bool {
    let geo = r.geo();
    let (mut n, mut fine, mut gradient, mut bend, mut ac) = (0, 0, 0, 0, 0);
    for y in 0..geo.y / 8 {
        for x in 0..geo.x / 8 {
            let g = y * geo.mcux + x;
            if excluded == Some(g / r.d.hdr().ri) || picks.iter().any(|p| p.span.contains(&g)) {
                continue;
            }
            let b = &blocks[g];
            n += 1;
            ac += b[1..].iter().filter(|&&v| v != 0.).count();
            fine += usize::from((1..64).any(|k| k / 8 + k % 8 >= 5 && b[k] != 0.));
            gradient += usize::from(b[1] != 0. || b[8] != 0.);
            bend += usize::from(b[2] != 0. || b[16] != 0. || b[9] != 0.);
        }
    }
    n >= 24 && ac <= n * 12 && gradient * 2 >= n && bend * 8 >= n && fine * 3 <= n
}

impl Field {
    fn new(r: &Repairer, excluded: Option<usize>) -> Option<Self> {
        let d = &r.d;
        let geo = r.geo();
        let (w, h) = (geo.x / 8, geo.y / 8);
        if !byte_repair::complete(r)
            || geo.ncomp != 1
            || r.ns != 1
            || !(1..=16).contains(&d.hdr().ri)
            || d.iv.len() < 4
            || w.min(h) < 5
            || w * h < 42
            || d.n > 512
            || r.data.len() > 2 << 20
            || d.buf.len() > 8192
            || d.ac.len() > d.n * 12 + 2 * 63 * d.hdr().ri
            || d.ac.is_empty()
            || r.qt[0].iter().any(|&x| !(1.0..=255.).contains(&x))
            || r.max_tries <= 0
        {
            return None;
        }
        let blocks = d.coef_array();
        if !smooth(r, &blocks, excluded, &[]) {
            return None;
        }
        let axes = [Axis::new(1, &r.qt[0]), Axis::new(8, &r.qt[0])];
        let mut edges = Vec::new();
        for y in 0..h {
            for x in 0..w {
                let g = y * geo.mcux + x;
                let b = &blocks[g];
                for (axis, stride) in [(0, 1), (1, geo.mcux)] {
                    if (axis == 0 && x == 0) || (axis == 1 && y == 0) {
                        continue;
                    }
                    let left = g - stride;
                    if [g, left].iter().any(|&i| excluded == Some(i / d.hdr().ri)) {
                        continue;
                    }
                    edges.push(Edge {
                        left,
                        right: g,
                        axis,
                        cost: axes[axis].error(&blocks[left], b),
                    });
                }
            }
        }
        if edges.len() < 48 || edges.iter().filter(|e| e.cost > 12.).count() * 4 > edges.len() {
            return None;
        }
        Some(Self {
            axes,
            edges,
            blocks,
        })
    }

    fn strongest(&self, skip: Option<&Range<usize>>) -> Option<&Edge> {
        self.edges
            .iter()
            .filter(|e| skip.is_none_or(|s| !e.touches(s)))
            .max_by(|a, b| a.cost.total_cmp(&b.cost))
            .filter(|e| e.cost >= PEAK)
    }

    fn choose(
        &self,
        r: &Repairer,
        peak: &Edge,
        skip: Option<&Range<usize>>,
        tries: &mut i64,
        work: &mut usize,
    ) -> Option<Pick> {
        let d = &r.d;
        let raw = r.raw_index();
        let mut best: Option<Pick> = None;
        let mut rival = 0f64;
        let mut last = None;
        for g in [peak.left, peak.right] {
            let k = g / d.hdr().ri;
            if last.replace(k) == Some(k) {
                continue;
            }
            let iv = &d.iv[k];
            let span = iv.m0 as usize..iv.m1 as usize;
            let edges: Vec<_> = self
                .edges
                .iter()
                .filter(|e| e.touches(&span) && skip.is_none_or(|s| !e.touches(s)))
                .collect();
            let start = usize::try_from(iv.ub).ok()? * 8;
            let stop = usize::try_from(*iv.starts.get(span.len())?).ok()?;
            *work = work.checked_sub(stop.checked_sub(start)? * span.len())?;
            let mut trial = self.blocks[span.clone()].to_vec();
            for p in start..stop {
                let offset = d.start + *raw.get(p / 8)?;
                let bit = (p % 8) as u8;
                if r.data[offset] == 255 || r.data[offset] ^ (128 >> bit) == 255 {
                    continue;
                }
                if *tries >= r.max_tries {
                    return None;
                }
                *tries += 1;
                let c = r.eval_flip(offset, bit, (iv.m0, iv.m1));
                if c.status == Status::Pending {
                    return None;
                }
                if c.status != Status::Valid || c.shift != 0 || c.nrec() == 0 {
                    continue;
                }
                *work = work.checked_sub(edges.len())?;
                let first = usize::try_from(c.g0?).ok()?;
                let done = first + c.nrec();
                if first < span.start || done > span.end {
                    return None;
                }
                let part = &mut trial[first - span.start..done - span.start];
                for (b, &dc) in part.iter_mut().zip(&c.rec.rd) {
                    *b = [0.; 64];
                    b[0] = dc as f32;
                }
                for &a in &c.rec.ra {
                    let i = usize::try_from(a >> 17).ok()?.checked_sub(first)?;
                    part.get_mut(i)?[ZIGZAG[((a >> 11) & 63) as usize]] =
                        ((a & 2047) - 1024) as f32;
                }
                let delta = c.delta.as_ref().map_or(0, |v| v[0]);
                if delta != 0 {
                    for b in &mut trial[done - span.start..] {
                        b[0] += delta as f32;
                    }
                }
                let changed = first..if delta == 0 { done } else { span.end };
                let block = |i: usize| {
                    if span.contains(&i) {
                        &trial[i - span.start]
                    } else {
                        &self.blocks[i]
                    }
                };
                let mut gain = 0.;
                let mut worst = 0f64;
                for e in &edges {
                    if !e.touches(&changed) {
                        worst = worst.max(e.cost);
                        continue;
                    }
                    let loss = self.axes[e.axis].error(block(e.left), block(e.right));
                    gain += e.cost - loss;
                    worst = worst.max(loss);
                }
                if best.as_ref().is_some_and(|b| b.gain >= gain) {
                    rival = rival.max(gain);
                } else {
                    if let Some(b) = &best {
                        rival = rival.max(b.gain);
                    }
                    best = Some(Pick {
                        span: span.clone(),
                        flip: (offset, bit),
                        blocks: trial.clone(),
                        gain,
                        worst,
                    });
                }
                trial[changed.start - span.start..changed.end - span.start]
                    .copy_from_slice(&self.blocks[changed]);
            }
        }
        let pick = best?;
        (pick.gain >= PEAK && pick.gain - rival >= 8. && pick.worst <= MAX_REST).then_some(pick)
    }
}

struct Pick {
    span: Range<usize>,
    flip: (usize, u8),
    blocks: Vec<Block>,
    gain: f64,
    worst: f64,
}

fn supported(field: &Field, r: &Repairer, fixed: &Repairer, pick: &Pick) -> bool {
    let mut axes = [0usize; 2];
    let mut gain = [[0f64; 2]; 2];
    let mut movement = [[0f64; 2]; 2];
    for edge in field.edges.iter().filter(|e| e.touches(&pick.span)) {
        let stride = field.axes[edge.axis].step;
        let mut changed = 0.;
        for i in 0..8 {
            let lo = i * (8 / stride);
            let hi = lo + 7 * stride;
            let measurements = |src: &Repairer| {
                let (left, right) = (&src.pix[edge.left], &src.pix[edge.right]);
                let jump = right[lo] - left[hi];
                let tilt = 0.5 * (left[hi] - left[hi - stride] + right[lo + stride] - right[lo]);
                [f64::from(jump), f64::from(jump - tilt)]
            };
            let old = measurements(r);
            let new = measurements(fixed);
            changed += (old[0] - new[0]).abs();
            for j in 0..2 {
                movement[edge.axis][j] += (old[j] - new[j]).abs();
                gain[edge.axis][j] += old[j].abs() - new[j].abs();
            }
        }
        if changed >= 4. {
            axes[edge.axis] += 1;
        }
    }
    for axis in 0..2 {
        for metric in 0..2 {
            if gain[axis][metric] < -(0.25 * movement[axis][metric]).max(4.) {
                return false;
            }
        }
    }
    axes[0].min(axes[1]) > 0
        && axes.iter().sum::<usize>() >= 3
        && movement[0][0] + movement[1][0] >= 20.
        && gain[0][0] + gain[1][0] > 0.
        && gain[0][1] + gain[1][1] > 0.3 * (movement[0][1] + movement[1][1])
}

fn score_support(r: &Repairer, fixed: &Repairer, span: &Range<usize>, other: usize) -> bool {
    let geo = r.geo();
    let Some(before) = byte_evidence::score_range(r, span.start, span.end) else {
        return span.clone().any(|g| {
            (g % geo.mcux + 1) * 8 <= geo.x
                && (g / geo.mcux + 1) * 8 <= geo.y
                && r.impossible_blocks(&[g], &r.pix[g..=g])
        });
    };
    let Some(after) = byte_evidence::score_patch(
        r,
        span.start,
        &fixed.d.dc[span.clone()],
        &fixed.pix[span.clone()],
    ) else {
        return false;
    };
    let scale = f64::from(r.noise_base(0));
    let mut reserve = 0.;
    for g in span.clone() {
        let (x, y) = (g % geo.mcux, g / geo.mcux);
        for (present, step, stride, prev) in [
            (x > 0, 1, 1, true),
            (x + 1 < geo.mcux, 1, 1, false),
            (y > 0, geo.mcux, 8, true),
            (y + 1 < geo.mcuy, geo.mcux, 8, false),
        ] {
            if !present {
                continue;
            }
            let neighbor = if prev { g - step } else { g + step };
            if neighbor / r.d.hdr().ri != other {
                continue;
            }
            let delta = |i: usize| f64::from(fixed.pix[g][i] - r.pix[g][i]);
            for i in 0..8 {
                let lo = i * (8 / stride);
                let hi = lo + 7 * stride;
                let (a, b) = if prev {
                    (lo, lo + stride)
                } else {
                    (hi, hi - stride)
                };
                let jump = delta(a);
                let extrapolated = 1.5 * jump - 0.5 * delta(b);
                reserve += (jump.abs().max(extrapolated.abs()) / scale).ln_1p();
            }
        }
    }
    before - after > reserve + 1e-4
}

fn restore(
    r: &mut Repairer,
    excluded: Option<usize>,
    pair: bool,
    tries: &mut i64,
) -> Option<(Vec<u8>, Vec<(usize, u8)>)> {
    let mut field = Field::new(r, excluded)?;
    let peak = field.strongest(None)?;
    r.blkpos_init();
    let mut work = MAX_WORK;
    let mut found = vec![field.choose(r, peak, None, tries, &mut work)?];
    if pair {
        let first = &found[0].span;
        let other = field.choose(
            r,
            field.strongest(Some(first))?,
            Some(first),
            tries,
            &mut work,
        )?;
        if other.span.start == first.start
            || field
                .edges
                .iter()
                .any(|e| e.touches(first) && e.touches(&other.span))
        {
            return None;
        }
        found.push(other);
    }
    if !smooth(r, &field.blocks, excluded, &found)
        || field
            .edges
            .iter()
            .any(|e| e.cost > MAX_REST && !found.iter().any(|p| e.touches(&p.span)))
    {
        return None;
    }
    if motifs::encode(r, &field.blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    for pick in &found {
        for (g, b) in pick.span.clone().zip(&pick.blocks) {
            if ((g % r.geo().mcux + 1) * 8 > r.geo().x || (g / r.geo().mcux + 1) * 8 > r.geo().y)
                && field.blocks[g][1..] != b[1..]
            {
                return None;
            }
        }
        let (offset, bit) = pick.flip;
        bytes[offset] ^= 128 >> bit;
        field.blocks[pick.span.clone()].copy_from_slice(&pick.blocks);
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.coef_array() != field.blocks
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || !found.iter().all(|p| supported(&field, r, &fixed, p))
        || motifs::encode(&fixed, &field.blocks)? != bytes
    {
        return None;
    }
    byte_evidence::score(&fixed)?;
    for p in &found {
        let other = excluded.or_else(|| {
            found
                .iter()
                .find(|q| q.span != p.span)
                .map(|q| q.span.start / r.d.hdr().ri)
        })?;
        if !score_support(r, &fixed, &p.span, other) {
            return None;
        }
    }
    let flips = found.iter().map(|p| p.flip).collect();
    Some((bytes, flips))
}

pub(super) fn second(r: &mut Repairer, at: usize, bit: u8, tries: &mut i64) -> Option<Correction> {
    let anchor = edge_extension::containing_block(r, at, bit)?;
    let k = r.d.interval_of_mcu((anchor / r.ns) as i64);
    let (bytes, flips) = restore(r, Some(k), false, tries)?;
    let (offset, bit) = flips[0];
    Some(Correction { bytes, offset, bit })
}

pub(super) fn pair(r: &mut Repairer, tries: &mut i64) -> Option<Pair> {
    let (bytes, flips) = restore(r, None, true, tries)?;
    Some(Pair {
        bytes,
        flips: flips.try_into().ok()?,
    })
}
