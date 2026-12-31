use super::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair,
    edge_extension::containing_block,
    edit_vote, motifs,
    repair::Step,
    scan::{ext, Block},
    Repairer,
};

#[derive(Default, Clone, Copy)]
struct Fit {
    n: f64,
    x: f64,
    y: f64,
    xx: f64,
    xy: f64,
    yy: f64,
}

impl Fit {
    fn add(&mut self, x: f64, y: f64, sign: f64) {
        self.n += sign;
        self.x += sign * x;
        self.y += sign * y;
        self.xx += sign * x * x;
        self.xy += sign * x * y;
        self.yy += sign * y * y;
    }

    fn estimate(self, x: f64) -> Option<f64> {
        let n = self.n;
        if n < 6. {
            return None;
        }
        let xx = self.xx - self.x * self.x / n;
        let yy = self.yy - self.y * self.y / n;
        let xy = self.xy - self.x * self.y / n;
        if xx < 9. * n || yy < 9. * n {
            return None;
        }
        let slope = xy / xx;
        let delta = x - self.x / n;
        if !(0.25..=2.5).contains(&slope.abs())
            || yy - slope * xy > 0.5 * n
            || delta * delta * n > 9. * xx
        {
            return None;
        }
        Some(self.y / n + slope * delta)
    }
}

struct Matrix {
    w: usize,
    h: usize,
    v: Vec<f64>,
}

impl Matrix {
    fn predict(&self, index: usize, across: bool, excluded: &[usize]) -> Option<f64> {
        let (lines, length, step, stride) = if across {
            (self.h, self.w, 1, self.w)
        } else {
            (self.w, self.h, self.w, 1)
        };
        let target = if across {
            index / self.w
        } else {
            index % self.w
        };
        let held = if across {
            index % self.w
        } else {
            index / self.w
        };
        let mut estimates = Vec::new();
        for other in 0..lines {
            if target == other || excluded.contains(&(other * stride + held * step)) {
                continue;
            }
            let mut fit = Fit::default();
            for i in 0..length {
                let a = other * stride + i * step;
                let b = target * stride + i * step;
                if i != held && !excluded.contains(&a) && !excluded.contains(&b) {
                    fit.add(self.v[a], self.v[b], 1.);
                }
            }
            if let Some(p) = fit.estimate(self.v[other * stride + held * step]) {
                estimates.push(p);
            }
        }
        if estimates.len() < 4 || estimates.len() * 3 < lines {
            return None;
        }
        estimates.sort_unstable_by(f64::total_cmp);
        let n = estimates.len();
        if estimates[n - 1] - estimates[0] > 2.25 {
            return None;
        }
        Some(0.5 * (estimates[(n - 1) / 2] + estimates[n / 2]))
    }

    fn predict_both(&self, index: usize, excluded: &[usize]) -> Option<[f64; 2]> {
        let a = self.predict(index, true, excluded)?;
        let b = self.predict(index, false, excluded)?;
        if (a - b).abs() > 1. || (self.v[index] - a).abs() < 4. || (self.v[index] - b).abs() < 4. {
            return None;
        }
        Some([a, b])
    }

    fn locate(&self, mut visit: impl FnMut(usize) -> Option<()>) -> Option<()> {
        let mut anchors = [(0., 0); 2];
        for x in 0..self.w {
            let mut f = Fit::default();
            for y in 0..self.h {
                f.add(self.v[y * self.w + x], 0., 1.);
            }
            let item = (f.xx - f.x * f.x / f.n, x);
            if item.0 > anchors[0].0 {
                anchors[1] = anchors[0];
                anchors[0] = item;
            } else if item.0 > anchors[1].0 {
                anchors[1] = item;
            }
        }
        if anchors[1].0 < 9. * (self.h - 1) as f64 {
            return Some(());
        }
        for x in 0..self.w {
            let reference = anchors[usize::from(anchors[0].1 == x)].1;
            let mut moments = Fit::default();
            for y in 0..self.h {
                let base = y * self.w;
                moments.add(self.v[base + reference], self.v[base + x], 1.);
            }
            for y in 0..self.h {
                let base = y * self.w;
                let (a, b) = (self.v[base + reference], self.v[base + x]);
                if b.abs() < 3. {
                    continue;
                }
                let mut fit = moments;
                fit.add(a, b, -1.);
                if fit.estimate(a).is_some_and(|p| (b - p).abs() > 3.) {
                    visit(base + x)?;
                }
            }
        }
        Some(())
    }
}

fn eligible(r: &Repairer, tries: i64) -> bool {
    let geo = r.geo();
    byte_repair::complete(r)
        && tries < r.max_tries
        && matches!(geo.ncomp, 1 | 3)
        && geo.hv.iter().all(|&v| v == (1, 1))
        && r.data.len() <= 2 << 20
        && r.d.buf.len() <= 16384
        && (8..=32).contains(&(geo.x / 8))
        && (8..=32).contains(&(geo.y / 8))
        && r.d.n <= 512
        && !r.d.ac.is_empty()
}

#[derive(Clone, Copy, PartialEq)]
pub(super) struct Change {
    pub g: usize,
    pub k: usize,
    pub value: f32,
}

fn replacement(old: i64, pred: [f64; 2]) -> Option<f32> {
    let width = 64 - old.unsigned_abs().leading_zeros();
    if !(3..=10).contains(&width) {
        return None;
    }
    let code = if old < 0 { old + (1 << width) - 1 } else { old };
    let mut winner = None;
    for i in 0..width {
        let new = ext(code ^ (1 << i), width);
        if pred.iter().all(|p| (new as f64 - p).abs() < 1.25) && winner.replace(new).is_some() {
            return None;
        }
    }
    let new = winner?;
    if old.abs_diff(new) < 4 || pred.iter().any(|p| (new as f64 - p).abs() > 0.95) {
        return None;
    }
    Some(new as f32)
}

fn proposed(
    r: &Repairer,
    blocks: &[Block],
    touched: &[usize],
    amendment: bool,
    tries: &mut i64,
) -> Option<Change> {
    let geo = r.geo();
    let (w, h) = (geo.x / 8, geo.y / 8);
    let mut m = Matrix {
        w,
        h,
        v: vec![0.; w * h],
    };
    let mut choice = None;
    let mut budget = 1usize << 20;
    for si in 0..geo.ncomp {
        let (stride, _, grid) = r.comp_grid(si);
        let block = |pos: usize| grid[pos / w * stride + pos % w];
        let mut power = [0.; 64];
        for pos in 0..w * h {
            let b = &blocks[block(pos)];
            for k in 1..64 {
                power[k] += f64::from(b[k]).powi(2);
            }
        }
        for k in 1..64 {
            if power[k] < 9. * (w * h) as f64 {
                continue;
            }
            budget = budget.checked_sub(3 * w * h)?;
            for pos in 0..w * h {
                m.v[pos] = f64::from(blocks[block(pos)][k]);
            }
            m.locate(|pos| {
                let g = block(pos);
                if touched.contains(&(g / r.ns)) != amendment {
                    return Some(());
                }
                if *tries >= r.max_tries {
                    return None;
                }
                *tries += 1;
                budget = budget.checked_sub(2 * w * h)?;
                let excluded: Vec<_> = touched
                    .iter()
                    .filter_map(|&mc| {
                        let (x, y) = (mc % geo.mcux, mc / geo.mcux);
                        (x < w && y < h && mc != g / r.ns).then_some(y * w + x)
                    })
                    .collect();
                let Some(pred) = m.predict_both(pos, &excluded) else {
                    return Some(());
                };
                let Some(value) = replacement(m.v[pos] as i64, pred) else {
                    return Some(());
                };
                if choice.replace(Change { g, k, value }).is_some() {
                    return None;
                }
                Some(())
            })?;
        }
    }
    choice
}

fn correct(
    r: &Repairer,
    touched: &[usize],
    amendment: bool,
    tries: &mut i64,
) -> Option<Correction> {
    let blocks = r.d.coef_array();
    let change = proposed(r, &blocks, touched, amendment, tries)?;
    replay(r, blocks, change, !amendment, tries)
}

pub(super) fn replay(
    r: &Repairer,
    mut blocks: Vec<Block>,
    Change { g, k, value }: Change,
    require_gain: bool,
    tries: &mut i64,
) -> Option<Correction> {
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    if *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    blocks[g][k] = value;
    let bytes = motifs::encode(r, &blocks)?;
    if bytes.len() != r.data.len() {
        return None;
    }
    let mut diff = bytes
        .iter()
        .zip(r.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let (offset, (&a, &b)) = diff.next()?;
    let mask = a ^ b;
    if diff.next().is_some()
        || a == 255
        || b == 255
        || !mask.is_power_of_two()
        || bit_consensus::amplitudes(r, offset)? & mask == 0
    {
        return None;
    }
    let bit = mask.leading_zeros() as u8;
    if containing_block(r, offset, bit) != Some(g) {
        return None;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.coef_array() != blocks
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
    {
        return None;
    }
    let m = g / r.ns;
    let after = byte_evidence::score_range(&fixed, m, m + 1)?;
    if !after.is_finite() || (require_gain && byte_evidence::score_range(r, m, m + 1)? <= after) {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}

pub(super) fn repair(
    r: &Repairer,
    prior: Option<(usize, u8)>,
    tries: &mut i64,
) -> Option<Correction> {
    if !eligible(r, *tries) {
        return None;
    }
    let mut touched = Vec::new();
    if let Some((at, bit)) = prior {
        touched.push(containing_block(r, at, bit)? / r.ns);
    }
    correct(r, &touched, false, tries)
}

pub(super) fn redundant(
    r: &Repairer,
    original: &[u8],
    rounds: &[Step],
    tries: &mut i64,
) -> Option<(usize, Vec<u8>)> {
    if !eligible(r, *tries) || original.len() != r.data.len() {
        return None;
    }
    let count = rounds.iter().filter(|s| s.accepted).count();
    if count < 2 || count > 8 || edit_vote::consistency(r) != Some(true) {
        return None;
    }
    let mut replay = original.to_vec();
    let mut touched = Vec::new();
    let mut flips = Vec::new();
    for (i, s) in rounds.iter().enumerate().filter(|(_, s)| s.accepted) {
        let (at, bit) = (s.rb?, s.bit?);
        let mc = containing_block(r, at, bit)? / r.ns;
        if touched.contains(&mc) {
            return None;
        }
        replay[at] ^= 128 >> bit;
        touched.push(mc);
        flips.push((i, at, bit));
    }
    if replay.as_slice() != r.data.as_slice() {
        return None;
    }
    let fix = correct(r, &touched, true, tries)?;
    let &(index, at, bit) = flips
        .iter()
        .find(|&&(_, p, b)| p == fix.offset && b == fix.bit)?;
    replay[at] ^= 128 >> bit;
    (replay == fix.bytes).then_some((index, replay))
}
