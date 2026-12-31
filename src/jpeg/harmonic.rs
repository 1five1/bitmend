use super::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair,
    edge_extension::containing_block,
    edit_vote, feasible, motifs,
    scan::{dct_basis, ext, Block},
    surface, Repairer,
};

type Basis = [f64; 6];
type Matrix = [Basis; 6];

fn dot(a: Basis, b: Basis) -> f64 {
    (0..4).map(|i| a[i] * b[i]).sum()
}

fn mul(a: &Matrix, b: Basis) -> Basis {
    std::array::from_fn(|i| dot(a[i], b))
}

fn add(a: &mut Basis, b: Basis, scale: f64) {
    for j in 0..4 {
        a[j] += b[j] * scale;
    }
}

#[derive(Default)]
struct Fit {
    gram: Matrix,
    rhs: Basis,
    energy: f64,
    count: usize,
}

impl Fit {
    fn push(&mut self, x: Basis, y: f64) {
        for k in 0..4 {
            add(&mut self.gram[k], x, x[k]);
        }
        add(&mut self.rhs, x, y);
        self.energy += y * y;
        self.count += 1;
    }

    fn solve(&self) -> Option<(Matrix, Basis, f64)> {
        let mut a = self.gram;
        a[4][4] = 1.;
        a[5][5] = 1.;
        let inv = surface::inverse(a)?;
        let beta = mul(&inv, self.rhs);
        Some((inv, beta, self.energy - dot(beta, self.rhs)))
    }
}

struct Axis {
    c: f64,
    trend: Basis,
    odd: f64,
    even: f64,
}

impl Axis {
    fn new(fit: &Fit) -> Option<Self> {
        let (_, beta, loss) = fit.solve()?;
        let c = beta[3] * 0.5;
        if fit.count < 32 || loss > 0.85 * fit.count as f64 || c.abs() > 0.96 {
            return None;
        }
        let w = c.acos();
        let mut trend = beta.map(|t| t / (2. - 2. * c));
        trend[3] = 0.;
        let (mut dc, mut odd, mut even) = (0., 0., 0.);
        let a = dct_basis();
        for j in 0..8 {
            let (s, t) = ((j as f64 - 3.5) * (w / 8.)).sin_cos();
            dc += t * f64::from(a[8 * j]);
            odd += s * f64::from(a[8 * j + 1]);
            even += t * f64::from(a[8 * j + 2]);
        }
        Some(Self {
            c,
            trend,
            odd: odd / (dc * w.sin()),
            even: even / dc,
        })
    }
}

fn ramp() -> f64 {
    (0..8)
        .map(|j| f64::from(dct_basis()[8 * j + 1]) * (j as f64 - 3.5))
        .sum::<f64>()
        / (8. * 8f64.sqrt())
}

struct Field<'a> {
    r: &'a Repairer,
    blocks: &'a [Block],
    skip: Option<usize>,
    source: usize,
    width: usize,
    height: usize,
    stride: usize,
}

#[derive(Clone, Copy, PartialEq)]
enum Change {
    Step {
        first: usize,
        component: usize,
        delta: i64,
    },
    Detail {
        g: usize,
        k: usize,
        value: f32,
    },
    Swap {
        g: usize,
        a: usize,
        b: usize,
    },
}

impl Field<'_> {
    fn basis(&self, m: usize) -> Basis {
        let coord = |i: usize, size: usize| {
            let pad = ((i + 1) * 8).saturating_sub(size);
            i as f64 - (pad * (pad + 1)) as f64 / 128.
        };
        let geo = self.r.geo();
        [
            1.,
            coord(m % self.stride, geo.x),
            coord(m / self.stride, geo.y),
            f64::from(self.blocks[m * 3 + self.source][0]),
            0.,
            0.,
        ]
    }

    fn axes(&self) -> Option<[Axis; 2]> {
        let mut xfit = Fit::default();
        let mut yfit = Fit::default();
        let mut power = [0.; 2];
        for y in 0..self.height {
            for x in 0..self.width {
                let m = y * self.stride + x;
                if self.skip == Some(m) {
                    continue;
                }
                let b = &self.blocks[m * 3 + self.source];
                power[0] += f64::from(b[1]).powi(2);
                power[1] += f64::from(b[8]).powi(2);
                let pair = |d: usize, fit: &mut Fit| {
                    if self.skip != Some(m - d) && self.skip != Some(m + d) {
                        fit.push(self.basis(m), self.basis(m - d)[3] + self.basis(m + d)[3]);
                    }
                };
                if x > 0 && x + 1 < self.width {
                    pair(1, &mut xfit);
                }
                if y > 0 && y + 1 < self.height {
                    pair(self.stride, &mut yfit);
                }
            }
        }
        if power
            .iter()
            .any(|&e| e < 4. * (self.width * self.height) as f64)
        {
            return None;
        }
        let axes = [Axis::new(&xfit)?, Axis::new(&yfit)?];
        for m in [
            0,
            self.width - 1,
            (self.height - 1) * self.stride,
            self.width - 1 + (self.height - 1) * self.stride,
        ] {
            let v = self.basis(m);
            if (dot(axes[0].trend, v) - dot(axes[1].trend, v)).abs() > 2. {
                return None;
            }
        }
        Some(axes)
    }

    fn detail(&self, axes: &[Axis; 2]) -> Option<Option<Change>> {
        let (a, b) = (&axes[0], &axes[1]);
        let q = &self.r.qt[self.source];
        let scale = |k: usize| f64::from(q[0]) / f64::from(q[k]);
        let mut choice = None;
        let mut error = [0.; 3];
        let ramp_weight = ramp();
        let mut count = 0;
        for y in 0..self.height {
            for x in 0..self.width {
                let m = y * self.stride + x;
                let lo = m - self.stride * usize::from(y != 0);
                let hi = m + self.stride * usize::from(y + 1 < self.height);
                if self.skip.is_some_and(|s| s == m || s == lo || s == hi) {
                    continue;
                }
                let g = m * 3 + self.source;
                let source = &self.blocks[g];
                let v = self.basis(m);
                let wave = |j: usize| {
                    let basis = self.basis(j);
                    basis[3] - dot(b.trend, basis)
                };
                let slope = if y == 0 {
                    wave(hi) - b.c * wave(m)
                } else if y + 1 == self.height {
                    b.c * wave(m) - wave(lo)
                } else {
                    (wave(hi) - wave(lo)) / 2.
                };
                let dx = |j: usize| f64::from(self.blocks[j * 3 + self.source][1]);
                let estimates = [
                    (2, (v[3] - dot(a.trend, v)) * a.even * scale(2)),
                    (8, (slope * b.odd + b.trend[2] * ramp_weight) * scale(8)),
                    (
                        9,
                        (dx(hi) - dx(lo)) * 0.5 * b.odd * f64::from(q[1]) / f64::from(q[9]),
                    ),
                ];
                let mut bad = Vec::new();
                for (j, (k, pred)) in estimates.into_iter().enumerate() {
                    if k == 9 && (y == 0 || y + 1 == self.height) {
                        continue;
                    }
                    let diff = (f64::from(source[k]) - pred).abs();
                    if diff > 1.05 {
                        bad.push((k, pred, diff));
                    } else {
                        error[j] += diff * diff;
                    }
                }
                count += 1;
                if bad.is_empty() {
                    continue;
                }
                if choice.is_some() {
                    return None;
                }
                choice = Some(match bad.as_slice() {
                    &[(k, p, d)] if d >= 1.65 && source[k] != 0. => {
                        let old = source[k] as i64;
                        let n = 64 - old.unsigned_abs().leading_zeros();
                        let bits = if old > 0 { old } else { old + (1i64 << n) - 1 };
                        let mut values = (0..n)
                            .map(|j| ext(bits ^ (1i64 << j), n))
                            .filter(|&v| (v as f64 - p).abs() <= 0.72);
                        let value = values.next()? as f32;
                        if values.next().is_some() {
                            return None;
                        }
                        Change::Detail { g, k, value }
                    }
                    &[(a, p, da), (b, q, db)]
                        if da.min(db) >= 1.8
                            && (source[b] as f64 - p).abs() <= 0.72
                            && (source[a] as f64 - q).abs() <= 0.72 =>
                    {
                        Change::Swap { g, a, b }
                    }
                    _ => return None,
                });
            }
        }
        if count < 48 || error.iter().any(|&v| v > 0.18 * count as f64) {
            return None;
        }
        Some(choice)
    }

    fn endpoint(&self, axes: &[Axis; 2]) -> Option<Change> {
        if self.skip.is_some() {
            return None;
        }
        let q = &self.r.qt[self.source];
        let mut result = None;
        for (n, w, along, across, k, axis, slope) in [
            (self.height, self.width, self.stride, 1, 1, &axes[1], 1),
            (self.width, self.height, 1, self.stride, 8, &axes[0], 2),
        ] {
            let scale = axis.odd * f64::from(q[k]) / f64::from(q[9]);
            if !scale.is_finite() || scale.abs() * (1. + axis.c.abs()) >= 1. {
                continue;
            }
            let trend = axis.trend[slope] * ramp() * f64::from(q[0]) / f64::from(q[k]);
            let index = |i: usize, j: usize| 3 * (i * along + j * across) + self.source;
            let block = |i, j| &self.blocks[index(i, j)];
            let predict = |i: usize, j: usize| {
                let gradient = |r| f64::from(block(r, j)[k]) - trend;
                scale
                    * if i == 0 {
                        gradient(1) - axis.c * gradient(0)
                    } else if i + 1 == n {
                        axis.c * gradient(i) - gradient(i - 1)
                    } else {
                        (gradient(i + 1) - gradient(i - 1)) * 0.5
                    }
            };
            for i in [0, n - 1] {
                for j in 0..w {
                    let old = block(i, j)[9];
                    let p = predict(i, j);
                    if (f64::from(old) - p).abs() <= 1.05 {
                        continue;
                    }
                    let value = p.round() as f32;
                    if result.is_some()
                        || old * value <= 0.
                        || (old.abs() as u32 ^ value.abs() as u32) != 1
                        || (f64::from(value) - p).abs() >= 0.5
                    {
                        return None;
                    }
                    let mut signs = [0; 2];
                    for x in (0..w).filter(|&x| x != j) {
                        let t = block(i, x)[9];
                        if t != 0. {
                            signs[usize::from(t > 0.)] += 1;
                        }
                    }
                    if signs.iter().any(|&count| count < 2) {
                        return None;
                    }
                    let mut witnesses = [Vec::new(), Vec::new()];
                    for r in (1..n - 1).filter(|&r| r.abs_diff(i) >= 3) {
                        for sign in [-1., 1.] {
                            if !(0..w).all(|x| {
                                let (a, b) = (block(i, x), block(r, x));
                                (x == j || a[9] == sign * b[9])
                                    && [1, 2, 8, 10, 16, 17]
                                        .into_iter()
                                        .all(|t| (a[t] - sign * b[t]).abs() <= 1.)
                            }) {
                                continue;
                            }
                            let donor = block(r, j)[9];
                            if value != sign * donor {
                                return None;
                            }
                            if (f64::from(donor) - predict(r, j)).abs() < 0.5 {
                                witnesses[usize::from(sign > 0.)].push(r);
                            }
                        }
                    }
                    if !witnesses[0]
                        .iter()
                        .any(|&a| witnesses[1].iter().any(|&b| a.abs_diff(b) >= 3))
                    {
                        return None;
                    }
                    result = Some(Change::Detail {
                        g: index(i, j),
                        k: 9,
                        value,
                    });
                }
            }
        }
        result
    }

    fn step(&self, s: usize, tries: &mut i64) -> Option<Option<Change>> {
        let mut fit = Fit::default();
        for m in 0..self.r.d.n {
            if self.skip != Some(m) {
                fit.push(self.basis(m), self.r.d.dc[m * 3 + s] as f64);
            }
        }
        let (inv, beta, loss) = fit.solve()?;
        if loss <= 0.15 * fit.count as f64 {
            return Some(None);
        }
        let mut part = [0.; 6];
        let mut sum = 0.;
        let mut count = 0;
        let mut result = None;
        let mut viable = 0;
        for m in (0..self.r.d.n).rev() {
            if self.skip == Some(m) {
                continue;
            }
            let g = m * 3 + s;
            let b = self.basis(m);
            count += 1;
            add(&mut part, b, 1.);
            sum += self.r.d.dc[g] as f64 - dot(beta, b);
            if count < 12 || fit.count - count < 12 {
                continue;
            }
            let projection = mul(&inv, part);
            let norm = count as f64 - dot(projection, part);
            if norm <= 1. || sum * sum / norm < 6. {
                continue;
            }
            let old = self.r.d.dc[g] - self.r.d.dc[g - 3];
            let width = 64 - old.unsigned_abs().leading_zeros();
            let bits = if old >= 0 {
                old
            } else {
                old + (1i64 << width) - 1
            };
            for j in 0..width {
                if *tries >= self.r.max_tries {
                    return None;
                }
                *tries += 1;
                let delta = ext(bits ^ (1i64 << j), width) - old;
                let d = delta as f64;
                let gain = -d * (2. * sum + d * norm);
                if gain < 6. || loss - gain > 0.13 * fit.count as f64 {
                    continue;
                }
                viable += 1;
                if viable > 16 {
                    return None;
                }
                let mut adjusted = beta;
                add(&mut adjusted, projection, d);
                if self.matches(s, m, d, adjusted) {
                    if result.is_some() {
                        return None;
                    }
                    result = Some(Change::Step {
                        first: m,
                        component: s,
                        delta,
                    });
                }
            }
        }
        Some(result)
    }

    fn matches(&self, s: usize, start: usize, shift: f64, model: Basis) -> bool {
        let q = &self.r.qt[s];
        let from = &self.r.qt[self.source];
        let scale = model[3] * f64::from(q[0]) / f64::from(from[0]);
        let factor = ramp() * f64::from(q[0]);
        let mut aligned = 0;
        if !(0.02..=0.5).contains(&scale.abs()) {
            return false;
        }
        for m in 0..self.r.d.n {
            if self.skip == Some(m) {
                continue;
            }
            let block = &self.blocks[m * 3 + s];
            let value = f64::from(block[0]) + if m >= start { shift } else { 0. };
            if (value - dot(model, self.basis(m))).abs() > 0.72 {
                return false;
            }
            if m % self.stride >= self.width || m / self.stride >= self.height {
                continue;
            }
            let source = &self.blocks[m * 3 + self.source];
            for k in 1..64 {
                let plane = match k {
                    1 => model[1] * factor,
                    8 => model[2] * factor,
                    _ => 0.,
                };
                let predicted =
                    (plane + scale * f64::from(source[k]) * f64::from(from[k])) / f64::from(q[k]);
                if (predicted - f64::from(block[k])).abs() > 0.85 {
                    return false;
                }
                if k == 1 || k == 8 {
                    aligned += usize::from((predicted - plane / f64::from(q[k])).abs() > 0.25);
                }
            }
        }
        aligned >= 12
    }
}

pub(super) fn repair(
    r: &Repairer,
    prior: Option<(usize, u8)>,
    tries: &mut i64,
) -> Option<Correction> {
    let geo = r.geo();
    if *tries >= r.max_tries
        || !byte_repair::complete(r)
        || r.ns != 3
        || geo.hv != [(1, 1); 3]
        || geo.x.min(geo.y) < 64
        || r.d.iv.len() != 1
        || r.d.n > 384
        || r.data.len() > 2 << 20
        || r.d.ac.len() < 2 * r.d.n
        || r.d.ac.len() > 14 * r.d.n
    {
        return None;
    }
    let skip = match prior {
        None => None,
        Some((at, bit)) => Some(containing_block(r, at, bit)? / 3),
    };
    let mut blocks = r.d.coef_array();
    let mut winner = None;
    for source in 0..3 {
        let f = Field {
            r,
            blocks: &blocks,
            skip,
            source,
            width: geo.x / 8,
            height: geo.y / 8,
            stride: geo.mcux,
        };
        let Some(axes) = f.axes() else {
            continue;
        };
        let Some(detail) = f.detail(&axes) else {
            continue;
        };
        if let Some(c) = detail.or_else(|| f.endpoint(&axes)) {
            if winner.replace(c).is_some() {
                return None;
            }
        }
        for slot in 0..3 {
            if slot == source {
                continue;
            }
            if let Some(c) = f.step(slot, tries)? {
                if winner.is_some_and(|other| other != c) {
                    return None;
                }
                winner = Some(c);
            }
        }
    }
    let change = winner?;
    if *tries >= r.max_tries || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    *tries += 1;
    let g = match change {
        Change::Detail { g, k, value } => {
            blocks[g][k] = value;
            g
        }
        Change::Swap { g, a, b } => {
            blocks[g].swap(a, b);
            g
        }
        Change::Step {
            first,
            component,
            delta,
        } => {
            for cell in blocks.chunks_exact_mut(3).skip(first) {
                cell[component][0] += delta as f32;
            }
            first * 3 + component
        }
    };
    let bytes = motifs::encode(r, &blocks)?;
    if bytes.len() != r.data.len() {
        return None;
    }
    let mut different = bytes
        .iter()
        .zip(r.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let (offset, (&a, &b)) = different.next()?;
    let mask = a ^ b;
    let bit = mask.leading_zeros() as u8;
    if different.next().is_some()
        || !mask.is_power_of_two()
        || a == 255
        || b == 255
        || prior.is_some_and(|p| p.0 == offset)
        || containing_block(r, offset, bit) != Some(g)
    {
        return None;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.coef_array() != blocks
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&fixed)?;
    Some(Correction { bytes, offset, bit })
}

impl Field<'_> {
    fn stationary_swap(&self, m: usize) -> bool {
        let (x, y) = (m % self.stride, m / self.stride);
        if x == 0 || x + 1 >= self.width || y == 0 || y + 1 >= self.height {
            return false;
        }
        let block = |i: usize| &self.blocks[3 * i + self.source];
        let disputed = block(m);
        if disputed[2] != 0. || disputed[9].abs() < 2. {
            return false;
        }
        let second = |i: usize| f64::from(block(i - 1)[0] + block(i + 1)[0] - 2. * block(i)[0]);
        let mut energy = 0.;
        let mut cross = 0.;
        let mut count = 0;
        let mut signs = [0; 2];
        for j in 0..self.height {
            for i in 1..self.width - 1 {
                if i == x {
                    continue;
                }
                let p = j * self.stride + i;
                let d = second(p);
                let value = f64::from(block(p)[2]);
                energy += d * d;
                cross += d * value;
                if value != 0. {
                    signs[usize::from(value > 0.)] += 1;
                }
                count += 1;
            }
        }
        if count < 16 || signs.iter().any(|&n| n < 4) || energy < 64. * count as f64 {
            return false;
        }
        let slope = cross / energy;
        if slope <= 0. || (slope * second(m) - f64::from(disputed[9])).abs() > 0.55 {
            return false;
        }
        let mut loss = 0.;
        for j in 0..self.height {
            for i in 1..self.width - 1 {
                let p = j * self.stride + i;
                if p == m {
                    continue;
                }
                let error = slope * second(p) - f64::from(block(p)[2]);
                if error.abs() > 0.75 {
                    return false;
                }
                loss += error * error;
            }
        }
        if loss > 0.18 * count as f64 {
            return false;
        }
        let mut votes = 0;
        for i in 0..self.width {
            let p = y * self.stride + i;
            let (a, b) = (block(p - self.stride), block(p + self.stride));
            if block(p)[8] != 0.
                || (i != x && block(p)[9] != 0.)
                || (a[1] - b[1]).abs() > 2.
                || (a[9] + b[9]).abs() > 1.
            {
                return false;
            }
            if a[9] * b[9] <= -4. {
                votes += 1;
            } else if i == x {
                return false;
            }
        }
        votes >= 4
    }

    fn prefix_change(&self, g: usize) -> Option<Block> {
        let m = g / 3;
        if m % self.stride >= self.width || m / self.stride + 1 >= self.height {
            return None;
        }
        let mut expected = self.blocks[g];
        if self.height * self.width >= 48 && (self.height - 2) * self.width >= 32 {
            match self.detail(&self.axes()?)?? {
                Change::Detail { g: at, k, value } if at == g => expected[k] = value,
                Change::Swap { g: at, a, b } if at == g => expected.swap(a, b),
                _ => return None,
            }
        } else if self.stationary_swap(m) {
            expected.swap(2, 9);
        } else {
            return None;
        }
        Some(expected)
    }
}

fn prefix_confirmed(
    r: &Repairer,
    before: &Repairer,
    prior: (usize, u8),
    touched: usize,
    fix: &Correction,
    tries: &mut i64,
) -> Option<()> {
    let (at, bit) = prior;
    let geo = r.geo();
    let g = containing_block(r, fix.offset, fix.bit)?;
    let height = touched / 3 / geo.mcux;
    if height < 3
        || g % 3 == 0
        || fix.offset >= at
        || containing_block(before, fix.offset, fix.bit)? != g
        || before.d.blk_pos[..=touched] != r.d.blk_pos[..=touched]
        || before.d.dc[..=touched] != r.d.dc[..=touched]
        || r.d.u_of(fix.offset) != before.d.u_of(fix.offset)
        || bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0
        || r.d.u_of(at) * 8 + i64::from(bit) < r.dc_amplitude(touched).0 as i64
        || *tries > r.max_tries - 2
    {
        return None;
    }
    let mut blocks = before.d.coef_array();
    let expected = Field {
        r: before,
        blocks: &blocks,
        skip: None,
        source: g % 3,
        width: geo.x / 8,
        height,
        stride: geo.mcux,
    }
    .prefix_change(g)?;
    if motifs::encode(before, &blocks)?.as_slice() != before.data.as_slice() {
        return None;
    }
    blocks[g] = expected;
    let mut alone = before.data.as_ref().clone();
    alone[fix.offset] ^= 128 >> fix.bit;
    if motifs::encode(before, &blocks)? != alone {
        return None;
    }
    *tries += 1;
    let trial = byte_repair::decode(&alone).ok()??;
    if !byte_repair::complete(&trial)
        || trial.d.blk_pos != before.d.blk_pos
        || trial.d.coef_array() != blocks
    {
        return None;
    }
    alone[at] ^= 128 >> bit;
    if alone != fix.bytes {
        return None;
    }
    *tries += 1;
    let fixed = byte_repair::decode(&fix.bytes).ok()??;
    if fixed.d.dc != r.d.dc
        || fixed.d.coef_block(g) != expected
        || edit_vote::consistency(&fixed) != Some(true)
        || confirms(&fixed, g % 3) != Some(true)
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    Some(())
}

pub(super) fn second(
    r: &Repairer,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    let fix = repair(r, Some(prior), tries)?;
    let (at, bit) = prior;
    let mut replay = r.data.as_ref().clone();
    *replay.get_mut(at)? ^= 128 >> bit;
    if replay != original || *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let mut before = byte_repair::decode(original).ok()??;
    let touched = containing_block(r, at, bit)?;
    if !byte_repair::complete(&before) || containing_block(&before, at, bit) != Some(touched) {
        return None;
    }
    if before.d.blk_pos != r.d.blk_pos || before.d.dc != r.d.dc {
        prefix_confirmed(r, &before, prior, touched, &fix, tries)?;
        return Some(fix);
    }
    if (0..r.pix.len()).any(|g| (before.pix[g] != r.pix[g]) != (g == touched)) {
        return None;
    }
    before.max_tries = r.max_tries;
    let independent = repair(&before, Some(prior), tries)?;
    replay[fix.offset] ^= 128 >> fix.bit;
    (independent.bytes == replay).then_some(fix)
}

pub(super) fn confirms(r: &Repairer, source: usize) -> Option<bool> {
    let geo = r.geo();
    if geo.hv != [(1, 1); 3] || geo.x.min(geo.y) < 64 || source > 2 {
        return None;
    }
    let blocks = r.d.coef_array();
    let field = Field {
        r,
        blocks: &blocks,
        skip: None,
        source,
        width: geo.x / 8,
        height: geo.y / 8,
        stride: geo.mcux,
    };
    let axes = field.axes()?;
    if field.detail(&axes)?.is_some() {
        return Some(false);
    }
    let axis = &axes[1];
    let q = &r.qt[source];
    let trend = axis.trend[1] * ramp() * f64::from(q[0] / q[1]);
    let w = axis.c.acos();
    let basis = dct_basis();
    let dc = (0..8)
        .map(|j| ((j as f64 - 3.5) * w / 8.).cos() * f64::from(basis[8 * j]))
        .sum::<f64>();
    let row = geo.mcuy - 1;
    let last = (geo.y - 1) % 8;
    for x in 0..field.width {
        let dx = |m: usize| f64::from(blocks[3 * m + source][1]) - trend;
        let expected = (dx(x + geo.mcux) - axis.c * dx(x)) * axis.odd * f64::from(q[1] / q[9]);
        if (expected - f64::from(blocks[3 * x + source][9])).abs() > 1.1 {
            return Some(false);
        }
        let m = row * geo.mcux + x;
        let wave = |i: usize| {
            let v = field.basis(i);
            v[3] - dot(v, axis.trend)
        };
        let previous = wave(m - geo.mcux);
        let a = 2. * axis.c * previous - wave(m - 2 * geo.mcux);
        let b = (axis.c * a - previous) / w.sin();
        let predicted = (0..8)
            .map(|j| {
                let pos = (j.min(last) as f64 - 3.5) / 8.;
                let (s, c) = (pos * w).sin_cos();
                f64::from(basis[8 * j + 2])
                    * ((a * c + b * s) / dc + axis.trend[2] * pos / 8f64.sqrt())
            })
            .sum::<f64>()
            * f64::from(q[0] / q[16]);
        if (predicted - f64::from(blocks[3 * m + source][16])).abs() > 1.1 {
            return Some(false);
        }
    }
    Some(true)
}
