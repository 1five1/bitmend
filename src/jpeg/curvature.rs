pub(super) mod bicubic;
pub(super) mod conditional;
use super::{
    factor::{add, dot},
    normal,
};
mod readings;
mod surface_fit;
use super::{
    bit_consensus, byte_evidence, byte_repair,
    driver::Verified,
    edge_extension::containing_block,
    edit_vote, motifs,
    scan::{dct_basis, decode_span, toggle_bit as toggle, Block, Kind, Rec, FAR, ZIGZAG},
    Repairer,
};

const MAX_PAIRS: usize = 1 << 18;

#[derive(Clone, Copy, PartialEq)]
enum Omit {
    None,
    HorizontalDc,
    VerticalDc,
}

impl Omit {
    fn observes(self, k: usize) -> bool {
        match self {
            Self::None => true,
            Self::HorizontalDc => k % 8 != 0,
            Self::VerticalDc => k / 8 != 0,
        }
    }
}

fn cubic(d: f64) -> f64 {
    let x = d.abs();
    if x <= 1. {
        1. + x * x * (1.5 * x - 2.5)
    } else if x < 2. {
        2. + x * (-4. + x * (2.5 - 0.5 * x))
    } else {
        0.
    }
}

fn basis(length: usize, n: usize, ac_only: bool) -> Option<Vec<Vec<f64>>> {
    let size = length.div_ceil(8) * 8;
    let mut cols = vec![vec![0.; size]; n + 2];
    for i in 0..size {
        let t = (i.min(length - 1) as f64 + 0.5) / length as f64;
        let pos = t * n as f64 - 0.5;
        let lo = (pos - 1.).floor().max(0.) as usize;
        let hi = (pos + 3.).floor().min(n as f64) as usize;
        let mut total = 0.;
        for j in lo..hi {
            let value = cubic(pos - j as f64);
            cols[j][i] = value;
            total += value;
        }
        if total <= 0. {
            return None;
        }
        for col in &mut cols[lo..hi] {
            col[i] /= total;
        }
        cols[n][i] = t - 0.5;
        cols[n + 1][i] = (t - 0.5).powi(2);
    }
    let a = dct_basis();
    if ac_only {
        cols.remove(n - 1);
    }
    for i in 0..cols.len() {
        let (prev, next) = cols.split_at_mut(i);
        let x = &mut next[0];
        for row in x.chunks_exact_mut(8) {
            let dct: [f64; 8] =
                std::array::from_fn(|k| (0..8).map(|j| f64::from(a[8 * j + k]) * row[j]).sum());
            row.copy_from_slice(&dct);
            if ac_only {
                row[0] = 0.;
            }
        }
        for v in prev {
            let scale = dot(v, x);
            add(x, v, -scale);
        }
        let z = dot(x, x).sqrt();
        if !z.is_finite() || z < 1e-8 {
            return None;
        }
        x.iter_mut().for_each(|v| *v /= z);
    }
    Some(cols)
}

struct Axis {
    diagonal: Vec<[[f64; 8]; 8]>,
    cols: Vec<Vec<f64>>,
}

impl Axis {
    fn infer(
        length: usize,
        lines: &[Vec<f64>],
        ac_only: bool,
        perpendicular: usize,
        excluded: Option<usize>,
    ) -> Option<Self> {
        let mut winner = None;
        let (mut best, mut second) = (f64::INFINITY, f64::INFINITY);
        let mut work = vec![0.; lines.first()?.len()];
        for n in 4..=24.min(length / 4) {
            let cols = basis(length, n, ac_only)?;
            let mut error = 0.;
            for (i, line) in lines.iter().skip(perpendicular).step_by(8).enumerate() {
                if Some(i) == excluded {
                    continue;
                }
                work.copy_from_slice(line);
                for col in &cols {
                    add(&mut work, col, -dot(col, line));
                }
                error += work.iter().map(|v| (v * v).min(9.)).sum::<f64>();
            }
            if error < best {
                second = best;
                best = error;
                winner = Some(cols);
            } else {
                second = second.min(error);
            }
        }
        let count = (lines.len() / 8 - usize::from(excluded.is_some())) * work.len();
        if best > 1.15 * count as f64 || second < 2.2 * best || second - best < 0.4 * count as f64 {
            return None;
        }
        let cols = winner?;
        let diagonal = (0..length.div_ceil(8))
            .map(|b| {
                std::array::from_fn(|j| {
                    std::array::from_fn(|i| {
                        cols.iter()
                            .map(|v| v[8 * b + j] * v[8 * b + i])
                            .sum::<f64>()
                    })
                })
            })
            .collect();
        Some(Self { diagonal, cols })
    }

    fn project(&self, line: &[f64], out: &mut [f64]) {
        out.fill(0.);
        for v in &self.cols {
            add(out, v, dot(line, v));
        }
    }
}

struct Residual {
    x: [f64; 64],
    y: [f64; 64],
    joint: [f64; 64],
}

impl Default for Residual {
    fn default() -> Self {
        Self {
            x: [0.; 64],
            y: [0.; 64],
            joint: [0.; 64],
        }
    }
}

struct Grid {
    x: Axis,
    y: Axis,
    errors: Vec<Residual>,
    stride: usize,
    omit: Omit,
}

impl Grid {
    fn new(r: &Repairer, c: &[Block], omit: Omit) -> Option<Self> {
        Self::fit(r, c, omit, None)
    }

    fn fit(r: &Repairer, c: &[Block], omit: Omit, excluded: Option<usize>) -> Option<Self> {
        let geo = r.geo();
        let (w, h) = (geo.mcux * 8, geo.mcuy * 8);
        let q = &r.qt[0];
        let mut rows = vec![vec![0.; w]; h];
        let mut cols = vec![vec![0.; h]; w];
        for (g, b) in c.iter().enumerate() {
            if Some(g) == excluded {
                continue;
            }
            for k in 0..64 {
                if !omit.observes(k) {
                    continue;
                }
                let i = g % geo.mcux * 8 + k % 8;
                let j = g / geo.mcux * 8 + k / 8;
                let z = f64::from(b[k] * q[k]);
                rows[j][i] = z;
                cols[i][j] = z;
            }
        }
        let perpendicular = usize::from(omit != Omit::None);
        let x = Axis::infer(
            geo.x,
            &rows,
            omit == Omit::HorizontalDc,
            perpendicular,
            excluded.map(|g| g / geo.mcux),
        )?;
        let y = Axis::infer(
            geo.y,
            &cols,
            omit == Omit::VerticalDc,
            perpendicular,
            excluded.map(|g| g % geo.mcux),
        )?;
        let mut errors: Vec<_> = (0..c.len()).map(|_| Residual::default()).collect();
        let mut buf = vec![0.; w.max(h)];
        for j in 0..h {
            x.project(&rows[j], &mut buf[..w]);
            for i in 0..w {
                let e = &mut errors[j / 8 * geo.mcux + i / 8];
                e.x[j % 8 * 8 + i % 8] = rows[j][i] - buf[i];
                rows[j][i] = buf[i];
            }
        }
        let mut strip = vec![0.; h];
        for i in 0..w {
            y.project(&cols[i], &mut buf[..h]);
            for j in 0..h {
                let e = &mut errors[j / 8 * geo.mcux + i / 8];
                e.y[j % 8 * 8 + i % 8] = cols[i][j] - buf[j];
                strip[j] = rows[j][i];
            }
            y.project(&strip, &mut buf[..h]);
            for j in 0..h {
                let e = &mut errors[j / 8 * geo.mcux + i / 8];
                e.joint[j % 8 * 8 + i % 8] = cols[i][j] - buf[j];
            }
        }
        Some(Self {
            x,
            y,
            errors,
            stride: geo.mcux,
            omit,
        })
    }

    fn suspect(&self, g: usize, q: &Block) -> bool {
        let x = &self.x.diagonal[g % self.stride];
        let y = &self.y.diagonal[g / self.stride];
        let e = &self.errors[g];
        (1..64).any(|k| {
            let px = x[k % 8][k % 8];
            let py = y[k / 8][k / 8];
            let v = (1. - px * py).max(0.05);
            let limit = (0.09 + f64::from(q[k]).powi(2) / 12.) * v;
            e.joint[k].powi(2) > 24. * limit
                && e.joint[k].abs() > 2.5 * v
                && e.x[k] * e.joint[k] > 0.
                && e.y[k] * e.joint[k] > 0.
        })
    }

    fn gain(
        &self,
        g: usize,
        delta: &[(usize, f64)],
        remaining: &mut usize,
    ) -> Option<([f64; 3], [f64; 3])> {
        *remaining = remaining.checked_sub(delta.len().checked_mul(delta.len())?)?;
        let x = &self.x.diagonal[g % self.stride];
        let y = &self.y.diagonal[g / self.stride];
        let e = &self.errors[g];
        let mut power = [0.; 3];
        let mut gain = [0.; 3];
        for &(i, a) in delta {
            let mut local = [a; 3];
            for &(j, b) in delta {
                let px = x[i % 8][j % 8];
                let py = y[i / 8][j / 8];
                if i / 8 == j / 8 {
                    local[0] -= b * px;
                }
                if i % 8 == j % 8 {
                    local[1] -= b * py;
                }
                local[2] -= b * px * py;
            }
            let error = [e.x[i], e.y[i], e.joint[i]];
            for j in 0..3 {
                power[j] += a * local[j];
                gain[j] -= a * (local[j] + 2. * error[j]);
            }
        }
        Some((gain, power))
    }
}

struct Pick {
    g: usize,
    at: usize,
    bit: u8,
    block: Block,
}

#[derive(Default)]
struct Profile {
    count: usize,
    total: f64,
    first: f64,
    second: f64,
    site: usize,
}

impl Profile {
    fn add(&mut self, g: usize, residual: f64, precision: f64) {
        let energy = residual * residual / precision.max(0.05);
        self.count += 1;
        self.total += energy;
        if energy > self.first {
            self.second = self.first;
            self.first = energy;
            self.site = g;
        } else {
            self.second = self.second.max(energy);
        }
    }

    fn peak(&self) -> Option<(usize, f64, f64)> {
        if self.count < 60 || self.first < 1. || self.second == 0. || self.total <= self.first {
            return None;
        }
        Some((
            self.site,
            self.first * (self.count - 1) as f64 / (self.total - self.first),
            self.first / self.second,
        ))
    }
}

struct Holdout {
    k: usize,
    peak: (usize, f64, f64),
    residual: f64,
    precision: f64,
}

impl Grid {
    fn precision(&self, g: usize, k: usize) -> [f64; 3] {
        let x = self.x.diagonal[g % self.stride][k % 8][k % 8];
        let y = self.y.diagonal[g / self.stride][k / 8][k / 8];
        [1. - x, 1. - y, 1. - x * y]
    }

    fn peaks(&self, r: &Repairer, k: usize) -> Option<(usize, f64, f64)> {
        let (w, h) = (r.geo().x / 8, r.geo().y / 8);
        let mut profile = Profile::default();
        for y in 0..h {
            for x in 0..w {
                let g = y * self.stride + x;
                profile.add(g, self.errors[g].joint[k], self.precision(g, k)[2]);
            }
        }
        profile.peak()
    }

    fn holdout(
        &self,
        r: &Repairer,
        c: &[Block],
        s: usize,
        site: usize,
        k: usize,
    ) -> Option<Holdout> {
        if site / self.stride == s / self.stride
            || site % self.stride == s % self.stride
            || self.peaks(r, k)?.0 != site
        {
            return None;
        }
        let grid = Self::fit(r, c, Omit::None, Some(s))?;
        if grid.x.cols.len() != self.x.cols.len() || grid.y.cols.len() != self.y.cols.len() {
            return None;
        }
        let sx = 8 * (s % self.stride);
        let sy = 8 * (s / self.stride);
        let px: Vec<_> = (sx..sx + 8).map(|i| projection(&grid.x.cols, i)).collect();
        let py: Vec<_> = (sy..sy + 8).map(|i| projection(&grid.y.cols, i)).collect();
        let weights = |g: usize, freq: usize| -> [f64; 64] {
            let x = 8 * (g % self.stride) + freq % 8;
            let y = 8 * (g / self.stride) + freq / 8;
            std::array::from_fn(|j| px[j % 8][x] * py[j / 8][y])
        };
        let mut lhs = vec![vec![0.; 64]; 64];
        let mut identity = vec![[0.; 64]; 64];
        for i in 0..64 {
            identity[i][i] = 1.;
            lhs[i][i] = 1.;
            add(&mut lhs[i], &weights(s, i), -1.);
        }
        let inv = super::resize::solve(lhs.clone(), identity)?;
        for (i, row) in inv.iter().enumerate() {
            if row.iter().map(|v| v.abs()).sum::<f64>() > 64. {
                return None;
            }
            for (j, a) in lhs.iter().enumerate() {
                let expected = if i == j { 1. } else { 0. };
                if (dot(a, row) - expected).abs() > 1e-8 {
                    return None;
                }
            }
        }
        let mut profile = Profile::default();
        let mut target = None;
        for y in 0..r.geo().y / 8 {
            for x in 0..r.geo().x / 8 {
                let g = y * self.stride + x;
                if g == s {
                    continue;
                }
                let h = weights(g, k);
                let response: [f64; 64] = std::array::from_fn(|i| dot(&inv[i], &h));
                let precision = grid.precision(g, k)[2] - dot(&h, &response);
                if !precision.is_finite() || precision < 0. {
                    return None;
                }
                let residual = grid.errors[g].joint[k] + dot(&response, &grid.errors[s].joint);
                profile.add(g, residual, precision);
                if g == site {
                    target = Some((residual, precision));
                }
            }
        }
        let peak = profile.peak()?;
        let (residual, precision) = target?;
        (peak.0 == site).then_some(Holdout {
            k,
            peak,
            residual,
            precision,
        })
    }

    fn unusual(
        &self,
        r: &Repairer,
        c: &[Block],
        paired: bool,
        tries: &mut i64,
    ) -> Option<Vec<Pick>> {
        self.ranked(r, c, paired, tries, None)
    }

    fn ranked(
        &self,
        r: &Repairer,
        c: &[Block],
        paired: bool,
        tries: &mut i64,
        held: Option<&Holdout>,
    ) -> Option<Vec<Pick>> {
        let mut magnitudes = Vec::new();
        let mut signs = Vec::new();
        let mut searches = 0;
        for k in 1..64 {
            if k / 8 + k % 8 < 2 {
                continue;
            }
            let independent = held.filter(|h| h.k == k);
            let Some((g, z2, margin)) = independent.map(|h| h.peak).or_else(|| self.peaks(r, k))
            else {
                continue;
            };
            let old = c[g][k];
            let sign = old.abs() == 1.;
            let (minimum, lead) = if sign {
                (5., 1.6)
            } else if paired {
                (3.6, 1.15)
            } else {
                (4.5, 1.5)
            };
            if old == 0. || z2 < minimum * minimum || margin < lead * lead {
                continue;
            }
            let mut precision = self.precision(g, k);
            let e = &self.errors[g];
            let mut residual = [e.x[k], e.y[k], e.joint[k]];
            if let Some(h) = independent {
                precision[2] = h.precision;
                residual[2] = h.residual;
            }
            if precision.iter().any(|&p| p < 0.04) {
                continue;
            }
            let q = f64::from(r.qt[0][k]);
            let n = r.ac_block_stop(g) - r.d.blk_pos[g];
            searches += 1;
            if searches > 6 || n <= 0 || n > 512 || n > r.max_tries - *tries {
                return None;
            }
            let (flips, blocks, cost) = r.aligned_ac_options(g, r.raw_index());
            *tries += cost;
            for ((at, bit), b) in flips.into_iter().zip(blocks) {
                let d = f64::from(old - b[k]) * q;
                if d.abs() < 2.
                    || (0..64).any(|j| j != k && c[g][j] != b[j])
                    || r.data[at] == 255
                    || r.data[at] ^ (128 >> bit) == 255
                    || bit_consensus::amplitudes(r, at)? & (128 >> bit) == 0
                {
                    continue;
                }
                let pick = Pick {
                    g,
                    at,
                    bit,
                    block: b,
                };
                if sign {
                    if (0..3).all(|j| {
                        let p = precision[j];
                        residual[j] * d >= 0.5 * p * d * d - 1e-7
                            && (residual[j] - p * d).powi(2) < 4. * p * (0.09 + q * q / 12.)
                    }) && (residual[2] - precision[2] * d).abs() < 0.32 * d.abs() * precision[2]
                    {
                        signs.push(pick);
                    }
                } else if old * b[k] > 0.
                    && (0..3).all(|j| {
                        let error = (residual[j] / precision[j] - d).abs();
                        error <= 0.35 * d.abs() && error <= 0.75 * q
                    })
                {
                    magnitudes.push(pick);
                }
            }
        }
        if magnitudes.len() > 1 || signs.len() > 2 {
            return None;
        }
        if signs.len() == 2 {
            if paired
                || !magnitudes.is_empty()
                || signs[0].at == signs[1].at
                || signs[0].g / self.stride == signs[1].g / self.stride
                || signs[0].g % self.stride == signs[1].g % self.stride
            {
                return None;
            }
            return Some(signs);
        }
        Some(magnitudes)
    }
}

fn choose(
    r: &Repairer,
    grid: &Grid,
    g: usize,
    c: &Block,
    tries: &mut i64,
    remaining: &mut usize,
    tied: &mut bool,
) -> Option<Option<Pick>> {
    let n = r.ac_block_stop(g) - r.d.blk_pos[g];
    if n <= 0 || n > 512 || n > r.max_tries - *tries {
        return None;
    }
    let (flips, blocks, cost) = r.aligned_ac_options(g, r.raw_index());
    *tries += cost;
    let q = &r.qt[0];
    let mut best = 0.;
    let mut second = 0.;
    let mut pick = None;
    let mut delta = Vec::new();
    for ((at, bit), block) in flips.into_iter().zip(blocks) {
        if r.data[at] == 255 || r.data[at] ^ (128 >> bit) == 255 {
            continue;
        }
        delta.clear();
        for k in 1..64 {
            if block[k] != c[k] && grid.omit.observes(k) {
                delta.push((k, f64::from((block[k] - c[k]) * q[k])));
            }
        }
        let (gain, power) = grid.gain(g, &delta, remaining)?;
        let score = gain[2];
        if score <= best {
            second = f64::max(second, score);
            continue;
        }
        second = best;
        best = score;
        pick = None;
        if score < 9.
            || power[2] < 11.
            || power[0].min(power[1]) < 1.5
            || (0..3).any(|i| gain[i] < 0.48 * power[i] || gain[i] > 1.70 * power[i])
        {
            continue;
        }
        pick = Some(Pick { g, at, bit, block });
    }
    if best - second < 5. || second > 0.85 * best {
        *tied |= best >= 9.;
        return Some(None);
    }
    Some(pick)
}

fn uncontested(
    r: &Repairer,
    grid: &Grid,
    c: &[Block],
    p: &Pick,
    tries: &mut i64,
    remaining: &mut usize,
) -> Option<()> {
    if grid.suspect(p.g, &r.qt[0]) {
        let mut tied = false;
        let strong = choose(r, grid, p.g, &c[p.g], tries, remaining, &mut tied)?;
        if tied || strong.is_some_and(|q| (p.at, p.bit) != (q.at, q.bit)) {
            return None;
        }
    }
    Some(())
}

fn earlier(
    r: &Repairer,
    original: &[u8],
    prior: (usize, u8),
    touched: usize,
    p: &Pick,
    unusual: bool,
    tries: &mut i64,
    remaining: &mut usize,
) -> Option<()> {
    let (at, bit) = prior;
    let mut bytes = r.data.as_ref().clone();
    *bytes.get_mut(at)? ^= 128 >> bit;
    if bytes != original || at == p.at || touched == p.g {
        return None;
    }
    let mut before = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&before) {
        return (!unusual).then_some(());
    }
    if before.d.blk_pos != r.d.blk_pos || before.d.coef_block(p.g)[1..] != r.d.coef_block(p.g)[1..]
    {
        return None;
    }
    let mut predicted = before.d.coef_array();
    let omit = if before.d.dc == r.d.dc {
        let width = r.geo().mcux;
        if p.g / width == touched / width
            || p.g % width == touched % width
            || (0..r.pix.len()).any(|g| g != touched && before.pix[g] != r.pix[g])
        {
            return None;
        }
        Omit::None
    } else {
        if before.d.ac != r.d.ac || before.first_conflict().is_none() {
            return None;
        }
        [Omit::VerticalDc, Omit::HorizontalDc]
            .into_iter()
            .find(|o| (1..64).all(|k| p.block[k] == predicted[p.g][k] || o.observes(k)))?
    };
    before.max_tries = r.max_tries;
    let grid = Grid::new(&before, &predicted, omit)?;
    let independent = if unusual {
        let mut votes = grid.unusual(&before, &predicted, true, tries)?;
        uncontested(&before, &grid, &predicted, p, tries, remaining)?;
        if votes.is_empty() && omit == Omit::None && grid.discrepancy(touched, &before.qt[0]) > 36.
        {
            let mut changed = (1..64).filter(|&k| p.block[k] != predicted[p.g][k]);
            let k = changed.next()?;
            if changed.next().is_some()
                || k / 8 == 0
                || k % 8 == 0
                || p.block[k] * predicted[p.g][k] <= 0.
            {
                return None;
            }
            let delta = f64::from((predicted[p.g][k] - p.block[k]) * before.qt[0][k]);
            let raw = grid.errors[p.g].joint[k] / grid.precision(p.g, k)[2];
            if (raw - delta).abs() > 0.35 * delta.abs()
                || (raw - delta).abs() > 0.75 * f64::from(before.qt[0][k])
            {
                return None;
            }
            let held = grid.holdout(&before, &predicted, touched, p.g, k)?;
            votes = grid.ranked(&before, &predicted, true, tries, Some(&held))?;
        }
        votes.pop()?
    } else {
        if !grid.suspect(p.g, &before.qt[0]) {
            return None;
        }
        choose(
            &before,
            &grid,
            p.g,
            &predicted[p.g],
            tries,
            remaining,
            &mut false,
        )??
    };
    if (independent.at, independent.bit) != (p.at, p.bit) || independent.block[1..] != p.block[1..]
    {
        return None;
    }
    predicted[p.g][1..].copy_from_slice(&p.block[1..]);
    bytes[p.at] ^= 128 >> p.bit;
    (motifs::encode(&before, &predicted)? == bytes).then_some(())
}

impl Grid {
    fn discrepancy(&self, g: usize, q: &Block) -> f64 {
        (0..64)
            .map(|k| {
                let variance =
                    self.precision(g, k)[2].max(0.05) * (0.09 + f64::from(q[k]).powi(2) / 12.);
                self.errors[g].joint[k].powi(2) / variance
            })
            .fold(0., f64::max)
    }
}

struct Response {
    base: f64,
    step: f64,
    ac: [f64; 128],
    bound: f64,
}

impl Response {
    fn value(&self, shift: i64, ac: &[f64; 128]) -> f64 {
        self.base + self.step * shift as f64 + dot(&self.ac, ac)
    }
}

fn projection(cols: &[Vec<f64>], i: usize) -> Vec<f64> {
    let mut p = vec![0.; cols[0].len()];
    for v in cols {
        add(&mut p, v, v[i]);
    }
    p
}

fn responses(
    r: &Repairer,
    blocks: &[Block],
    site: usize,
    x: &[Vec<f64>],
    y: &[Vec<f64>],
) -> Vec<Response> {
    let stride = r.geo().mcux;
    let q = &r.qt[0];
    let mut rows = Vec::with_capacity(32);
    for target in site - 1..=site {
        for v in 0..4 {
            let j = target / stride * 8 + v;
            let py = projection(y, j);
            for u in 0..4 {
                let i = target % stride * 8 + u;
                let px = projection(x, i);
                let k = 8 * v + u;
                let variance =
                    (1. - px[i] * py[j]).max(0.05) * (0.09 + f64::from(q[k]).powi(2) / 12.);
                let mut row = Response {
                    base: 0.,
                    step: 0.,
                    ac: [0.; 128],
                    bound: 6. * variance.sqrt() + 1e-6,
                };
                for (g, b) in blocks.iter().enumerate() {
                    let bx = g % stride * 8;
                    let by = g / stride * 8;
                    for mode in 0..64 {
                        let same = if g == target && mode == k { 1. } else { 0. };
                        let weight =
                            (same - px[bx + mode % 8] * py[by + mode / 8]) * f64::from(q[mode]);
                        if mode != 0 && (site - 1..=site).contains(&g) {
                            row.ac[(g - (site - 1)) * 64 + mode] = weight;
                        } else {
                            row.base += weight * f64::from(b[mode]);
                            if mode == 0 && g >= site {
                                row.step += weight;
                            }
                        }
                    }
                }
                rows.push(row);
            }
        }
    }
    rows
}

fn pair_values(first: usize, packed: &[i64]) -> Option<[f64; 128]> {
    let mut ac = [0.; 128];
    for &v in packed {
        let g = ((v >> 17) as usize).checked_sub(first)?;
        let k = ZIGZAG[((v >> 11) & 63) as usize];
        *ac.get_mut(64 * g + k)? = ((v & 2047) - 1024) as f64;
    }
    Some(ac)
}

fn displacement(r: &Repairer, c: &[Block], tries: &mut i64) -> Option<Verified> {
    if r.d.iv.len() != 1 || r.d.n < 64 || edit_vote::consistency(r) != Some(true) {
        return None;
    }
    let pilot = Grid::new(r, c, Omit::VerticalDc)?;
    let (mut site, mut high, mut rival) = (0, 0., 0.);
    let geo = r.geo();
    let q = &r.qt[0];
    for g in 0..r.d.n {
        let z = pilot.discrepancy(g, q);
        if z > high {
            rival = high;
            high = z;
            site = g;
        } else {
            rival = f64::max(rival, z);
        }
    }
    if high < 64. * 64.
        || high < 2. * rival
        || site < 2
        || site + geo.mcux >= r.d.n
        || site % geo.mcux == 0
        || site % geo.mcux >= geo.x / 8
        || site / geo.mcux >= geo.y / 8
    {
        return None;
    }
    let first = site - 1;
    let left = r.dc_amplitude(first).0;
    let right = usize::try_from(r.ac_block_stop(first)).ok()?;
    if right.checked_sub(left)? > 512 || motifs::encode(r, c)?.as_slice() != r.data.as_slice() {
        return None;
    }
    let vertical = basis(geo.y, pilot.y.cols.len().checked_sub(1)?, false)?;
    let screen = responses(r, c, site, &pilot.x.cols, &vertical);
    let end = r.d.blk_pos[site + 1];
    let mut rec = Rec::default();
    let mut words = r.d.w.clone();
    let mut winner = None;
    let mut checks = 16usize;
    let mut fits = 4usize;
    for p in left..right {
        let at = r.d.start + *r.raw_index().get(p / 8)?;
        let bit = (p % 8) as u8;
        let mask = 128 >> bit;
        if r.data[at] == 255
            || r.data[at] ^ mask == 255
            || bit_consensus::amplitudes(r, at)? & mask != 0
        {
            continue;
        }
        if *tries >= r.max_tries {
            return None;
        }
        *tries += 1;
        rec.ra.clear();
        rec.rd.clear();
        rec.rp.clear();
        toggle(&mut words, p);
        let stop = decode_span(
            &words,
            r.d.blk_pos[first],
            first as i64,
            0,
            &mut [r.d.dc[first - 1]],
            (site + 1) as i64,
            (site + 1) as i64,
            end,
            &r.sh.ctx,
            &mut rec,
            0,
            None,
            FAR,
            None,
        );
        toggle(&mut words, p);
        if !matches!(stop.kind, Kind::End)
            || stop.pos != end
            || rec.rd.len() != 2
            || rec.rp[1] == r.d.blk_pos[site]
            || rec.rd[0] != r.d.dc[first]
        {
            continue;
        }
        let shift = rec.rd[1] - r.d.dc[site];
        if shift.abs() < 16 {
            continue;
        }
        let ac = pair_values(first, &rec.ra)?;
        if screen
            .iter()
            .any(|test| test.value(shift, &ac).abs() > test.bound)
        {
            continue;
        }
        checks = checks.checked_sub(1)?;
        let mut bytes = r.data.as_ref().clone();
        bytes[at] ^= mask;
        let mid = Repairer::from_shared(bytes, r.sh.clone(), false);
        if !byte_repair::complete(&mid)
            || mid.first_conflict().is_some()
            || edit_vote::consistency(&mid) != Some(true)
            || edit_vote::contradiction(&mid)
            || (site..r.d.n).any(|g| mid.d.dc[g] - r.d.dc[g] != shift)
        {
            continue;
        }
        fits = fits.checked_sub(1)?;
        let restored = mid.d.coef_array();
        let Some(grid) = Grid::new(&mid, &restored, Omit::None) else {
            continue;
        };
        if grid.x.cols.len() != pilot.x.cols.len()
            || grid.y.cols.len() != pilot.y.cols.len() + 1
            || (first..=site)
                .any(|g| grid.discrepancy(g, q) > 36. || super::feasible::conflicts(&mid, g))
        {
            continue;
        }
        if winner.is_some() || motifs::encode(&mid, &restored)?.as_slice() != mid.data.as_slice() {
            return None;
        }
        winner = Some((mid, restored, grid, (at, bit)));
    }
    let (mut mid, mut blocks, grid, first_flip) = winner?;
    mid.max_tries = r.max_tries;
    let mut flips = vec![first_flip];
    let mut bytes = mid.data.as_ref().clone();
    let mut extra = grid.unusual(&mid, &blocks, true, tries)?;
    if let Some(p) = extra.pop() {
        let mut remaining = MAX_PAIRS;
        uncontested(&mid, &grid, &blocks, &p, tries, &mut remaining)?;
        if p.g / geo.mcux >= first / geo.mcux || p.at >= first_flip.0 {
            return None;
        }
        let k = (1..64).find(|&k| c[p.g][k] != p.block[k])?;
        let delta = f64::from((c[p.g][k] - p.block[k]) * q[k]);
        if !pilot.omit.observes(k)
            || (pilot.errors[p.g].x[k] / pilot.precision(p.g, k)[0] - delta).abs()
                > 0.35 * delta.abs()
        {
            return None;
        }
        let mut alone = r.data.as_ref().clone();
        alone[p.at] ^= 128 >> p.bit;
        let mut expected = c.to_vec();
        expected[p.g] = p.block;
        if motifs::encode(r, &expected)? != alone {
            return None;
        }
        blocks[p.g] = p.block;
        bytes[p.at] ^= 128 >> p.bit;
        flips.push((p.at, p.bit));
    }
    if *tries >= r.max_tries || motifs::encode(&mid, &blocks)? != bytes {
        return None;
    }
    *tries += 1;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.coef_array() != blocks
        || fixed.d.blk_pos != mid.d.blk_pos
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) != Some(true)
        || edit_vote::contradiction(&fixed)
        || (0..fixed.d.n).any(|m| super::feasible::conflicts(&fixed, m))
    {
        return None;
    }
    byte_evidence::score(&fixed)?;
    Some(Verified {
        bytes,
        flips,
        why: "interpolation without DC locates a displaced block and confirms predictor alignment",
    })
}

pub(super) fn assess(
    r: &Repairer,
    original: &[u8],
    prior: Option<(usize, u8)>,
    can_pair: bool,
    tries: &mut i64,
) -> Option<Verified> {
    let geo = r.geo();
    if *tries >= r.max_tries
        || !byte_repair::complete(r)
        || geo.ncomp != 1
        || r.ns != 1
        || !(48..=128).contains(&geo.x)
        || !(48..=128).contains(&geo.y)
        || r.d.n > 196
        || r.data.len() > 512 << 10
        || r.d.ac.len() < 6 * r.d.n
        || r.d.ac.len() > 32 * r.d.n
        || [0, 1, 2, 8, 9, 16].iter().any(|&k| r.qt[0][k] > 2.)
    {
        return None;
    }
    let mut low = 0.;
    let mut high = 0.;
    let mut blocks = r.d.coef_array();
    for b in &blocks {
        for k in 1..64 {
            let power = f64::from(b[k] * r.qt[0][k]).powi(2);
            if k % 8 + k / 8 >= 5 {
                high += power;
            } else {
                low += power;
            }
        }
    }
    if low < 512. * r.d.n as f64 || high * 20. > low {
        return None;
    }
    let Some(grid) = Grid::new(r, &blocks, Omit::None) else {
        if prior.is_none() && can_pair && original == r.data.as_slice() {
            return displacement(r, &blocks, tries);
        }
        return None;
    };
    let mut remaining = MAX_PAIRS;
    let mut picks: Vec<Pick> = Vec::new();
    let mut inspected = 0;
    let mut tied = false;
    for (g, block) in blocks.iter().enumerate() {
        if g % geo.mcux >= geo.x / 8 || g / geo.mcux >= geo.y / 8 || !grid.suspect(g, &r.qt[0]) {
            continue;
        }
        inspected += 1;
        if inspected > 12 {
            return None;
        }
        if let Some(p) = choose(r, &grid, g, block, tries, &mut remaining, &mut tied)? {
            if picks.len() >= usize::from(can_pair && prior.is_none()) + 1
                || picks.iter().any(|other| {
                    other.at == p.at
                        || other.g / geo.mcux == g / geo.mcux
                        || other.g % geo.mcux == g % geo.mcux
                })
            {
                return None;
            }
            picks.push(p);
        }
    }
    let unusual = picks.is_empty();
    if unusual {
        if tied {
            return None;
        }
        picks = grid.unusual(r, &blocks, prior.is_some(), tries)?;
        if picks.len() > 1 && (!can_pair || prior.is_some()) {
            return None;
        }
    }
    if picks.is_empty()
        || *tries >= r.max_tries
        || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    if let Some(pair) = prior {
        let touched = containing_block(r, pair.0, pair.1)?;
        *tries += 1;
        earlier(
            r,
            original,
            pair,
            touched,
            &picks[0],
            unusual,
            tries,
            &mut remaining,
        )?;
    }
    if *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let mut bytes = r.data.as_ref().clone();
    let mut flips = Vec::new();
    for p in &picks {
        bytes[p.at] ^= 128 >> p.bit;
        blocks[p.g] = p.block;
        flips.push((p.at, p.bit));
    }
    if motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.dc != r.d.dc
        || fixed.d.coef_array() != blocks
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || picks
            .iter()
            .any(|p| super::feasible::conflicts(&fixed, p.g))
    {
        return None;
    }
    byte_evidence::score(&fixed)?;
    Some(Verified {
        bytes,
        flips,
        why: "independent interpolation fits along both axes agree on the AC repair",
    })
}
