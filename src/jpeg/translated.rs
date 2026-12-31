use super::local::log1pf;
use super::repair::{Cand, Repairer, Status};
use super::scan::{block_variation, idct_block, sample_conflicts, Block};
use crate::numpy::{argmax32, argsort32, mean32, sum32, sum_by};

type Complex = (f32, f32);
type Point = (i32, i32);

fn fft(a: &mut [Complex], roots: &[Complex], inverse: bool) {
    let n = a.len();
    let shift = n.leading_zeros() + 1;
    for i in 1..n {
        let j = i.reverse_bits() >> shift;
        if i < j {
            a.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        for chunk in a.chunks_exact_mut(len) {
            let (left, right) = chunk.split_at_mut(len / 2);
            for (k, (l, r)) in left.iter_mut().zip(right).enumerate() {
                let (cos, sin) = roots[k * (n / len)];
                let sin = if inverse { -sin } else { sin };
                let re = r.0 * cos - r.1 * sin;
                let im = r.0 * sin + r.1 * cos;
                *r = (l.0 - re, l.1 - im);
                *l = (l.0 + re, l.1 + im);
            }
        }
        len *= 2;
    }
}

fn fft_roots(span: usize) -> Vec<Complex> {
    (0..span / 2)
        .map(|i| {
            let (sin, cos) = (-std::f64::consts::TAU * i as f64 / span as f64).sin_cos();
            (cos as f32, sin as f32)
        })
        .collect()
}

fn product((a, b): Complex, (c, d): Complex) -> Complex {
    (a * c - b * d, a * d + b * c)
}

pub(crate) fn transform(signal: &[Complex], n: usize) -> Vec<Complex> {
    if n < 2 {
        return vec![signal.first().copied().unwrap_or_default(); n];
    }
    if n.is_power_of_two() {
        let mut a = signal[..signal.len().min(n)].to_vec();
        a.resize(n, (0., 0.));
        fft(&mut a, &fft_roots(n), false);
        return a;
    }
    let span = (2 * n - 1).next_power_of_two();
    let roots = fft_roots(span);
    let mut a = vec![(0., 0.); span];
    let mut b = vec![(0., 0.); span];
    let mut chirp = Vec::with_capacity(n);
    for k in 0..n {
        let (sin, cos) = (std::f64::consts::PI * k as f64 * k as f64 / n as f64).sin_cos();
        let z = (cos as f32, -(sin as f32));
        chirp.push(z);
        if k < signal.len() {
            a[k] = product(signal[k], z);
        }
        b[k] = (z.0, -z.1);
        if k > 0 {
            b[span - k] = b[k];
        }
    }
    fft(&mut a, &roots, false);
    fft(&mut b, &roots, false);
    for (x, y) in a.iter_mut().zip(b) {
        *x = product(*x, y);
    }
    fft(&mut a, &roots, true);
    a.truncate(n);
    for (x, z) in a.iter_mut().zip(chirp) {
        let (re, im) = product(*x, z);
        *x = (re / span as f32, im / span as f32);
    }
    a
}

pub(crate) fn rfft(signal: &[f32], n: usize) -> Vec<Complex> {
    let data: Vec<_> = signal.iter().map(|&x| (x, 0.)).collect();
    let mut out = transform(&data, n);
    out.truncate(n / 2 + 1);
    out
}

fn translation_lags(
    rows: usize,
    n: usize,
    sample: impl Fn(usize, usize) -> f32,
) -> Vec<(i32, f32)> {
    let span = (2 * n).next_power_of_two();
    let roots = fft_roots(span);
    let mut line = vec![(0., 0.); span];
    let mut power = vec![(0., 0.); span];
    let mut energy = vec![0.0f32; n];
    for i in 0..48 {
        let row = i * (rows - 1) / 47;
        let mut before = sample(row, 0);
        for x in 1..n {
            let after = sample(row, x);
            let delta = after - before;
            let gradient = log1pf(delta.abs() / 4.).copysign(delta);
            line[x - 1] = (gradient, 0.);
            energy[x] += gradient * gradient;
            before = after;
        }
        line[n - 1..].fill((0., 0.));
        fft(&mut line, &roots, false);
        for (p, &(re, im)) in power.iter_mut().zip(&line) {
            p.0 += re * re + im * im;
        }
    }
    fft(&mut power, &roots, true);
    for i in 1..n {
        energy[i] += energy[i - 1];
    }
    let mut corr = vec![0.0; n];
    for i in 28..(0.85 * n as f64) as usize {
        let norm = (energy[n - 1 - i] * (energy[n - 1] - energy[i]))
            .sqrt()
            .max(1e-3);
        corr[i] = power[i].0 / span as f32 / norm;
    }
    let mut peaks = Vec::new();
    for _ in 0..4 {
        let i = argmax32(&corr);
        if corr[i] < 0.12 {
            break;
        }
        peaks.push((i as i32, corr[i]));
        corr[i - 12..(i + 13).min(n)].fill(0.);
    }
    peaks
}

fn offsets(mut vertical: Vec<(i32, f32)>, mut horizontal: Vec<(i32, f32)>) -> Vec<Point> {
    if ![&vertical, &horizontal]
        .iter()
        .any(|p| p.first().is_some_and(|&(_, v)| v > 0.28))
    {
        return vec![];
    }
    vertical.push((0, 1.));
    horizontal.push((0, 1.));
    let mut lags = Vec::new();
    for &(y, a) in &vertical {
        for &(x, b) in &horizontal {
            let weight = a as f64 * b as f64;
            if (y % 8 != 0 || x % 8 != 0) && (x == 0 || y == 0 || weight > 0.12) {
                lags.push((weight, y, x));
            }
        }
    }
    lags.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let mut shifts = Vec::new();
    for &(_, y, x) in lags.iter().take(8) {
        for dy in [y, -y].into_iter().take(if y == 0 { 1 } else { 2 }) {
            for dx in [x, -x].into_iter().take(if x == 0 { 1 } else { 2 }) {
                shifts.push((dy, dx));
            }
        }
    }
    shifts
}

fn separated((ay, ax): Point, (by, bx): Point) -> bool {
    (ay - by).abs().max((ax - bx).abs()) >= 28
}

fn distinct(a: Point, b: Point) -> bool {
    separated(a, b) && ((a.0 - b.0) % 8 != 0 || (a.1 - b.1) % 8 != 0)
}

fn stddev(a: &[f32]) -> f32 {
    let mean = mean32(a);
    (sum_by(a.len(), |i| (a[i] - mean).powi(2)) / a.len() as f32).sqrt()
}

fn mse(a: &[f32], b: &[f32]) -> f32 {
    sum_by(a.len(), |i| (a[i] - b[i]).powi(2)) / a.len() as f32
}

fn clip_norm(block: &Block) -> f32 {
    sum_by(64, |j| (block[j] - block[j].clamp(-128., 127.)).powi(2)).sqrt()
}

fn rim(i: usize) -> Point {
    match i {
        0..64 => (i as i32 / 16 - 4, i as i32 % 16 - 4),
        64..128 => (
            (i as i32 - 64) / 8,
            i as i32 % 8 + if i % 8 < 4 { -4 } else { 4 },
        ),
        _ => (i as i32 / 16, i as i32 % 16 - 4),
    }
}

fn choose_peers(costs: &mut [(f32, Point)]) -> Option<[Point; 3]> {
    let mut selected = [(0, 0); 3];
    for loc in &mut selected {
        let &(best, point) = costs.iter().min_by(|a, b| a.0.total_cmp(&b.0))?;
        if !best.is_finite() || costs.iter().filter(|&&(v, _)| v == best).count() != 1 {
            return None;
        }
        *loc = point;
        for (v, other) in costs.iter_mut() {
            if !distinct(point, *other) {
                *v = f32::INFINITY;
            }
        }
    }
    Some(selected)
}

struct Site {
    discrepancy: f32,
    g: usize,
    peers: [Block; 3],
    patches: [Point; 4],
}

impl Repairer {
    fn translated_regions(&self) -> Vec<Site> {
        let geo = self.geo();
        let (h, v) = if geo.ncomp > 1 {
            geo.hv[0]
        } else {
            (geo.hmax, geo.vmax)
        };
        let height = geo.y * v / geo.vmax;
        let width = geo.x * h / geo.hmax;
        if height.min(width) < 60 {
            return vec![];
        }
        let (stride, _, grid) = self.comp_grid(0);
        let pixel = |y: usize, x: usize| {
            let g = grid[y / 8 * stride + x / 8];
            self.pix[g][y % 8 * 8 + x % 8].clamp(-128., 127.)
        };
        let vertical = translation_lags(width, height, |x, y| pixel(y, x));
        let horizontal = translation_lags(height, width, pixel);
        let shifts = offsets(vertical, horizontal);
        if shifts.len() < 3 {
            return vec![];
        }
        let mut ac_count = vec![0u8; self.d.dc.len()];
        for &ac in &self.d.ac {
            ac_count[(ac >> 17) as usize] += 1;
        }
        let ids: Vec<_> = grid
            .iter()
            .copied()
            .filter(|&g| {
                let (y, x) = (geo.blk_by[g] * 8, geo.blk_bx[g] * 8);
                ac_count[g] >= 10 && y >= 8 && x >= 8 && y + 16 <= height && x + 16 <= width
            })
            .take(65537)
            .collect();
        if ids.len() > 65536 {
            return vec![];
        }

        let sample = |(y, x): Point, (dy, dx): Point| pixel((y + dy) as usize, (x + dx) as usize);
        let rim: [Point; 192] = std::array::from_fn(rim);
        let probe: [Point; 48] = std::array::from_fn(|i| {
            let (y, x) = rim[4 * i];
            (y, x + y.rem_euclid(4))
        });
        let mut sites = Vec::new();
        let mut shortlisted = 0;
        let mut close = Vec::with_capacity(shifts.len());
        let mut costs = Vec::with_capacity(shifts.len());
        for g in ids {
            let center = (geo.blk_by[g] as i32 * 8, geo.blk_bx[g] as i32 * 8);
            let small = probe.map(|p| sample(center, p));
            let scale = stddev(&small);
            if scale < 6. {
                continue;
            }
            let max_error = (0.35 * scale).min(10.).powi(2);
            close.clear();
            for &(dy, dx) in &shifts {
                let pos = (center.0 + dy, center.1 + dx);
                if pos.0 < 4 || pos.1 < 4 || pos.0 + 12 > height as i32 || pos.1 + 12 > width as i32
                {
                    continue;
                }
                let dist = sum_by(48, |i| (sample(pos, probe[i]) - small[i]).powi(2)) / 48.;
                if dist <= max_error {
                    close.push(pos);
                }
            }
            if close.len() < 3 {
                continue;
            }
            shortlisted += 1;
            if shortlisted > 8192 {
                return vec![];
            }

            let surround = rim.map(|p| sample(center, p));
            let limit = (0.25 * stddev(&surround)).min(8.);
            if limit < 2. {
                continue;
            }
            costs.clear();
            for &pos in &close {
                let error = sum_by(192, |i| (sample(pos, rim[i]) - surround[i]).powi(2)) / 192.;
                if error <= limit * limit {
                    costs.push((error, pos));
                }
            }
            let Some(locations) = choose_peers(&mut costs) else {
                continue;
            };
            let peers =
                locations.map(|p| std::array::from_fn(|j| sample(p, (j as i32 / 8, j as i32 % 8))));
            let mean: Block =
                std::array::from_fn(|j| (peers[0][j] + peers[1][j] + peers[2][j]) / 3.);
            let bias = mse(&self.pix[g], &mean);
            let spread = sum_by(192, |j| (peers[j / 64][j % 64] - mean[j % 64]).powi(2)) / 192.;
            if bias >= (2. * spread).max(4.) {
                sites.push(Site {
                    discrepancy: bias - spread,
                    g,
                    peers,
                    patches: [center, locations[0], locations[1], locations[2]],
                });
            }
        }
        sites
    }

    fn translated_vote(
        &self,
        site: &Site,
        edits: &[(usize, u8)],
        coefficients: &[Block],
    ) -> Option<(Cand, bool)> {
        let g = site.g;
        let mut blocks = Vec::with_capacity(1 + edits.len());
        blocks.push(self.pix[g]);
        blocks.extend(coefficients.iter().map(|row| idct_block(row, &self.qt[0])));
        let errors: Vec<[f32; 3]> = blocks
            .iter()
            .map(|b| std::array::from_fn(|k| mse(&site.peers[k], b).sqrt()))
            .collect();
        let rms: Vec<_> = errors.iter().map(|e| mean32(e)).collect();
        let order = argsort32(&rms);
        let (i, j) = (order[0], order[1]);
        if i == 0 || rms[0] - rms[i] < 0.75 || rms[j] - rms[i] < 0.5 {
            return None;
        }
        let gains: [f32; 3] = std::array::from_fn(|k| errors[0][k] - errors[i][k]);
        for k in 0..3 {
            if gains[k] < 0.1 || !unique_minimum(blocks.len(), i, |j| errors[j][k]) {
                return None;
            }
        }
        let median: Block = std::array::from_fn(|j| {
            let [a, b, c] = site.peers.each_ref().map(|row| row[j]);
            a.min(b).max(a.max(b).min(c))
        });
        if !unique_minimum(blocks.len(), i, |k| {
            sum_by(64, |j| (blocks[k][j] - median[j]).abs())
        }) {
            return None;
        }

        let (cost, _, joint) = self.local_costs(g, &blocks[1..]);
        let gain: [f32; 4] = std::array::from_fn(|k| cost[0][k] - cost[i][k]);
        if sum32(&gain) < 2. || joint[0] - joint[i] < 2. || gain.iter().any(|&x| x < -0.5) {
            return None;
        }
        let (before, after) = (clip_norm(&blocks[0]), clip_norm(&blocks[i]));
        if after > before
            || self.profile_recurs(g)
            || sample_conflicts(&blocks[i..=i], &self.qt[0])[0]
        {
            return None;
        }
        let strict = unique_minimum(blocks.len(), i, |j| joint[j])
            && unique_minimum(blocks.len(), i, |j| block_variation(&blocks[j]));
        if !strict
            && (gain.iter().any(|&x| x <= 0.) || gains.iter().any(|&x| x < 1.) || after >= before)
        {
            return None;
        }
        let m = (g / self.ns) as i64;
        let (rb, bit) = edits[i - 1];
        let mut c = self.eval_flip(rb, bit, (m, m + 1));
        if c.status != Status::Valid
            || c.g_sync != Some(g as i64 + 1)
            || c.shift != 0
            || c.any_delta()
        {
            return None;
        }
        c.score = Some(-(rms[0] - rms[i]) as f64);
        c.why = "three translated copies agree on a local coding error".into();
        Some((c, strict))
    }

    pub(crate) fn translated_edit(&self) -> (Option<Cand>, i64) {
        let mut sites = self.translated_regions();
        sites.sort_by(|a, b| b.discrepancy.total_cmp(&a.discrepancy));
        if sites.is_empty() || (sites.len() > 96 && sites[95].discrepancy == sites[96].discrepancy)
        {
            return (None, 0);
        }
        let raw = self.raw_index();
        let mut proposals = Vec::new();
        let mut tries = 0;
        for site in sites.iter().take(96) {
            let g = site.g;
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            if tries + (self.d.blk_pos[g + 1] - self.d.blk_pos[g]) > self.max_tries.min(32768) {
                return (None, tries);
            }
            let (edits, coefficients, n) = self.local_options(g, &raw);
            tries += n;
            if edits.len() < 2 {
                continue;
            }
            if let Some((c, strict)) = self.translated_vote(site, &edits, &coefficients) {
                proposals.push((c, strict, site.patches));
                if proposals.len() > 2 {
                    return (None, tries);
                }
            }
        }
        if proposals.len() == 2 {
            let (b, strong_b, pb) = proposals.pop().unwrap();
            let (a, strong_a, pa) = proposals.pop().unwrap();
            if (!strong_a && !strong_b) || pa.iter().any(|&p| pb.iter().any(|&q| !separated(p, q)))
            {
                return (None, tries);
            }
            if strong_a == strong_b && a.score == b.score {
                return (None, tries);
            }
            let take_a = if strong_a != strong_b {
                strong_a
            } else {
                a.sc() < b.sc()
            };
            return (Some(if take_a { a } else { b }), tries);
        }
        (proposals.pop().map(|p| p.0), tries)
    }
}

fn unique_minimum(n: usize, i: usize, value: impl Fn(usize) -> f32) -> bool {
    let best = value(i);
    (0..n).all(|j| j == i || value(j) > best)
}
