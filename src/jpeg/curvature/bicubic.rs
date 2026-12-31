use super::{add, dot, Axis, Grid, Omit};
use crate::jpeg::{
    bit_consensus, byte_evidence, byte_repair, driver::Verified, edit_vote, motifs, scan::Block,
    Repairer,
};

type Flip = (usize, u8);
type Pair = [usize; 2];
const N: usize = 128;
const VARIANCE_TOLERANCE: f64 = 1e-8;

fn strips(r: &Repairer, c: &[Block], sites: Pair, vertical: bool) -> Option<Axis> {
    let geo = r.geo();
    let (length, n, across, along, k) = if vertical {
        (geo.y, geo.mcux, 1, geo.mcux, 8)
    } else {
        (geo.x, geo.mcuy, geo.mcux, 1, 1)
    };
    let mut lines = Vec::new();
    for i in 0..n {
        if sites.iter().any(|g| g / across % n == i) {
            continue;
        }
        let line = (0..8 * length.div_ceil(8))
            .map(|j| {
                let m = i * across + j / 8 * along;
                let f = j % 8 * k;
                f64::from(c[m][f] * r.qt[0][f])
            })
            .collect();
        lines.push(line);
        lines.resize_with(lines.len() + 7, Vec::new);
    }
    Axis::infer(length, &lines, false, 0, None)
}

fn moments(cols: &[Vec<f64>]) -> Vec<[f64; 8]> {
    let mut values = Vec::new();
    for a in cols {
        for b in cols {
            let mut x = [0.; 8];
            for (i, (t, v)) in a.iter().zip(b).enumerate() {
                x[i % 8] += t * v;
            }
            values.push(x);
        }
    }
    values
}

struct Prediction {
    mean: [f64; N],
    variance: [f64; N],
    precision: Vec<[f64; N]>,
}

struct Factor {
    rows: Vec<Vec<f64>>,
    order: Vec<usize>,
}

impl Factor {
    fn new(mut rows: Vec<Vec<f64>>) -> Option<Self> {
        let n = rows.len();
        let mut order: Vec<_> = (0..n).collect();
        for i in 0..n {
            let p = (i..n).max_by(|&a, &b| rows[a][i].abs().total_cmp(&rows[b][i].abs()))?;
            rows.swap(i, p);
            order.swap(i, p);
            let (head, tail) = rows.split_at_mut(i + 1);
            let d = head[i][i];
            if !d.is_finite() || d == 0. {
                return None;
            }
            let pivot = &mut head[i][i + 1..];
            for x in pivot.iter_mut() {
                *x /= d;
            }
            for row in tail {
                let scale = -row[i];
                add(&mut row[i + 1..], pivot, scale);
            }
        }
        Some(Self { rows, order })
    }

    fn solve<const M: usize>(&self, rhs: &[[f64; M]]) -> Option<Vec<[f64; M]>> {
        let mut b: Vec<_> = self.order.iter().map(|&i| rhs[i]).collect();
        for (i, row) in self.rows.iter().enumerate() {
            let (head, tail) = b.split_at_mut(i + 1);
            for x in &mut head[i] {
                *x /= row[i];
            }
            for (dst, a) in tail.iter_mut().zip(&self.rows[i + 1..]) {
                add(dst, &head[i], -a[i]);
            }
        }
        for (i, row) in self.rows.iter().enumerate().rev() {
            let (head, tail) = b.split_at_mut(i + 1);
            for (src, &v) in tail.iter().zip(&row[i + 1..]) {
                add(&mut head[i], src, -v);
            }
        }
        b.iter().flatten().all(|x| x.is_finite()).then_some(b)
    }
}

fn fit(
    x: &[Vec<f64>],
    y: &[Vec<f64>],
    c: &[Block],
    q: &Block,
    sites: Pair,
    noise: f64,
    plausible: impl FnOnce(&[f64; N], &[f64; 64]) -> bool,
) -> Option<Prediction> {
    let (nx, ny) = (x.len(), y.len());
    let size = nx * ny;
    if size > 224 {
        return None;
    }
    let stride = x.first()?.len() / 8;
    let var = q.map(|v| f64::from(v).powi(2) / 12. + noise * noise);
    let mx = moments(x);
    let my = moments(y);
    let mut scaled = vec![[0.; 8]; mx.len()];
    for (a, b) in scaled.iter_mut().zip(mx) {
        for v in 0..8 {
            for u in 0..8 {
                a[v] += b[u] / var[v * 8 + u];
            }
        }
    }
    let mut gram = vec![vec![0.; size]; size];
    for i in 0..size {
        for j in 0..=i {
            gram[i][j] = dot(&scaled[(i % nx) * nx + j % nx], &my[(i / nx) * ny + j / nx]);
        }
    }
    let mut rhs = vec![[0.; N]; size];
    let mut data = vec![[0.]; size];
    let mut held = vec![vec![0.; size]; N];
    for (g, block) in c.iter().enumerate() {
        let missing = sites.iter().position(|&m| m == g);
        for k in 0..64 {
            if block[k] == 0. && missing.is_none() {
                continue;
            }
            let i = (g % stride) * 8 + k % 8;
            let j = (g / stride) * 8 + k / 8;
            if let Some(part) = missing {
                let z = part * 64 + k;
                for d in 0..size {
                    let v = x[d % nx][i] * y[d / nx][j];
                    held[z][d] = v;
                    rhs[d][z] = v;
                    add(&mut gram[d][..=d], &held[z][..=d], -v / var[k]);
                }
            } else {
                let value = f64::from(block[k] * q[k]) / var[k];
                for (v, column) in y.iter().enumerate() {
                    let w = column[j] * value;
                    for u in 0..nx {
                        data[v * nx + u][0] += w * x[u][i];
                    }
                }
            }
        }
    }
    for i in 0..size {
        for j in 0..i {
            gram[j][i] = gram[i][j];
        }
    }
    let factors = Factor::new(gram)?;
    let model = factors.solve(&data)?;
    let mean = std::array::from_fn(|i| dot(&held[i], model.as_flattened()));
    if !mean.iter().all(|v| v.is_finite()) || !plausible(&mean, &var) {
        return None;
    }
    let sol = factors.solve(&rhs)?;
    let mut cov = vec![vec![0.; N]; N];
    let mut identity = vec![[0.; N]; N];
    for i in 0..N {
        for (row, &w) in sol.iter().zip(&held[i]) {
            add(&mut cov[i][..=i], &row[..=i], w);
        }
        cov[i][i] += var[i % 64];
        if cov[i][i] < var[i % 64] - VARIANCE_TOLERANCE || cov[i][i] > 100. * var[i % 64] {
            return None;
        }
        for j in 0..i {
            cov[j][i] = cov[i][j];
        }
        identity[i][i] = 1.;
    }
    let variance = std::array::from_fn(|i| cov[i][i]);
    let precision = Factor::new(cov.clone())?.solve(&identity)?;
    for i in 0..N {
        let mut check = [0.; N];
        for (&w, row) in precision[i].iter().zip(&cov) {
            add(&mut check, row, w);
        }
        check[i] -= 1.;
        if precision[i][i] <= 0. || check.iter().any(|v| !v.is_finite() || v.abs() > 1e-7) {
            return None;
        }
    }
    Some(Prediction {
        mean,
        variance,
        precision,
    })
}

struct Reading {
    flip: Option<Flip>,
    block: Block,
    delta: Vec<(usize, f64)>,
}

fn options(
    r: &Repairer,
    c: &[Block],
    g: usize,
    part: usize,
    tries: &mut i64,
) -> Option<Vec<Reading>> {
    let bits = r.ac_block_stop(g) - r.d.blk_pos[g];
    if !(1..=320).contains(&bits) || tries.checked_add(bits)? > r.max_tries {
        return None;
    }
    let (edits, blocks, cost) = r.aligned_ac_options(g, r.raw_index());
    *tries += cost;
    if edits.len() > 144 || edits.len() != blocks.len() {
        return None;
    }
    let mut choices = vec![Reading {
        flip: None,
        block: c[g],
        delta: Vec::new(),
    }];
    for (flip, b) in edits.into_iter().zip(blocks) {
        let delta = (0..64)
            .filter(|&k| b[k] != c[g][k])
            .map(|k| (part * 64 + k, f64::from((b[k] - c[g][k]) * r.qt[0][k])))
            .collect();
        choices.push(Reading {
            flip: Some(flip),
            block: b,
            delta,
        });
    }
    Some(choices)
}

fn sign(old: &Block, p: &Reading) -> Option<usize> {
    let &[(index, _)] = p.delta.as_slice() else {
        return None;
    };
    let k = index % 64;
    (k % 8 + k / 8 >= 2 && old[k].abs() == 1. && p.block[k] == -old[k]).then_some(index)
}

fn scores(f: &Prediction, observed: &[f64; N], options: &[Vec<Reading>; 2]) -> Vec<f64> {
    let residual: [f64; N] = std::array::from_fn(|i| observed[i] - f.mean[i]);
    let grad: Vec<_> = f.precision.iter().map(|row| dot(row, &residual)).collect();
    let change = |a: &Reading| {
        a.delta
            .iter()
            .map(|&(i, u)| {
                u * (2. * grad[i]
                    + a.delta
                        .iter()
                        .map(|&(j, v)| f.precision[i][j] * v)
                        .sum::<f64>())
            })
            .sum::<f64>()
    };
    let right: Vec<_> = options[1].iter().map(change).collect();
    let mut values = Vec::with_capacity(right.len() * options[0].len());
    for a in &options[0] {
        let left = change(a);
        let mut cross = [0.; N];
        for &(i, u) in &a.delta {
            for j in 64..N {
                cross[j] += 2. * u * f.precision[i][j];
            }
        }
        for (b, &v) in options[1].iter().zip(&right) {
            values.push(left + v + b.delta.iter().map(|&(j, z)| cross[j] * z).sum::<f64>());
        }
    }
    values
}

fn discrepancy(actual: f64, forecast: f64, sigma: f64) -> bool {
    actual * forecast < 0.
        && forecast.abs() > 0.5 * actual.abs()
        && (forecast - actual).abs() > 2.25 * sigma
}

fn supports(f: &Prediction, k: usize, observed: &[f64; N]) -> bool {
    let (actual, forecast, sigma) = (observed[k], f.mean[k], f.variance[k].sqrt());
    discrepancy(actual, forecast, sigma) && (forecast + actual).abs() < 2. * sigma
}

pub(in crate::jpeg) fn pair(r: &mut Repairer, tries: &mut i64) -> Option<Verified> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || r.ns != 1
        || geo.ncomp != 1
        || r.d.iv.len() != 1
        || !(48..=112).contains(&geo.x)
        || !(48..=112).contains(&geo.y)
        || !(64..=144).contains(&r.d.n)
        || r.data.len() > 512 << 10
        || r.d.buf.len() > 8192
        || r.d.ac.len() < 6 * r.d.n
        || r.d.ac.len() > 32 * r.d.n
        || *tries >= r.max_tries
        || [0, 1, 2, 8, 9, 16].iter().any(|&k| r.qt[0][k] > 2.)
        || !r.qt[0].iter().all(|&q| (1.0..=255.).contains(&q))
    {
        return None;
    }
    let c = r.d.coef_array();
    let q = &r.qt[0];
    let mut low = 0.;
    let mut high = 0.;
    for b in &c {
        for k in 1..64 {
            let e = f64::from(b[k] * q[k]).powi(2);
            if k % 8 + k / 8 >= 5 {
                high += e;
            } else {
                low += e;
            }
        }
    }
    if low < 512. * r.d.n as f64 || high * 20. > low || edit_vote::consistency(r) != Some(true) {
        return None;
    }
    let grid = Grid::new(r, &c, Omit::None)?;
    let mut suspicious = (0..c.len())
        .filter(|&g| g % geo.mcux < geo.x / 8 && g / geo.mcux < geo.y / 8 && grid.suspect(g, q));
    let sites = [suspicious.next()?, suspicious.next()?];
    if suspicious.next().is_some()
        || sites[0] / geo.mcux == sites[1] / geo.mcux
        || sites[0] % geo.mcux == sites[1] % geo.mcux
    {
        return None;
    }
    let x = strips(r, &c, sites, false)?;
    let y = strips(r, &c, sites, true)?;
    if x.cols.len() != grid.x.cols.len()
        || y.cols.len() != grid.y.cols.len()
        || x.cols.len() * y.cols.len() > 224
        || motifs::encode(r, &c)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    let observed = std::array::from_fn(|i| f64::from(c[sites[i / 64]][i % 64] * q[i % 64]));
    r.blkpos_init();
    let options = [
        options(r, &c, sites[0], 0, tries)?,
        options(r, &c, sites[1], 1, tries)?,
    ];
    let signs = [0usize, 1].map(|i| {
        options[i]
            .iter()
            .filter_map(|reading| sign(&c[sites[i]], reading))
            .collect::<Vec<_>>()
    });
    if signs.iter().any(Vec::is_empty) {
        return None;
    }
    let count = options[0].len() * options[1].len();
    if count > 16384 || tries.checked_add(count as i64)? > r.max_tries {
        return None;
    }
    *tries += count as i64;
    let read = |i: usize| {
        [
            &options[0][i / options[1].len()],
            &options[1][i % options[1].len()],
        ]
    };
    let mut winner = None;
    let mut gaps = vec![(f64::INFINITY, 0f64); count];
    for noise in [1., 0.3] {
        let f = fit(&x.cols, &y.cols, &c, &r.qt[0], sites, noise, |mean, var| {
            signs.iter().all(|modes| {
                modes.iter().any(|&k| {
                    discrepancy(
                        observed[k],
                        mean[k],
                        (var[k % 64] - VARIANCE_TOLERANCE).sqrt(),
                    )
                })
            })
        })?;
        let costs = scores(&f, &observed, &options);
        let i = (0..count).min_by(|&i, &j| costs[i].total_cmp(&costs[j]))?;
        if !costs[i].is_finite() || costs[i] > -10. || winner.replace(i).is_some_and(|v| v != i) {
            return None;
        }
        for (slot, a) in read(i).into_iter().enumerate() {
            let k = sign(&c[sites[slot]], a)?;
            if !supports(&f, k, &observed) {
                return None;
            }
        }
        for (j, v) in costs.iter().enumerate() {
            if j == i {
                continue;
            }
            let gap = v - costs[i];
            if !gap.is_finite()
                || gap < 1.
                || (read(j).iter().any(|a| a.flip.is_none()) && gap < 4.)
            {
                return None;
            }
            gaps[j] = (gaps[j].0.min(gap), gaps[j].1.max(gap));
        }
    }
    let i = winner?;
    let mut checks = 8usize;
    for (j, &(low, high)) in gaps.iter().enumerate() {
        if i == j || low >= 4. {
            continue;
        }
        if high >= 4.
            && read(j).iter().all(|p| {
                p.flip.is_some_and(|(at, k)| {
                    bit_consensus::amplitudes(r, at).is_some_and(|v| v & (128 >> k) != 0)
                })
            })
        {
            continue;
        }
        checks = checks.checked_sub(1)?;
        if *tries >= r.max_tries {
            return None;
        }
        *tries += 1;
        let mut bytes = r.data.as_ref().clone();
        for reading in read(j) {
            let (at, b) = reading.flip?;
            bytes[at] ^= 128 >> b;
        }
        let rival = Repairer::from_shared(bytes, r.sh.clone(), false);
        if byte_repair::complete(&rival) && edit_vote::consistency(&rival) != Some(false) {
            return None;
        }
    }
    if *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let mut bytes = r.data.as_ref().clone();
    let mut expected = c;
    let mut flips = Vec::new();
    for (a, &g) in read(i).into_iter().zip(&sites) {
        let (at, b) = a.flip?;
        let mask = 128 >> b;
        if bytes[at] == 255
            || bytes[at] ^ mask == 255
            || bit_consensus::amplitudes(r, at)? & mask == 0
        {
            return None;
        }
        bytes[at] ^= mask;
        expected[g] = a.block;
        flips.push((at, b));
    }
    if flips[0].0 == flips[1].0 || motifs::encode(r, &expected)? != bytes {
        return None;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.dc != r.d.dc
        || fixed.d.coef_array() != expected
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) != Some(true)
        || byte_evidence::score(&fixed).is_none()
    {
        return None;
    }
    Some(Verified {
        bytes,
        flips,
        why: "two estimates from the surrounding surface agree on separate AC sign changes",
    })
}
