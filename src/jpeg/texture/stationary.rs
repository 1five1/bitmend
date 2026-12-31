use super::*;
const RIDGE: f64 = 0.05;

fn sample(interior: &[usize], limit: usize) -> Vec<usize> {
    let n = interior.len().min(limit);
    let step = (interior.len() - 1) as f64 / (n - 1) as f64;
    (0..n)
        .map(|i| {
            if i + 1 == n {
                interior[interior.len() - 1]
            } else {
                interior[(i as f64 * step) as usize]
            }
        })
        .collect()
}

fn percentile(spread: &[f32], p: f64) -> f64 {
    let t = (spread.len() - 1) as f64 * p;
    let i = t.floor() as usize;
    f64::from(spread[i]) + (t - i as f64) * f64::from(spread[i + 1] - spread[i])
}

struct Matrix {
    n: usize,
    data: Vec<f64>,
}
impl Matrix {
    fn zeros(rows: usize, n: usize) -> Self {
        Self {
            n,
            data: vec![0.; rows * n],
        }
    }
    fn rows(&self) -> usize {
        self.data.len() / self.n
    }
    fn row(&self, j: usize) -> &[f64] {
        &self.data[j * self.n..(j + 1) * self.n]
    }
    fn row_mut(&mut self, j: usize) -> &mut [f64] {
        &mut self.data[j * self.n..(j + 1) * self.n]
    }
    fn product(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.; self.n];
        for (row, &s) in self.data.chunks_exact(self.n).zip(x) {
            for (v, &a) in y.iter_mut().zip(row) {
                *v += a * s;
            }
        }
        y
    }
    fn gram(&self) -> Self {
        let n = self.n;
        let mut m = Self::zeros(n, n);
        for x in self.data.chunks_exact(n) {
            for (i, row) in m.data.chunks_exact_mut(n).enumerate() {
                let s = x[i];
                for (a, &b) in row[..=i].iter_mut().zip(x) {
                    *a += s * b;
                }
            }
        }
        for i in 0..n {
            m.data[i * n + i] += RIDGE * self.rows() as f64;
            for j in 0..i {
                m.data[j * n + i] = m.data[i * n + j];
            }
        }
        m
    }

    fn solve(&mut self, rhs: &mut Self) -> Option<()> {
        let n = self.n;
        for i in 0..n {
            for j in 0..=i {
                let mut e = self.data[i * n + j];
                for k in 0..j {
                    e -= self.data[i * n + k] * self.data[j * n + k];
                }
                self.data[i * n + j] = if i == j {
                    if e <= 0. || !e.is_finite() {
                        return None;
                    }
                    e.sqrt()
                } else {
                    e / self.data[j * n + j]
                };
            }
        }
        for i in 0..n {
            let (before, tail) = rhs.data.split_at_mut(i * rhs.n);
            let row = &mut tail[..rhs.n];
            for (j, r) in before.chunks_exact(rhs.n).enumerate() {
                let scale = self.data[i * n + j];
                for (x, &v) in row.iter_mut().zip(r) {
                    *x -= scale * v;
                }
            }
            for x in row {
                *x /= self.data[i * n + i];
            }
        }
        for i in (0..n).rev() {
            let (before, after) = rhs.data.split_at_mut((i + 1) * rhs.n);
            let row = &mut before[i * rhs.n..];
            for (k, r) in after.chunks_exact(rhs.n).enumerate() {
                let scale = self.data[(i + 1 + k) * n + i];
                for (x, &v) in row.iter_mut().zip(r) {
                    *x -= scale * v;
                }
            }
            for x in row {
                *x /= self.data[i * n + i];
            }
        }
        Some(())
    }

    fn precision(&self) -> Option<Self> {
        let mut precision = Self::zeros(self.n, self.n);
        for k in 0..self.n {
            precision.data[k * self.n + k] = self.rows() as f64;
        }
        self.gram().solve(&mut precision)?;
        Some(precision)
    }
    fn energy(&self, row: &[f64]) -> f64 {
        self.product(row).iter().zip(row).map(|(a, b)| a * b).sum()
    }
}

fn fit(x: &Matrix, y: &Matrix, rows: &[usize]) -> Option<(Matrix, Matrix, Matrix)> {
    let mut model = Matrix::zeros(x.n, y.n);
    for (j, &r) in rows.iter().enumerate() {
        let observed = y.row(r);
        for (row, &s) in model.data.chunks_exact_mut(y.n).zip(x.row(j)) {
            for (a, &b) in row.iter_mut().zip(observed) {
                *a += b * s;
            }
        }
    }
    x.gram().solve(&mut model)?;
    let mut error = Matrix::zeros(rows.len(), y.n);
    for (j, &r) in rows.iter().enumerate() {
        let prediction = model.product(x.row(j));
        for ((e, &v), p) in error.row_mut(j).iter_mut().zip(y.row(r)).zip(prediction) {
            *e = v - p;
        }
    }
    let inv = error.precision()?;
    Some((model, error, inv))
}

impl Repairer {
    pub(crate) fn stationary_edit(&self, previous: &[usize]) -> Choice {
        let grid = Grid::luma(self);
        let interior: Vec<_> = grid.inner().collect();
        if interior.len() < 2048 {
            return (None, 0);
        }
        let mut spread: Vec<_> = sample(&interior, 2048)
            .iter()
            .map(|&i| var(&self.pix[grid.ids[i]]).sqrt())
            .collect();
        spread.sort_by(f32::total_cmp);
        let median = percentile(&spread, 0.5);
        if median < 2.
            || percentile(&spread, 0.1) < 0.6 * median
            || percentile(&spread, 0.9) > 1.6 * median
        {
            return (None, 0);
        }
        let ids = sample(&interior, 8192);
        let n = ids.len();
        let dense: Vec<_> = ids
            .iter()
            .map(|&j| self.d.coef_block(grid.ids[j]))
            .collect();
        let mean: [f64; 64] = from_fn(|k| sum_by(n, |i| f64::from(dense[i][k])) / n as f64);
        let scale: [f64; 64] = from_fn(|k| {
            (sum_by(n, |i| (f64::from(dense[i][k]) - mean[k]).powi(2)) / n as f64)
                .sqrt()
                .max(0.15)
        });
        let standardize =
            |b: &Block| from_fn::<_, 64, _>(|k| (f64::from(b[k]) - mean[k]) / scale[k]);
        let mut y = Matrix::zeros(n, 63);
        for (j, b) in dense.iter().enumerate() {
            y.row_mut(j).copy_from_slice(&standardize(b)[1..]);
        }
        let features = |rows: &[usize], neighbors: usize| {
            let mut x = Matrix::zeros(rows.len(), 64 * neighbors);
            for (i, &r) in rows.iter().enumerate() {
                let j = ids[r];
                let [a, b, c, d] = grid.neighbors(j);
                for (slot, id) in
                    x.row_mut(i)
                        .chunks_exact_mut(64)
                        .zip([a, b, c, d, a - 1, a + 1, b - 1, b + 1])
                {
                    slot.copy_from_slice(&standardize(&self.d.coef_block(grid.ids[id])));
                }
            }
            x
        };
        let rows: Vec<_> = (0..n).collect();
        let Some(base) = y.precision() else {
            return (None, 0);
        };
        let Some((_, error, inv)) = fit(&features(&rows, 4), &y, &rows) else {
            return (None, 0);
        };
        let mse = error.data.iter().map(|x| x * x).sum::<f64>() / error.data.len() as f64;
        if mse <= 0.15 || mse >= 0.8 {
            return (None, 0);
        }
        let anomaly: Vec<_> = (0..n)
            .map(|j| inv.energy(error.row(j)) - base.energy(y.row(j)))
            .collect();
        let order = argsort64(&anomaly);
        let j = order[n - 1];
        if anomaly[j] < 25. || anomaly[j] - anomaly[order[n - 2]] < 2. {
            return (None, 0);
        }
        let g = grid.ids[ids[j]];
        if g + 1 >= self.iv_end_block(g) {
            return (None, 0);
        }
        let m = (g / self.ns) as i64;
        let Some((lo, hi)) = self.raw_range(m, m + 1) else {
            return (None, 0);
        };
        if previous.iter().any(|&b| lo <= b && b < hi) {
            return (None, 0);
        }
        let (pool, coef, tries) = self.local_options(g, &self.raw_index());
        if pool.len() < 2 {
            return (None, tries);
        }
        let trials: Vec<_> = std::iter::once(y.row(j).to_vec())
            .chain(coef.iter().map(|b| standardize(b)[1..].to_vec()))
            .collect();
        let assess = |pred: &[f64], matrix: &Matrix| -> Option<usize> {
            let scores: Vec<_> = trials
                .iter()
                .map(|t| matrix.energy(&t.iter().zip(pred).map(|(a, b)| a - b).collect::<Vec<_>>()))
                .collect();
            let ranking = argsort64(&scores);
            let i = ranking[0];
            if i == 0 || scores[0] - scores[i] < 20. || scores[ranking[1]] - scores[i] < 10. {
                return None;
            }
            if std::ptr::eq(matrix, &inv) && scores[i] - base.energy(&trials[i]) > anomaly[j] / 3. {
                return None;
            }
            Some(i)
        };
        let prediction: Vec<_> = y
            .row(j)
            .iter()
            .zip(error.row(j))
            .map(|(a, b)| a - b)
            .collect();
        let Some(i) = assess(&prediction, &inv) else {
            return (None, tries);
        };
        let half = grid.h / 2;
        for top in [true, false] {
            let rows: Vec<_> = (0..n)
                .filter(|&r| {
                    let y = ids[r] / grid.w;
                    y.abs_diff(ids[j] / grid.w) > 1 && if top { y + 1 < half } else { y > half }
                })
                .collect();
            if rows.len() < 1024 {
                return (None, tries);
            }
            let Some((model, _, precision)) = fit(&features(&rows, 8), &y, &rows) else {
                return (None, tries);
            };
            if assess(&model.product(features(&[j], 8).row(0)), &precision) != Some(i) {
                return (None, tries);
            }
        }
        if group_count(&coef[i - 1], &dense[j]) < 8
            || self.texture_conflict(&idct_block(&coef[i - 1], &self.qt[0]))
        {
            return (None, tries);
        }
        let mut pick = self.texture_cand(
            g,
            pool[i - 1],
            anomaly[j] as f32,
            "restores the spectrum predicted by surrounding texture",
        );
        if let Some(c) = &mut pick {
            c.score = Some(-anomaly[j]);
        }
        (pick, tries)
    }
}
