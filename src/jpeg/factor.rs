pub(super) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

pub(super) fn add(a: &mut [f64], b: &[f64], scale: f64) {
    for (x, y) in a.iter_mut().zip(b) {
        *x += scale * y;
    }
}

pub(super) struct Factor {
    lower: Vec<f64>,
    n: usize,
}

impl Factor {
    pub(super) fn lower(&self) -> &[f64] {
        &self.lower
    }

    pub(super) fn new(mut lower: Vec<f64>, n: usize) -> Option<Self> {
        if n == 0 || lower.len() != n.checked_mul(n)? {
            return None;
        }
        for i in 0..n {
            let (prefix, rest) = lower.split_at_mut(i * n);
            let row = &mut rest[..n];
            for (j, prev) in prefix.chunks_exact(n).enumerate() {
                row[j] = (row[j] - dot(&row[..j], &prev[..j])) / prev[j];
            }
            let pivot = row[i] - dot(&row[..i], &row[..i]);
            if !pivot.is_finite() || pivot <= 1e-12 {
                return None;
            }
            row[i] = pivot.sqrt();
        }
        Some(Self { lower, n })
    }

    pub(super) fn solve(&self, mut b: Vec<f64>) -> Option<Vec<f64>> {
        if b.len() != self.n {
            return None;
        }
        for (i, row) in self.lower.chunks_exact(self.n).enumerate() {
            b[i] = (b[i] - dot(&row[..i], &b[..i])) / row[i];
        }
        for (i, row) in self.lower.chunks_exact(self.n).enumerate().rev() {
            b[i] /= row[i];
            let scale = -b[i];
            add(&mut b[..i], &row[..i], scale);
        }
        b.iter().all(|v| v.is_finite()).then_some(b)
    }

    pub(super) fn inverse(&self) -> Vec<f64> {
        let n = self.n;
        let mut inv_l = vec![0.; n * n];
        let mut result = vec![0.; n * n];
        for (i, row) in self.lower.chunks_exact(n).enumerate() {
            let (prev, rest) = inv_l.split_at_mut(n * i);
            let t = &mut rest[..=i];
            t[i] = 1.;
            for (j, line) in prev.chunks_exact(n).enumerate() {
                add(&mut t[..=j], &line[..=j], -row[j]);
            }
            for x in t.iter_mut() {
                *x /= row[i];
            }
            for (j, &scale) in t.iter().enumerate() {
                add(&mut result[n * j..=n * j + j], &t[..=j], scale);
            }
        }
        result
    }
}
