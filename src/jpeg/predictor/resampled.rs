use super::super::{resize::residual_basis, translated::rfft};
use super::*;
use std::f64::consts::PI;

impl Repairer {
    pub(crate) fn resize_ratio(&self, vertical: bool) -> Option<f64> {
        let geo = self.geo();
        let (bw, bh) = (geo.bw[0], geo.bh[0]);
        if bw.min(bh) < 5 {
            return None;
        }
        let (length, height) = if vertical { (geo.y, bw * 8) } else { (geo.x, bh * 8) };
        let length = length.min(if vertical { bh } else { bw } * 8);
        if length < 4 {
            return None;
        }
        let rows = height.min(256);
        let (h, v) = geo.hv[0];
        let mut line = vec![0f32; length];
        let mut sharp = vec![0f32; length - 3];
        let step = (height - 1) as f64 / (rows - 1) as f64;
        for i in 0..rows {
            let r = if i == rows - 1 {
                height - 1
            } else {
                (i as f64 * step) as usize
            };
            for (j, dst) in line.chunks_mut(8).enumerate() {
                let (x, y) = if vertical { (r / 8, j) } else { (j, r / 8) };
                let g = (y / v * geo.mcux + x / h) * self.ns + y % v * h + x % h;
                let block = &self.pix[g];
                for (a, x) in dst.iter_mut().enumerate() {
                    *x = if vertical {
                        block[a * 8 + r % 8]
                    } else {
                        block[r % 8 * 8 + a]
                    };
                }
            }
            for (out, t) in sharp.iter_mut().zip(line.windows(4)) {
                let (a, b, c) = (t[1] - t[0], t[2] - t[1], t[3] - t[2]);
                *out += super::super::local::log1pf(((c - b) - (b - a)).abs());
            }
        }
        for s in &mut sharp {
            *s /= rows as f32;
        }
        let fft = rfft(&sharp, length);
        let mut spectrum: Vec<_> = fft.iter().map(|&(re, im)| re.hypot(im)).collect();
        spectrum[..length / 10].fill(0.);
        for k in 1..4 {
            spectrum[((k * length) as f64 / 8.).round_ties_even() as usize] = 0.;
        }
        *spectrum.last_mut()? = 0.;
        let peak = argmax32(&spectrum);
        let fraction = peak as f64 / length as f64;
        if spectrum[peak] <= 12. * median32(&spectrum) || fraction <= 0.2 || fraction >= 0.48 {
            return None;
        }
        let (sin, cos) = (4. * PI * fraction).sin_cos();
        let (re, im) = fft[peak];
        let aligned = re as f64 * cos + im as f64 * sin;
        (aligned >= 0.9 * spectrum[peak] as f64).then_some(1. - fraction)
    }
}

fn sinc(x: f64) -> f64 {
    if x == 0. {
        1.
    } else {
        (PI * x).sin() / (PI * x)
    }
}

fn centered_residual(scale: f64) -> Vec<Vec<f64>> {
    let mut cols = vec![vec![0.; 32]; 40];
    for i in 0..32 {
        let x = (i as f64 - 15.5) * scale;
        let mut row = [0.; 40];
        for (j, w) in row.iter_mut().enumerate() {
            let d = x - (j as f64 - 19.5);
            if d.abs() < 3. {
                *w = sinc(d) * sinc(d / 3.);
            }
        }
        let total = sum64(&row);
        for (col, val) in cols.iter_mut().zip(row) {
            col[i] = val / total;
        }
    }
    cols.retain(|a| a.iter().map(|x| x * x).sum::<f64>().sqrt() > 0.05);
    residual_basis(&cols, 32)
}

impl Repairer {
    fn resize_boundary_votes(&self, ratio: [f64; 2], change: f64, starts: &[usize]) -> Vec<[f64; 2]> {
        let (bw, bh, grid) = self.comp_grid(0);
        let mut gains = vec![[0., 0.]; starts.len()];
        for (axis, scale) in ratio.into_iter().enumerate() {
            let residual = centered_residual(scale);
            if residual.is_empty() {
                continue;
            }
            let (h, w) = if axis == 0 { (bh, bw) } else { (bw, bh) };
            let index = |r: usize, c: usize| if axis == 0 { grid[r * bw + c] } else { grid[c * bw + r] };
            let correction: Vec<_> = residual.iter().map(|v| change * sum64(&v[16..])).collect();
            for r in 0..h {
                for c in 0..w.saturating_sub(3) {
                    let a = index(r, c + 1);
                    let b = index(r, c + 2);
                    if a >= *starts.last().unwrap() || b < starts[0] {
                        continue;
                    }
                    let mut line = [0.; 32];
                    for j in 0..4 {
                        let block = &self.pix[index(r, c + j)];
                        for i in 0..8 {
                            let mean = if axis == 0 {
                                (0..8).map(|y| block[y * 8 + i]).sum::<f32>() / 8.
                            } else {
                                mean32(&block[i * 8..(i + 1) * 8])
                            };
                            line[j * 8 + i] = mean as f64;
                        }
                    }
                    let gain = -sum_by(residual.len(), |i| {
                        let before = sum_by(32, |j| line[j] * residual[i][j]);
                        (2. * before + correction[i]) * correction[i]
                    });
                    for (row, &cut) in gains.iter_mut().zip(starts) {
                        if a < cut && b >= cut {
                            row[0] += gain;
                            if gain != 0. {
                                row[1] += gain.signum();
                            }
                        }
                    }
                }
            }
        }
        gains
    }

    pub(crate) fn resize_dc(&mut self) -> Proposal {
        let (w, unit) = (self.geo().mcux, self.qdc[0] as f64);
        if self.sh.hdr.ri != 0 || !self.d.valid || w < 32 || self.d.n < 3 * w || !(unit > 0. && unit < 1.) {
            return (None, 0);
        }
        let ids: Vec<_> = (0..self.d.dc.len()).filter(|&g| self.geo().blk_comp[g] == 0).collect();
        let bad: Vec<_> = ids
            .iter()
            .copied()
            .filter(|&g| !within_mean(self.d.dc[g], self.qdc[0]))
            .collect();
        if bad.len() < 8 {
            return (None, 0);
        }
        let shift = -self.d.dc[bad[0]].signum();
        let change = shift as f64 * unit;
        if bad.iter().any(|&g| !within_mean(self.d.dc[g] + shift, self.qdc[0])) {
            return (None, 0);
        }
        self.predictor_setup();
        let scale = (8 * self.geo().hv[0].0) as f64 * unit;
        let top: Vec<_> = self.tops.as_ref().unwrap()[0].iter().map(|&z| z / scale).collect();
        let mut sums = vec![0.];
        for &t in &top {
            sums.push(sums.last().unwrap() + (t.abs() - (t + shift as f64).abs()));
        }
        let strength: Vec<_> = (0..=top.len() - w).map(|i| sums[i + w] - sums[i]).collect();
        let m = argmax64(&strength);
        if m < w
            || m + w >= self.d.n
            || (m % w).min(w - m % w) < 8
            || strength[m] < 0.1 * w as f64
            || strength
                .iter()
                .enumerate()
                .any(|(i, &x)| i.abs_diff(m) > w && strength[m] < 1.25 * x)
            || (median64(&top[m..m + w]) + shift as f64).abs() > 0.1
        {
            return (None, 0);
        }
        let Some(rx) = self.resize_ratio(false) else {
            return (None, 0);
        };
        let Some(ry) = self.resize_ratio(true) else {
            return (None, 0);
        };
        if (rx - ry).abs() > 0.002 {
            return (None, 0);
        }
        let raw = self.raw_index();
        let (lo, hi) = (m - 9, m + 10);
        let win = self.make_window(None, lo as i64, hi as i64);
        let mut candidates = Vec::new();
        let mut tries = 0;
        for &g in &ids {
            if g < lo * self.ns {
                continue;
            }
            if g > bad[0] || g >= hi * self.ns {
                break;
            }
            let (end, bits) = self.dc_amplitude(g);
            if bits == 0 {
                continue;
            }
            let c = self.dc_flip(&raw, end - 1, win.strip);
            tries += 1;
            if self.pure_dc(&c, g, 0, shift) {
                candidates.push(c);
            }
        }
        if candidates.len() < 2 {
            return (None, tries);
        }
        let starts: Vec<_> = candidates.iter().map(|c| c.g0() as usize).collect();
        let gains = self.resize_boundary_votes([rx, ry], change, &starts);
        let pick = argmax64(&gains.iter().map(|g| g[0]).collect::<Vec<_>>());
        if gains[pick][0] <= 0.
            || gains[pick][1] < 8.
            || gains
                .iter()
                .enumerate()
                .any(|(i, g)| i != pick && gains[pick][1] - g[1] < 4.)
        {
            return (None, tries);
        }
        let mut c = candidates.swap_remove(pick);
        let onset = starts[pick] / self.ns;
        if onset.abs_diff(m) > 1 || onset + w > self.d.n {
            return (None, tries);
        }
        let (a, b) = top[onset..onset + w].split_at(w - onset % w);
        if edge_gain(a, shift as f64) <= 0.
            || edge_gain(b, shift as f64) <= 0.
            || ids
                .iter()
                .any(|&g| g >= starts[pick] && !within_mean(self.d.dc[g] + shift, self.qdc[0]))
        {
            return (None, tries);
        }
        self.score(&mut c, &win, false);
        ((c.sc() < 0.).then_some(c), tries)
    }
}
