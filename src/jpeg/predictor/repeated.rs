use super::*;

impl Repairer {
    pub(crate) fn flat_pair_shift(&mut self) -> Proposal {
        let Some(FlatPeak {
            m,
            si,
            shift,
            tied,
            coverage,
        }) = self.flat_pair_peak()
        else {
            return (None, 0);
        };
        self.predictor_setup();
        let w = self.geo().mcux;
        let (lo, hi) = (
            w.max(m.saturating_sub(16)) as i64,
            (self.d.n - w + 1).min(m + 17) as i64,
        );
        let Some((start, end)) = self.raw_range(lo, hi) else {
            return (None, 0);
        };
        if end - start > 4096 {
            return (None, 0);
        }
        let win = self.make_window(None, lo, hi);
        let tries = 8 * (end - start) as i64;
        let limit = self.pending_blocks.replace(8);
        let mut choices = Vec::new();
        for rb in start..end {
            for bit in 0..8 {
                let c = self.eval_flip(rb, bit, win.strip);
                if c.status == Status::Valid
                    && c.shift == 0
                    && c.delta.as_ref().is_some_and(|d| d[si] == shift)
                    && (1..=8).contains(&c.nrec())
                    && c.g_sync == Some(c.g0() + c.nrec() as i64)
                {
                    choices.push(c);
                    if choices.len() > 128 {
                        self.pending_blocks.set(limit);
                        return (None, tries);
                    }
                }
            }
        }
        self.pending_blocks.set(limit);
        let gains = choices
            .into_iter()
            .map(|mut c| {
                let s = self.gain_pair(&mut c, &win, true);
                (c, s)
            })
            .collect();
        let size = shift as f64 * self.qdc[si] as f64;
        let threshold = 0.25 * (w * 8 * self.geo().hv[si].0) as f64 * size.abs();
        let Some(best) = consensus(gains, threshold, (4. * size.abs()).max(8.), 1.) else {
            return (None, tries);
        };
        if !self.supports_offset(&best, si, false, false) {
            return (None, tries);
        }
        let g = best.g0() as usize;
        let end = best.g_sync.unwrap() as usize;
        let delta = best.delta.as_ref().unwrap();
        for j in end..self.d.dc.len() {
            let k = self.geo().blk_comp[j];
            if !within_mean(self.d.dc[j] + delta[k], self.qdc[k]) {
                return (None, tries);
            }
        }
        let px = self.rec_pixels(&best);
        let ids: Vec<_> = (g..end).collect();
        let old = &self.pix[g..end];
        if sum32(&activity(old)) - sum32(&activity(&px)) > 1. {
            if self.cost_delta(&win, &ids, &px, true, None, false) > -32. {
                return (None, tries);
            }
        } else {
            let onset = g / self.ns;
            if ids.len() != 1
                || !coverage
                || self.predictor_ac(g, end) != best.rec.ra
                || !(m..m + tied).contains(&onset)
                || tied > 3
                || (tied > 1 && !(self.restores_means(&best) && self.onset_evidence(&best, si, size)))
            {
                return (None, tries);
            }
        }
        if self.impossible_blocks(&ids, &px) {
            return (None, tries);
        }
        (Some(best), tries)
    }

    pub(crate) fn plateau_shift(&mut self) -> Proposal {
        let Some(FlatPeak {
            m,
            si,
            shift,
            tied,
            coverage,
        }) = self.flat_pair_peak()
        else {
            return (None, 0);
        };
        let (w, ns) = (self.geo().mcux, self.ns);
        if !(1..=w).contains(&tied) {
            return (None, 0);
        }
        let mut k = bit_length(shift) as usize - 1;
        if 1 << k != shift.abs() {
            k -= 1;
            if (3 << k) - 1 != shift.abs() {
                return (None, 0);
            }
        }
        let lo = w.max(m - w / 2);
        let hi = (self.d.n - w + 1).min(m + w / 2 + tied);
        let (h, v) = self.geo().hv[si];
        if lo >= hi || (hi - lo) * h * v > 4096 {
            return (None, 0);
        }
        self.predictor_setup();
        let raw = self.raw_index();
        let mut tries = 0;
        let mut choices = Vec::new();
        for g in lo * ns..hi * ns {
            if self.geo().blk_comp[g] != si {
                continue;
            }
            let (end, width) = self.dc_amplitude(g);
            let bit = if width == 1 && shift.abs() == 2 { 0 } else { k };
            if bit >= width {
                continue;
            }
            let start = (g / ns) as i64;
            let c = self.dc_flip(&raw, end - 1 - bit, (start, start + 1));
            tries += 1;
            if !self.pure_dc(&c, g, si, shift) {
                continue;
            }
            choices.push(c);
            if choices.len() > 128 {
                return (None, tries);
            }
        }
        if choices.is_empty() {
            return (None, tries);
        }
        let win = self.make_window(None, lo as i64, hi as i64);
        let gains = choices
            .into_iter()
            .map(|mut c| {
                let s = self.gain_pair(&mut c, &win, false);
                (c, s)
            })
            .collect();
        let size = shift as f32 * self.qdc[si];
        let threshold = 0.25 * (w * 8 * h) as f64 * size.abs() as f64;
        let Some(best) = consensus(gains, threshold, 8. * size.abs() as f64, 1.) else {
            return (None, tries);
        };
        let g = best.g0() as usize;
        if best.rec.ra.is_empty()
            || !(m..m + tied).contains(&(g / ns))
            || self.shift_outside(&best)
            || !self.supports_offset(&best, si, false, false)
        {
            return (None, tries);
        }
        let Some((left, above)) = self.incident_blocks(g) else {
            return (None, tries);
        };
        for (side, vertical) in [(left, false), (above, true)] {
            let (jump, slope) = self.incident_edges(side, g, vertical);
            if (median32(&jump) + size).abs() > size.abs() / 2.
                || edge_gain32(&jump, size) < size.abs() / 4.
                || edge_gain32(&slope, size) < size.abs() / 4.
            {
                return (None, tries);
            }
        }
        let Some(conflicts) = self.shifted_conflicts(g, si, size, !coverage) else {
            return (None, tries);
        };
        if !coverage && conflicts < 2 {
            return (None, tries);
        }
        (Some(best), tries)
    }

    fn incident_blocks(&self, g: usize) -> Option<(usize, usize)> {
        let geo = self.geo();
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        if x == 0 || y == 0 {
            return None;
        }
        let (h, v) = geo.hv[geo.blk_comp[g]];
        let left = g - if x % h != 0 { 1 } else { self.ns - h + 1 };
        let above = g - if y % v != 0 {
            h
        } else {
            geo.mcux * self.ns - (v - 1) * h
        };
        Some((left, above))
    }

    fn incident_edges(&self, neighbor: usize, g: usize, vertical: bool) -> ([f32; 8], [f32; 8]) {
        let a = &self.pix[neighbor];
        let b = &self.pix[g];
        let (axis, stride) = if vertical { (1, 8) } else { (8, 1) };
        let jump = std::array::from_fn(|k| b[k * axis] - a[k * axis + 7 * stride]);
        let slope = std::array::from_fn(|k| 1.5 * jump[k] - 0.5 * (b[k * axis + stride] - a[k * axis + 6 * stride]));
        (jump, slope)
    }

    fn shifted_conflicts(&self, g: usize, si: usize, step: f32, count_before: bool) -> Option<usize> {
        let mut count = 0;
        for i in g..self.d.dc.len() {
            if self.geo().blk_comp[i] != si {
                continue;
            }
            let old = &self.pix[i];
            if count_before && outside8(old) && sample_conflicts(std::slice::from_ref(old), &self.qt[si])[0] {
                count += 1;
            }
            let new = old.map(|x| x + step);
            if outside8(&new) && sample_conflicts(&[new], &self.qt[si])[0] {
                return None;
            }
        }
        Some(count)
    }

    pub(crate) fn repeated_dc_shift(&mut self) -> Proposal {
        if !self.d.valid || self.sh.hdr.ri != 0 || self.qt[0].iter().any(|&q| q <= 0.) {
            return (None, 0);
        }
        let geo = self.geo();
        let mut bad = (0..self.pix.len()).filter(|&g| {
            geo.blk_comp[g] == 0 && outside8(&self.pix[g]) && sample_conflicts(&self.pix[g..g + 1], &self.qt[0])[0]
        });
        let Some(g) = bad.next() else {
            return (None, 0);
        };
        if bad.nth(6).is_none() {
            return (None, 0);
        }
        let pattern = self.predictor_ac(g, g + 1);
        if pattern.len() < 2 {
            return (None, 0);
        }
        let (h, v) = if geo.ncomp > 1 { geo.hv[0] } else { (geo.hmax, geo.vmax) };
        let complete = |index: usize| {
            (geo.blk_bx[index] + 1) * 8 * geo.hmax <= geo.x * h && (geo.blk_by[index] + 1) * 8 * geo.vmax <= geo.y * v
        };
        if !complete(g) {
            return (None, 0);
        }
        let same = |ac: &[i64]| ac.len() == pattern.len() && ac.iter().zip(pattern).all(|(x, y)| (x ^ y) & 131071 == 0);
        let (mut before, mut after, mut prior) = (0, 0, None);
        for i in 0..self.d.dc.len() {
            if geo.blk_comp[i] != 0
                || geo.blk_bx[i].abs_diff(geo.blk_bx[g]) > 4
                || geo.blk_by[i].abs_diff(geo.blk_by[g]) > 4
                || !complete(i)
                || !same(self.predictor_ac(i, i + 1))
            {
                continue;
            }
            if i < g {
                let z = self.d.dc[i];
                if prior.is_some_and(|x| x != z) || z == self.d.dc[g] {
                    return (None, 0);
                }
                prior = Some(z);
                before += 1;
            } else if i > g {
                if self.d.dc[i] != self.d.dc[g] {
                    return (None, 0);
                }
                after += 1;
            }
        }
        if before.min(after) < 2 {
            return (None, 0);
        }
        let delta = prior.unwrap() - self.d.dc[g];
        let step = delta as f32 * self.qdc[0];
        self.predictor_setup();
        let (end, width) = self.dc_amplitude(g);
        let raw = self.raw_index();
        let m = (g / self.ns) as i64;
        let win = self.make_window(None, m, m + 1);
        let mut tries = 0;
        let mut best = None;
        for k in 0..width {
            let c = self.dc_flip(&raw, end - 1 - k, win.strip);
            tries += 1;
            if self.pure_dc(&c, g, 0, delta) && best.replace(c).is_some() {
                return (None, tries);
            }
        }
        let Some(mut c) = best else {
            return (None, tries);
        };
        if !self.onset_evidence(&c, 0, step as f64)
            || self.shift_outside(&c)
            || self.shifted_conflicts(g, 0, step, false).is_none()
        {
            return (None, tries);
        }
        let score = self.cost_delta(&win, &[g], &[self.pix[g].map(|x| x + step)], true, None, false);
        c.score = Some(score);
        ((score < 0.).then_some(c), tries)
    }

    pub(crate) fn repeated_levels(&mut self) -> Proposal {
        let Some(FlatPeak {
            m, si, shift, coverage, ..
        }) = self.flat_pair_peak()
        else {
            return (None, 0);
        };
        if si != 0 || shift.abs() > 4 || !coverage {
            return (None, 0);
        }
        let width = self.geo().mcux;
        let ids: Vec<_> = (0..self.d.dc.len()).filter(|&g| self.geo().blk_comp[g] == 0).collect();
        let a = ids.partition_point(|&g| g < (m - width / 2) * self.ns);
        let b = ids.partition_point(|&g| g < (m + width / 2) * self.ns);
        if a.min(ids.len() - b) < 128 || ids.iter().any(|&g| self.d.dc[g].abs() >= 32000) {
            return (None, 0);
        }
        let mut labels: FxMap<Vec<u32>, i64> = FxMap::default();
        let mut keys = Vec::with_capacity(ids.len());
        let mut pattern = Vec::new();
        for &g in &ids {
            pattern.clear();
            pattern.extend(self.predictor_ac(g, g + 1).iter().map(|&x| (x & 131071) as u32));
            let label = *labels.get(&pattern).unwrap_or(&(labels.len() as i64));
            if label == labels.len() as i64 {
                labels.insert(pattern.clone(), label);
            }
            keys.push(label * 65536 + self.d.dc[g]);
        }
        let mut training: FxMap<i64, usize> = FxMap::default();
        for key in keys[..a].iter().copied().chain(keys[b..].iter().map(|k| k + shift)) {
            *training.entry(key).or_default() += 1;
        }
        let mut freq = Vec::with_capacity(b - a);
        let mut agreement = vec![0.0f64];
        for &key in &keys[a..b] {
            let old = *training.get(&key).unwrap_or(&0);
            let fixed = *training.get(&(key + shift)).unwrap_or(&0);
            freq.push((old, fixed));
            agreement.push(agreement.last().unwrap() + ((old as f64 + 0.5) / (fixed as f64 + 0.5)).ln());
        }
        self.predictor_setup();
        let raw = self.raw_index();
        let k = bit_length(shift) as usize - 1;
        let mut possible = Vec::new();
        let mut tries = 0;
        for (i, &g) in ids[a..b].iter().enumerate() {
            let (end, bits) = self.dc_amplitude(g);
            if bits <= k {
                continue;
            }
            let start = (g / self.ns) as i64;
            let c = self.dc_flip(&raw, end - k - 1, (start, start + 1));
            tries += 1;
            if self.pure_dc(&c, g, 0, shift) {
                possible.push((i, c));
            }
        }
        if possible.is_empty() {
            return (None, tries);
        }
        let pick = argmax64(&possible.iter().map(|&(i, _)| agreement[i]).collect::<Vec<_>>());
        let (i, mut best) = possible.swap_remove(pick);
        let other = possible
            .iter()
            .fold(agreement[0].max(*agreement.last().unwrap()), |score, &(j, _)| {
                score.max(agreement[j])
            });
        if i < 4
            || i + 4 > freq.len()
            || freq[i - 4..i].iter().any(|(old, new)| old < new)
            || freq[i..i + 4].iter().any(|(old, new)| new < old)
            || agreement[i] - other < 8.
            || (best.g0() as usize / self.ns).abs_diff(m) > 8
            || freq[..i].iter().filter(|&&(old, new)| old >= 4 && new == 0).count() < 4
            || freq[i..].iter().filter(|&&(old, new)| new >= 4 && old == 0).count() < 4
            || self.shift_outside(&best)
        {
            return (None, tries);
        }
        let g = best.g0() as usize;
        let Some((left, above)) = self.incident_blocks(g) else {
            return (None, tries);
        };
        if self.predictor_ac(g, g + 1).is_empty() {
            return (None, tries);
        }
        let (dx, slope) = self.incident_edges(left, g, false);
        let (dy, _) = self.incident_edges(above, g, true);
        let offset = shift as f32 * self.qdc[0];
        let step = freq[i - 4..i].iter().all(|&(old, new)| old >= 4 && new == 0)
            && freq[i..i + 4].iter().all(|&(old, new)| new >= 4 && old == 0);
        let change = |edge: [f32; 8]| sum32(&edge.map(|z| (z + offset).abs())) - sum32(&edge.map(f32::abs));
        if change(dx) >= 0. || change(dy) > 0. || !(step || slope.iter().any(|&z| (z + offset).abs() < z.abs())) {
            return (None, tries);
        }
        best.score = Some(other - agreement[i]);
        (Some(best), tries)
    }
}
