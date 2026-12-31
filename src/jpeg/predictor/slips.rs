use super::*;

fn axial_change(a: &[i64], b: &[i64]) -> bool {
    let axial = |v: &&i64| {
        let mode = ZIGZAG[((**v >> 11) & 63) as usize];
        mode < 8 || mode % 8 == 0
    };
    a.iter().filter(axial).ne(b.iter().filter(axial))
}

impl Repairer {
    fn in_bounds_after(&self, c: &Cand, si: usize, shift: i64) -> bool {
        let sync = c.g_sync.unwrap() as usize;
        (sync..self.d.dc.len()).all(|g| self.geo().blk_comp[g] != si || within_mean(self.d.dc[g] + shift, self.qdc[si]))
    }

    fn unit_steps(&self, si: usize) -> Vec<f64> {
        let scale = (8 * self.geo().hv[si].0) as f64 * self.qdc[si] as f64;
        self.tops.as_ref().unwrap()[si].iter().map(|x| x / scale).collect()
    }

    fn quantized_boundaries(&self) -> Vec<(usize, usize, i64)> {
        let w = self.geo().mcux;
        let mut peaks = Vec::new();
        let minimum = 12.max(w / 8);
        for si in 0..self.geo().ncomp {
            if self.qdc[si] <= 0. {
                continue;
            }
            let x = self.unit_steps(si);
            let q: Vec<_> = x.iter().map(|v| v.round_ties_even()).collect();
            let levels = counts(q.iter().zip(&x).filter_map(|(&r, &value)| {
                ((value - r).abs() < 1e-3 && (2.0..=16.).contains(&r.abs())).then_some(r as i64)
            }));
            for (level, count) in levels {
                if count < minimum {
                    continue;
                }
                let level = level as f64;
                let votes: Vec<_> = q.iter().map(|&v| (v == level) as i64 - (v == 0.) as i64).collect();
                let strength = row_votes(&votes, w);
                let m = strongest(&strength);
                if m < w
                    || (m % w).min(w - m % w) < 8
                    || 4 * strength[m] < w as i64
                    || self
                        .dc_strength
                        .get(si)
                        .and_then(|z| z.get(m))
                        .is_none_or(|&x| x < self.z_dc_min)
                {
                    continue;
                }
                let edges = &x[m..m + w];
                if edges.iter().filter(|&&e| (e - level).abs() < 1e-3).count() < minimum
                    || (median64(edges) - level).abs() > 0.25
                {
                    continue;
                }
                let (a, b) = edges.split_at(w - m % w);
                if edge_gain(a, -level).min(edge_gain(b, -level)) < 0.3 * level.abs() {
                    continue;
                }
                peaks.push((m, si, -level as i64));
            }
        }
        peaks
    }

    fn predictor_chroma_agreement(&self, g: usize, pixels: &[Block]) -> f32 {
        let geo = self.geo();
        if geo.ncomp != 3 || geo.hv[1..] != [(1, 1), (1, 1)] || g % self.ns != self.ns - 2 || pixels.len() != 2 {
            return 0.;
        }
        let (h, v) = geo.hv[0];
        if 8 % h != 0 || 8 % v != 0 {
            return 0.;
        }
        let y_plane = std::array::from_fn(|j| {
            let (y, x) = (j / 8 * v, j % 8 * h);
            let block = &self.pix[g - h * v + y / 8 * h + x / 8];
            sum_by(h * v, |k| block[(y % 8 + k / h) * 8 + x % 8 + k % h]) / (h * v) as f32
        });
        let mut channels = [y_plane, pixels[0], pixels[1]];
        for channel in &mut channels {
            let mean = mean32(channel);
            for x in channel.iter_mut() {
                *x -= mean;
            }
            let norm = sum_by(64, |i| channel[i] * channel[i]).sqrt();
            if norm < 1. {
                return 0.;
            }
            for x in channel.iter_mut() {
                *x /= norm;
            }
        }
        let mut weakest = f32::INFINITY;
        for i in 0..3 {
            for j in i..3 {
                let dot = (0..64).fold(0., |acc, x| channels[i][x].mul_add(channels[j][x], acc));
                weakest = weakest.min(dot.abs());
            }
        }
        weakest
    }

    pub(crate) fn quantized_slip(&mut self) -> Proposal {
        if !self.d.valid || self.sh.hdr.ri != 0 || self.d.n < 2 * self.geo().mcux {
            return (None, 0);
        }
        self.predictor_setup();
        let peaks = self.quantized_boundaries();
        let &[(m, si, shift)] = peaks.as_slice() else {
            return (None, 0);
        };
        let (lo, hi) = (m.saturating_sub(9) as i64, self.d.n.min(m + 10) as i64);
        let Some((begin, end)) = self.raw_range(lo, hi) else {
            return (None, 0);
        };
        let win = self.make_window(None, lo, hi);
        let mut choices = Vec::new();
        let mut tries = 0;
        let energy = shift.abs() as f64 * self.qdc[si] as f64 * (8 * self.geo().hv[si].0 * self.geo().mcux) as f64;
        for rb in begin..end {
            for bit in 0..8 {
                let mut c = self.eval_flip(rb, bit, win.strip);
                tries += 1;
                let n = c.nrec();
                if c.status != Status::Valid
                    || c.shift != 0
                    || !single_plane(&c, si, shift)
                    || !(1..=2).contains(&n)
                    || c.g_sync != Some(c.g0() + n as i64)
                    || !self.supports_offset(&c, si, true, false)
                {
                    continue;
                }
                let g = c.g0() as usize;
                if self.predictor_ac(g, g + n) == c.rec.ra {
                    continue;
                }
                let (ids, px) = self.changed_blocks(&c, &win);
                if ids.len() < n
                    || self.cost_delta(&win, &ids[..n], &px[..n], true, None, false) > -32.
                    || sum32(&activity(&self.pix[g..g + n])) <= sum32(&activity(&px[..n]))
                {
                    continue;
                }
                self.score(&mut c, &win, false);
                if c.sc() > -0.3 * energy || self.impossible_blocks(&ids, &px) || !self.in_bounds_after(&c, si, shift) {
                    continue;
                }
                choices.push((c, self.predictor_chroma_agreement(g, &px[..n])));
            }
        }
        let best = choices.iter().map(|(c, _)| c.rk()).fold(f64::INFINITY, f64::min);
        choices.retain(|(c, _)| c.rk() <= 0.9 * best);
        if choices.len() == 1 {
            return (Some(choices.remove(0).0), tries);
        }
        if choices.is_empty()
            || choices
                .iter()
                .any(|(c, _)| c.g0 != choices[0].0.g0 || c.g_sync != choices[0].0.g_sync)
        {
            return (None, tries);
        }
        choices.sort_by(|a, b| b.1.total_cmp(&a.1));
        if choices[0].1 < 0.5 || choices[0].1 as f64 - (choices[1].1 as f64) < 0.05 {
            return (None, tries);
        }
        (Some(choices.swap_remove(0).0), tries)
    }

    pub(crate) fn mixed_predictor_slip(&mut self) -> Proposal {
        let w = self.geo().mcux;
        if !self.d.valid || self.sh.hdr.ri != 0 || self.geo().ncomp < 2 || w < 24 || self.d.n < 2 * w {
            return (None, 0);
        }
        self.predictor_setup();
        let signals: Vec<_> = (0..self.geo().ncomp).map(|i| self.unit_steps(i)).collect();
        let mut peaks = Vec::new();
        for (si, x) in signals.iter().enumerate() {
            let exact: Vec<_> = x
                .iter()
                .map(|&v| {
                    let q = v.round_ties_even();
                    if (v - q).abs() < 0.005 && q.abs() <= 32. {
                        q as i64
                    } else {
                        0
                    }
                })
                .collect();
            let levels = counts(exact.iter().copied().filter(|&q| q != 0));
            for (level, count) in levels {
                if 2 * count < w {
                    continue;
                }
                let hits: Vec<_> = exact.iter().map(|&v| (v == level) as i64).collect();
                let votes = row_votes(&hits, w);
                let m = strongest(&votes);
                if 2 * votes[m] < w as i64 || m < w {
                    continue;
                }
                if 2 * (votes[m - w] + votes.get(m + w).copied().unwrap_or(0)) > w as i64 {
                    continue;
                }
                peaks.push((votes[m] * level.abs(), m, si, -level));
            }
        }
        peaks.sort_unstable_by(|a, b| b.cmp(a));
        let mut pool = FxMap::default();
        let mut tries = 0;
        for (_, m, si, delta) in peaks.into_iter().take(8) {
            let (lo, hi) = (m.saturating_sub(24) as i64, self.d.n.min(m + 17) as i64);
            let Some((begin, end)) = self.raw_range(lo, hi) else {
                continue;
            };
            if tries + 8 * (end - begin) as i64 > 16384.min(self.max_tries) {
                continue;
            }
            let win = self.make_window(None, lo, hi);
            for rb in begin..end {
                for bit in 0..8 {
                    if pool.contains_key(&(rb, bit)) {
                        continue;
                    }
                    let mut c = self.eval_flip(rb, bit, win.strip);
                    tries += 1;
                    let n = c.nrec();
                    if c.status != Status::Valid
                        || c.shift != 0
                        || c.delta.as_ref().is_none_or(|d| d[si] != delta)
                        || !(2..=160.min(w * self.ns / 2)).contains(&n)
                        || c.g_sync != Some(c.g0() + n as i64)
                    {
                        continue;
                    }
                    let g = c.g0() as usize;
                    let start = (g + n) / self.ns;
                    if 2 * (self.d.n - start) < w {
                        continue;
                    }
                    if c.delta.as_ref().unwrap().iter().enumerate().any(|(k, &v)| {
                        if v == 0 {
                            return false;
                        }
                        let edges = &signals[k][start..self.d.n.min(start + w)];
                        2 * edges.iter().filter(|&&x| (x + v as f64).abs() < 0.005).count() < edges.len()
                            || edge_gain(edges, v as f64) < 0.45 * v.abs() as f64
                    }) {
                        continue;
                    }
                    if !axial_change(self.predictor_ac(g, g + n), &c.rec.ra) {
                        continue;
                    }
                    self.score(&mut c, &win, false);
                    if c.sc() >= -256. || self.shift_outside(&c) {
                        continue;
                    }
                    let (ids, px) = self.changed_blocks(&c, &win);
                    if ids.len() < n
                        || self.cost_delta(&win, &ids[..n], &px[..n], true, None, false) > -8.
                        || sum32(&activity(&self.pix[g..g + n])) <= sum32(&activity(&px[..n]))
                        || self.impossible_blocks(&ids, &px)
                    {
                        continue;
                    }
                    pool.insert((rb, bit), c);
                }
            }
        }
        let mut choices: Vec<_> = pool.into_values().collect();
        choices.sort_by(|a, b| a.rk().total_cmp(&b.rk()));
        if choices.is_empty() || (choices.len() > 1 && choices[1].rk() < choices[0].rk() + 64.) {
            return (None, tries);
        }
        (Some(choices.swap_remove(0)), tries)
    }

    pub(crate) fn last_row_slip(&self, windows: &[ResultEntry]) -> Option<Cand> {
        let (d, geo) = (&self.d, self.geo());
        let (w, unit) = (geo.mcux, self.qdc[0]);
        if windows.is_empty() || self.sh.hdr.ri != 0 || !d.valid || d.n <= 5 * w {
            return None;
        }
        let start = (d.n - w) * self.ns;
        let mut chosen = None;
        for window in windows {
            let h = &window.hint;
            if h.kind != HintKind::Dc || h.comp != 0 || h.m < (d.n - w) as i64 || h.cons < 1. {
                continue;
            }
            for c in &window.slips {
                let shift = c.delta.as_ref()?[0];
                let step = shift as f64 * unit as f64;
                let g = c.g0() as usize;
                if !(2..=16).contains(&shift.abs())
                    || !single_plane(c, 0, shift)
                    || g < start
                    || ((g / self.ns) as i64 - h.m).abs() > 1
                    || (h.level + step).abs() > 0.5 * step.abs()
                    || c.sc() >= -self.dc_gain_frac * h.energy
                    || c.rec.rd.first() != Some(&d.dc[g])
                    || geo.blk_comp[g..c.g_sync? as usize].iter().any(|&s| s != 0)
                {
                    continue;
                }
                if chosen.replace(c).is_some() {
                    return None;
                }
            }
        }
        let c = chosen?;
        let shift = c.delta.as_ref()?[0];
        let mut bad = 0;
        for i in 0..d.dc.len() {
            if geo.blk_comp[i] != 0 {
                continue;
            }
            if !within_mean(d.dc[i], unit) {
                bad += 1;
            }
            if !within_mean(d.dc[i] + if i > c.g0() as usize { shift } else { 0 }, unit) {
                return None;
            }
        }
        if bad < 2 {
            return None;
        }
        let flat = self.flat_mask();
        let ids: Vec<_> = (0..flat.len())
            .filter(|&i| flat[i] && geo.blk_comp[i] == 0 && geo.blk_bx[i] * 8 < geo.x && geo.blk_by[i] * 8 < geo.y)
            .collect();
        let tail: Vec<_> = ids
            .iter()
            .filter(|&&i| i >= c.g_sync.unwrap() as usize)
            .map(|&i| d.dc[i])
            .collect();
        if tail.len() < 6 || counts(tail.iter().copied()).len() < 3 {
            return None;
        }
        for lo in [0, start - 4 * w * self.ns] {
            let history = counts(ids.iter().filter(|&&i| (lo..start).contains(&i)).map(|&i| d.dc[i]));
            let fit: Vec<_> = (-16..=16)
                .map(|change| {
                    sum_by(tail.len(), |i| {
                        (*history.get(&(tail[i] + change)).unwrap_or(&0) as f64).ln_1p()
                    })
                })
                .collect();
            let i = argmax64(&fit);
            if i as i64 - 16 != shift || fit.iter().enumerate().any(|(j, &f)| i != j && fit[i] - f < 1.) {
                return None;
            }
        }
        let win = self.make_window(None, c.g0() / self.ns as i64, d.n as i64);
        let (ids, px) = self.changed_blocks(c, &win);
        if self.component_conflicts(&ids, &px, 0) {
            return None;
        }
        Some(c.clone())
    }

    fn component_conflicts(&self, ids: &[usize], px: &[Block], si: usize) -> bool {
        ids.iter().zip(px).any(|(&i, b)| {
            self.geo().blk_comp[i] == si && outside8(b) && sample_conflicts(std::slice::from_ref(b), &self.qt[si])[0]
        })
    }
}

impl Repairer {
    pub(crate) fn recenter_offset(&mut self, best: &Cand, bounds: (i64, i64), res: &[ResultEntry]) -> Proposal {
        let Some(original) = self.window_of(best, res) else {
            return (None, 0);
        };
        let si = original.hint.comp;
        let Some(delta) = best.delta.as_ref().map(|d| d[si]) else {
            return (None, 0);
        };
        if best.nrec() != 1
            || delta.abs() < 2
            || best.shift != 0
            || self.onset_evidence(best, si, delta as f64 * self.qdc[si] as f64)
        {
            return (None, 0);
        }
        let g = best.g0() as usize;
        if self.predictor_ac(g, g + 1) != best.rec.ra {
            return (None, 0);
        }
        let m = (g / self.ns) as i64;
        let hint = Hint {
            m,
            back: 9,
            fwd: 9,
            ..original.hint.clone()
        };
        let again = self.search(&[hint], bounds);
        let tries = again.tries;
        let Some(pick) = again.best else {
            return (None, tries);
        };
        let n = pick.nrec();
        if again.mode != "valid"
            || !(2..=8).contains(&n)
            || pick.shift != 0
            || pick.g_sync != Some(pick.g0() + n as i64)
            || pick.delta.as_ref().is_none_or(|d| d[si] != delta)
            || !self.accept(&pick, again.mode, &again.results).0
            || self.shift_outside(&pick)
        {
            return (None, tries);
        }
        if pick
            .delta
            .as_ref()
            .unwrap()
            .iter()
            .enumerate()
            .any(|(k, &v)| v != 0 && k != si && !self.supports_offset(&pick, k, false, false))
        {
            return (None, tries);
        }
        let onset = pick.g0() / self.ns as i64;
        let win = self.make_window(None, m.min(onset), m.max(onset) + 1);
        let (ids, px) = self.changed_blocks(&pick, &win);
        if ids.len() < n {
            return (None, tries);
        }
        let original: Vec<_> = ids[..n].iter().map(|&g| self.pix[g]).collect();
        if sum32(&activity(&original)) - sum32(&activity(&px[..n])) < 12.
            || self.cost_delta(&win, &ids[..n], &px[..n], true, None, false) > -64.
            || self.impossible_blocks(&ids, &px)
        {
            return (None, tries);
        }
        let (before, old) = self.changed_blocks(best, &win);
        for direct in [false, true] {
            let first = self.cost_delta(&win, &before, &old, direct, None, false);
            let alt = self.cost_delta(&win, &ids, &px, direct, None, false);
            if alt > first - (0.1 * first.abs()).max(64.) {
                return (None, tries);
            }
        }
        (Some(pick), tries)
    }

    pub(crate) fn two_block_offset(&self, windows: &[ResultEntry]) -> Option<Cand> {
        if self.sh.hdr.ri != 0 {
            return None;
        }
        let mut choices = Vec::new();
        for window in windows {
            let hint = &window.hint;
            if hint.kind != HintKind::Dc || hint.z < self.z_dc_min {
                continue;
            }
            let si = hint.comp;
            let unit = self.qdc[si] as f64;
            if unit <= 0. {
                continue;
            }
            let shift = (-hint.level / unit).round_ties_even() as i64;
            if shift.abs() < 2 {
                continue;
            }
            let win = self.make_window(None, window.win.0, window.win.1);
            for c in &window.slips {
                let g = c.g0() as usize;
                let end = c.g_sync? as usize;
                if !single_plane(c, si, shift)
                    || g / self.ns != (end - 1) / self.ns
                    || self.geo().blk_comp[g..end].iter().any(|&x| x != si)
                    || c.sc() > -0.15 * hint.energy
                    || !self.supports_offset(c, si, false, false)
                {
                    continue;
                }
                let (ids, px) = self.changed_blocks(c, &win);
                if ids.len() < 2 {
                    continue;
                }
                let old = activity(&[self.pix[ids[0]], self.pix[ids[1]]]);
                let new = activity(&px[..2]);
                let (a, b) = (old[0] - new[0], old[1] - new[1]);
                if a.min(b) <= 1.
                    || a + b <= 4.
                    || !self.in_bounds_after(c, si, shift)
                    || self.component_conflicts(&ids, &px, si)
                {
                    continue;
                }
                choices.push(c);
            }
        }
        if choices.len() == 1 {
            return Some(choices[0].clone());
        }
        let best = choices.iter().map(|c| c.rk()).fold(f64::INFINITY, f64::min);
        choices.retain(|c| c.rk() <= 0.99 * best);
        if choices.len() < 2
            || choices
                .iter()
                .any(|c| c.g0 != choices[0].g0 || c.delta != choices[0].delta)
        {
            return None;
        }
        choices.sort_by_key(|c| c.rec.ra.len());
        (choices[1].rec.ra.len() - choices[0].rec.ra.len() >= 3).then(|| choices[0].clone())
    }

    fn restart_suspects(&self) -> Vec<(usize, usize, usize, i64)> {
        let (geo, n, ri) = (self.geo(), self.d.n, self.sh.hdr.ri);
        let w = geo.mcux;
        let mut peaks = Vec::new();
        if !self.d.valid || !(24..=w).contains(&ri) || n <= 2 * w {
            return peaks;
        }
        let ranges: Vec<_> = (w..n - w)
            .filter_map(|m| {
                let stop = (m / ri + 1) * ri;
                (stop <= n - w && (8..=ri - 8).contains(&(stop - m))).then_some((m, stop))
            })
            .collect();
        if ranges.is_empty() {
            return peaks;
        }
        for (si, &(h, v)) in geo.hv.iter().enumerate() {
            let start = geo.slot_comp.iter().position(|&s| s == si).unwrap();
            let last = start + (v - 1) * h;
            let mut sums = vec![0f64; n + 1];
            for m in w..n {
                let first = &self.pix[m * self.ns + start..][..h];
                let above = &self.pix[(m - w) * self.ns + last..][..h];
                let vote = sum_by(h * 8, |i| {
                    let (a, b) = (&first[i / 8], &above[i / 8]);
                    let x = i % 8;
                    let jump = a[x] - b[56 + x];
                    let noise = (a[8 + x] - a[x]).abs() + (b[56 + x] - b[48 + x]).abs();
                    jump / (1. + jump.abs() + 0.5 * noise)
                }) / (h * 8) as f32;
                sums[m + 1] = sums[m] + vote as f64;
            }
            let strength: Vec<_> = ranges
                .iter()
                .map(|&(m, stop)| {
                    let up = sums[stop] - sums[m];
                    let down = sums[stop + w] - sums[m + w];
                    if up * down < 0. {
                        up.abs().min(down.abs()) / ((stop - m) as f64).sqrt()
                    } else {
                        0.
                    }
                })
                .collect();
            let p = argmax64(&strength);
            let (m, stop) = ranges[p];
            if strength[p] < 0.45
                || ranges
                    .iter()
                    .zip(&strength)
                    .any(|(&(_, end), &s)| end != stop && strength[p] < 1.4 * s)
            {
                continue;
            }
            peaks.push((m, stop, si, -(sums[stop] - sums[m]).signum() as i64));
        }
        peaks
    }

    pub(crate) fn restart_slip(&mut self) -> Proposal {
        let peaks = self.restart_suspects();
        if peaks.is_empty() {
            return (None, 0);
        }
        self.predictor_setup();
        let w = self.geo().mcux;
        let ri = self.sh.hdr.ri;
        let mut choices = Vec::new();
        let mut tries = 0;
        for (m, stop, si, sign) in peaks {
            let (lo, hi) = ((stop - ri).max(m - 5) as i64, stop.min(m + 6) as i64);
            let Some((start, end)) = self.raw_range(lo, hi) else {
                continue;
            };
            let win = self.make_window(None, lo, hi);
            let scale = (8 * self.geo().hv[si].0) as f64;
            let edge = &self.tops.as_ref().unwrap()[si];
            for rb in start..end {
                for bit in 0..8 {
                    let mut c = self.eval_flip(rb, bit, win.strip);
                    tries += 1;
                    let Some(offset) = c.delta.as_ref().map(|d| d[si]) else {
                        continue;
                    };
                    if c.status != Status::Valid
                        || c.shift != 0
                        || c.nrec() != 1
                        || sign * offset <= 0
                        || !single_plane(&c, si, offset)
                    {
                        continue;
                    }
                    let first = c.g0() as usize / self.ns + 1;
                    if !(8..=ri - 8).contains(&stop.saturating_sub(first)) {
                        continue;
                    }
                    let shift = offset as f64 * self.qdc[si] as f64;
                    let upper: Vec<_> = edge[first..stop].iter().map(|&v| v / scale).collect();
                    let lower: Vec<_> = edge[first + w..stop + w].iter().map(|&v| -v / scale).collect();
                    if edge_gain(&upper, shift).min(edge_gain(&lower, shift)) < 0.05 * shift.abs()
                        || (median64(&[upper, lower].concat()) + shift).abs() > 0.5 * shift.abs()
                    {
                        continue;
                    }
                    let (ids, px) = self.changed_blocks(&c, &win);
                    if ids.is_empty()
                        || activity(&[self.pix[ids[0]]])[0] - activity(&px[..1])[0] <= 4.
                        || self.cost_delta(&win, &ids[..1], &px[..1], true, None, false) >= 0.
                        || self.component_conflicts(&ids, &px, si)
                    {
                        continue;
                    }
                    self.score(&mut c, &win, false);
                    if c.sc() < 0. {
                        choices.push(c);
                    }
                }
            }
        }
        choices.sort_by(|a, b| a.rk().total_cmp(&b.rk()));
        if choices.is_empty() || (choices.len() > 1 && choices[0].rk() > 1.2 * choices[1].rk()) {
            return (None, tries);
        }
        (Some(choices.swap_remove(0)), tries)
    }
}
