use super::*;
use std::collections::BTreeSet;

fn possible(dc: i64, unit: f32) -> bool {
    let level = dc as f64 * unit as f64;
    (level - level.round_ties_even()).abs() <= unit as f64 / 2.
}

impl Repairer {
    pub(super) fn integer_boundary(&self) -> Option<(usize, usize, i64)> {
        let (d, geo, q) = (&self.d, self.geo(), self.qdc[0]);
        let w = geo.mcux;
        if !d.valid || self.sh.hdr.ri != 0 || !(0. < q && q < 1.) || d.n < 3 * w {
            return None;
        }
        let (h, v) = if geo.ncomp > 1 { geo.hv[0] } else { (geo.hmax, geo.vmax) };
        let flat = self.flat_mask();
        let ids: Vec<_> = (0..flat.len())
            .filter(|&g| {
                flat[g]
                    && geo.blk_comp[g] == 0
                    && (geo.blk_bx[g] + 1) * 8 * geo.hmax <= geo.x * h
                    && (geo.blk_by[g] + 1) * 8 * geo.vmax <= geo.y * v
            })
            .collect();
        if ids.len() < 256 {
            return None;
        }
        let ok: Vec<_> = ids.iter().map(|&g| possible(d.dc[g], q)).collect();
        if ok.iter().filter(|&&v| !v).count() < 128 {
            return None;
        }
        let (mut balance, mut highest, mut cut) = (0i64, i64::MIN, 0);
        for (i, &good) in ok.iter().enumerate() {
            balance += if good { 1 } else { -1 };
            if balance > highest {
                highest = balance;
                cut = i + 1;
            }
        }
        let right_len = ids.len() - cut;
        if cut.min(right_len) < 128
            || ok[..cut].iter().filter(|&&x| x).count() * 10 < 9 * cut
            || ok[cut..].iter().filter(|&&x| x).count() * 20 > 3 * right_len
        {
            return None;
        }
        let first = ids[cut - 1] / self.ns;
        let last = ids[cut] / self.ns;
        if first < w || last + w > d.n || last - first > w / 2 {
            return None;
        }
        let history = counts(ids[..cut].iter().map(|&g| d.dc[g]));
        let tail = counts(ids[cut..].iter().map(|&g| d.dc[g]));
        let left = history.keys().copied().filter(|k| history[k] * 8 >= cut);
        let right: Vec<_> = tail.keys().copied().filter(|k| tail[k] * 8 >= right_len).collect();
        let mut options = BTreeSet::from([0]);
        for x in left {
            for y in &right {
                options.insert(x - y);
            }
        }
        if options.len() < 2 {
            return None;
        }
        let mut scores = Vec::new();
        for shift in options {
            let (mut plausible, mut covered) = (0, 0);
            let mut scores_per_level = Vec::with_capacity(tail.len());
            for (&dc, &n) in &tail {
                let fixed = dc + shift;
                let matched = *history.get(&fixed).unwrap_or(&0);
                if possible(fixed, q) {
                    plausible += n;
                }
                if matched != 0 {
                    covered += n;
                }
                scores_per_level.push((matched as f64).ln_1p() * n as f64);
            }
            scores.push((sum64(&scores_per_level) / right_len as f64, shift, plausible, covered));
        }
        scores.sort_by(|a, b| b.partial_cmp(a).unwrap());
        let (score, shift, plausible, covered) = scores[0];
        if shift == 0 || plausible * 20 < 19 * right_len || covered * 10 < 9 * right_len || score - scores[1].0 < 1. {
            return None;
        }
        Some((first, last, shift))
    }

    pub(crate) fn integer_offset(&mut self) -> Proposal {
        let Some((a, b, shift)) = self.integer_boundary() else {
            return (None, 0);
        };
        self.predictor_setup();
        let geo = self.geo();
        let (w, ns) = (geo.mcux, self.ns);
        let (lo, hi) = (a.saturating_sub(4) as i64, self.d.n.min(b + 5) as i64);
        let Some((begin, end)) = self.raw_range(lo, hi) else {
            return (None, 0);
        };
        if (end - begin) as i64 * 8 > 32768.min(self.max_tries) {
            return (None, 0);
        }
        let win = self.make_window(None, lo, hi);
        let mut choices = Vec::new();
        let mut tries = 0;
        let limit = self.pending_blocks.replace(8);
        for rb in begin..end {
            for bit in 0..8 {
                let mut c = self.eval_flip(rb, bit, win.strip);
                tries += 1;
                if c.status != Status::Valid
                    || c.shift != 0
                    || c.delta.as_ref().is_none_or(|v| v[0] != shift)
                    || !(1..=8).contains(&c.nrec())
                    || c.g_sync != Some(c.g0() + c.nrec() as i64)
                {
                    continue;
                }
                if choices.len() >= 64 {
                    self.pending_blocks.set(limit);
                    return (None, tries);
                }
                let gains = self.gain_pair(&mut c, &win, true);
                choices.push((c, gains));
            }
        }
        self.pending_blocks.set(limit);
        let threshold = (shift as f64 * self.qdc[0] as f64 * 8.).abs().max(64.);
        let Some(best) = consensus(choices, 2. * threshold, threshold, 1.) else {
            return (None, tries);
        };
        let g = best.g0() as usize;
        let m = g / ns;
        if !(a..=b).contains(&m) || self.shift_outside(&best) {
            return (None, tries);
        }
        let start = (best.g_sync.unwrap() as usize).div_ceil(ns);
        let stop = m + w;
        if stop < start + 12.max(w / 2) {
            return (None, tries);
        }
        let delta = best.delta.as_ref().unwrap();
        for (si, &jump) in delta.iter().enumerate() {
            if jump == 0 {
                continue;
            }
            let scale = (8 * geo.hv[si].0) as f64;
            let raw = self.raw_jump(start..stop, si, 0);
            let level: Vec<_> = self.tops.as_ref().unwrap()[si][start..stop]
                .iter()
                .map(|&t| t / scale)
                .collect();
            let change = jump as f32 * self.qdc[si];
            if (median32(&raw) + change).abs() > change.abs() / 4.
                || edge_gain32(&raw, change) < 0.5 * change.abs()
                || (median64(&level) + change as f64).abs() > change.abs() as f64 / 4.
                || edge_gain(&level, change as f64) < 0.5 * change.abs() as f64
            {
                return (None, tries);
            }
        }
        let px = self.rec_pixels(&best);
        let ids: Vec<_> = (g..g + px.len()).collect();
        if self.impossible_blocks(&ids, &px) {
            return (None, tries);
        }
        if ids.len() == 1 {
            if self.predictor_ac(g, g + 1) != best.rec.ra
                || !self.onset_evidence(&best, 0, shift as f64 * self.qdc[0] as f64)
                || !self.supports_offset(&best, 0, false, false)
            {
                return (None, tries);
            }
        } else {
            let old = &self.pix[g..g + px.len()];
            if (!self.supports_offset(&best, 0, false, false) && delta.iter().filter(|&&v| v != 0).count() < 2)
                || sum32(&activity(old)) - sum32(&activity(&px)) < 12.
                || variation(old) - variation(&px) < 128.
                || self.cost_delta(&win, &ids, &px, true, None, false) > -64.
            {
                return (None, tries);
            }
        }
        (Some(best), tries)
    }

    pub(crate) fn flat_level_shift(&mut self) -> Proposal {
        let w = self.geo().mcux;
        let unit = self.qdc[0];
        if !self.d.valid || self.sh.hdr.ri != 0 || self.d.n < 3 * w || !(unit > 0. && unit < 1.) {
            return (None, 0);
        }
        let flat = self.flat_mask();
        let ids: Vec<_> = (0..flat.len())
            .filter(|&i| flat[i] && self.geo().blk_comp[i] == 0)
            .collect();
        let n = ids.len();
        if n < 256 {
            return (None, 0);
        }
        let old: Vec<_> = ids.iter().map(|&g| possible(self.d.dc[g], unit)).collect();
        let total = old.iter().filter(|&&x| x).count();
        let mut before = 0usize;
        let mut strong = vec![false; n];
        for i in 0..n {
            strong[i] = i >= 128 && n - i >= 128 && 5 * before >= 4 * i && 10 * (total - before) <= 3 * (n - i);
            before += old[i] as usize;
        }
        if !strong.iter().any(|&v| v) {
            return (None, 0);
        }
        self.predictor_setup();
        let h = self.geo().hv[0].0;
        let raw = self.raw_index();
        let unit_edges: Vec<_> = self.tops.as_ref().unwrap()[0]
            .iter()
            .map(|t| *t / (8 * h) as f64 / unit as f64)
            .collect();
        let mut tries = 0;
        let mut choices = Vec::new();
        for shift in [-1i64, 1] {
            let mut tail = 0;
            let mut starts = Vec::new();
            for i in (0..n).rev() {
                let repaired = possible(self.d.dc[ids[i]] + shift, unit);
                tail += repaired as usize;
                if strong[i] && repaired && !old[i] && 20 * tail >= 17 * (n - i) {
                    starts.push(ids[i]);
                }
            }
            if starts.is_empty() {
                continue;
            }
            starts.reverse();
            let votes: Vec<_> = unit_edges
                .iter()
                .map(|&x| ((x + shift as f64).abs() < 1e-3) as i64 - (x.abs() < 1e-3) as i64)
                .collect();
            let Some(peak) = unique_peak(&row_votes(&votes, w), w, 8.max(w / 16) as i64) else {
                continue;
            };
            starts.retain(|&g| (g / self.ns).abs_diff(peak) <= w / 2);
            if starts.is_empty() || starts.len() > 128 {
                continue;
            }
            let win = self.make_window(
                None,
                (starts[0] / self.ns) as i64,
                (*starts.last().unwrap() / self.ns + 1) as i64,
            );
            for g in starts {
                let m = g / self.ns;
                if m < w || m + w > self.d.n || (m % w).min(w - m % w) < 4 {
                    continue;
                }
                let (a, b) = unit_edges[m..m + w].split_at(w - m % w);
                if edge_gain(a, shift as f64) <= 0. || edge_gain(b, shift as f64) <= 0. {
                    continue;
                }
                let (end, bits) = self.dc_amplitude(g);
                if bits == 0 {
                    continue;
                }
                let mut c = self.dc_flip(&raw, end - 1, win.strip);
                tries += 1;
                if !self.pure_dc(&c, g, 0, shift) {
                    continue;
                }
                if (0..self.d.dc.len()).any(|i| {
                    self.geo().blk_comp[i] == 0 && !within_mean(self.d.dc[i] + if i < g { 0 } else { shift }, unit)
                }) {
                    continue;
                }
                let gains = self.gain_pair(&mut c, &win, false);
                choices.push((c, gains));
            }
        }
        (
            consensus(choices, 0.1 * (w * 8 * h) as f64 * unit as f64, 0., 1.15),
            tries,
        )
    }
}
