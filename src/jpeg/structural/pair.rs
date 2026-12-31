use super::*;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Prefix {
    Sample,
    Stop,
    First,
    Terminal,
    Crossing,
}

impl Repairer {
    fn broken_prefix(
        &mut self,
        mut budget: i64,
        partial: bool,
        anchored: bool,
    ) -> (Option<Cand>, i64) {
        let (d, w, ns) = (&self.d, self.geo().mcux as i64, self.ns as i64);
        if d.iv.len() != 1 || d.eoi.is_none() || d.bogus.len() > 1 {
            return (None, 0);
        }
        let iv = &d.iv[0];
        let n = d.n as i64;
        let (Some(stop), Some(&end)) = (iv.err_mcu, iv.starts.last()) else {
            return (None, 0);
        };
        let count = iv.starts.len() as i64 - 1;
        let net = count - n;
        let padded = padding_ok(&d.buf, end, iv.bit_end);
        let conflict = self.first_conflict().map(|g| g as i64);
        let mut windows = Vec::new();
        if anchored {
            let Some(g) = conflict else { return (None, 0) };
            let m = g / ns;
            if padded || !d.bogus.is_empty() || m > stop {
                return (None, 0);
            }
            windows.push((
                (m - 4).max(0),
                m + 1,
                if stop - m <= 4 {
                    Prefix::Terminal
                } else {
                    Prefix::Crossing
                },
            ));
            budget = budget.min(8192);
        } else {
            if let Some(g) = conflict {
                let m = g / ns;
                if m < stop.min(count) - 2 {
                    let back = if padded { net.abs().clamp(8, 128) } else { 24 };
                    windows.push(((m - back).max(0), m + 1, Prefix::Sample));
                }
            }
            if !padded && stop < n {
                windows.push(((stop - 3).max(0), stop + 1, Prefix::Stop))
            }
            if padded && net != 0 && w < n {
                windows.push((0, w, Prefix::First))
            }
        }
        self.blkpos_init();
        let mut used = 0;
        for (lo, hi, mode) in windows {
            let Some(raw) = self.raw_range(lo, hi) else {
                continue;
            };
            if cost(raw) > budget - used {
                continue;
            }
            let win = self.make_window(None, lo, hi);
            let mut pool = Vec::new();
            for rb in raw.0..raw.1 {
                for bit in 0..8 {
                    let mut c = self.eval_flip(rb, bit, win.strip);
                    used += 1;
                    let Some(g0) = c.g0 else { continue };
                    if mode == Prefix::Sample && conflict.is_none_or(|g| g0 > g) {
                        continue;
                    }
                    let allowed = match mode {
                        Prefix::Terminal => {
                            c.g0 == conflict
                                && matches!(c.kind, Some(KindTag::End | KindTag::Limit))
                        }
                        Prefix::Crossing => {
                            c.kind == Some(KindTag::Sync)
                                && c.any_delta()
                                && c.status == Status::Invalid
                                && c.nrec() <= 64
                                && c.g_sync == Some(g0 + c.nrec() as i64)
                                && conflict.is_some_and(|g| g0 <= g && g < c.g_sync.unwrap())
                        }
                        Prefix::Stop => {
                            matches!(c.kind, Some(KindTag::Err | KindTag::End | KindTag::Limit))
                                && c.err_mcu.is_some_and(|m| m >= stop + w / 2)
                        }
                        Prefix::Sample if c.status == Status::Pending => true,
                        Prefix::Sample | Prefix::First => {
                            c.kind == Some(KindTag::Sync)
                                && c.shift != 0
                                && c.delta.is_some()
                                && (!padded
                                    || (c.shift.signum() == -net.signum()
                                        && c.shift.abs() <= net.abs()))
                                && (mode != Prefix::First || c.status == Status::Valid)
                        }
                    };
                    if !allowed || (!partial && c.status != Status::Valid) {
                        continue;
                    }
                    self.score(&mut c, &win, true);
                    if !c.rk().is_finite()
                        || !c.sc().is_finite()
                        || (!matches!(mode, Prefix::Stop | Prefix::Terminal)
                            && c.rk().max(c.sc()) >= -128.)
                    {
                        continue;
                    }
                    pool.push(c);
                    if pool.len() == 32 {
                        pool.sort_by(|a, b| a.rk().total_cmp(&b.rk()));
                        pool.truncate(16);
                    }
                }
            }
            pool.sort_by(|a, b| a.rk().total_cmp(&b.rk()));
            let mut winner: Option<Cand> = None;
            for mut c in pool.iter().take(12).cloned() {
                if winner.as_ref().is_some_and(|p| c.rk() > p.rk() + 16.) {
                    break;
                }
                let (ids, pixels) = self.changed_blocks(&c, &win);
                let len = c.nrec().min((w * ns / 2) as usize);
                let present = len.min(ids.len());
                if len == 0 || self.impossible_blocks(&ids[..present], &pixels[..present]) {
                    continue;
                }
                if mode == Prefix::Terminal && c.status == Status::Pending {
                    self.finish_pending(&mut c, win.strip);
                    if c.status != Status::Valid {
                        continue;
                    }
                    self.score(&mut c, &win, false);
                }
                if winner.is_some() {
                    return (None, used);
                }
                winner = Some(c);
            }
            if winner
                .as_ref()
                .is_some_and(|p| pool.get(12).is_none_or(|next| next.rk() > p.rk() + 16.))
            {
                return (winner, used);
            }
        }
        if partial && self.d.bogus.len() == 1 && used < budget {
            let rb = self.d.bogus[0] + 1;
            if let Some(&value) = self.data.get(rb) {
                if value.is_power_of_two() {
                    let mut c = self.new_cand(rb, value.leading_zeros() as u8);
                    c.score = Some(0.);
                    c.status = Status::Invalid;
                    return (Some(c), used + 1);
                }
            }
        }
        (None, used)
    }

    pub(crate) fn finish_broken(
        &mut self,
        limit: usize,
        allow_offset: bool,
        anchored: bool,
    ) -> (Vec<Step>, i64) {
        let original = self.data.clone();
        let mut records: Vec<Step> = vec![];
        let mut total = 0;
        let mut conflict = None;
        for j in 0..limit.min(2) {
            let (mut pick, mut n) = if j == 0 {
                self.broken_prefix(self.max_tries, limit > 1, anchored)
            } else if let Some(g) = conflict {
                self.conflict_slip(g, false, self.max_tries - total, true)
            } else {
                let (p, tried, _) =
                    self.alignment_retry(None, self.max_tries - total, false, false);
                (p, tried)
            };
            total += n;
            if pick.is_none() && limit > 1 && !self.d.valid && !anchored {
                let (p, extra) = self.secondary_alignment(self.max_tries - total, j == 0);
                pick = p;
                n += extra;
                total += extra;
            }
            let Some(c) = pick else { break };
            if (j > 0 && records[0].rb == Some(c.rb))
                || (c.status == Status::Valid && self.suffix_color_conflict(&c))
            {
                break;
            }
            self.load(toggle(&self.data, &c));
            let mut item = step(
                j,
                &c,
                n,
                self.d.valid,
                "restores the scan without sample conflicts",
            );
            item.status = if self.d.valid { "valid" } else { "invalid" }.into();
            records.push(item);
            if self.d.valid {
                conflict = self.first_conflict();
                let Some(g) = conflict else {
                    return (records, total);
                };
                if j > 0
                    || !allow_offset
                    || c.shift == 0
                    || (g as i64) < c.g0() + (self.geo().mcux * self.ns) as i64
                {
                    break;
                }
            }
        }
        if !records.is_empty() {
            self.load((*original).clone())
        }
        (vec![], total)
    }

    fn mirrored_conflict(&mut self, g: usize, budget: i64) -> (Option<Cand>, i64) {
        let (m, si) = ((g / self.ns) as i64, self.geo().blk_comp[g]);
        let (x, y) = (self.geo().blk_bx[g], self.geo().blk_by[g]);
        if x == 0
            || y == 0
            || x + 1 >= self.geo().bw[si]
            || y + 1 >= self.geo().bh[si]
            || g + 1 >= self.pix.len()
        {
            return (None, 0);
        }
        self.blkpos_init();
        if self
            .raw_range(m, m + 1)
            .is_none_or(|range| cost(range) > budget)
        {
            return (None, 0);
        }
        let (pool, coeff, tries) = self.local_options(g, &self.raw_index());
        if pool.len() < 2 || tries > budget {
            return (None, tries);
        }
        let table = &self.qt[si];
        let blocks: Vec<_> = coeff.iter().map(|p| idct_block(p, table)).collect();
        let (sides, _, _) = self.local_costs(g, &blocks);
        let before = self.d.coef_block(g);
        let (h, k) = self.geo().hv[si];
        let mut winner = None;
        for axis in 0..2 {
            let odd: Vec<usize> = (0..64)
                .filter(|&i| {
                    if axis == 0 {
                        (i / 8) % 2 == 1 && i % 8 > 0
                    } else {
                        i % 2 == 1 && i / 8 > 0
                    }
                })
                .collect();
            let energy = |b: &Block| {
                sum_by(odd.len(), |j| {
                    let i = odd[j];
                    (b[i] * table[i]).powi(2)
                })
                .sqrt()
            };
            if energy(&before) < 32. {
                continue;
            }
            let energies: Vec<_> = coeff.iter().map(energy).collect();
            let Some(i) = energies.iter().position(|&e| e == 0.) else {
                continue;
            };
            if energies.iter().filter(|&&e| e < 4.).count() != 1
                || (0..4).any(|j| sides[0][j] <= sides[i + 1][j])
            {
                continue;
            }
            let (left, right) = if axis == 0 {
                let step = self.geo().mcux * self.ns - (k - 1) * h;
                (
                    g - if y % k == 0 { step } else { h },
                    g + if y % k == k - 1 { step } else { h },
                )
            } else {
                let step = self.ns - h + 1;
                (
                    g - if x % h == 0 { step } else { 1 },
                    g + if x % h == h - 1 { step } else { 1 },
                )
            };
            let a = borders(&self.pix[left])[2 * axis + 1];
            let b = borders(&self.pix[right])[2 * axis];
            let mean: [f32; 8] = std::array::from_fn(|i| (a[i] + b[i]) * 0.5);
            let max = mean.iter().copied().fold(f32::NEG_INFINITY, f32::max);
            let min = mean.iter().copied().fold(f32::INFINITY, f32::min);
            if max - min < 32.
                || sum_by(8, |j| (a[j] - b[j]).powi(2)).sqrt() > 16.
                || self.conflict(g, &blocks[i])
            {
                continue;
            }
            let mut c = self.eval_flip(pool[i].0, pool[i].1, (m, m + 1));
            if c.status == Status::Valid
                && c.g_sync == Some(g as i64 + 1)
                && c.shift == 0
                && !c.any_delta()
            {
                if winner.is_some() {
                    return (None, tries);
                }
                self.score(&mut c, &self.make_window(None, m, m + 1), false);
                if c.sc().max(c.rk()) < -128. {
                    winner = Some(c)
                }
            }
        }
        (winner, tries)
    }

    pub(crate) fn provisional_pair(&mut self, history: &[Step]) -> (Vec<Step>, i64) {
        let budget = self.max_tries;
        if self.d.iv.len() != 1 || self.d.eoi.is_none() || budget < 2 {
            return (vec![], 0);
        }
        let mut used = 0;
        let mut first = None;
        if let Some(prev) = history.first().filter(|s| s.mode == "partial") {
            let (Some(rb), Some(bit)) = (prev.rb, prev.bit) else {
                return (vec![], 0);
            };
            self.blkpos_init();
            let mut c = self.eval_flip(rb, bit, (0, 0));
            used += 1;
            if c.status == Status::Invalid
                && c.kind == Some(KindTag::Sync)
                && (c.shift != 0 || self.d.bogus.iter().any(|&p| rb >= p && rb - p <= 1))
            {
                let m = c.g0() / self.ns as i64;
                let win = self.make_window(None, (m - 4).max(0), (m + 5).min(self.d.n as i64));
                c = self.eval_flip(rb, bit, win.strip);
                used += 1;
                self.score(&mut c, &win, true);
                if c.rk().max(c.sc()) < -512. {
                    first = Some(c)
                }
            }
        }
        if first.is_none() {
            let (c, n) = self.broken_prefix(budget - used, true, false);
            first = c;
            used += n;
        }
        let Some(mut first) = first else {
            return (vec![], used);
        };
        if first.status == Status::Valid && self.suffix_color_conflict(&first) {
            let Some(g) = self.first_conflict() else {
                return (vec![], used);
            };
            let (c, n) = self.conflict_slip(g, true, budget - used, false);
            used += n;
            let Some(c) = c else { return (vec![], used) };
            first = c;
        }
        if first.g0.is_none() || used >= budget {
            return (vec![], used);
        }
        let data = toggle(&self.data, &first);
        let Ok(mut trial) = Repairer::new(data, false) else {
            return (vec![], used);
        };
        trial.max_tries = budget - used;
        if !trial.d.bogus.is_empty() || trial.d.eoi.is_none() {
            return (vec![], used);
        }
        let (second, n) = if trial.d.valid {
            let Some(g) = trial.first_conflict() else {
                return (vec![], used);
            };
            if first.shift == 0 {
                return (vec![], used);
            }
            trial.mirrored_conflict(g, budget - used)
        } else {
            let (hints, bounds) = trial.damage_hints();
            let mut allowed = Vec::new();
            let mut remaining = budget - used;
            for hint in hints {
                let lo = bounds.0.max(hint.m - hint.back);
                let hi = (self.d.n as i64).min(hint.m + hint.fwd + 1);
                if lo >= hi {
                    continue;
                }
                let Some(raw) = trial.raw_range(lo, hi) else {
                    continue;
                };
                remaining -= cost(raw);
                if remaining < 0 {
                    break;
                }
                allowed.push(hint);
            }
            if allowed.is_empty() {
                return (vec![], used);
            }
            let out = trial.search(&allowed, bounds);
            let Some(ref c) = out.best else {
                return (vec![], used + out.tries);
            };
            if out.mode != "valid" || !trial.accept(c, out.mode, &out.results).0 {
                return (vec![], used + out.tries);
            }
            let peers = out
                .results
                .iter()
                .find(|r| r.pool.iter().any(|p| p.id == c.id));
            if peers.is_none_or(|r| {
                r.pool
                    .iter()
                    .any(|p| p.id != c.id && p.rk() < c.rk() + 128.)
            }) {
                return (vec![], used + out.tries);
            }
            (out.best, out.tries)
        };
        let total = used + n;
        let Some(second) = second else {
            return (vec![], total);
        };
        if !second.sc().is_finite()
            || !second.rk().is_finite()
            || second.sc().max(second.rk()) >= -128.
            || first.rb == second.rb
            || (first.g0() - second.g0()).abs() < (self.geo().mcux * self.ns) as i64
            || trial.suffix_color_conflict(&second)
        {
            return (vec![], total);
        }
        let data = toggle(&trial.data, &second);
        trial.load(data);
        if !trial.d.valid || trial.first_conflict().is_some() {
            return (vec![], total);
        }
        self.load((*trial.data).clone());
        let why = "restores the scan after an independent alignment change";
        (
            vec![
                step(0, &first, used, first.status == Status::Valid, why),
                step(1, &second, n, second.status == Status::Valid, why),
            ],
            total,
        )
    }

    pub(crate) fn retry_failed_scan(&mut self, limit: usize) -> (Vec<Step>, i64) {
        let original = self.data.clone();
        let mut log: Vec<Step> = vec![];
        let mut total = 0;
        let mut first = 0;
        for j in 0..limit.min(2) {
            let (pick, tried, _) =
                self.alignment_retry(None, self.max_tries - total, j == 0 && limit >= 2, false);
            total += tried;
            let Some(pick) = pick else { break };
            if j > 0
                && (Some(pick.rb) == log[0].rb
                    || (pick.g0() - first).abs() < (self.geo().mcux * self.ns) as i64)
            {
                break;
            }
            first = pick.g0();
            self.load(toggle(&self.data, &pick));
            log.push(step(
                j,
                &pick,
                tried,
                self.d.valid,
                "reconstructs a complete entropy scan",
            ));
            if self.d.valid {
                return (log, total);
            }
        }
        if !log.is_empty() {
            self.load((*original).clone())
        }
        (vec![], total)
    }

    pub(crate) fn retry_after_offset(&mut self, log: &mut Vec<Step>) -> i64 {
        let edits: Vec<_> = log
            .iter()
            .enumerate()
            .filter_map(|(i, s)| s.accepted.then_some(i))
            .collect();
        let &[i, j] = edits.as_slice() else { return 0 };
        let (first, later) = (&log[i], &log[j]);
        if first.mode != "valid"
            || later.mode != "valid"
            || first.score <= 0.
            || later.score >= 0.
            || later.rb >= first.rb
        {
            return 0;
        }
        let (Some(rb), Some(bit), Some(prev)) = (first.rb, first.bit, later.rb) else {
            return 0;
        };
        let mut data = (*self.data).clone();
        data[rb] ^= 128 >> bit;
        let Ok(mut trial) = Repairer::new(data, false) else {
            return 0;
        };
        if trial.d.valid {
            return 0;
        }
        trial.max_tries = self.max_tries;
        let (pick, mut tries, records) =
            trial.alignment_retry(None, 16384.min(self.max_tries), false, false);
        let Some(pick) = pick else { return tries };
        if pick.kind != Some(KindTag::End)
            || records.len() != 1
            || pick.sc() >= 0.
            || (pick.rb, pick.bit) == (rb, bit)
        {
            return tries;
        }
        let record = &records[0];
        let (lo, hi) = record.bytes;
        if !(lo..hi).contains(&rb)
            || prev >= lo
            || record.pool.iter().skip(1).any(|c| c.sc() < pick.sc() + 64.)
        {
            return tries;
        }
        let win = trial.make_window(None, record.win.0, record.win.1);
        let mut old = trial.eval_flip(rb, bit, win.strip);
        tries += 1;
        if old.status == Status::Pending {
            trial.finish_pending(&mut old, win.strip)
        }
        if old.status != Status::Valid || old.kind != Some(KindTag::End) {
            return tries;
        }
        trial.score(&mut old, &win, false);
        if old.sc() >= 0. || old.sc() - pick.sc() < 128. || old.rk() - pick.rk() < 128. {
            return tries;
        }
        trial.load(toggle(&trial.data, &pick));
        if !trial.d.valid || trial.impossible_scan() {
            return tries;
        }
        self.load((*trial.data).clone());
        log[i].accepted = false;
        log[i].rolled_back = true;
        log.push(step(
            log.len(),
            &pick,
            tries,
            true,
            "rechecks the continuation after correcting an earlier predictor",
        ));
        tries
    }
}

type Alternative = (Cand, Cand, Vec<u8>);

impl Repairer {
    pub(crate) fn competing_pair(
        &mut self,
        original: &[u8],
        incumbent: &Cand,
        records: &[ResultEntry],
        budget: i64,
    ) -> (Option<Alternative>, i64) {
        let Some(g) = self.first_conflict() else {
            return (None, 0);
        };
        let row = (self.geo().mcux * self.ns) as i64;
        let mut used = 0;
        let first = if g as i64 + row <= incumbent.g0() {
            let Ok(mut source) = Repairer::new(original.to_vec(), false) else {
                return (None, 0);
            };
            let (first, n) = source.conflict_slip(g, true, budget, false);
            used = n;
            let Some(first) = first else {
                return (None, used);
            };
            Some(first)
        } else if incumbent.kind == Some(KindTag::End) {
            let first = records
                .iter()
                .find(|r| r.pool.iter().any(|p| p.id == incumbent.id) && r.partial.is_some())
                .and_then(|r| r.partial.clone());
            if first.is_none() {
                return (None, 0);
            }
            first
        } else if (g as i64) < incumbent.g0() + row {
            return (None, 0);
        } else {
            None
        };

        let (first, second, data) = if let Some(first) = first {
            let Ok(mut trial) = Repairer::new(toggle(original, &first), false) else {
                return (None, used);
            };
            if trial.d.valid || !trial.d.bogus.is_empty() || trial.d.eoi.is_none() {
                return (None, used);
            }
            let Some(g) = trial.first_conflict() else {
                return (None, used);
            };
            if g as i64 - first.g0() < row {
                return (None, used);
            }
            let m = (g / self.ns) as i64;
            let n = trial.d.n as i64;
            if trial
                .raw_range((m - 4).max(0), (m + 5).min(n))
                .is_none_or(|raw| cost(raw) > budget - used)
            {
                return (None, used);
            }
            let out = trial.search(&[shift_hint(m, 4, 4, 0.)], (0, n));
            used += out.tries;
            let Some(second) = out.best else {
                return (None, used);
            };
            if out.mode != "valid"
                || !second.rk().is_finite()
                || !second.sc().is_finite()
                || second.sc() >= -128.
                || second.g0() > g as i64
                || out.results[0]
                    .pool
                    .iter()
                    .skip(1)
                    .any(|peer| peer.rk() < second.rk() + 128.)
            {
                return (None, used);
            }
            (first, second, trial.data)
        } else {
            let (pick, tried) = self.conflict_slip(g, false, budget, false);
            used = tried;
            let Some(second) = pick else {
                return (None, used);
            };
            (incumbent.clone(), second, self.data.clone())
        };
        if second.rb <= first.rb || second.g0() - first.g0() < row {
            return (None, used);
        }
        let Ok(checked) = Repairer::new(toggle(&data, &second), false) else {
            return (None, used);
        };
        if !checked.d.valid || checked.first_conflict().is_some() {
            return (None, used);
        }
        (Some((first, second, (*checked.data).clone())), used)
    }

    pub(crate) fn predictor_before_shift(&mut self, blocked: (usize, u8, i64)) -> (Vec<Step>, i64) {
        let g = blocked.2;
        let width = self.geo().mcux as i64;
        let Some(bad) = self.first_conflict() else {
            return (vec![], 0);
        };
        if bad as i64 + width * self.ns as i64 >= g {
            return (vec![], 0);
        }
        let Some((h, v)) = self.standard_sampling() else {
            return (vec![], 0);
        };
        let si = self.geo().blk_comp[bad];
        let Ok(mut trial) = Repairer::new((*self.data).clone(), false) else {
            return (vec![], 0);
        };
        trial.max_tries = self.max_tries;
        let mut total = 0;
        let mut fixes = vec![];
        for j in 0..2 {
            let (mut hints, bounds) = trial.damage_hints();
            if j == 0 {
                hints.retain(|hint| {
                    hint.kind == HintKind::Dc
                        && hint.comp == si
                        && hint.z >= trial.z_strong
                        && hint.cons >= 1.
                        && (0..width).contains(&((bad / trial.ns) as i64 - hint.m))
                });
                if hints.len() != 1 {
                    return (vec![], total);
                }
            } else if hints
                .first()
                .is_none_or(|hint| hint.kind != HintKind::Shift)
            {
                return (vec![], total);
            }
            let hint = &hints[0];
            let lo = bounds.0.max(hint.m - hint.back);
            let hi = (trial.d.n as i64).min(hint.m + hint.fwd + 1);
            if lo >= hi
                || trial
                    .raw_range(lo, hi)
                    .is_none_or(|raw| cost(raw) + total > self.max_tries.min(16384))
            {
                return (vec![], total);
            }
            let out = trial.search(std::slice::from_ref(hint), bounds);
            total += out.tries;
            let Some(c) = out.best else {
                return (vec![], total);
            };
            if c.kind != Some(KindTag::Sync) || c.sc().max(c.rk()) >= -512. {
                return (vec![], total);
            }
            if j == 0 {
                let Some(delta) = &c.delta else {
                    return (vec![], total);
                };
                if out.mode != "partial"
                    || c.shift != 0
                    || c.g0() > bad as i64
                    || c.g_sync != Some(c.g0() + 1)
                    || delta[si] == 0
                    || !trial.supports_offset(&c, si, false, false)
                    || (delta[si] as f64 * trial.qdc[si] as f64 + hint.level).abs()
                        > trial.qdc[si] as f64
                    || out.results[0].pool.iter().any(|p| {
                        (p.rb, p.bit) != (c.rb, c.bit)
                            && (p.rk() < c.rk() + 128. || p.sc() < c.sc() + 128.)
                    })
                {
                    return (vec![], total);
                }
            } else if out.mode != "valid"
                || (c.rb, c.bit, c.g0()) != blocked
                || out.results[0].valid != 1
                || trial.suffix_color_conflict(&c)
            {
                return (vec![], total);
            }
            trial.load(toggle(&trial.data, &c));
            if trial.d.valid != (j == 1)
                || trial
                    .first_conflict()
                    .is_some_and(|k| j == 1 || (k as i64) < g)
            {
                return (vec![], total);
            }
            fixes.push(step(
                j,
                &c,
                out.tries,
                j == 1,
                "predictor and alignment corrections restore feasible colors",
            ));
        }
        let tables: Vec<_> = trial.geo().slot_comp.iter().map(|&s| trial.qt[s]).collect();
        if trial
            .pix
            .chunks_exact(self.ns)
            .any(|p| rgb_overflow(p, h, v) > 0. && rgb_conflicts(p, &tables, h, v))
        {
            return (vec![], total);
        }
        self.load((*trial.data).clone());
        (fixes, total)
    }
}
