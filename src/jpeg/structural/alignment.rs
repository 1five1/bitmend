use super::*;

type Alignment = (Option<Cand>, i64, Vec<ResultEntry>);

struct Retry {
    lo: i64,
    hi: i64,
    budget: i64,
    small: bool,
    tries: i64,
    records: Vec<ResultEntry>,
}

impl Retry {
    fn finish(self, pick: Option<Cand>) -> Alignment {
        (pick, self.tries, self.records)
    }
    fn scan(
        &mut self,
        r: &mut Repairer,
        first: i64,
        last: i64,
        strength: f64,
        pending: i64,
        physical: bool,
    ) -> Option<Cand> {
        let (first, last) = (first.max(self.lo), last.min(self.hi - 1));
        if first > last || cost(r.raw_range(first, last + 1)?) > self.budget - self.tries {
            return None;
        }
        let m = (first + last) / 2;
        let mut hint = shift_hint(m, m - first, last - m, strength);
        hint.pending = pending;
        hint.physical = physical;
        hint.small_shift = self.small;
        let out = r.search(&[hint], (self.lo, self.hi));
        let start = self.records.len();
        self.tries += out.tries;
        self.records.extend(out.results);
        let c = out.best?;
        if !c.sc().is_finite() || !c.rk().is_finite() {
            return None;
        }
        for peer in &self.records.get(start)?.pool {
            if (peer.rb, peer.bit) == (c.rb, c.bit) {
                continue;
            }
            if physical {
                if peer.sc() < c.sc() + 8. || peer.rk() < c.rk() + 8. {
                    return None;
                }
            } else if peer.rk() < c.rk() + 64. {
                return None;
            }
        }
        Some(c)
    }
}

fn location(lo: i64, hi: i64, raw: (usize, usize)) -> ResultEntry {
    ResultEntry {
        window: 0,
        hint: shift_hint(lo, 0, hi - lo - 1, 0.),
        win: (lo, hi),
        bytes: raw,
        valid: 1,
        pool: Vec::new(),
        more: Vec::new(),
        partial: None,
        slips: Vec::new(),
        base: 0.,
        tries: 0,
    }
}

impl Repairer {
    fn flat_interrupt(&mut self, lo: i64, hi: i64, shift: i64, budget: i64) -> Alignment {
        let ns = self.ns as i64;
        let mut textured = vec![false; self.pix.len()];
        for &ac in &self.d.ac {
            textured[(ac >> 17) as usize] = true
        }
        let end = hi.min(hi + shift);
        let mut marks = vec![lo - 1];
        marks.extend(
            (lo..end)
                .filter(|&m| textured[(m * ns) as usize..((m + 1) * ns) as usize].contains(&true)),
        );
        marks.push(end);
        let gaps: Vec<_> = marks
            .windows(2)
            .enumerate()
            .filter_map(|(i, p)| (p[1] - p[0] > 8).then_some(i))
            .collect();
        let mut tries = 0;
        let mut found = None;
        let mut records = Vec::new();
        self.blkpos_init();
        for pair in gaps.windows(2) {
            let (a, b) = (marks[pair[0] + 1], marks[pair[1]]);
            if b - a >= 8 || a < 8 || b + 9 > hi {
                continue;
            }
            let region = &self.d.dc[((a - 8) * ns) as usize..((b + 9) * ns) as usize];
            let row = &region[..self.ns];
            if !region.chunks_exact(self.ns).all(|s| s == row) {
                continue;
            }
            let Some(raw) = self.raw_range(a, b + 1) else {
                return (None, tries, vec![]);
            };
            if tries + cost(raw) > budget {
                return (None, tries, vec![]);
            }
            for rb in raw.0..raw.1 {
                for bit in 0..8 {
                    let mut c = self.eval_flip(rb, bit, (a, hi.min(b + 2 - shift)));
                    tries += 1;
                    if c.status != Status::Valid
                        || c.shift != -shift
                        || c.delta.is_none()
                        || c.any_delta()
                        || !c.rec.ra.is_empty()
                        || c.g0() / ns != a
                        || c.g_sync != Some(c.g0() + c.nrec() as i64)
                        || textured[(a * ns) as usize..c.g0() as usize].contains(&true)
                    {
                        continue;
                    }
                    let start = c.g_sync.unwrap() - c.shift * ns;
                    if start < 0
                        || (start < (b + 1) * ns
                            && textured[start as usize..((b + 1) * ns) as usize].contains(&true))
                    {
                        continue;
                    }
                    if c.rec
                        .rd
                        .iter()
                        .enumerate()
                        .any(|(j, &x)| x != row[(c.g0() as usize + j) % self.ns])
                    {
                        continue;
                    }
                    if found.is_some() {
                        return (None, tries, vec![]);
                    }
                    self.score(&mut c, &self.make_window(None, a, b + 1), false);
                    found = Some(c);
                    records.push(location(a, b + 1, raw));
                }
            }
        }
        (found, tries, records)
    }

    fn alignment_votes(&self, start: i64, end: i64, span: i64, limit: f32) -> Vec<f64> {
        if span <= 0 || end - start < span {
            return vec![];
        }
        let rows: Vec<_> = (start..end).collect();
        let (a, c) = self.alignment(&rows, self.geo().mcux as i64);
        let (b, d) = self.alignment(&rows, span);
        let mut sum = Vec::with_capacity(rows.len() + 1);
        sum.push(0.);
        for i in 0..rows.len() {
            let x = (a[i] / b[i]).ln().clamp(-limit, limit);
            let y = (c[i] / d[i]).ln().clamp(-limit, limit);
            sum.push(sum[i] + (x as f64 + y as f64));
        }
        sum.windows(span as usize + 1)
            .map(|p| (p[span as usize] - p[0]) / (2 * span) as f64)
            .collect()
    }

    fn useful_shift(&self, c: &Cand, shift: i64) -> bool {
        c.shift == -shift
            && c.status == Status::Valid
            && c.sc() < -128.
            && c.rk() < 0.
            && !self.suffix_color_conflict(c)
    }

    fn first_bad_dc(&self, start: i64, stop: i64) -> Option<i64> {
        (start * self.ns as i64..stop * self.ns as i64).find(|&g| {
            bad_dc(
                self.d.dc[g as usize],
                self.qdc[self.geo().blk_comp[g as usize]],
            )
        })
    }

    pub(crate) fn alignment_retry(
        &mut self,
        incumbent: Option<&Cand>,
        budget: i64,
        paired: bool,
        compare: bool,
    ) -> Alignment {
        let width = self.geo().mcux as i64;
        let ns = self.ns as i64;
        let mut bad = self.d.iv.iter().filter(|iv| !iv.valid);
        let Some(iv) = bad.next() else {
            return (None, 0, vec![]);
        };
        if bad.next().is_some() || !self.d.bogus.is_empty() || self.d.eoi.is_none() {
            return (None, 0, vec![]);
        }
        let (lo, hi) = (iv.m0, iv.m1);
        let count = iv.starts.len() as i64 - 1;
        let shift = count - (hi - lo);
        let budget = if incumbent.is_some() {
            budget.min(16384)
        } else {
            budget
        };
        let outside = incumbent.is_some_and(|c| self.shift_outside(c));
        let broad = !outside
            && incumbent.is_some_and(|c| {
                c.delta
                    .as_ref()
                    .is_some_and(|d| d.iter().any(|v| v.abs() > 2))
            });
        if broad && !compare {
            return (None, 0, vec![]);
        }
        let mut r = Retry {
            lo,
            hi,
            budget,
            small: incumbent.is_some() && !broad,
            tries: 0,
            records: Vec::new(),
        };
        if let Some(stop) = iv.err_mcu {
            if incumbent.is_none()
                && hi - stop > width
                && matches!(iv.why, Some(Why::Code | Why::Overflow))
            {
                let cap = (8000000 / ((hi - stop) * ns)).clamp(12, 64);
                let pick = r
                    .scan(self, stop - 24, stop + 1, 0., cap, false)
                    .filter(|c| {
                        c.kind == Some(KindTag::End)
                            && c.status == Status::Valid
                            && c.nrec() >= (width * ns) as usize
                    });
                return r.finish(pick);
            }
        }
        if shift == 0
            || shift.abs() >= width / 2
            || hi - lo < 3 * width
            || !iv
                .starts
                .last()
                .is_some_and(|&pos| padding_ok(&self.d.buf, pos, iv.bit_end))
        {
            return r.finish(None);
        }
        let span = width + shift;
        let start = lo + width.max(span);
        let strength = self.alignment_votes(
            start,
            hi.min(lo + count),
            span,
            if r.small { 1. } else { 3. },
        );
        if strength.is_empty() {
            return r.finish(None);
        }
        let first = argmax64(&strength);
        let z = strength[first];
        let mut last = first;
        while last + 1 < strength.len() && strength[last + 1] == z {
            last += 1
        }
        let m = start + first as i64;
        if let Some(old) = incumbent {
            if z < 0.05 {
                return r.finish(None);
            }
            let pos = old.g0() / ns;
            let plateau = last - first > 96;
            let pick = if plateau {
                if outside || broad {
                    return r.finish(None);
                }
                let (pick, n, records) = self.flat_interrupt(lo, hi, shift, budget);
                r.tries = n;
                r.records = records;
                pick.filter(|p| {
                    p.g0() / ns >= m
                        && p.g0() / ns <= start + last as i64
                        && (p.g0() - old.g0()).abs() <= width * ns
                })
            } else if broad {
                if z < 0.08 || (pos - m).abs() <= 20 || (pos - m).abs() > width.min(96) {
                    return r.finish(None);
                }
                let p = r.scan(
                    self,
                    (m - 48).min(pos - 1),
                    (m + 48).max(pos + 1),
                    z,
                    12,
                    true,
                );
                p.filter(|p| {
                    p.sc().max(p.rk()) < -512.
                        && !r.records[0]
                            .pool
                            .iter()
                            .skip(1)
                            .any(|x| x.rk() < p.rk() + 32. || x.sc() < p.sc() + 32.)
                })
            } else {
                let radius = (width / 3).clamp(20, 64);
                r.scan(self, m - radius, m + radius, z, 12, false)
            };
            let Some(mut pick) = pick else {
                return r.finish(None);
            };
            if !self.useful_shift(&pick, shift) || self.shift_outside(&pick) {
                return r.finish(None);
            }
            if !outside {
                let (mut a, mut b) = r.records[0].win;
                if plateau {
                    a = a.min(pos);
                    b = b.max(pos + 1)
                }
                if r.tries >= budget || !(a..b).contains(&pos) {
                    return r.finish(None);
                }
                let win = self.make_window(None, a, b);
                let mut prev = self.eval_flip(old.rb, old.bit, win.strip);
                r.tries += 1;
                if prev.status != Status::Valid {
                    return r.finish(None);
                }
                self.score(&mut prev, &win, false);
                if plateau {
                    self.score(&mut pick, &win, false);
                    if !self.useful_shift(&pick, shift) {
                        return r.finish(None);
                    }
                }
                let factor = if broad { 2. } else { 1.2 };
                if pick.sc() >= factor * prev.sc() || pick.rk() >= factor * prev.rk() {
                    return r.finish(None);
                }
            }
            return r.finish(Some(pick));
        }
        if z >= 0.04 && last - first <= 96 {
            let radius = if first == last { 48 } else { 20 };
            if let Some(p) = r.scan(self, m - radius, start + last as i64 + radius, z, 12, false) {
                if self.useful_shift(&p, shift)
                    || (paired
                        && p.kind == Some(KindTag::Sync)
                        && p.nrec() <= 16
                        && p.status == Status::Invalid
                        && p.shift.signum() == -shift.signum()
                        && p.shift.abs() < shift.abs()
                        && p.sc() < -512.
                        && p.rk() < 0.)
                {
                    return r.finish(Some(p));
                }
            }
        }
        if (0.02..0.12).contains(&z) && z * span as f64 > 4. {
            let radius = width.min(192);
            if let Some(p) = r
                .scan(self, m - radius, m + radius, z, 12, false)
                .filter(|p| self.useful_shift(p, shift))
            {
                return r.finish(Some(p));
            }
        }
        if let Some(g) = self.first_bad_dc(lo, hi.min(hi + shift)) {
            let m = g / ns;
            let pick = r
                .scan(self, m - (2 * width).min(160), m + 16, 0., 12, true)
                .filter(|p| self.useful_shift(p, shift) && p.g0() <= g);
            r.finish(pick)
        } else {
            let (pick, used, more) = self.flat_interrupt(lo, hi, shift, budget - r.tries);
            r.tries += used;
            r.records.extend(more);
            r.finish(pick)
        }
    }

    pub(super) fn secondary_alignment(&mut self, budget: i64, pair: bool) -> (Option<Cand>, i64) {
        let (d, w) = (&self.d, self.geo().mcux as i64);
        if d.iv.len() != 1 || d.eoi.is_none() || !d.bogus.is_empty() {
            return (None, 0);
        }
        let iv = &d.iv[0];
        let n = d.n as i64;
        let Some(&end) = iv.starts.last() else {
            return (None, 0);
        };
        let count = iv.starts.len() as i64 - 1;
        let net = count - n;
        let padded = padding_ok(&d.buf, end, iv.bit_end);
        let (center, shift, lo, hi) = if padded {
            let shift = if pair {
                if !(2..=8).contains(&net.abs()) || net % 2 != 0 {
                    return (None, 0);
                }
                -net / 2
            } else {
                if net.abs() != 1 {
                    return (None, 0);
                }
                -net
            };
            let span = w - shift;
            let start = w.max(span);
            let mut gain = self.alignment_votes(start, n.min(count), span, 3.);
            if gain.is_empty() {
                return (None, 0);
            }
            let mut centers = [0; 2];
            for center in &mut centers {
                let j = argmax64(&gain);
                if gain[j] < if pair { 0.05 } else { 0.01 } {
                    return (None, 0);
                }
                *center = start + j as i64;
                let last = (j + w as usize + 1).min(gain.len());
                gain[j.saturating_sub(w as usize)..last].fill(f64::NEG_INFINITY);
            }
            let center = if pair {
                centers[0].min(centers[1])
            } else {
                centers[1]
            };
            (center, shift, (center - 24).max(0), n.min(center + 25))
        } else {
            if pair || iv.err_mcu.is_none_or(|m| m < n - w) {
                return (None, 0);
            }
            (n - 1, 0, (n - w.min(128)).max(0), n)
        };
        if self.raw_range(lo, hi).is_none_or(|raw| cost(raw) > budget) {
            return (None, 0);
        }
        let result = self.search(
            &[shift_hint(center, center - lo, hi - center - 1, 0.)],
            (0, n),
        );
        let pick = result.best.filter(|c| {
            result.mode == (if pair { "partial" } else { "valid" })
                && c.shift == shift
                && c.kind == Some(if padded { KindTag::Sync } else { KindTag::End })
                && c.sc().is_finite()
                && c.rk().is_finite()
                && c.sc().max(c.rk()) < -512.
                && !result.results[0]
                    .pool
                    .iter()
                    .skip(1)
                    .any(|p| p.rk() < c.rk() + 128.)
        });
        (pick, result.tries)
    }

    pub(crate) fn boundary_recheck(&mut self, incumbent: &Cand) -> Alignment {
        let (d, w) = (&self.d, self.geo().mcux as i64);
        let n = d.n as i64;
        if d.iv.len() != 1 || !d.bogus.is_empty() || d.eoi.is_none() || n < 3 * w {
            return (None, 0, vec![]);
        }
        let iv = &d.iv[0];
        let shift = incumbent.shift;
        if shift <= 0
            || shift >= w / 2
            || n - iv.starts.len() as i64 + 1 != shift
            || !iv
                .starts
                .last()
                .is_some_and(|&p| padding_ok(&d.buf, p, iv.bit_end))
            || !self.shift_outside(incumbent)
        {
            return (None, 0, vec![]);
        }
        let bad = self.first_bad_dc(0, n - shift);
        let ns = self.ns as i64;
        let (mut tries, mut checked) = (0, 0);
        let mut pool = Vec::new();
        self.blkpos_init();
        for (lo, hi) in [(0, w), (n - w, n)] {
            if bad.is_some_and(|g| lo * ns > g) {
                continue;
            }
            let Some(raw) = self.raw_range(lo, hi) else {
                return (None, tries, vec![]);
            };
            if tries + cost(raw) > self.max_tries.min(16384) {
                return (None, tries, vec![]);
            }
            let win = self.make_window(None, lo, hi);
            for rb in raw.0..raw.1 {
                for bit in 0..8 {
                    let mut c = self.eval_flip(rb, bit, win.strip);
                    tries += 1;
                    if c.status != Status::Valid
                        || c.shift != shift
                        || c.delta.is_none()
                        || !(lo..hi).contains(&(c.g0() / ns))
                        || c.g_sync != Some(c.g0() + c.nrec() as i64)
                        || bad.is_some_and(|g| c.g0() > g)
                        || (bad.is_none() && c.delta.as_ref().unwrap().iter().any(|x| x.abs() > 1))
                    {
                        continue;
                    }
                    checked += 1;
                    if checked > 128 {
                        return (None, tries, vec![]);
                    }
                    if c.rec.rd.iter().enumerate().any(|(i, &x)| {
                        bad_dc(x, self.qdc[self.geo().blk_comp[c.g0() as usize + i]])
                    }) || self.shift_outside(&c)
                    {
                        continue;
                    }
                    self.score(&mut c, &win, false);
                    pool.push((c, (lo, hi), raw));
                }
            }
        }
        pool.sort_by(|a, b| a.0.rk().total_cmp(&b.0.rk()));
        let Some((best, bounds, _)) = pool.first() else {
            return (None, tries, vec![]);
        };
        let z = best.rk().max(best.sc());
        if z > 8. * w as f64
            || pool.iter().skip(1).any(|(p, b, _)| {
                b != bounds || p.rk() < best.rk() + 128. || p.sc() < best.sc() + 128.
            })
            || ((pool.len() > 1 || best.any_delta()) && z >= -128.)
        {
            return (None, tries, vec![]);
        }
        let (best, (lo, hi), raw) = pool.swap_remove(0);
        (Some(best), tries, vec![location(lo, hi, raw)])
    }
}

impl Repairer {
    pub(crate) fn overlong_pixels(&self, k: usize, count: usize) -> Option<Vec<Block>> {
        let iv = self.d.iv.get(k)?;
        let n = (iv.m1 - iv.m0) as usize;
        let end = *iv.starts.get(n.checked_add(count)?)?;
        let pos = iv.starts[n];
        let mut preds = vec![0; self.geo().ncomp];
        let first = (iv.m1 as usize).checked_sub(1)? * self.ns;
        for (slot, &comp) in self.geo().slot_comp.iter().enumerate() {
            preds[comp] = self.d.dc[first + slot];
        }
        let mut rec = Rec::default();
        let span = decode_span(
            &self.d.w,
            pos,
            0,
            0,
            &mut preds,
            count as i64,
            count as i64,
            iv.bit_end,
            &self.sh.ctx,
            &mut rec,
            0,
            None,
            FAR,
            None,
        );
        if span.kind != Kind::End || span.pos != end || rec.rd.len() != count * self.ns {
            return None;
        }
        let mut blocks = vec![[0.; 64]; rec.rd.len()];
        for (block, &dc) in blocks.iter_mut().zip(&rec.rd) {
            block[0] = dc as f32;
        }
        for &a in &rec.ra {
            blocks[(a >> 17) as usize][ZIGZAG[((a >> 11) & 63) as usize]] =
                ((a & 2047) - 1024) as f32;
        }
        for (index, block) in blocks.iter_mut().enumerate() {
            *block = idct_block(block, &self.qt[self.geo().slot_comp[index % self.ns]]);
        }
        Some(blocks)
    }

    pub(crate) fn avoid_impossible_realignments(&self, pool: &mut [Cand], win: &Window) -> bool {
        let Some(first) = pool.first() else {
            return false;
        };
        if first.nrec() == 0 || first.nrec() > 16 {
            return false;
        }
        let impossible = |c: &Cand| {
            let (ids, pixels) = self.changed_blocks(c, win);
            let end = (c.g0() as usize) + c.nrec();
            let n = ids.partition_point(|&g| g < end);
            n != c.nrec() || self.impossible_blocks(&ids[..n], &pixels[..n])
        };
        if !impossible(first) {
            return false;
        }
        let alternative = pool.iter().take(16).enumerate().skip(1).find(|(_, p)| {
            p.g0 == first.g0
                && p.g_sync == first.g_sync
                && p.shift == first.shift
                && p.delta == first.delta
                && p.sc() < first.sc()
                && !impossible(p)
        });
        if let Some((i, _)) = alternative {
            pool[..=i].rotate_right(1)
        }
        true
    }

    pub(crate) fn preceding_slip(&self, pool: &mut [Cand], cands: &[Cand], win: &Window) {
        let Some(first) = pool.first() else { return };
        if first.delta.is_none() || first.sc() >= 0. || first.nrec() > 16 {
            return;
        }
        let ns = self.ns as i64;
        let m = first.g0() / ns;
        if !self.dc_strength.iter().any(|s| {
            s.iter()
                .take(m as usize + 1)
                .skip((m - 5).max(0) as usize)
                .any(|&v| v >= self.z_dc_min)
        }) {
            return;
        }
        let plain = |p: &Cand| {
            self.data[p.rb - 1] != 255
                && self.data[p.rb] != 255
                && self.data[p.rb] ^ (128 >> p.bit) != 255
        };
        let peers: Vec<_> = pool
            .iter()
            .enumerate()
            .filter(|(_, p)| {
                p.g0 == first.g0
                    && p.g_sync == first.g_sync
                    && p.shift == first.shift
                    && p.sc() < 0.
                    && p.delta.is_some()
                    && plain(p)
            })
            .collect();
        if peers.len() > 16 || !peers.iter().any(|(_, p)| p.delta != first.delta) {
            return;
        }
        let earliest = peers.iter().map(|(_, p)| p.rb).min().unwrap();
        let earlier: Vec<_> = cands
            .iter()
            .filter(|p| {
                p.kind == Some(KindTag::Sync)
                    && p.shift == 0
                    && p.g0() >= first.g0() - 5 * ns
                    && p.g0() < first.g0()
                    && p.g_sync.is_some_and(|g| g <= first.g0())
                    && (2..=8).contains(&p.nrec())
                    && p.delta
                        .as_ref()
                        .is_some_and(|d| d.iter().filter(|&&v| v != 0).count() >= 2)
                    && plain(p)
                    && p.rb < earliest
            })
            .collect();
        if earlier.is_empty() || earlier.len() * peers.len() > 256 {
            return;
        }
        let mut prefixes = Vec::new();
        for prev in earlier {
            let (mut ids, mut blocks) = self.changed_blocks(prev, win);
            let length = ids.partition_point(|&g| (g as i64) < first.g0());
            ids.truncate(length);
            blocks.truncate(length);
            if length as i64 != first.g0() - prev.g0() || self.impossible_blocks(&ids, &blocks) {
                continue;
            }
            let delta = prev.delta.as_ref().unwrap();
            let offset: Vec<_> = delta
                .iter()
                .zip(&self.qdc)
                .map(|(&x, &q)| x as f32 * q)
                .collect();
            prefixes.push((delta, ids, blocks, offset));
        }
        if prefixes.is_empty() {
            return;
        }
        let mut choices = Vec::new();
        for (i, c) in peers {
            let (ids, pixels) = self.changed_blocks(c, win);
            let n = c.nrec();
            if ids.len() < n || self.impossible_blocks(&ids[..n], &pixels[..n]) {
                continue;
            }
            let mut joined = Vec::new();
            let mut joint = Vec::new();
            for (prev, head, blocks, offset) in &prefixes {
                joined.clear();
                joined.extend_from_slice(head);
                joined.extend_from_slice(&ids);
                joint.clear();
                joint.extend_from_slice(blocks);
                joint.extend(
                    ids.iter()
                        .zip(&pixels)
                        .map(|(&g, p)| p.map(|x| x + offset[self.geo().blk_comp[g]])),
                );
                if self.impossible_blocks(&joined, &joint) {
                    continue;
                }
                let edge = self.cost_delta(win, &joined, &joint, false, None, true);
                let tv = sum_by_cast64(head.len() + n, |k| {
                    block_variation(&joint[k]) - block_variation(&self.pix[joined[k]])
                });
                let rank = edge + 0.75f64.min(0.25 * c.shift.abs() as f64) * tv;
                let delta: Vec<_> = prev
                    .iter()
                    .zip(c.delta.as_ref().unwrap())
                    .map(|(a, b)| a + b)
                    .collect();
                choices.push((rank, edge, delta, i));
            }
        }
        choices.sort_by(|a, b| a.0.total_cmp(&b.0));
        let Some(&(rank, edge, ref delta, i)) = choices.first() else {
            return;
        };
        if i == 0
            || edge > first.sc() - 100_f64.max(0.25 * first.sc().abs())
            || choices.iter().skip(1).any(|(r, e, d, _)| {
                *r < rank + 10. || *e <= edge || (d != delta && *e < edge + 100.)
            })
        {
            return;
        }
        let (begin, end) = self.d.iv_mcus[self.d.interval_of_mcu(m)];
        let displacement = pool[i].shift * ns;
        let Some(sync) = pool[i].g_sync else { return };
        let a = sync - displacement;
        let b = end * ns - displacement;
        if a < begin * ns
            || b > end * ns
            || a > b
            || !self.d.known[a as usize..b as usize].iter().all(|&x| x)
        {
            return;
        }
        for g in win.g_hi..(end * ns) as usize {
            let Some(source) = self.pix.get((g as i64 - displacement) as usize) else {
                return;
            };
            let si = self.geo().blk_comp[g];
            let off = delta[si] as f32 * self.qdc[si];
            if self.conflict(g, &source.map(|x| x + off)) {
                return;
            }
        }
        pool[..=i].rotate_right(1);
    }
}
