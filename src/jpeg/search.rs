use super::local::activity;
use super::repair::*;
use super::scan::*;
use crate::numpy::*;

const HELD: usize = 64 << 20;

pub(crate) fn log1p64(x: f64) -> f64 {
    x.ln_1p()
}

fn mean_f64(v: &[f64]) -> f64 {
    sum64(v) / v.len() as f64
}

pub(crate) struct SearchOut {
    pub best: Option<Cand>,
    pub mode: &'static str,
    pub tries: i64,
    pub results: Vec<ResultEntry>,
}

impl Repairer {

    pub(crate) fn onset_evidence(&self, c: &Cand, si: usize, d: f64) -> bool {
        let geo = self.geo();
        let mut g = c.g0() as usize;
        while g < self.pix.len() && geo.blk_comp[g] != si {
            g += 1;
        }
        if g == self.pix.len() {
            return false;
        }
        let q = self.qdc[si] as f64;
        let mean = self.d.dc[g] as f64 * q;
        if (mean < -128.0 - q / 2.0 || mean > 127.0 + q / 2.0)
            && -128.0 - q / 2.0 <= mean + d
            && mean + d <= 127.0 + q / 2.0
        {
            return true;
        }
        let x = geo.blk_bx[g];
        if x == 0 {
            return false;
        }
        let h = geo.hv[si].0;
        let left = if x % h != 0 { g - 1 } else { g - self.ns + h - 1 };
        let (a, b) = (&self.pix[left], &self.pix[g]);
        let d32 = d as f32;
        let vals: [f32; 8] = std::array::from_fn(|r| {
            let e = 1.5f32 * (b[r * 8] - a[r * 8 + 7]) - 0.5f32 * (b[r * 8 + 1] - a[r * 8 + 6]);
            e.abs() - (e + d32).abs()
        });
        sum32(&vals) / 8.0 > (0.25 * d.abs()) as f32
    }

    pub(super) fn offset_edges(&self, c: &Cand, si: usize, segments: &[(i64, i64, i64)], delta: f32) -> bool {
        let mut gain = 0.0;
        for &(lo, hi, sign) in segments {
            let step = sign as f32 * delta;
            let jump = self.raw_jump(lo as usize..hi as usize, si, 0);
            gain += sum_by(jump.len(), |i| jump[i].abs() - (jump[i] + step).abs()) as f64;
            if segments.len() == 1 && c.nrec() == 1 {
                let inner = self.raw_jump(lo as usize..hi as usize, si, 1);
                let new = sum_by(inner.len(), |i| (inner[i] + step).abs());
                let old = sum_by(inner.len(), |i| inner[i].abs());
                if new >= old && !self.restores_means(c) {
                    return false;
                }
            }
        }
        if gain <= 0.0 {
            return false;
        }
        let first = c.g0() as usize;
        let fixed = self.rec_pixels(c);
        let before = &self.pix[first..first + fixed.len()];
        if sum32(&activity(&fixed)) > sum32(&activity(before)) + 0.05 {
            if self.shift_outside(c) {
                return false;
            }
        } else if segments.len() > 1 || self.restores_means(c) {
            return true;
        }
        let geo = self.geo();
        let mut old = Vec::new();
        let mut new = Vec::new();
        for (i, block) in fixed.iter().enumerate() {
            let g = first + i;
            let x = geo.blk_bx[g];
            if x == 0 {
                continue;
            }
            let width = geo.hv[geo.blk_comp[g]].0;
            let left = g - if x % width != 0 { 1 } else { self.ns - width + 1 };
            if left < first {
                for y in 0..8 {
                    let reference = self.pix[left][8 * y + 7];
                    old.push((before[i][8 * y] - reference).abs());
                    new.push((block[8 * y] - reference).abs());
                }
            }
        }
        sum32(&new) < sum32(&old)
    }

    pub(crate) fn supports_offset(&self, c: &Cand, si: usize, strict: bool, ac_violation: bool) -> bool {
        let Some(delta) = c.delta.as_ref() else { return false };
        if c.shift != 0 || delta[si] == 0 || self.qdc[si] <= 0.0 {
            return false;
        }
        let geo = self.geo();
        let width = geo.mcux as i64;
        let ns = self.ns as i64;
        let n = self.d.n as i64;
        let m = c.g0() / ns;
        let a = (c.g_sync.unwrap() + ns - 1).div_euclid(ns);
        let b = self.d.iv_mcus[self.d.interval_of_mcu(m)].1;
        if c.g_sync.is_some_and(|sync| sync > c.g0() + 1) {
            let start = c.g_sync.unwrap() as usize;
            let end = (b * ns) as usize;
            for (plane, &change) in delta.iter().enumerate() {
                if change == 0 {
                    continue;
                }
                let unit = self.qdc[plane] as f64;
                let low = -128.0 - unit / 2.0;
                let high = 127.0 + unit / 2.0;
                let (mut count, mut old, mut new) = (0usize, 0usize, 0usize);
                for g in start..end {
                    if geo.blk_comp[g] != plane {
                        continue;
                    }
                    let prior = self.d.dc[g] as f64 * unit;
                    let corrected = prior + change as f64 * unit;
                    count += 1;
                    old += (prior < low || prior > high) as usize;
                    new += (corrected < low || corrected > high) as usize;
                }
                if count >= 8 && 2 * new > count && new > old {
                    return false;
                }
            }
        }
        let d = (delta[si] as f32 * self.qdc[si]) as f64;
        let scale = (8 * geo.hv[si].0) as f64;
        let top = &self.tops.as_ref().unwrap()[si];
        let boundaries = [
            (a.max(width), (m + width).min(b), 1i64),
            ((a + width).max(b), (b + width).min(n), -1i64),
        ];
        let mut cnt = 0usize;
        let mut improvement = 0.0f64;
        let mut segments: Vec<(i64, i64, i64)> = Vec::new();
        for (mut lo, hi, sign) in boundaries {
            while lo < hi {
                let end = hi.min((lo.div_euclid(width) + 1) * width);
                if end - lo >= 4 {
                    let f = sign as f64 / scale;
                    let gain: Vec<f64> = top[lo as usize..end as usize]
                        .iter()
                        .map(|&t| ((t * f).abs() - (t * f + d).abs()) / d.abs())
                        .collect();
                    let support = gain.iter().filter(|&&g| g > 0.0).count() as f64 / gain.len() as f64;
                    let gm = mean_f64(&gain);
                    if gm < 0.10 || support < 0.5 {
                        return false;
                    }
                    if support == 0.5 && (gm < 0.25 || !self.onset_evidence(c, si, d)) {
                        return false;
                    }
                    improvement += sum64(&gain);
                    cnt += gain.len();
                    segments.push((lo, end, sign));
                }
                lo = end;
            }
        }
        let minimum = if segments.len() < 2 || delta[si].abs() == 1 {
            0.5
        } else {
            0.2
        };
        if cnt == 0 || improvement < minimum * cnt as f64 {
            return false;
        }
        if !ac_violation && !self.offset_edges(c, si, &segments, d as f32) {
            return false;
        }
        if strict {
            if segments.len() < 2 || delta[si].abs() < 2 || !self.onset_evidence(c, si, d) {
                return false;
            }
            let (h, v) = geo.hv[si];
            let offset = geo.slot_comp.iter().position(|&x| x == si).unwrap();
            let bottom = offset + (v - 1) * h;
            let ns_u = self.ns;
            let mut edges: Vec<f64> = Vec::new();
            let mut direct: Vec<f32> = Vec::new();
            for &(lo, end, sign) in &segments {
                for t in lo..end {
                    edges.push(top[t as usize] * (sign as f64 / scale));
                    let mut diff = Vec::with_capacity(8 * h);
                    for hh in 0..h {
                        let row = &self.pix[t as usize * ns_u + offset + hh];
                        let above = &self.pix[(t - width) as usize * ns_u + bottom + hh];
                        for x in 0..8 {
                            diff.push(row[x] - above[56 + x]);
                        }
                    }
                    direct.push(sum32(&diff) / (8 * h) as f32 * sign as f32);
                }
            }
            let med = median64(&edges);
            let mg = mean_f64(&edges.iter().map(|e| e.abs() - (e + d).abs()).collect::<Vec<_>>());
            if (med + d).abs() > 0.25 * d.abs() || mg < 0.5 * d.abs() {
                return false;
            }
            let d32 = d as f32;
            let med = median32(&direct);
            let mg = mean32(&direct.iter().map(|e| e.abs() - (e + d32).abs()).collect::<Vec<_>>());
            if (med + d32).abs() > (0.25 * d.abs()) as f32 || mg < (0.5 * d.abs()) as f32 {
                return false;
            }
        }
        if c.g_sync == Some(c.g0() + 1) && !ac_violation {
            let typical = |offset: i64| -> f64 {
                let mut parts: Vec<f64> = Vec::new();
                for &(lo, end, sign) in &segments {
                    if lo + offset >= width && end + offset <= top.len() as i64 {
                        parts.extend(
                            top[(lo + offset) as usize..(end + offset) as usize]
                                .iter()
                                .map(|&t| t * sign as f64),
                        );
                    }
                }
                if parts.is_empty() {
                    0.0
                } else {
                    median64(&parts) / scale
                }
            };
            let narrow = segments.iter().any(|&(lo, end, sign)| {
                (median64(&top[lo as usize..end as usize]) * (sign as f64 / scale) + d).abs() > d.abs()
            });
            if narrow
                && !(segments.len() >= 2
                    && segments.iter().all(|s| s.2 == 1)
                    && self.onset_evidence(c, si, d)
                    && (typical(0) + d).abs() <= d.abs())
            {
                return false;
            }
            if delta[si].abs() <= 2 && segments.len() < 2 {
                return false;
            }
            if delta[si].abs() == 1
                && [-width, width].iter().any(|&o| typical(o) / d <= -0.5)
                && !self.onset_evidence(c, si, d)
            {
                return false;
            }
        }
        if m % width == 0 || (segments.len() == 1 && (a % width == 0 || m + width > n)) {
            return self.onset_evidence(c, si, d);
        }
        true
    }

    pub(crate) fn window_of<'a>(&self, best: &Cand, res: &'a [ResultEntry]) -> Option<&'a ResultEntry> {
        match best.win {
            Some(i) => res.get(i),
            None => res.iter().find(|w| w.pool.iter().any(|p| p.id == best.id)),
        }
    }

    pub(super) fn weak_chroma_step(&self, c: &Cand, res: &[ResultEntry]) -> bool {
        let Some(window) = self.window_of(c, res) else { return false };
        let h = &window.hint;
        h.kind == HintKind::Dc
            && h.comp != 0
            && c.nrec() == 1
            && -c.sc() < 0.5 * h.energy
            && c.delta.as_ref().is_some_and(|d| (d[h.comp] as f32 * self.qdc[h.comp]).abs() <= 1.)
            && !self.restores_means(c)
    }

    fn passes_break(&self, best: &Cand, r: &ResultEntry) -> bool {
        if self.d.valid || best.err_mcu.is_none_or(|e| e <= r.win.1) {
            return false;
        }
        let same = |c: &&Cand| c.rb == best.rb && c.bit == best.bit;
        let Some(own) = r.pool.iter().find(same) else { return false };
        r.pool.iter().filter(|c| !same(c)).all(|c| c.rk() > own.rk())
    }

    pub(crate) fn accept(&self, best: &Cand, mode: &str, res: &[ResultEntry]) -> (bool, String) {
        let Some(r) = self.window_of(best, res) else {
            return (false, "no window".into());
        };
        let h = &r.hint;
        let gain = -best.sc();
        if h.kind == HintKind::Dc {
            if gain < self.dc_gain_frac * h.energy.max(1.0) {
                return (false, "too little improvement at the predictor boundary".into());
            }
            if self.d.valid {
                if !self.supports_offset(best, h.comp, false, false) && !self.bounded_amplitude(best, h) {
                    return (false, "inconsistent predictor boundary".into());
                }
                if h.z < self.z_dc_min {
                    let si = h.comp;
                    let d = (best.delta.as_ref().unwrap()[si] as f32 * self.qdc[si]) as f64;
                    if best.g_sync == Some(best.g0() + 1) || !self.onset_evidence(best, si, d) {
                        return (false, "weak shift lacks independent evidence".into());
                    }
                }
            } else if self.sh.hdr.ri == 0
                && (best.g0() / self.ns as i64) % self.geo().mcux as i64 == 0
                && !self.onset_evidence(best, h.comp, -h.level)
            {
                return (false, "unconfirmed full-width edge".into());
            }
        }
        if mode == "valid" {
            if !self.d.valid {
                return (true, "restores the restart interval".into());
            }
            if h.kind != HintKind::Dc {
                return (false, "not a DC staircase".into());
            }
            return (
                true,
                format!("removes {:.0}% of the staircase", 100.0 * gain / h.energy.max(1.0)),
            );
        }
        let frac = gain / r.base.max(1.0);
        let ok = frac >= self.partial_frac && best.err_mcu.is_some_and(|e| e > r.win.1);
        if !ok && self.passes_break(best, r) {
            return (true, "reads on past the break".into());
        }
        (ok, format!("partial fix, edge cost -{:.0}%", 100.0 * frac))
    }

    pub(crate) fn finish_pending(&self, c: &mut Cand, strip: (i64, i64)) {
        let old = self.pending_blocks.get();
        self.pending_blocks.set(1 << 40);
        let c2 = self.eval_flip(c.rb, c.bit, strip);
        self.pending_blocks.set(old);
        let id = c.id;
        *c = c2;
        c.id = id;
    }

    fn score_packed(&self, c: &mut Cand, win: &Window, paired: bool) {
        let packed = c.packed.clone();
        c.open();
        self.score(c, win, paired);
        if !packed.is_empty() {
            c.rec = Rec::default();
            c.packed = packed;
        }
    }

    pub(crate) fn search(&mut self, hints: &[Hint], bounds: (i64, i64)) -> SearchOut {
        self.search_budget(hints, bounds, self.max_tries)
    }

    pub(crate) fn search_budget(&mut self, hints: &[Hint], bounds: (i64, i64), budget: i64) -> SearchOut {
        self.blkpos_init();
        let mut tried: FxMap<usize, ()> = FxMap::default();
        let mut results: Vec<ResultEntry> = Vec::new();
        let mut n_tries = 0i64;
        let mut fallback: Vec<Cand> = Vec::new();
        let valid_scan = self.d.valid;
        for (wi, h) in hints.iter().enumerate() {
            let (lo, hi) = self.d.iv_mcus[self.d.interval_of_mcu(h.m)];
            let m_lo = lo.max(bounds.0).max(h.m - h.back);
            let m_hi = hi.min(h.m + h.fwd + 1);
            if m_hi <= m_lo {
                continue;
            }
            let Some(rng) = self.raw_range(m_lo, m_hi) else {
                continue;
            };
            let win = self.make_window(Some(h.clone()), m_lo, m_hi);
            let mut cands: Vec<Cand> = Vec::new();
            let mut held = 0usize;
            let inert = if valid_scan && h.kind == HintKind::Dc {
                Some(self.dc_inert(m_lo, m_hi))
            } else {
                None
            };
            let start_count = n_tries;
            let mut trial = None;
            for rb in rng.0..rng.1 {
                if tried.contains_key(&rb) {
                    continue;
                }
                tried.insert(rb, ());
                n_tries += 8;
                let plain =
                    inert.as_ref().is_some_and(|s| !s.is_empty()) && self.data[rb] != 255 && self.data[rb - 1] != 255;
                let base = if plain { 8 * self.d.u_of(rb) } else { 0 };
                for bit in 0..8u8 {
                    if plain
                        && inert.as_ref().unwrap().contains_key(&(base + bit as i64))
                        && self.data[rb] ^ (128 >> bit) != 255
                    {
                        continue;
                    }
                    let c = self.trial_flip(&mut trial, rb, bit, win.strip);
                    if h.small_shift && c.status != Status::Pending && !c.small_shift() {
                        continue;
                    }
                    if valid_scan {
                        if c.status != Status::Valid {
                            continue;
                        }
                        if h.kind == HintKind::Dc && c.delta.as_ref().is_some_and(|d| {
                            !((d[h.comp] as f64) * h.level < 0.0)
                        }) {
                            continue;
                        }
                    } else if h.kind != HintKind::Shift && c.status == Status::Invalid
                        && c.err_mcu.unwrap_or(0) < win.strip.1
                    {
                        continue;
                    }
                    let size = 8 * (c.rec.rp.len() + c.rec.rd.len() + c.rec.ra.len());
                    if valid_scan || c.status == Status::Valid || held + size <= HELD {
                        held += size;
                        cands.push(c.clone());
                    } else {
                        let rec = std::mem::take(&mut c.rec);
                        cands.push(Cand { packed: rec.pack(), ..c.clone() });
                        c.rec = rec;
                    }
                }
            }
            let mut valid: Vec<usize> = (0..cands.len()).filter(|&i| cands[i].status == Status::Valid).collect();
            let mut partial = None;
            let pending: Vec<usize> = (0..cands.len())
                .filter(|&i| cands[i].status == Status::Pending)
                .collect();
            if valid.is_empty() && !pending.is_empty() && !valid_scan {
                for &i in &pending {
                    let mut c = std::mem::replace(&mut cands[i], self.new_cand(0, 0));
                    self.score_packed(&mut c, &win, true);
                    cands[i] = c;
                }
                let mut order = pending.clone();
                order.sort_by(|&a, &b| {
                    cands[a]
                        .rk()
                        .partial_cmp(&cands[b].rk())
                        .unwrap_or(std::cmp::Ordering::Equal)
                });
                let clear = order.len() == 1 || cands[order[0]].rk() + 128. < cands[order[1]].rk();
                for &i in order.iter().take(h.pending as usize) {
                    let mut c = std::mem::replace(&mut cands[i], self.new_cand(0, 0));
                    let (score, rank) = (c.sc(), c.rk());
                    self.finish_pending(&mut c, win.strip);
                    if clear
                        && i == order[0]
                        && h.kind == HintKind::StructMid
                        && c.status == Status::Invalid
                        && c.kind == Some(KindTag::Err)
                        && c.err_mcu.is_some_and(|m| m >= hi - 4)
                        && score < -128.
                    {
                        c.score = Some(score);
                        c.rank = Some(rank);
                        partial = Some(c.clone());
                    }
                    let ok = c.status == Status::Valid && (!h.small_shift || c.small_shift());
                    cands[i] = c;
                    if ok {
                        valid.push(i);
                    }
                }
            }
            let mut pool: Vec<Cand> = if valid_scan {
                std::mem::take(&mut cands)
            } else if !valid.is_empty() {
                valid.iter().map(|&i| cands[i].clone()).collect()
            } else {
                cands.retain(|c| {
                    matches!(c.status, Status::Invalid | Status::Pending)
                        && c.err_mcu.unwrap_or(0) >= win.strip.1
                });
                std::mem::take(&mut cands)
            };
            for c in pool.iter_mut() {
                self.score_packed(c, &win, false);
            }
            pool.sort_by(|a, b| a.rk().partial_cmp(&b.rk()).unwrap_or(std::cmp::Ordering::Equal));
            if !valid_scan
                && !valid.is_empty()
                && pool[0].shift != 0
                && !h.small_shift
                && !h.physical
                && partial.is_none()
                && !self.avoid_impossible_realignments(&mut pool, &win)
                && h.kind == HintKind::Shift
            {
                self.preceding_slip(&mut pool, &cands, &win);
                if pool.len() > 1 && self.prefer_sync_peer(&pool[0], &pool[1], &win) {
                    pool.swap(0, 1);
                }
            }
            for c in pool.iter_mut().take(5) {
                c.open();
            }
            for c in pool.iter_mut() {
                c.why = format!("{} [window {wi} {}]", c.why, h.kind.name());
            }
            self.log(|| {
                format!(
                    "  window {wi} [{} z={:.1}] MCU {m_lo}..{} (row {}) bytes {}-{} tries {} valid {} pool {} best {:.1} ({}) base {:.0}",
                    h.kind.name(),
                    h.z,
                    m_hi - 1,
                    m_lo / self.geo().mcux as i64,
                    rng.0,
                    rng.1,
                    n_tries - start_count,
                    valid.len(),
                    pool.len(),
                    pool.first().map(|c| c.sc()).unwrap_or(f64::NAN),
                    pool.first().map(|c| format!("{}:{}", c.rb, c.bit)).unwrap_or("-:-".into()),
                    win.base
                )
            });
            let mut entry = ResultEntry {
                partial: partial
                    .filter(|p| !valid.is_empty() && p.sc() + 128. < pool[0].sc() && p.rk() + 128. < pool[0].rk()),
                slips: pool
                    .iter()
                    .filter(|c| {
                        valid_scan && c.delta.is_some() && c.shift == 0 && c.g_sync == Some(c.g0() + 2) && c.nrec() == 2
                    })
                    .cloned()
                    .collect(),
                window: wi,
                hint: h.clone(),
                win: (m_lo, m_hi),
                bytes: rng,
                valid: valid.len(),
                pool: pool.iter().take(5).cloned().collect(),
                more: if valid_scan {
                    pool.iter().take(16).cloned().collect()
                } else {
                    Vec::new()
                },
                base: win.base,
                tries: n_tries - start_count,
            };
            if h.physical && pool.len() > 5 {
                entry.pool.push(
                    pool[5..]
                        .iter()
                        .min_by(|a, b| a.sc().total_cmp(&b.sc()))
                        .unwrap()
                        .clone(),
                );
                entry.pool.last_mut().unwrap().open();
            }
            results.push(entry);
            if !valid_scan && !valid.is_empty() {
                if pool[0].sc() <= 1.0 {
                    return SearchOut {
                        best: Some(pool[0].clone()),
                        mode: "valid",
                        tries: n_tries,
                        results,
                    };
                }
                fallback.push(pool[0].clone());
            }
            if n_tries >= budget {
                break;
            }
        }
        if !fallback.is_empty() {
            let mut bi = 0;
            for i in 1..fallback.len() {
                if fallback[i].sc() < fallback[bi].sc() {
                    bi = i;
                }
            }
            return SearchOut {
                best: Some(fallback.swap_remove(bi)),
                mode: "valid",
                tries: n_tries,
                results,
            };
        }
        let fin: Vec<(usize, Cand)> = results
            .iter()
            .enumerate()
            .flat_map(|(ri, r)| r.pool.iter().take(3).map(move |c| (ri, c.clone())))
            .collect();
        if fin.is_empty() {
            return SearchOut {
                best: None,
                mode: "none",
                tries: n_tries,
                results,
            };
        }
        let rs: Vec<&ResultEntry> = results.iter().filter(|r| !r.pool.is_empty()).collect();
        let lo = rs.iter().map(|r| r.win.0).min().unwrap();
        let hi = rs.iter().map(|r| r.win.1).max().unwrap();
        let common = self.make_window(None, lo, hi);
        let mut finalists: Vec<Cand> = Vec::new();
        let mut best_i = 0usize;
        for (ri, c) in fin {
            let mut c2 = self.eval_flip(c.rb, c.bit, common.strip);
            if c2.status == Status::Pending && c.status != Status::Pending {
                self.finish_pending(&mut c2, common.strip);
            }
            self.score(&mut c2, &common, false);
            c2.win = Some(ri);
            c2.why = c.why.clone();
            finalists.push(c2);
            let last = finalists.len() - 1;
            if last == 0 || finalists[last].rk() < finalists[best_i].rk() {
                best_i = last;
            }
        }
        let mut best = finalists[best_i].clone();
        if valid_scan && best.delta.is_some() && self.accept(&best, "valid", &results).0 {
            match self.resolve_offset(best, &common, &results) {
                Some(b) => best = b,
                None => {
                    return SearchOut {
                        best: None,
                        mode: "ambiguous",
                        tries: n_tries,
                        results,
                    }
                }
            }
        } else if valid_scan {
            let mut order: Vec<usize> = (0..finalists.len()).collect();
            order.sort_by(|&a, &b| {
                finalists[a]
                    .rk()
                    .partial_cmp(&finalists[b].rk())
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            for i in order {
                let item = &finalists[i];
                if item.win == best.win
                    || item.status != Status::Valid
                    || item.delta.is_none()
                    || !self.accept(item, "valid", &results).0
                {
                    continue;
                }
                let comp = results[item.win.unwrap()].hint.comp;
                if self.supports_offset(item, comp, true, false) {
                    best = item.clone();
                    break;
                }
            }
        }
        self.log(|| {
            format!(
                "  common strip MCU {:?}: best {}:{} score {:.0}",
                common.strip,
                best.rb,
                best.bit,
                best.sc()
            )
        });
        let mode = if best.status == Status::Valid {
            "valid"
        } else {
            "partial"
        };
        SearchOut {
            best: Some(best),
            mode,
            tries: n_tries,
            results,
        }
    }

    pub(crate) fn rescore(&self, c: &Cand, win_idx: Option<usize>, common: &Window) -> Cand {
        let mut item = self.eval_flip(c.rb, c.bit, common.strip);
        item.win = win_idx;
        self.score(&mut item, common, false);
        item
    }

    fn resolve_offset(&self, winner: Cand, common: &Window, res: &[ResultEntry]) -> Option<Cand> {
        let wr = &res[winner.win.unwrap()];
        let si = wr.hint.comp;
        let wdelta = winner.delta.clone().unwrap();
        let delta = wdelta[si];
        let qd = |d: i64, s: usize| (d as f32 * self.qdc[s]) as f64;
        if delta.abs() == 2 && winner.nrec() == 1 && !self.onset_evidence(&winner, si, qd(delta, si)) {
            for alt in &wr.pool {
                let Some(ad) = alt.delta.as_ref() else { continue };
                if alt.g0 != winner.g0 || 2 * ad[si] != delta || alt.shift != 0 || alt.nrec() != 1 {
                    continue;
                }
                let item = self.rescore(alt, winner.win, common);
                if item.status == Status::Valid
                    && item.sc() <= 0.85 * winner.sc()
                    && self.onset_evidence(&item, si, qd(item.delta.as_ref().unwrap()[si], si))
                    && self.accept(&item, "valid", res).0
                {
                    return Some(item);
                }
            }
        }
        let mut alternatives: Vec<Cand> = Vec::new();
        for c in &wr.pool {
            if c.delta.as_ref() != Some(&wdelta) || c.shift != 0 || (c.rb, c.bit) == (winner.rb, winner.bit) {
                continue;
            }
            let item = self.rescore(c, winner.win, common);
            if item.status == Status::Valid && self.accept(&item, "valid", res).0 {
                alternatives.push(item);
            }
        }
        if alternatives.is_empty() {
            return Some(winner);
        }
        if (delta as f32 * self.qdc[si]).abs() >= 128.0
            && wdelta.iter().filter(|&&x| x != 0).count() == 1
            && alternatives
                .iter()
                .all(|c| c.g0 == winner.g0 && c.g_sync == winner.g_sync)
        {
            return Some(winner);
        }
        let rank = |item: &Cand| -> f64 {
            let (gs, px) = self.changed_blocks(item, common);
            let jumps = self.cost_delta(common, &gs, &px, true, None, false);
            item.rk() + 2.0 * (jumps - item.sc())
        };
        let mut all = vec![winner];
        all.extend(alternatives);
        let mut ordered: Vec<(f64, usize)> = all.iter().enumerate().map(|(i, it)| (rank(it), i)).collect();
        ordered.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let (cost, bi) = ordered[0];
        let (runner, oi) = ordered[1];
        let best = &all[bi];
        let other = &all[oi];
        let hint = &res[best.win.unwrap()].hint;
        let si = hint.comp;
        let bdelta = best.delta.as_ref().unwrap();
        let d = bdelta[si];
        let fraction = -best.sc() / hint.energy.max(1.0);
        let scale = cost.abs().max(runner.abs()).max(best.rk().abs()).max(other.rk().abs());
        let tolerance = 2.0 * spacing32(scale as f32) as f64;
        let pick_rank = |a: &Cand, b: &Cand| if b.rk() < a.rk() { b.clone() } else { a.clone() };
        if fraction >= 0.5 && runner - cost <= tolerance && (best.rk() - other.rk()).abs() <= tolerance {
            return Some(pick_rank(best, other));
        }
        if d.abs() <= 8 && fraction < 0.5 && bdelta.iter().filter(|&&x| x != 0).count() == 1 {
            let onset = self.onset_evidence(best, si, qd(d, si));
            if !onset && best.nrec() == 1 && cost < 0.0 {
                for c in &res[best.win.unwrap()].pool {
                    let Some(cd) = c.delta.as_ref() else { continue };
                    if c.shift != 0
                        || c.nrec() != 1
                        || cd.iter().zip(bdelta).map(|(x, y)| (x - y).abs()).sum::<i64>() != 1
                        || (cd[si] - d).abs() != 1
                    {
                        continue;
                    }
                    let q = self.rescore(c, best.win, common);
                    if q.status == Status::Valid
                        && self.accept(&q, "valid", res).0
                        && self.supports_offset(&q, si, true, false)
                        && rank(&q) < 0.95 * cost
                    {
                        return Some(q);
                    }
                }
            }
            if runner - cost < 4.0 && (!onset || best.g0 != other.g0) {
                let unit = self.qdc[si] as f64;
                if runner - cost <= unit
                    && best.nrec() == 1
                    && other.nrec() == 1
                    && (ordered.len() == 2 || ordered[2].0 - cost > unit)
                    && cost.abs() < 0.5 * best.sc().abs()
                    && (best.g0() - other.g0()).abs() == self.ns as i64
                    && (best.sc() - other.sc()).abs() > 4.0 * unit
                {
                    return Some(if other.sc() < best.sc() {
                        other.clone()
                    } else {
                        best.clone()
                    });
                }
                return None;
            }
            if !onset && fraction < 0.25 && best.nrec() == 1 {
                let g0 = best.g0();
                let lo = self.d.ac.partition_point(|&a| a < g0 << 17);
                let hi = self.d.ac.partition_point(|&a| a < (g0 + 1) << 17);
                if self.d.ac[lo..hi] == best.rec.ra[..] {
                    return None;
                }
            }
        }
        Some(best.clone())
    }

    fn corroboration_costs(p: &Plane) -> [f64; 2] {
        let (h, w) = (p.h, p.w);
        let mut raw = 0.0f64;
        let mut slope = 0.0f64;
        let nr = if h >= 16 { h / 8 - 1 } else { 0 };
        let mut t1 = Vec::with_capacity(nr * w);
        let mut t2 = Vec::with_capacity(nr * w);
        for r in 0..nr {
            let y = 8 * r;
            for x in 0..w {
                let (a, b, c, d) = (p.at(y + 6, x), p.at(y + 7, x), p.at(y + 8, x), p.at(y + 9, x));
                let noise = (1.0f32 + (b - a).abs()) + (d - c).abs();
                t1.push((c - b).abs() / noise);
                t2.push(((c - b) - 0.5f32 * ((b - a) + (d - c))).abs() / noise);
            }
        }
        raw += sum_by_cast64(t1.len(), |i| t1[i]);
        slope += sum_by_cast64(t2.len(), |i| t2[i]);
        let nc = if w >= 16 { w / 8 - 1 } else { 0 };
        t1.clear();
        t2.clear();
        for y in 0..h {
            for j in 0..nc {
                let x = 8 * j;
                let (a, b, c, d) = (p.at(y, x + 6), p.at(y, x + 7), p.at(y, x + 8), p.at(y, x + 9));
                let noise = (1.0f32 + (b - a).abs()) + (d - c).abs();
                t1.push((c - b).abs() / noise);
                t2.push(((c - b) - 0.5f32 * ((b - a) + (d - c))).abs() / noise);
            }
        }
        raw += sum_by_cast64(t1.len(), |i| t1[i]);
        slope += sum_by_cast64(t2.len(), |i| t2[i]);
        [raw, slope]
    }

    pub(crate) fn corroborated_offset(&self, windows: &[ResultEntry]) -> Option<Cand> {
        let mut visited: Vec<Vec<usize>> = Vec::new();
        let geo = self.geo();
        for window in windows {
            let h = &window.hint;
            if h.kind != HintKind::Dc || h.z < self.z_dc_min {
                continue;
            }
            let si = h.comp;
            let unit = self.qdc[si] as f64;
            if unit <= 0.0 {
                continue;
            }
            let shift = -(h.level / unit).round_ties_even() as i64;
            if !(2..=4).contains(&shift.abs()) || (h.level + shift as f64 * unit).abs() > unit / 8.0 {
                continue;
            }
            let k = self.d.interval_of_mcu(h.m);
            let same: Vec<&ResultEntry> = windows
                .iter()
                .filter(|w| {
                    let wh = &w.hint;
                    wh.kind == HintKind::Dc
                        && wh.comp == si
                        && wh.z >= self.z_dc_min
                        && (wh.m - h.m).abs() <= h.back
                        && self.d.interval_of_mcu(wh.m) == k
                        && (wh.level + shift as f64 * unit).abs() <= unit / 8.0
                })
                .collect();
            let mut ms: Vec<i64> = same.iter().map(|w| w.hint.m).collect();
            ms.sort_unstable();
            ms.dedup();
            if ms.len() < 2 {
                continue;
            }
            let key: Vec<usize> = same.iter().map(|w| w.window).collect();
            if visited.contains(&key) {
                continue;
            }
            visited.push(key);
            let mut choices: Vec<&Cand> = Vec::new();
            let end = self.d.iv_mcus[k].1 as usize * self.ns;
            for c in same.iter().flat_map(|w| w.more.iter()) {
                let Some(cd) = c.delta.as_ref() else { continue };
                if c.status != Status::Valid
                    || c.g_sync != Some(c.g0() + 1)
                    || c.shift != 0
                    || cd[si] != shift
                    || c.sc() >= 0.0
                    || cd.iter().filter(|&&x| x != 0).count() != 1
                    || !self.supports_offset(c, si, false, false)
                {
                    continue;
                }
                let g0 = c.g0();
                let lo = self.d.ac.partition_point(|&a| a < g0 << 17);
                let hi = self.d.ac.partition_point(|&a| a < (g0 + 1) << 17);
                if self.d.ac[lo..hi] != c.rec.ra[..] {
                    continue;
                }
                let g0 = g0 as usize;
                let means: Vec<i64> = (g0..end)
                    .filter(|&g| geo.blk_comp[g] == si)
                    .map(|g| self.d.dc[g])
                    .collect();
                if !means.is_empty() {
                    let mn = *means.iter().min().unwrap() as f64;
                    let mx = *means.iter().max().unwrap() as f64;
                    if mn + (shift as f64) < -128.0 / unit - 0.5 || mx + (shift as f64) > 127.0 / unit + 0.5 {
                        continue;
                    }
                }
                choices.push(c);
            }
            if choices.len() < 2 {
                continue;
            }
            let lo = same.iter().map(|w| w.win.0).min().unwrap();
            let hi = same.iter().map(|w| w.win.1).max().unwrap();
            let win = self.make_window(None, lo, hi);
            let p = &win.planes[si];
            let base = Self::corroboration_costs(p);
            let mut gains: Vec<[f64; 2]> = Vec::new();
            for c in &choices {
                let (gs, px) = self.changed_blocks(c, &win);
                let mut new = p.clone();
                let v = geo.hv[si].1;
                for (i, &g) in gs.iter().enumerate() {
                    if geo.blk_comp[g] != si {
                        continue;
                    }
                    let y = geo.blk_by[g] - win.r0 * v;
                    new.put_block(y, geo.blk_bx[g], &px[i]);
                }
                let cc = Self::corroboration_costs(&new);
                gains.push([base[0] - cc[0], base[1] - cc[1]]);
            }
            let col = |j: usize| -> Vec<f64> { gains.iter().map(|g| g[j]).collect() };
            let (c0, c1) = (col(0), col(1));
            let (i, j) = (argmax64(&c0), argmax64(&c1));
            if i != j || choices[i].sc() >= 0.0 || gains[i].iter().any(|&g| g < 0.1 * h.energy) {
                continue;
            }
            let second = |v: &[f64]| {
                let mut s = v.to_vec();
                s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                s[s.len() - 2]
            };
            let m0 = gains[i][0] - second(&c0);
            let m1 = gains[i][1] - second(&c1);
            if m0.min(m1) > 0.5 {
                return Some(choices[i].clone());
            }
        }
        None
    }

    pub(crate) fn offset_from_range(&self, results: &[ResultEntry]) -> Option<Cand> {
        let geo = self.geo();
        let mut best: Option<&Cand> = None;
        for result in results {
            let hint = &result.hint;
            if hint.kind != HintKind::Dc {
                continue;
            }
            let si = hint.comp;
            let unit = self.qdc[si] as f64;
            if unit <= 0.0 {
                continue;
            }
            let low = (-128.0 / unit - 0.5).ceil() as i64;
            let high = (127.0 / unit + 0.5).floor() as i64;
            for c in &result.pool {
                let Some(cd) = c.delta.as_ref() else { continue };
                if c.status != Status::Valid || c.sc() >= 0.0 || c.shift != 0 || cd[si] == 0 || c.g_sync != Some(c.g0() + 1)
                {
                    continue;
                }
                let d = cd[si];
                if d.abs() > 4 {
                    continue;
                }
                let m = c.g0() / self.ns as i64;
                let end = self.d.iv_mcus[self.d.interval_of_mcu(m)].1 as usize * self.ns;
                let values: Vec<i64> = (c.g0() as usize..end)
                    .filter(|&g| geo.blk_comp[g] == si)
                    .map(|g| self.d.dc[g])
                    .collect();
                if values.is_empty() {
                    continue;
                }
                let (mn, mx) = (*values.iter().min().unwrap(), *values.iter().max().unwrap());
                let outside = values.iter().filter(|&&v| v < low || v > high).count();
                let need = if d > 0 { low - mn } else { high - mx };
                if outside < 8 || need != d || mn + d < low || mx + d > high {
                    continue;
                }
                if self.supports_offset(c, si, false, false) && best.is_none_or(|b| c.rk() < b.rk()) {
                    best = Some(c);
                }
            }
        }
        best.cloned()
    }

    pub(crate) fn faint_shift(&mut self) -> (Option<Cand>, i64) {
        let w = self.geo().mcux as i64;
        let n = self.d.n as i64;
        if self.sh.hdr.ri != 0 || n < 2 * w {
            return (None, 0);
        }
        let mut peaks: Vec<(f64, i64, usize, i64)> = Vec::new();
        let tops = self.tops.clone().unwrap();
        for (si, top) in tops.iter().enumerate() {
            if self.qdc[si] <= 0.0 {
                continue;
            }
            let div = ((8 * self.geo().hv[si].0) as f32 * self.qdc[si]) as f64;
            let values: Vec<f64> = top.iter().map(|t| t / div).collect();
            for sign in [-1i64, 1] {
                let x: Vec<f64> = values.iter().map(|v| v * sign as f64).collect();
                let matched: Vec<bool> = x.iter().map(|v| (v - 1.0).abs() < 0.1).collect();
                let gain: Vec<f64> = x.iter().map(|v| v.abs() - (v - 1.0).abs()).collect();
                let mut sums = vec![0.0f64];
                let mut acc = 0.0;
                for i in 0..x.len() {
                    let vote = (gain[i] + if matched[i] { 2.0 } else { 0.0 }) - if x[i].abs() < 0.1 { 1.0 } else { 0.0 };
                    acc += vote;
                    sums.push(acc);
                }
                let wu = w as usize;
                if sums.len() <= wu {
                    continue;
                }
                let score: Vec<f64> = (0..sums.len() - wu).map(|i| sums[i + wu] - sums[i]).collect();
                let m = argmax64(&score) as i64;
                if m < w || (m % w).min(w - m % w) < 4 || self.dc_strength[si][m as usize] < self.z_dc_min / 2.0 {
                    continue;
                }
                let seg = m as usize..((m + w) as usize).min(x.len());
                let nm = matched[seg.clone()].iter().filter(|&&b| b).count() as f64;
                if nm < 8f64.max(0.08 * w as f64)
                    || mean_f64(&gain[seg.clone()]) < 0.10
                    || (median64(&x[seg]) - 1.0).abs() > 0.10
                {
                    continue;
                }
                peaks.push((score[m as usize], m, si, -sign));
            }
        }
        if peaks.is_empty() {
            return (None, 0);
        }
        let (_, m, si, delta) = *peaks
            .iter()
            .max_by(|a, b| {
                a.0.partial_cmp(&b.0)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then(a.1.cmp(&b.1))
                    .then(a.2.cmp(&b.2))
                    .then(a.3.cmp(&b.3))
            })
            .unwrap();
        self.blkpos_init();
        let (lo, hi) = (m - 4, m + 5);
        let Some(bounds) = self.raw_range(lo, hi) else {
            return (None, 0);
        };
        let win = self.make_window(None, lo, hi);
        let mut choices: Vec<Cand> = Vec::new();
        let mut attempts = 0i64;
        let ns = self.ns as i64;
        let geo = self.geo().clone();
        let mut trial = None;
        for rb in bounds.0..bounds.1 {
            for bit in 0..8u8 {
                attempts += 1;
                let c = self.trial_flip(&mut trial, rb, bit, win.strip);
                let Some(cd) = c.delta.as_ref() else { continue };
                if c.status != Status::Valid
                    || c.shift != 0
                    || cd[si] != delta
                    || cd.iter().filter(|&&v| v != 0).count() != 1
                    || c.nrec() < 2
                    || !self.onset_evidence(c, si, (delta as f32 * self.qdc[si]) as f64)
                {
                    continue;
                }
                let onset = c.g0() / ns;
                let first = (c.g_sync.unwrap() + ns - 1).div_euclid(ns);
                let boundary = (onset / w + 1) * w;
                let last = (onset + w).min(n);
                if (boundary - first).min(last - boundary) < 4 {
                    continue;
                }
                let scale = self.qdc[si] as f64;
                let level: Vec<f64> = tops[si]
                    .iter()
                    .map(|t| t / ((8 * geo.hv[si].0) as f64 * scale))
                    .collect();
                let segs = [(first, boundary), (boundary, last)];
                if segs.iter().any(|&(a, b)| {
                    let v: Vec<f64> = level[a.max(0) as usize..b.max(a).max(0) as usize]
                        .iter()
                        .map(|x| x.abs() - (x + delta as f64).abs())
                        .collect();
                    !(mean_f64(&v) > 0.0)
                }) {
                    continue;
                }
                let g0 = c.g0() as usize;
                let bad_mean = (0..c.nrec()).any(|i| {
                    let q = self.qdc[geo.blk_comp[g0 + i]];
                    let mean = c.rec.rd[i] as f64 * q as f64;
                    mean < (-128.0f32 - q / 2.0) as f64 || mean > (127.0f32 + q / 2.0) as f64
                });
                if bad_mean {
                    continue;
                }
                let gs = c.g_sync.unwrap() as usize;
                let values: Vec<i64> = (gs..self.pix.len())
                    .filter(|&g| geo.blk_comp[g] == si)
                    .map(|g| self.d.dc[g])
                    .collect();
                if !values.is_empty() {
                    let mn = *values.iter().min().unwrap() as f64;
                    let mx = *values.iter().max().unwrap() as f64;
                    if mn + (delta as f64) < -128.0 / scale - 0.5 || mx + (delta as f64) > 127.0 / scale + 0.5 {
                        continue;
                    }
                }
                self.score(c, &win, false);
                if c.sc() < 0.0 && c.rk() < 0.0 {
                    choices.push(trial.take().unwrap());
                }
            }
        }
        if choices.is_empty() {
            return (None, attempts);
        }
        choices.sort_by(|a, b| a.rk().partial_cmp(&b.rk()).unwrap_or(std::cmp::Ordering::Equal));
        if choices.len() > 1 && choices[0].rk() > 1.15 * choices[1].rk() {
            return (None, attempts);
        }
        (Some(choices.swap_remove(0)), attempts)
    }

    pub(crate) fn short_offset(&mut self) -> (Option<Cand>, i64) {
        let width = self.geo().mcux as i64;
        let (n, ri) = (self.d.n as i64, self.sh.hdr.ri as i64);
        if !(24 <= ri && ri <= width) || n <= 2 * width {
            return (None, 0);
        }
        let mut positions: Vec<i64> = Vec::new();
        let mut ends: Vec<i64> = Vec::new();
        for p in width..(n - width) {
            let e = (p / ri + 1) * ri;
            if e <= n - width {
                positions.push(p);
                ends.push(e);
            }
        }
        if positions.is_empty() {
            return (None, 0);
        }
        let count: Vec<i64> = ends.iter().zip(&positions).map(|(e, p)| e - p).collect();
        let tops = self.tops.clone().unwrap();
        let geo = self.geo().clone();
        let mut peaks: Vec<(f64, i64, usize, i64)> = Vec::new();
        for (si, top) in tops.iter().enumerate() {
            if self.qdc[si] <= 0.0 {
                continue;
            }
            let div = ((8 * geo.hv[si].0) as f32 * self.qdc[si]) as f64;
            let values: Vec<f64> = top.iter().map(|t| t / div).collect();
            for direction in [-1i64, 1] {
                let x: Vec<f64> = values.iter().map(|v| v * direction as f64).collect();
                let mut up = vec![0.0f64];
                let mut down = vec![0.0f64];
                let (mut a1, mut a2) = (0.0, 0.0);
                for v in &x {
                    a1 += v.abs() - (v - 1.0).abs();
                    a2 += v.abs() - (v + 1.0).abs();
                    up.push(a1);
                    down.push(a2);
                }
                let score: Vec<f64> = (0..positions.len())
                    .map(|i| {
                        let (p, e) = (positions[i] as usize, ends[i] as usize);
                        let wu = width as usize;
                        (up[e] - up[p]).min(down[e + wu] - down[p + wu]) / (count[i] as f64).sqrt()
                    })
                    .collect();
                let k = argmax64(&score);
                if score[k] < 2.0 || !(12 <= count[k] && count[k] <= ri - 12) {
                    continue;
                }
                let (a, b) = (positions[k] as usize, ends[k] as usize);
                let wu = width as usize;
                let e1: Vec<f64> = x[a..b].to_vec();
                let e2: Vec<f64> = x[a + wu..b + wu].iter().map(|v| -v).collect();
                let mut both = e1.clone();
                both.extend_from_slice(&e2);
                let step = median64(&both).round_ties_even() as i64;
                let sf = step as f64;
                if step < 2
                    || [&e1, &e2]
                        .iter()
                        .any(|v| mean_f64(&v.iter().map(|t| t.abs() - (t - sf).abs()).collect::<Vec<_>>()) < 0.3 * sf)
                {
                    continue;
                }
                peaks.push((score[k], a as i64, si, -direction * step));
            }
        }
        if peaks.is_empty() {
            return (None, 0);
        }
        let (_, m, si, delta) = *peaks
            .iter()
            .max_by(|a, b| {
                a.0.partial_cmp(&b.0)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then(a.1.cmp(&b.1))
                    .then(a.2.cmp(&b.2))
                    .then(a.3.cmp(&b.3))
            })
            .unwrap();
        self.blkpos_init();
        let (start, finish) = self.d.iv_mcus[self.d.interval_of_mcu(m)];
        let start = start.max(width);
        let div = ((8 * geo.hv[si].0) as f32 * self.qdc[si]) as f64;
        let top: Vec<f64> = tops[si].iter().map(|t| t / div).collect();
        let df = delta as f64;
        let fit = |x: f64| log1p64(2.0 * x.abs()) - log1p64(2.0 * (x + df).abs());
        let len = (finish - start).max(0) as usize;
        let votes: Vec<f64> = (0..len)
            .map(|i| fit(top[start as usize + i]) + fit(-top[(start + width) as usize + i]))
            .collect();
        let mut suffix = vec![0.0f64; len];
        let mut acc = 0.0;
        for i in (0..len).rev() {
            acc += votes[i];
            suffix[i] = acc;
        }
        let m = start + argmax64(&suffix) as i64;
        let (lo, hi) = (start.max(m - 5), finish.min(m + 6));
        let Some(bounds) = self.raw_range(lo, hi) else {
            return (None, 0);
        };
        let window = self.make_window(None, lo, hi);
        let mut best: Option<Cand> = None;
        let mut attempts = 0i64;
        let ns = self.ns as i64;
        let mut trial = None;
        for rb in bounds.0..bounds.1 {
            for bit in 0..8u8 {
                let c = self.trial_flip(&mut trial, rb, bit, window.strip);
                attempts += 1;
                let Some(cd) = c.delta.as_ref() else { continue };
                if c.status != Status::Valid
                    || cd[si] != delta
                    || c.shift != 0
                    || !self.supports_offset(c, si, false, false)
                {
                    continue;
                }
                let first = c.g0() / ns;
                let synced = (c.g_sync.unwrap() + ns - 1).div_euclid(ns);
                if finish - synced < 12 {
                    continue;
                }
                let s0 = synced as usize;
                let f0 = finish as usize;
                let wu = width as usize;
                let a1: Vec<f64> = top[s0..f0].to_vec();
                let a2: Vec<f64> = top[s0 + wu..f0 + wu].iter().map(|v| -v).collect();
                if [&a1, &a2]
                    .iter()
                    .any(|x| mean_f64(&x.iter().map(|t| t.abs() - (t + df).abs()).collect::<Vec<_>>()) < 0.3 * df.abs())
                {
                    continue;
                }
                if first - start < 12 && !self.onset_evidence(c, si, (delta as f32 * self.qdc[si]) as f64) {
                    continue;
                }
                if cd
                    .iter()
                    .enumerate()
                    .any(|(plane, &change)| plane != si && change != 0 && !self.supports_offset(c, plane, false, false))
                {
                    continue;
                }
                self.score(c, &window, false);
                if c.sc() < 0.0 && best.as_ref().is_none_or(|b| c.rk() < b.rk()) {
                    best = trial.take();
                }
            }
        }
        (best, attempts)
    }
}
