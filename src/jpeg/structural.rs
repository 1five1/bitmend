use super::color::{rgb_conflicts, rgb_overflow};
use super::local::activity;
use super::repair::*;
use super::scan::*;
use crate::numpy::*;

mod alignment;
mod pair;
mod repeated;

fn shift_hint(m: i64, back: i64, fwd: i64, z: f64) -> Hint {
    Hint {
        m,
        back,
        fwd,
        kind: HintKind::Shift,
        z,
        energy: f64::NAN,
        cons: f64::NAN,
        comp: 0,
        level: 0.0,
        pending: 12,
        physical: false,
        small_shift: false,
    }
}

fn step(round: usize, pick: &Cand, trials: i64, valid: bool, why: &str) -> Step {
    Step {
        round,
        rb: Some(pick.rb),
        bit: Some(pick.bit),
        score: pick.sc(),
        mode: if valid { "valid" } else { "partial" }.into(),
        status: pick.status.name().into(),
        accepted: true,
        tries: trials,
        why: why.into(),
        ..Step::default()
    }
}

fn toggle(bytes: &[u8], c: &Cand) -> Vec<u8> {
    let mut v = bytes.to_vec();
    v[c.rb] ^= 128 >> c.bit;
    v
}

fn cost(raw: (usize, usize)) -> i64 {
    8 * (raw.1 - raw.0) as i64
}

fn bad_dc(dc: i64, q: f32) -> bool {
    (dc as f64 * q as f64 + 0.5).abs() > 127.5 + q as f64 / 2. + 0.25 / 8.
}

fn parts(ac: &[i64], g: usize) -> &[i64] {
    let start = ac.partition_point(|&x| x >> 17 < g as i64);
    let end = ac.partition_point(|&x| x >> 17 <= g as i64);
    &ac[start..end]
}

impl Repairer {
    fn conflict(&self, g: usize, block: &Block) -> bool {
        outside8(block)
            && sample_conflicts(
                std::slice::from_ref(block),
                &self.qt[self.geo().blk_comp[g]],
            )[0]
    }

    pub(crate) fn first_conflict(&self) -> Option<usize> {
        self.pix
            .iter()
            .enumerate()
            .find(|&(g, p)| self.conflict(g, p))
            .map(|(g, _)| g)
    }

    pub(crate) fn impossible_blocks(&self, ids: &[usize], pixels: &[Block]) -> bool {
        ids.iter().zip(pixels).any(|(&g, p)| self.conflict(g, p))
    }

    pub(crate) fn shift_outside(&self, c: &Cand) -> bool {
        let (Some(g0), Some(sync), Some(delta)) = (c.g0, c.g_sync, c.delta.as_ref()) else {
            return true;
        };
        let ns = self.ns as i64;
        let end = self.d.iv_mcus[self.d.interval_of_mcu(g0 / ns)].1;
        let first = sync - c.shift * ns;
        let last = end.min(end - c.shift) * ns;
        if first < 0 || last > self.d.dc.len() as i64 {
            return true;
        }
        (first..last).any(|g| {
            let si = self.geo().blk_comp[g as usize];
            bad_dc(self.d.dc[g as usize] + delta[si], self.qdc[si])
        })
    }

    fn standard_sampling(&self) -> Option<(usize, usize)> {
        let geo = self.geo();
        let hdr = self.d.hdr();
        if geo.ncomp != 3
            || !hdr.allow_ycbcr
            || geo.hv[1..] != [(1, 1), (1, 1)]
            || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
            || !matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
        {
            return None;
        }
        Some(geo.hv[0])
    }

    pub(crate) fn suffix_color_conflict(&self, c: &Cand) -> bool {
        let (d, geo) = (&self.d, self.geo());
        if d.iv.len() != 1 || !d.bogus.is_empty() || d.eoi.is_none() || c.shift <= 0 {
            return false;
        }
        let (Some(delta), Some(sync), Some((h, v))) =
            (c.delta.as_ref(), c.g_sync, self.standard_sampling())
        else {
            return false;
        };
        let offset: Vec<_> = delta
            .iter()
            .zip(&self.qdc)
            .map(|(&x, &q)| x as f32 * q)
            .collect();
        if offset.iter().all(|x| x.abs() < 4.) {
            return false;
        }
        let iv = &d.iv[0];
        if iv.starts.len() as i64 - 1 + c.shift != d.n as i64
            || !iv
                .starts
                .last()
                .is_some_and(|&pos| padding_ok(&d.buf, pos, iv.bit_end))
        {
            return false;
        }
        let first = (sync as usize).div_ceil(self.ns);
        let count = d.n.saturating_sub(first).min(4096);
        if count < 16 || first < c.shift as usize {
            return false;
        }
        let mut after = vec![[0.; 64]; self.ns];
        let shifted = |i: usize, out: &mut [Block]| {
            for (s, p) in out.iter_mut().enumerate() {
                let off = offset[geo.slot_comp[s]];
                *p = self.pix[i * self.ns + s].map(|x| x + off);
            }
        };
        let mut excess = Vec::with_capacity(count);
        for j in 0..count {
            let m = first + j * (d.n - first - 1) / (count - 1);
            if (m % geo.mcux + 1) * 8 * h > geo.x || (m / geo.mcux + 1) * 8 * v > geo.y {
                continue;
            }
            let i = m - c.shift as usize;
            shifted(i, &mut after);
            excess.push((rgb_overflow(&after, h, v), i));
        }
        if excess.len() < 16 || excess.iter().filter(|x| x.0 >= 16.).count() < 12 {
            return false;
        }
        excess.select_nth_unstable_by(15, |a, b| b.0.total_cmp(&a.0));
        let tables: Vec<_> = geo.slot_comp.iter().map(|&i| self.qt[i]).collect();
        let mut bad = 0;
        for &(_, i) in &excess[..16] {
            shifted(i, &mut after);
            bad += usize::from(rgb_conflicts(&after, &tables, h, v));
        }
        bad >= 12
            && excess[..16]
                .iter()
                .filter(|&&(_, i)| {
                    rgb_conflicts(&self.pix[i * self.ns..(i + 1) * self.ns], &tables, h, v)
                })
                .count()
                <= 2
    }

    fn conflict_slip(
        &mut self,
        g: usize,
        displaced: bool,
        budget: i64,
        restore_means: bool,
    ) -> (Option<Cand>, i64) {
        self.blkpos_init();
        let m = (g / self.ns) as i64;
        let (lo, hi) = ((m - 4).max(0), m + 1);
        let Some(raw) = self.raw_range(lo, hi) else {
            return (None, 0);
        };
        let tried = cost(raw);
        if tried > budget {
            return (None, 0);
        }
        let win = self.make_window(None, lo, hi);
        let mut pool = Vec::new();
        for rb in raw.0..raw.1 {
            for bit in 0..8 {
                let mut c = self.eval_flip(rb, bit, win.strip);
                if c.kind != Some(KindTag::Sync)
                    || (c.shift != 0) != displaced
                    || c.delta.is_none()
                    || c.g0() > g as i64
                    || c.g_sync != Some(c.g0() + c.nrec() as i64)
                    || c.nrec() > 64
                    || c.shift.abs() > 8
                {
                    continue;
                }
                if displaced {
                    if c.status != Status::Invalid {
                        continue;
                    }
                } else {
                    if c.status != Status::Valid || c.g_sync.unwrap() <= g as i64 {
                        continue;
                    }
                    if restore_means {
                        if !self.restores_means(&c) || self.shift_outside(&c) {
                            continue;
                        }
                    } else if c
                        .delta
                        .as_ref()
                        .unwrap()
                        .iter()
                        .map(|x| x.abs())
                        .sum::<i64>()
                        > 1
                    {
                        continue;
                    }
                }
                self.score(&mut c, &win, displaced);
                if c.sc() < -128. && c.rk() < -128. {
                    pool.push(c)
                }
            }
        }
        pool.sort_by(|a, b| a.rk().total_cmp(&b.rk()));
        let mut winner: Option<&Cand> = None;
        for c in pool.iter().take(32) {
            if winner.is_some_and(|w| c.rk() > w.rk() + 128.) {
                break;
            }
            let (ids, px) = self.changed_blocks(c, &win);
            if self.impossible_blocks(&ids, &px) {
                continue;
            }
            if winner.is_some() {
                return (None, tried);
            }
            winner = Some(c);
        }
        if winner.is_some_and(|w| pool.get(32).is_some_and(|p| p.rk() <= w.rk() + 128.)) {
            return (None, tried);
        }
        (winner.cloned(), tried)
    }

    pub(crate) fn mixed_range_repair(&mut self, previous: Option<&Cand>) -> (Option<Cand>, i64) {
        if !self.d.valid || self.sh.hdr.ri != 0 || self.d.ac.is_empty() {
            return (None, 0);
        }
        let Some(g) = self.first_conflict() else {
            return (None, 0);
        };
        if previous.is_some_and(|p| {
            p.g0() < g as i64
                || (p.g0() == g as i64
                    && (p.g_sync != Some(g as i64 + 1) || p.delta.is_none() || p.any_delta()))
        }) {
            return (None, 0);
        }
        let m = (g / self.ns) as i64;
        self.blkpos_init();
        let (lo, hi) = ((m - 3).max(0), m + 1);
        let Some(raw) = self.raw_range(lo, hi) else {
            return (None, 0);
        };
        if cost(raw) > self.max_tries.min(16384) {
            return (None, 0);
        }
        let win = self.make_window(None, lo, hi);
        let mut possible = Vec::new();
        let limit = self.pending_blocks.replace(64);
        let mut tries = 0;
        for rb in raw.0..raw.1 {
            for bit in 0..8 {
                let mut c = self.eval_flip(rb, bit, win.strip);
                tries += 1;
                if c.kind != Some(KindTag::Sync)
                    || c.shift != 0
                    || c.status != Status::Valid
                    || !c.any_delta()
                    || c.g0() > g as i64
                    || c.g_sync != Some(c.g0() + c.nrec() as i64)
                    || !(1..=64).contains(&c.nrec())
                    || c.g_sync.unwrap() + 2 * self.ns as i64 <= g as i64
                {
                    continue;
                }
                self.score(&mut c, &win, false);
                if c.rk() < -64. {
                    possible.push(c);
                    if possible.len() > 192 {
                        self.pending_blocks.set(limit);
                        return (None, tries);
                    }
                }
            }
        }
        self.pending_blocks.set(limit);
        possible.sort_by(|a, b| a.rk().total_cmp(&b.rk()));
        let Some(c) = possible.first() else {
            return (None, tries);
        };
        if previous.is_some_and(|p| p.g0() == g as i64)
            && (c.g0() >= g as i64
                || c.g_sync.unwrap() <= g as i64
                || !(g + 1..self.pix.len()).any(|i| self.conflict(i, &self.pix[i])))
        {
            return (None, tries);
        }
        let (gs, px) = self.changed_blocks(c, &win);
        let n = c.nrec();
        if c.rk() >= -256.
            || gs.len() < n
            || self.shift_outside(c)
            || self.impossible_blocks(&gs, &px)
        {
            return (None, tries);
        }
        let direct = self.cost_delta(&win, &gs, &px, true, None, false);
        let original: Vec<_> = gs[..n].iter().map(|&i| self.pix[i]).collect();
        if direct >= -128.
            || self.cost_delta(&win, &gs[..n], &px[..n], true, None, false) >= -64.
            || sum32(&activity(&original)) - sum32(&activity(&px[..n])) < 4.
            || sum_by(n, |i| {
                block_variation(&original[i]) - block_variation(&px[i])
            }) < 128.
        {
            return (None, tries);
        }
        for other in &possible[1..] {
            if other.rk() >= c.rk() + 512. {
                break;
            }
            let (ids, trial) = self.changed_blocks(other, &win);
            if self.shift_outside(other) || self.impossible_blocks(&ids, &trial) {
                continue;
            }
            if other.rk() < c.rk() + 64.
                || self.cost_delta(&win, &ids, &trial, true, None, false) < direct + 24.
            {
                return (None, tries);
            }
            if other.g0 == c.g0
                && other.g_sync == c.g_sync
                && other.delta == c.delta
                && sum_by(n.min(trial.len()), |i| block_variation(&trial[i]))
                    <= sum_by(n, |i| block_variation(&px[i]))
            {
                return (None, tries);
            }
        }
        let mut winner = possible.swap_remove(0);
        winner.why = "restores texture and predictors at the first impossible sample".into();
        (Some(winner), tries)
    }
}
