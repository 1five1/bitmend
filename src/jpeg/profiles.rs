mod replica;
use super::local::activity;
use super::repair::{Cand, Repairer, Status};
use super::scan::{block_variation, idct_block, sample_conflicts, Block};
use crate::numpy::{sum32, sum_by, FxMap};

struct Gap {
    g: usize,
    reference: usize,
    line: Vec<usize>,
    sides: usize,
}

struct Tail {
    row: [usize; 11],
    vertical: bool,
}

fn along(b: &Block, vertical: bool) -> f32 {
    let mut max: f32 = 0.0;
    for i in 0..8 {
        let mut lo = f32::INFINITY;
        let mut hi = f32::NEG_INFINITY;
        for j in 0..8 {
            let z = b[if vertical { j * 8 + i } else { i * 8 + j }];
            lo = lo.min(z);
            hi = hi.max(z);
        }
        max = max.max(hi - lo);
    }
    max
}

fn only_match(values: &[Block], target: &Block) -> Option<usize> {
    let mut matching = values.iter().enumerate().filter(|(_, b)| *b == target);
    let (i, _) = matching.next()?;
    matching.next().is_none().then_some(i)
}

fn syncs(c: &Cand, g: usize) -> bool {
    c.status == Status::Valid && c.g_sync == Some(g as i64 + 1) && c.shift == 0 && !c.any_delta()
}

fn leads(costs: &[f32], i: usize, margin: f32) -> bool {
    costs
        .iter()
        .enumerate()
        .all(|(j, &x)| j == i || x - costs[i] >= margin)
}

impl Repairer {
    pub(crate) fn profile_recurs(&self, g: usize) -> bool {
        self.profile_recurs_block(g, &self.pix[g])
    }

    pub(crate) fn profile_recurs_block(&self, g: usize, block: &Block) -> bool {
        let d = &self.d;
        let comp = &self.geo().blk_comp;
        (0..d.dc.len()).any(|j| {
            j != g
                && comp[j] == comp[g]
                && d.dc[j] == d.dc[g]
                && self.pix[j][0] == block[0]
                && self.pix[j][63] == block[63]
                && self.pix[j] == *block
        })
    }

    fn profile_lines(&self, mut gaps: Option<&mut Vec<Gap>>, mut ends: Option<&mut Vec<Tail>>) {
        let same = |g: usize, h: usize| {
            self.pix[g][0] == self.pix[h][0] && self.pix[g][63] == self.pix[h][63]
        };
        let marked = |g: usize| self.pix[g][0] != self.pix[g][63];
        let geo = self.geo();
        for si in 0..geo.ncomp {
            if geo.bw[si].min(geo.bh[si]) < 3 {
                continue;
            }
            let (w, h, grid) = self.comp_grid(si);
            for vertical in [false, true] {
                let (n, rows) = if vertical { (h, w) } else { (w, h) };
                if n < 4 {
                    continue;
                }
                let at = |r: usize, j: usize| grid[if vertical { j * w + r } else { r * w + j }];
                if let Some(ends) = ends.as_deref_mut() {
                    if geo.ncomp >= 2 && n >= 11 {
                        for backwards in [false, true] {
                            for row in 0..rows {
                                let pos = |j| at(row, if backwards { n - 1 - j } else { j });
                                for start in 0..=n - 11 {
                                    let a = pos(start + 7);
                                    let b = pos(start + 8);
                                    if marked(a)
                                        && !same(a, b)
                                        && self.d.dc[a] == self.d.dc[b]
                                        && (start..start + 7).all(|j| same(pos(j), a))
                                    {
                                        ends.push(Tail {
                                            row: std::array::from_fn(|j| pos(start + j)),
                                            vertical,
                                        });
                                        if ends.len() > 128 {
                                            return;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                let Some(gaps) = gaps.as_deref_mut() else {
                    continue;
                };
                for row in 0..rows {
                    let pos = |j| at(row, j);
                    for col in 0..n {
                        let g = pos(col);
                        let reference = pos(if col == 0 { 1 } else { col - 1 });
                        if !marked(reference)
                            || same(g, reference)
                            || self.d.dc[g] != self.d.dc[reference]
                        {
                            continue;
                        }
                        if col != 0 && col + 1 != n && !same(reference, pos(col + 1)) {
                            continue;
                        }
                        let target = &self.pix[reference];
                        if along(target, vertical) > 1e-4 {
                            continue;
                        }
                        let left = (0..col)
                            .rev()
                            .take(8)
                            .take_while(|&j| self.pix[pos(j)] == *target)
                            .count();
                        let right = (col + 1..n)
                            .take(8)
                            .take_while(|&j| self.pix[pos(j)] == *target)
                            .count();
                        if left + right >= 3 && (col == 0 || col + 1 == n || left.min(right) > 0) {
                            gaps.push(Gap {
                                g,
                                reference,
                                line: (col - left..=col + right).map(pos).collect(),
                                sides: left.min(right),
                            });
                            if gaps.len() > 128 {
                                return;
                            }
                        }
                    }
                }
            }
        }
    }

    fn profile_context(&self, m: usize, other: usize, slot: usize) -> bool {
        (0..self.ns)
            .all(|j| j == slot || self.pix[m * self.ns + j] == self.pix[other * self.ns + j])
    }

    fn profile_choice(
        &self,
        g: usize,
        reference: usize,
        raw: &[usize],
        margin: f32,
    ) -> (Option<Cand>, i64) {
        let si = self.geo().blk_comp[g];
        let (pool, coeff, n) = self.local_options(g, raw);
        let Some(k) = only_match(&coeff, &self.d.coef_block(reference)) else {
            return (None, n);
        };
        let blocks: Vec<_> = coeff.iter().map(|v| idct_block(v, &self.qt[si])).collect();
        let (_, seam, joint) = self.local_costs(g, &blocks);
        let i = k + 1;
        if [&seam, &joint]
            .iter()
            .any(|z| z[0] - z[i] < 6.0 || !leads(z, i, margin))
            || sample_conflicts(&blocks[k..=k], &self.qt[si])[0]
        {
            return (None, n);
        }
        let m = (g / self.ns) as i64;
        let mut c = self.eval_flip(pool[k].0, pool[k].1, (m, m + 1));
        if !syncs(&c, g) {
            return (None, n);
        }
        c.score = Some(-((joint[0] - joint[i]) as f64));
        (Some(c), n)
    }

    pub(crate) fn stripe_tail(&self) -> (Option<Cand>, i64) {
        let geo = self.geo();
        if geo.ncomp < 2 {
            return (None, 0);
        }
        let mut ends = Vec::new();
        self.profile_lines(None, Some(&mut ends));
        if ends.is_empty() || ends.len() > 128 {
            return (None, 0);
        }
        let mut best: Option<Cand> = None;
        let mut tries = 0;
        let mut raw = None;
        for Tail { row, vertical } in ends {
            let (refs, g, beyond) = (&row[..8], row[8], &row[9..]);
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let (h, v) = geo.hv[geo.blk_comp[g]];
            if row.iter().any(|&j| {
                (geo.blk_bx[j] + 1) * 8 * geo.hmax > geo.x * h
                    || (geo.blk_by[j] + 1) * 8 * geo.vmax > geo.y * v
            }) {
                continue;
            }
            let reference = refs[7];
            let target = &self.pix[reference];
            if along(target, vertical) > 1e-4
                || refs.iter().any(|&j| self.pix[j] != *target)
                || (beyond.iter().any(|&j| self.pix[j] != *target)
                    && along(&self.pix[g], vertical) < 4.0)
            {
                continue;
            }
            let (m, slot) = (g / self.ns, g % self.ns);
            let peers: Vec<_> = refs
                .iter()
                .filter(|&&j| j % self.ns == slot)
                .map(|&j| j / self.ns)
                .collect();
            if peers.len() < 2 || peers.iter().any(|&j| !self.profile_context(m, j, slot)) {
                continue;
            }
            let before = self.d.coef_block(g);
            let wanted = self.d.coef_block(reference);
            if wanted.iter().filter(|&&x| x != 0.0).count() < 4
                || sum_by(64, |i| (before[i] - wanted[i]).abs()) < 2.0
                || self.profile_recurs(g)
            {
                continue;
            }
            if tries + self.d.blk_pos[g + 1] - self.d.blk_pos[g] > self.max_tries.min(32768) {
                return (None, tries);
            }
            let (choice, n) = self.profile_choice(
                g,
                reference,
                raw.get_or_insert_with(|| self.raw_index()),
                4.0,
            );
            tries += n;
            if let Some(mut c) = choice {
                if best
                    .as_ref()
                    .is_some_and(|b| (b.rb, b.bit) != (c.rb, c.bit))
                {
                    return (None, tries);
                }
                c.why = "restores a repeated profile near a stripe endpoint".into();
                best = Some(c);
            }
        }
        (best, tries)
    }

    fn profile_ac(&self, g: usize) -> &[i64] {
        let a = &self.d.ac;
        let first = a.partition_point(|&n| (n >> 17) < g as i64);
        let last = first + a[first..].partition_point(|&n| (n >> 17) == g as i64);
        &a[first..last]
    }

    fn ambiguous_stripe(&self, c: &Cand, structural_repair: bool) -> bool {
        if c.nrec() != 1 || c.rec.ra.len() != 1 {
            return false;
        }
        let g = c.g0() as usize;
        let ac = self.profile_ac(g);
        if ac.len() != 1
            || ac[0] >> 11 != c.rec.ra[0] >> 11
            || (structural_repair && (ac[0] ^ c.rec.ra[0]) & 1024 == 0)
        {
            return false;
        }
        !sample_conflicts(&self.pix[g..=g], &self.qt[self.geo().blk_comp[g]])[0]
    }

    pub(crate) fn repeat_repair(&self, structural_repair: bool) -> (Option<Cand>, i64, bool) {
        let mut gaps = Vec::new();
        self.profile_lines(Some(&mut gaps), None);
        if gaps.is_empty() || gaps.len() > 128 {
            return (None, 0, false);
        }
        let (mut best, tries) = self.profile_edits(gaps);
        let veto = best
            .as_ref()
            .is_some_and(|c| self.ambiguous_stripe(c, structural_repair));
        if veto {
            best = None;
        }
        (best, tries, veto)
    }

    fn profile_edits(&self, gaps: Vec<Gap>) -> (Option<Cand>, i64) {
        let (d, geo) = (&self.d, self.geo());
        let raw = self.raw_index();
        let mut tries = 0;
        let mut options = Vec::new();
        for Gap {
            g,
            reference,
            line,
            sides,
        } in gaps
        {
            if g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let si = geo.blk_comp[g];
            let m = g / self.ns;
            let slot = g % self.ns;
            let conflict = sample_conflicts(&self.pix[g..=g], &self.qt[si])[0];
            if sides == 0 && !conflict {
                continue;
            }
            let complete = sides > 0
                && geo.hv[si] == (1, 1)
                && geo.ncomp > 1
                && line
                    .iter()
                    .all(|&j| self.profile_context(line[0] / self.ns, j / self.ns, slot));
            if !conflict && sides < 2 && !complete {
                continue;
            }
            let target: Vec<i64> = self
                .profile_ac(reference)
                .iter()
                .map(|&a| a + (((g as i64) - (reference as i64)) << 17))
                .collect();
            let m64 = m as i64;
            for pos in d.blk_pos[g]..d.blk_pos[g + 1] {
                let mut c = self.eval_flip(
                    d.start + raw[pos as usize / 8],
                    (pos % 8) as u8,
                    (m64, m64 + 1),
                );
                tries += 1;
                let Some(delta) = &c.delta else {
                    continue;
                };
                let n = c.nrec();
                if c.status != Status::Valid
                    || c.g0 != Some(g as i64)
                    || c.shift != 0
                    || n == 0
                    || c.g_sync != Some((g + n) as i64)
                    || c.rec.rd[0] != d.dc[reference]
                    || delta[si] != 0
                    || !c
                        .rec
                        .ra
                        .iter()
                        .copied()
                        .filter(|&a| a >> 17 == g as i64)
                        .eq(target.iter().copied())
                {
                    continue;
                }
                let win = self.make_window(None, m64, m64 + 1);
                let (gs, px) = self.changed_blocks(&c, &win);
                if gs.len() < n || px.len() < n {
                    continue;
                }
                let original: Vec<_> = gs[..n].iter().map(|&j| self.pix[j]).collect();
                let old = activity(&original);
                let new = activity(&px[..n]);
                let gain = sum_by(n, |i| old[i] - new[i]);
                let local = -self.cost_delta(&win, &gs[..n], &px[..n], true, None, false);
                if n == 1 {
                    let long = sides >= 4 && line.len() >= 13;
                    if c.any_delta()
                        || !(conflict || long || (complete && gain > 0.5))
                        || self.profile_recurs(g)
                    {
                        continue;
                    }
                    if !conflict && geo.ncomp > 1 && !complete {
                        let old = self.profile_ac(g);
                        if old.len() == target.len()
                            && old
                                .iter()
                                .zip(&target)
                                .map(|(a, b)| (a - b).abs())
                                .sum::<i64>()
                                == 1
                        {
                            let mut left = false;
                            let mut right = false;
                            for j in line.iter().map(|&b| b / self.ns) {
                                if j != m && self.profile_context(m, j, slot) {
                                    left |= j < m;
                                    right |= j > m;
                                }
                            }
                            if !(left || right)
                                || (geo.hv[si] != (geo.hmax, geo.vmax) && !(left && right))
                            {
                                continue;
                            }
                        }
                    }
                } else {
                    if sides < 2 || local < 64.0 || gain <= 2.0 {
                        continue;
                    }
                    if delta.iter().map(|x| x.abs()).sum::<i64>() > 1
                        && (!conflict
                            || reference >= g
                            || (g + n - 1) / self.ns != m
                            || reference % self.ns != slot
                            || (0..n).any(|i| {
                                px[i]
                                    .iter()
                                    .zip(&self.pix[reference + i])
                                    .any(|(x, y)| (x - y).abs() > 1e-4)
                            }))
                    {
                        continue;
                    }
                    if -self.cost_delta(&win, &gs, &px, true, None, false) < 100.0
                        || gs.iter().zip(&px).any(|(&j, b)| {
                            sample_conflicts(std::slice::from_ref(b), &self.qt[geo.blk_comp[j]])[0]
                        })
                    {
                        continue;
                    }
                }
                c.score = Some(-local);
                c.why = "restores the exact repeated row or column profile".into();
                options.push(c);
            }
        }
        let Some(w) = options.iter().min_by(|a, b| a.sc().total_cmp(&b.sc())) else {
            return (None, tries);
        };
        if options
            .iter()
            .any(|c| c.g0 == w.g0 && (c.rb, c.bit) != (w.rb, w.bit))
        {
            return (None, tries);
        }
        (Some(w.clone()), tries)
    }

    pub(crate) fn line_motif(&self) -> (Option<Cand>, i64) {
        let geo = self.geo();
        let (w, h, grid) = self.comp_grid(0);
        let (width, height) = (w.min(geo.x / 8), h.min(geo.y / 8));
        if width < 3 || height < 3 {
            return (None, 0);
        }
        let mut counts = vec![0; self.pix.len()];
        for &a in &self.d.ac {
            counts[(a >> 17) as usize] += 1;
        }
        let mut flat = 0;
        let mut ids = Vec::new();
        let mut freq = FxMap::default();
        for y in 1..height - 1 {
            for x in 1..width - 1 {
                let g = grid[y * w + x];
                if counts[g] == 0 {
                    flat += 1;
                }
                if (4..8).contains(&counts[g]) {
                    ids.push(g);
                    if ids.len() > 8192 {
                        return (None, 0);
                    }
                    *freq.entry(self.pix[g].map(f32::to_bits)).or_insert(0usize) += 1;
                }
            }
        }
        if ids.len() < 4 || 4 * flat < (width - 2) * (height - 2) {
            return (None, 0);
        }
        let freq_of = |g: usize| freq[&self.pix[g].map(f32::to_bits)];
        let index = |g: usize| geo.blk_by[g] * w + geo.blk_bx[g];
        let corners = [
            [0, 1, 2, 3, 6],
            [0, 1, 2, 5, 8],
            [0, 3, 6, 7, 8],
            [2, 5, 6, 7, 8],
        ];
        let context_matches = |a: usize, b: usize| {
            let (off_a, off_b) = (index(a) - w - 1, index(b) - w - 1);
            corners.iter().any(|corner| {
                corner.iter().all(|&i| {
                    let offset = i / 3 * w + i % 3;
                    self.pix[grid[off_a + offset]] == self.pix[grid[off_b + offset]]
                })
            })
        };
        let mut target: Option<(usize, usize)> = None;
        for axis in [&geo.blk_by, &geo.blk_bx] {
            let mut groups = FxMap::default();
            for &g in &ids {
                groups
                    .entry((axis[g], self.d.dc[g], counts[g]))
                    .or_insert_with(Vec::new)
                    .push(g);
            }
            for group in groups.values().filter(|v| v.len() >= 4) {
                let peers: Vec<_> = group.iter().copied().filter(|&g| freq_of(g) >= 3).collect();
                if !(3..=256).contains(&peers.len()) {
                    continue;
                }
                for g in group.iter().copied().filter(|&g| freq_of(g) == 1) {
                    let matches: Vec<_> = peers
                        .iter()
                        .copied()
                        .filter(|&p| context_matches(g, p))
                        .collect();
                    if matches.len() < 3 {
                        continue;
                    }
                    let reference = matches[0];
                    let b = self.pix[reference];
                    if matches
                        .iter()
                        .any(|&j| self.pix[j].map(f32::to_bits) != b.map(f32::to_bits))
                    {
                        continue;
                    }
                    let pair = [self.pix[g], b];
                    let act = activity(&pair);
                    if act[0] - act[1] < 1.0 || block_variation(&pair[0]) <= block_variation(&b) {
                        continue;
                    }
                    if target.is_some_and(|(j, k)| j != g || self.pix[k] != b) {
                        return (None, 0);
                    }
                    target = Some((g, reference));
                }
            }
        }
        let Some((g, reference)) = target else {
            return (None, 0);
        };
        if g + 1 >= self.iv_end_block(g) || self.profile_recurs(g) {
            return (None, 0);
        }
        let (mut best, tries) = self.profile_choice(g, reference, &self.raw_index(), 2.0);
        if let Some(c) = &mut best {
            c.why = "restores a repeated mark along a row or column".into();
        }
        (best, tries)
    }

    fn mcu_labels(&self) -> (Vec<usize>, Vec<usize>) {
        let mut dict = FxMap::default();
        let mut labels = Vec::with_capacity(self.d.n);
        let mut freq = Vec::new();
        let mut ac = self.d.ac.iter().copied().peekable();
        for (m, dcs) in self.d.dc.chunks_exact(self.ns).enumerate() {
            let g = (m * self.ns) as i64;
            let mut key = dcs.to_vec();
            while ac.peek().is_some_and(|&a| (a >> 17) < g + self.ns as i64) {
                key.push(ac.next().unwrap() - (g << 17));
            }
            let label = *dict.entry(key).or_insert_with(|| {
                freq.push(0);
                freq.len() - 1
            });
            labels.push(label);
            freq[label] += 1;
        }
        (labels, freq)
    }

    pub(crate) fn repeated_patch(&self) -> (Option<Cand>, i64) {
        let (geo, d, ns) = (self.geo(), &self.d, self.ns);
        let (w, width, height) = (geo.mcux, geo.x / (8 * geo.hmax), geo.y / (8 * geo.vmax));
        if width < 3 || height < 3 || width > w || height > geo.mcuy {
            return (None, 0);
        }
        let mut count = vec![0; d.dc.len()];
        for &a in &d.ac {
            count[(a >> 17) as usize] += 1;
        }
        if count.iter().step_by(ns).filter(|&&n| n == 0).count() * 10 < d.n {
            return (None, 0);
        }
        let cross = |m: usize| [m - w, m - 1, m + 1, m + w];
        let diag = |m: usize| [m - w - 1, m - w + 1, m + w - 1, m + w + 1];
        let mut sites = Vec::new();
        for y in 1..height - 1 {
            for x in 1..width - 1 {
                let m = y * w + x;
                if count[m * ns..(m + 1) * ns].iter().any(|&n| n >= 12)
                    && cross(m)
                        .iter()
                        .filter(|&&j| count[j * ns..(j + 1) * ns].iter().sum::<usize>() >= 12)
                        .count()
                        >= 2
                {
                    sites.push(m);
                }
            }
        }
        if sites.is_empty() {
            return (None, 0);
        }
        let (label, freq) = self.mcu_labels();
        let mut groups = FxMap::default();
        let context = |m: usize| (cross(m).map(|p| label[p]), &d.dc[m * ns..(m + 1) * ns]);
        for &m in &sites {
            groups.entry(context(m)).or_insert_with(Vec::new).push(m);
        }
        sites.retain(|&m| freq[label[m]] == 1 && (2..=16).contains(&groups[&context(m)].len()));
        if sites.len() > 256 {
            return (None, 0);
        }
        let mut raw = None;
        let mut winner = None;
        let mut tries = 0;
        for m in sites {
            let key = context(m);
            let mut around = key.0;
            around.sort_unstable();
            if around.windows(2).filter(|a| a[0] != a[1]).count() < 2 {
                continue;
            }
            let neighbors = diag(m).map(|j| label[j]);
            let matches: Vec<_> = groups[&key]
                .iter()
                .copied()
                .filter(|&j| {
                    j != m
                        && diag(j)
                            .iter()
                            .zip(neighbors)
                            .filter(|&(&n, k)| label[n] == k)
                            .count()
                            >= 3
                })
                .collect();
            let Some(&reference) = matches.first() else {
                continue;
            };
            if matches.iter().any(|&j| label[j] != label[reference]) {
                continue;
            }
            let mut diffs =
                (0..ns).filter(|&i| d.coef_block(m * ns + i) != d.coef_block(reference * ns + i));
            let Some(slot) = diffs.next() else {
                continue;
            };
            let g = m * ns + slot;
            if diffs.next().is_some() || count[g] < 12 || g + 1 >= self.iv_end_block(g) {
                continue;
            }
            let pair = [self.pix[g], self.pix[reference * ns + slot]];
            let (edges, _, joint) = self.local_costs(g, &pair[1..]);
            let gain = joint[0] - joint[1];
            let tv = block_variation(&pair[0]) - block_variation(&pair[1]);
            let act = activity(&pair);
            let texture = act[0] - act[1];
            if gain < 1.0
                || (0..4).filter(|&i| edges[0][i] > edges[1][i]).count() < 3
                || sum32(&edges[0]) <= sum32(&edges[1])
                || tv <= 0.0
                || texture <= 0.0
                || (matches.len() == 1 && (tv < 128.0 || texture < 2.0 || gain < 8.0))
            {
                continue;
            }
            let (pool, choices, n) =
                self.local_options(g, raw.get_or_insert_with(|| self.raw_index()));
            tries += n;
            let Some(i) = only_match(&choices, &d.coef_block(reference * ns + slot)) else {
                continue;
            };
            let mut c = self.eval_flip(pool[i].0, pool[i].1, (m as i64, m as i64 + 1));
            if syncs(&c, g) {
                if winner.is_some() {
                    return (None, tries);
                }
                c.score = Some(-(gain as f64));
                c.why = "restores a repeated patch with matching surrounding blocks".into();
                winner = Some(c);
            }
        }
        (winner, tries)
    }
}

impl Repairer {
    fn stripe_witness(&self, c: &Cand) -> bool {
        use super::scan::ZIGZAG;
        let (Some(g0), Some(sync), Some(delta)) = (c.g0, c.g_sync, c.delta.as_ref()) else {
            return false;
        };
        let g = g0 as usize;
        let geo = self.geo();
        let si = geo.blk_comp[g];
        let strip = c.rec.ra.partition_point(|a| a >> 17 <= g0);
        let pattern = &c.rec.ra[..strip];
        if pattern.is_empty() || c.rec.rd.is_empty() {
            return false;
        }
        let mode = |a: i64| ZIGZAG[((a >> 11) & 63) as usize];
        let (along, fixed) = if pattern.iter().all(|&x| mode(x) % 8 == 0) {
            (&geo.blk_bx, &geo.blk_by)
        } else if pattern.iter().all(|&x| mode(x) < 8) {
            (&geo.blk_by, &geo.blk_bx)
        } else {
            return false;
        };
        let (h, v) = geo.hv[si];
        let end = self.iv_end_block(g);
        let mut copies = [false; 9];
        for j in 0..self.pix.len() {
            if geo.blk_comp[j] != si
                || fixed[j] != fixed[g]
                || along[j].abs_diff(along[g]) > 4
                || (geo.blk_bx[j] + 1) * 8 * geo.hmax > geo.x * h
                || (geo.blk_by[j] + 1) * 8 * geo.vmax > geo.y * v
                || (g <= j && j < sync as usize)
                || (sync as usize <= j && j < end && delta[si] != 0)
                || self.d.dc[j] != c.rec.rd[0]
            {
                continue;
            }
            if self
                .profile_ac(j)
                .iter()
                .map(|a| a & 131071)
                .eq(pattern.iter().map(|a| a & 131071))
            {
                copies[along[j] + 4 - along[g]] = true;
            }
        }
        copies.windows(2).any(|p| p[0] && p[1])
    }

    pub(crate) fn shared_tones(&self, c: &Cand, end: usize) -> bool {
        let (Some(g0), Some(sync), Some(delta)) = (c.g0, c.g_sync, c.delta.as_ref()) else {
            return false;
        };
        let geo = self.geo();
        let mut flat = vec![true; self.pix.len()];
        for &a in &self.d.ac {
            flat[(a >> 17) as usize] = false;
        }
        for (si, &shift) in delta.iter().enumerate() {
            if shift == 0 {
                continue;
            }
            let (h, v) = geo.hv[si];
            let mut left = FxMap::default();
            let mut right = FxMap::default();
            for (j, &ok) in flat.iter().enumerate() {
                if !ok
                    || geo.blk_comp[j] != si
                    || (geo.blk_bx[j] + 1) * 8 * geo.hmax > geo.x * h
                    || (geo.blk_by[j] + 1) * 8 * geo.vmax > geo.y * v
                {
                    continue;
                }
                if j < g0 as usize || j >= end {
                    *left.entry(self.d.dc[j]).or_insert(0i64) += 1;
                } else if j >= sync as usize {
                    *right.entry(self.d.dc[j]).or_insert(0i64) += 1;
                }
            }
            let n = left.values().sum::<i64>().min(right.values().sum::<i64>());
            if n < 32 {
                return false;
            }
            let overlap = |offset: i64| {
                right
                    .iter()
                    .map(|(&dc, &count)| count.min(left.get(&(dc + offset)).copied().unwrap_or(0)))
                    .sum::<i64>()
            };
            let min = if self.supports_offset(c, si, false, false) {
                0.2
            } else {
                0.5
            };
            let matched = overlap(shift);
            if matched * 2 < n || ((matched - overlap(0)) as f64) < min * n as f64 {
                return false;
            }
        }
        true
    }

    pub(crate) fn recheck_stripe(&self, best: Cand) -> (Cand, i64) {
        let d = &self.d;
        let Some(g0) = best.g0 else {
            return (best, 0);
        };
        let g = g0 as usize;
        let n = best.nrec();
        if !d.valid
            || best.shift != 0
            || best.g_sync != Some((g + n) as i64)
            || !(1..=4).contains(&n)
            || g + n > self.pix.len()
            || !(g..g + n)
                .any(|j| sample_conflicts(&self.pix[j..=j], &self.qt[self.geo().blk_comp[j]])[0])
        {
            return (best, 0);
        }
        let m = (g / self.ns) as i64;
        let (lo, hi) = d.iv_mcus[d.interval_of_mcu(m)];
        let start = (lo as usize * self.ns).max(g.saturating_sub(1));
        let stop = hi as usize * self.ns;
        if g + 1 >= stop {
            return (best, 0);
        }
        let win = self.make_window(None, lo.max(m - 2), hi.min(m + 3));
        let mut prior = self.eval_flip(best.rb, best.bit, win.strip);
        if prior.status != Status::Valid || prior.g_sync != best.g_sync {
            return (best, 1);
        }
        self.score(&mut prior, &win, false);
        let raw = self.raw_index();
        let mut winner = None;
        let mut tries = 1;
        for pos in d.blk_pos[start]..d.blk_pos[g + 1] {
            let mut c = self.eval_flip(d.start + raw[pos as usize / 8], (pos % 8) as u8, win.strip);
            tries += 1;
            if c.status != Status::Valid
                || c.shift != 0
                || !c.any_delta()
                || !(2..=4).contains(&c.nrec())
                || c.g_sync != Some(c.g0() + c.nrec() as i64)
                || c.g_sync < best.g_sync
                || !self.stripe_witness(&c)
                || self.shift_outside(&c)
            {
                continue;
            }
            let blocks = self.rec_pixels(&c);
            if blocks.iter().enumerate().any(|(j, b)| {
                sample_conflicts(
                    std::slice::from_ref(b),
                    &self.qt[self.geo().blk_comp[c.g0() as usize + j]],
                )[0]
            }) {
                continue;
            }
            self.score(&mut c, &win, false);
            if c.sc() + 64.0 >= prior.sc()
                || c.rk() + 64.0 >= prior.rk()
                || !self.shared_tones(&c, stop)
            {
                continue;
            }
            if winner.is_some() {
                winner = None;
                break;
            }
            c.why = "a longer recode restores an exact neighboring stripe and shared levels".into();
            winner = Some(c);
        }
        (winner.unwrap_or(best), tries)
    }

    pub(crate) fn color_stripe_slip(&self, starts: &[usize]) -> (Option<Cand>, i64) {
        let (geo, d, ns) = (self.geo(), &self.d, self.ns);
        if geo.ncomp != 3 || geo.hv[1..] != [(1, 1), (1, 1)] || starts.is_empty() {
            return (None, 0);
        }
        let mut starts = starts.to_vec();
        starts.sort_unstable();
        starts.dedup();
        let mut best = None;
        let mut tries = 0;
        let raw = self.raw_index();
        let blocks = |m: usize| &self.pix[m * ns..(m + 1) * ns];
        let colors = |m: usize| &blocks(m)[ns - 2..];
        let spread = |a: &[Block], b: &[Block]| {
            a.iter()
                .zip(b)
                .map(|(a, b)| {
                    let mut hi = f32::NEG_INFINITY;
                    let mut lo = f32::INFINITY;
                    for k in 0..64 {
                        hi = hi.max(a[k] - b[k]);
                        lo = lo.min(a[k] - b[k]);
                    }
                    hi - lo
                })
                .fold(0.0f32, f32::max)
        };
        let approx = |a: &[Block], b: &[Block]| {
            a.iter()
                .flatten()
                .zip(b.iter().flatten())
                .all(|(x, y)| (x - y).abs() <= 1e-4)
        };
        for m in starts {
            let (lo, hi) = d.iv_mcus[d.interval_of_mcu(m as i64)];
            let (x, y) = (m % geo.mcux, m / geo.mcux);
            if m < lo as usize + 2
                || m + 4 > hi as usize
                || x < 2
                || (x + 4) * 8 * geo.hmax > geo.x
                || ((y + 1) * geo.vmax - 1) * 8 >= geo.y
            {
                continue;
            }
            let reference = colors(m - 1);
            if reference != colors(m - 2)
                || colors(m + 2) != colors(m + 3)
                || spread(colors(m), reference) < 4.0
                || spread(colors(m + 2), reference) > 1e-4
            {
                continue;
            }
            let win = self.make_window(None, m as i64, m as i64 + 4);
            for pos in d.blk_pos[m * ns]..d.blk_pos[(m + 1) * ns] {
                let mut c =
                    self.eval_flip(d.start + raw[pos as usize / 8], (pos % 8) as u8, win.strip);
                tries += 1;
                let n = c.nrec();
                if c.status != Status::Valid
                    || c.shift != 0
                    || !c.any_delta()
                    || c.g0() as usize / ns != m
                    || n < 2
                    || c.g_sync != Some(c.g0() + n as i64)
                    || c.g0() as usize + n > (m + 2) * ns
                {
                    continue;
                }
                let delta = c.delta.as_ref().unwrap();
                if (0..2).any(|j| {
                    let shift = delta[j + 1] as f64 * self.qdc[j + 1] as f64;
                    (0..64).any(|k| {
                        ((colors(m + 2)[j][k] - reference[j][k]) as f64 + shift).abs() > 1e-4
                    })
                }) {
                    continue;
                }
                let (mut gs, mut px) = self.changed_blocks(&c, &win);
                let len = gs.partition_point(|&g| g < (m + 4) * ns);
                gs.truncate(len);
                px.truncate(len);
                if len < n {
                    continue;
                }
                let mut area = self.pix[m * ns..(m + 4) * ns].to_vec();
                for (&g, b) in gs.iter().zip(&px) {
                    area[g - m * ns] = *b;
                }
                if !area
                    .chunks_exact(ns)
                    .all(|frame| approx(&frame[ns - 2..], reference))
                {
                    continue;
                }
                let complete = blocks(m - 2) == blocks(m - 1)
                    && area
                        .chunks_exact(ns)
                        .all(|frame| approx(frame, blocks(m - 1)));
                let prev = &self.pix[gs[0]..gs[0] + n];
                let conflict = |buf: &[Block]| {
                    buf.iter().enumerate().any(|(j, b)| {
                        sample_conflicts(std::slice::from_ref(b), &self.qt[geo.blk_comp[gs[j]]])[0]
                    })
                };
                if complete {
                    if !conflict(prev) {
                        continue;
                    }
                } else if !self.restores_means(&c)
                    || delta
                        .iter()
                        .enumerate()
                        .any(|(si, &z)| z != 0 && !self.supports_offset(&c, si, false, false))
                {
                    continue;
                }
                if sum32(&activity(prev)) - sum32(&activity(&px[..n])) < 12.0 || conflict(&px[..n])
                {
                    continue;
                }
                let gain = -self.cost_delta(&win, &gs, &px, true, None, false);
                if gain < 100.0 {
                    continue;
                }
                if best.is_some() {
                    return (None, tries);
                }
                c.score = Some(-gain);
                c.why = "restores a stripe across multiple components".into();
                best = Some(c);
            }
        }
        (best, tries)
    }
}
