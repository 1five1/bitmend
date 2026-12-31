use super::detect::bit_length;
use super::local::activity;
use super::repair::*;
use super::scan::*;
use crate::numpy::*;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug)]
pub(crate) struct FlatPeak {
    m: usize,
    si: usize,
    shift: i64,
    tied: usize,
    coverage: bool,
}

type Proposal = (Option<Cand>, i64);
type Counts = BTreeMap<i64, usize>;

fn row_votes(values: &[i64], w: usize) -> Vec<i64> {
    if values.len() < w || w == 0 {
        return Vec::new();
    }
    let mut prefix = Vec::with_capacity(values.len() + 1);
    prefix.push(0);
    for &v in values {
        prefix.push(prefix.last().unwrap() + v);
    }
    for i in 0..=values.len() - w {
        prefix[i] = prefix[i + w] - prefix[i];
    }
    prefix.truncate(values.len() - w + 1);
    prefix
}

fn strongest(votes: &[i64]) -> usize {
    (0..votes.len()).rev().max_by_key(|&i| votes[i]).unwrap()
}

fn unique_peak(votes: &[i64], width: usize, threshold: i64) -> Option<usize> {
    if votes.is_empty() {
        return None;
    }
    let i = strongest(votes);
    (votes[i] >= threshold
        && !votes
            .iter()
            .enumerate()
            .any(|(j, &x)| i.abs_diff(j) > width && 2 * x >= votes[i]))
    .then_some(i)
}

fn counts(values: impl IntoIterator<Item = i64>) -> Counts {
    let mut histogram = Counts::new();
    for value in values {
        *histogram.entry(value).or_default() += 1;
    }
    histogram
}

fn edge_gain(edges: &[f64], step: f64) -> f64 {
    sum_by(edges.len(), |i| edges[i].abs() - (edges[i] + step).abs()) / edges.len() as f64
}

fn edge_gain32(edges: &[f32], step: f32) -> f32 {
    sum_by(edges.len(), |i| edges[i].abs() - (edges[i] + step).abs()) / edges.len() as f32
}

fn within_mean(dc: i64, unit: f32) -> bool {
    (dc as f64 * unit as f64 + 0.5).abs() <= 127.5 + unit as f64 * 0.5
}

fn single_plane(c: &Cand, si: usize, shift: i64) -> bool {
    c.delta
        .as_ref()
        .is_some_and(|d| d[si] == shift && d.iter().filter(|&&v| v != 0).count() == 1)
}

fn consensus(mut choices: Vec<(Cand, [f64; 2])>, minimum: f64, margin: f64, factor: f64) -> Option<Cand> {
    let mut winner = None;
    for k in 0..2 {
        let mut first = f64::NEG_INFINITY;
        let mut second = f64::NEG_INFINITY;
        let mut pick = None;
        for (idx, (_, scores)) in choices.iter().enumerate() {
            let gain = scores[k];
            if gain > first {
                second = first;
                first = gain;
                pick = Some(idx);
            } else if gain > second {
                second = gain;
            }
        }
        if first < minimum || first - factor * second < margin || (k > 0 && pick != winner) {
            return None;
        }
        winner = pick;
    }
    Some(choices.swap_remove(winner?).0)
}

impl Repairer {
    fn predictor_setup(&mut self) {
        if self.blkidx.is_empty() {
            self.blkpos_init();
        }
        if self.tops.is_none() {
            self.tops = Some(self.signed_features().into_iter().map(|(top, _)| top).collect());
        }
    }

    fn flat_mask(&self) -> Vec<bool> {
        let mut flat = vec![true; self.d.dc.len()];
        for &a in &self.d.ac {
            flat[(a >> 17) as usize] = false;
        }
        flat
    }

    fn predictor_ac(&self, g: usize, end: usize) -> &[i64] {
        let lo = self.d.ac.partition_point(|&a| a < (g as i64) << 17);
        let hi = self.d.ac.partition_point(|&a| a < (end as i64) << 17);
        &self.d.ac[lo..hi]
    }

    pub(super) fn dc_amplitude(&self, g: usize) -> (usize, usize) {
        let p = self.d.blk_pos[g] as usize;
        let peek = (self.d.w[p >> 3] >> (16 - p % 8)) & 65535;
        let e = self.sh.ctx.dcl[g % self.ns][peek as usize];
        let width = if e.t == 0 {
            bit_length(e.val as i64) as usize
        } else {
            e.t as usize
        };
        (p + e.n as usize + e.t as usize, width)
    }

    fn dc_flip(&self, raw: &[usize], pos: usize, strip: (i64, i64)) -> Cand {
        self.eval_flip(self.d.start + raw[pos >> 3], (pos % 8) as u8, strip)
    }

    fn pure_dc(&self, c: &Cand, g: usize, si: usize, shift: i64) -> bool {
        c.status == Status::Valid
            && c.shift == 0
            && c.g0 == Some(g as i64)
            && c.g_sync == Some(g as i64 + 1)
            && single_plane(c, si, shift)
            && self.predictor_ac(g, g + 1) == c.rec.ra
    }

    fn gain_pair(&self, c: &mut Cand, win: &Window, rank: bool) -> [f64; 2] {
        self.score(c, win, false);
        let (ids, px) = self.changed_blocks(c, win);
        let direct = c.sc() - 2. * self.cost_delta(win, &ids, &px, true, None, false);
        [if rank { -c.rk() } else { -c.sc() }, direct]
    }

    pub(crate) fn raw_jump(&self, range: std::ops::Range<usize>, si: usize, depth: usize) -> Vec<f32> {
        let geo = self.geo();
        let (h, v) = geo.hv[si];
        let top = geo.slot_comp.iter().position(|&s| s == si).unwrap();
        let bottom = top + (v - 1) * h;
        let mut edges = Vec::with_capacity(range.len() * h * 8);
        for m in range {
            for j in 0..h {
                let row = &self.pix[m * self.ns + top + j];
                let above = &self.pix[(m - geo.mcux) * self.ns + bottom + j];
                edges.extend((0..8).map(|x| row[8 * depth + x] - above[56 - 8 * depth + x]));
            }
        }
        edges
    }

    pub(crate) fn bounded_amplitude(&self, c: &Cand, hint: &Hint) -> bool {
        let Some(delta) = c.delta.as_ref() else {
            return false;
        };
        let si = hint.comp;
        let Some(g) = c.g0.map(|x| x as usize) else {
            return false;
        };
        let m = g / self.ns;
        let w = self.geo().mcux;
        let size = delta[si] as f32 * self.qdc[si];
        if self.sh.hdr.ri != 0
            || c.shift != 0
            || c.g_sync != Some(g as i64 + 1)
            || size == 0.
            || !single_plane(c, si, delta[si])
            || hint.m != m as i64
            || hint.z < self.z_strong
            || (hint.level + size as f64).abs() > self.qdc[si] as f64 / 2.
            || m < w
            || m + w > self.d.n
            || (m % w).min(w - m % w) < 4
            || !self.restores_means(c)
            || self.shift_outside(c)
            || !self.onset_evidence(c, si, size as f64)
            || self.predictor_ac(g, g + 1) != c.rec.ra
        {
            return false;
        }
        let jump = self.raw_jump(m..m + w, si, 0);
        let split = (w - m % w) * self.geo().hv[si].0 * 8;
        [&jump[..split], &jump[split..]].iter().all(|edge| {
            (median32(edge) + size).abs() <= size.abs() * 0.25 && edge_gain32(edge, size) >= size.abs() * 0.5
        })
    }

    fn flat_pair_peak(&self) -> Option<FlatPeak> {
        if let Some(cached) = self.flat_peak.get() {
            return cached;
        }
        let result = self.find_flat_peak();
        self.flat_peak.set(Some(result));
        result
    }

    fn find_flat_peak(&self) -> Option<FlatPeak> {
        let (d, geo, ns) = (&self.d, self.geo(), self.ns);
        let w = geo.mcux;
        if !d.valid || self.sh.hdr.ri != 0 || d.n < 3 * w {
            return None;
        }
        let flat = self.flat_mask();
        let mut result = None;
        for (si, &(h, v)) in geo.hv.iter().enumerate() {
            if self.qdc[si] <= 0. {
                continue;
            }
            let (sx, sy) = if geo.ncomp > 1 { (h, v) } else { (geo.hmax, geo.vmax) };
            let selected: Vec<_> = (0..flat.len())
                .map(|g| {
                    flat[g]
                        && geo.blk_comp[g] == si
                        && geo.blk_bx[g] * 8 * geo.hmax < geo.x * sx
                        && geo.blk_by[g] * 8 * geo.vmax < geo.y * sy
                })
                .collect();
            let ids: Vec<_> = (0..flat.len()).filter(|&g| selected[g]).collect();
            if ids.len() < 256 {
                continue;
            }
            let first = geo.slot_comp.iter().position(|&s| s == si)?;
            let minimum = 12.max(w * h / 8);
            let mut unchanged = vec![0i64; d.n - w];
            let mut by_level: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
            for m in w..d.n {
                for col in 0..h {
                    let a = m * ns + first + col;
                    let b = (m - w) * ns + first + (v - 1) * h + col;
                    if !selected[a] || !selected[b] {
                        continue;
                    }
                    let diff = d.dc[a] - d.dc[b];
                    if diff == 0 {
                        unchanged[m - w] += 1;
                    } else if diff.abs() <= 32 {
                        by_level.entry(diff).or_default().push(m - w);
                    }
                }
            }
            by_level.retain(|_, indices| indices.len() >= minimum);
            if by_level.len() > 16 {
                continue;
            }
            for (level, indices) in by_level {
                let mut votes: Vec<_> = unchanged.iter().map(|x| -x).collect();
                for i in indices {
                    votes[i] += 1;
                }
                let strength = row_votes(&votes, w);
                let Some(j) = unique_peak(&strength, w, minimum as i64) else {
                    continue;
                };
                let m = w + j;
                if (m % w).min(w - m % w) < 4 {
                    continue;
                }
                let pos = ids.partition_point(|&g| g < m * ns);
                if pos.min(ids.len() - pos) < 128 {
                    continue;
                }
                let history = counts(ids[..pos].iter().map(|&g| d.dc[g]));
                let tail = counts(ids[pos..].iter().map(|&g| d.dc[g]));
                let mut coverage = 0i64;
                let mut gain = 0.;
                for (&x, &weight) in &tail {
                    let old = *history.get(&x).unwrap_or(&0);
                    let new = *history.get(&(x - level)).unwrap_or(&0);
                    coverage += ((new > 0) as i64 - (old > 0) as i64) * weight as i64;
                    gain += ((new as f64).ln_1p() - (old as f64).ln_1p()) * weight as f64;
                }
                if gain >= 2. * (ids.len() - pos) as f64 {
                    if result.is_some() {
                        return None;
                    }
                    let mut tied = strength.iter().filter(|&&s| s == strength[j]).count();
                    if strength[j..j + tied].iter().any(|&s| s != strength[j]) {
                        tied = 0;
                    }
                    result = Some(FlatPeak {
                        m,
                        si,
                        shift: -level,
                        tied,
                        coverage: 4 * coverage >= (ids.len() - pos) as i64,
                    });
                }
            }
        }
        result
    }
}

mod integer;
mod repeated;
mod resampled;
mod slips;
