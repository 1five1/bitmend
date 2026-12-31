use super::*;

fn same_ac(a: &[i64], b: &[i64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(&x, &y)| (x ^ y) & 131071 == 0)
}

fn edge_gap(block: &Block, qt: &Block, level: f32, side: usize) -> f32 {
    let a = dct_basis();
    let coeff = mm8(
        &mm8(a, true, &block.map(|x| x - level), false),
        false,
        a,
        false,
    );
    let mut gap = f32::NEG_INFINITY;
    for i in 0..8 {
        let (mut lo, mut hi) = (f32::NEG_INFINITY, f32::INFINITY);
        for j in 0..8 {
            let basis = a[if side % 2 == 1 { 56 + j } else { j }];
            let u = if side < 2 { 8 * j + i } else { 8 * i + j };
            let center = coeff[u] / basis;
            let radius = (qt[u] * 0.5 + 0.5) / basis.abs();
            lo = lo.max(center - radius);
            hi = hi.min(center + radius);
        }
        gap = gap.max(lo - hi);
    }
    gap
}

fn seam_stats(p: &[Block; 5], noise: f32) -> ([f32; 4], f32, f32) {
    let b = borders(&p[0]);
    let mut gaps = [0.; 32];
    let edges = std::array::from_fn(|s| {
        let mut e = [0.; 8];
        for i in 0..8 {
            let (idx, prev) = match s {
                0 => (56 + i, 48 + i),
                1 => (i, 8 + i),
                2 => (8 * i + 7, 8 * i + 6),
                _ => (8 * i, 8 * i + 1),
            };
            let level = p[s + 1][idx];
            let err = (b[s][i] - level).abs();
            gaps[8 * s + i] = err;
            e[i] = super::super::local::log1pf(err / (noise + (level - p[s + 1][prev]).abs()));
        }
        sum32(&e)
    });
    (edges, sum32(&gaps), block_variation(&p[0]))
}

impl Repairer {
    fn interior_neighbors(&self, g: usize) -> Option<[usize; 5]> {
        let geo = self.geo();
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let (h, v) = geo.hv[geo.blk_comp[g]];
        let (sx, sy) = if geo.ncomp > 1 {
            (h, v)
        } else {
            (geo.hmax, geo.vmax)
        };
        if x == 0
            || y == 0
            || (x + 2) * 8 * geo.hmax > geo.x * sx
            || (y + 2) * 8 * geo.vmax > geo.y * sy
        {
            return None;
        }
        let (dx, dy) = (self.ns - h + 1, geo.mcux * self.ns - (v - 1) * h);
        Some([
            g,
            g - if y % v == 0 { dy } else { h },
            g + if y % v == v - 1 { dy } else { h },
            g - if x % h == 0 { dx } else { 1 },
            g + if x % h == h - 1 { dx } else { 1 },
        ])
    }

    fn continues_stripe(&self, c: &Cand, first: usize) -> bool {
        if c.rec.rd.is_empty() || c.rec.ra.is_empty() {
            return false;
        }
        let g = c.g0() as usize;
        let geo = self.geo();
        let pattern = parts(&c.rec.ra, g);
        if pattern.is_empty() {
            return false;
        }
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let (h, v) = geo.hv[geo.blk_comp[g]];
        let (sx, sy) = if geo.ncomp > 1 {
            (h, v)
        } else {
            (geo.hmax, geo.vmax)
        };
        let modes = pattern.iter().map(|&a| ZIGZAG[(a >> 11 & 63) as usize]);
        let (pos, period, step, stride) = if modes.clone().all(|x| x % 8 == 0) {
            if x < 2 || (x + 3) * 8 * geo.hmax > geo.x * sx || (y + 1) * 8 * geo.vmax > geo.y * sy {
                return false;
            }
            (x, h, 1, self.ns)
        } else if modes.clone().all(|x| x < 8) {
            if y < 2 || (y + 3) * 8 * geo.vmax > geo.y * sy || (x + 1) * 8 * geo.hmax > geo.x * sx {
                return false;
            }
            (y, v, h, geo.mcux * self.ns)
        } else {
            return false;
        };
        for j in [-2i64, -1, 1, 2] {
            let m = ((pos % period) as i64 + j).div_euclid(period as i64);
            let t = (g as i64 + j * step as i64 + m * (stride - period * step) as i64) as usize;
            let ac = if j < 0 {
                if t >= first || !self.d.known[t] || self.d.dc[t] != c.rec.rd[0] {
                    return false;
                }
                &self.d.ac
            } else {
                if c.rec.rd.get(t - g) != c.rec.rd.first() {
                    return false;
                }
                &c.rec.ra
            };
            if !same_ac(parts(ac, t), pattern) {
                return false;
            }
        }
        true
    }

    fn close_predictors(&self, c: &Cand, best: &Cand) -> bool {
        if c.kind == Some(KindTag::Sync) {
            let (Some(a), Some(b)) = (&c.delta, &best.delta) else {
                return false;
            };
            return a
                .iter()
                .zip(b)
                .zip(&self.qdc)
                .all(|((&x, &y), &q)| ((x - y) as f32 * q).abs() <= 2.);
        }
        let start = c.g0().max(best.g0()) as usize + self.ns;
        let (a, b) = (start - c.g0() as usize, start - best.g0() as usize);
        if a + self.ns > c.nrec()
            || b + self.ns > best.nrec()
            || c.rec.rp[a..a + self.ns] != best.rec.rp[b..b + self.ns]
        {
            return false;
        }
        (0..self.ns).all(|i| {
            let delta = c.rec.rd[a + i] - best.rec.rd[b + i];
            (delta as f32 * self.qdc[self.geo().blk_comp[start + i]]).abs() <= 2.
        })
    }

    fn seam_patch(&self, c: &Cand, win: &Window, ids: [usize; 5]) -> Option<[Block; 5]> {
        let (gs, px) = self.changed_blocks(c, win);
        let mut patch = [[0.; 64]; 5];
        for (k, g) in ids.into_iter().enumerate() {
            patch[k] = if g >= c.g0() as usize {
                px[gs.binary_search(&g).ok()?]
            } else {
                self.pix[g]
            };
        }
        Some(patch)
    }

    pub(crate) fn repeated_origin(&self, best: &Cand, records: &[ResultEntry]) -> Option<Cand> {
        if best.sc() >= 0. || !matches!(best.kind, Some(KindTag::End | KindTag::Sync)) {
            return None;
        }
        let result = records
            .iter()
            .find(|r| r.pool.iter().any(|c| c.id == best.id))?;
        if result.pool.len() < 2 {
            return None;
        }
        let mut window = None;
        let mut pick = None;
        for c in &result.pool {
            if c.id == best.id
                || c.kind != best.kind
                || c.shift != best.shift
                || c.g_sync != best.g_sync
                || c.rec.rd.is_empty()
                || c.rec.ra.is_empty()
                || (c.sc() - best.sc()).max(c.rk() - best.rk()) > -0.05 * best.sc()
                || (c.g0() - best.g0()).abs() > self.ns as i64
            {
                continue;
            }
            let g = c.g0() as usize;
            let first = g.min(best.g0() as usize);
            if self.continues_stripe(c, first) {
                if pick.is_some() || self.continues_stripe(best, first) {
                    return None;
                }
                pick = Some(c);
                continue;
            }
            if !self.close_predictors(c, best) {
                continue;
            }
            let Some(ids) = self.interior_neighbors(g) else {
                continue;
            };
            let pattern = parts(&c.rec.ra, g);
            if pattern.is_empty()
                || ![ids[1], ids[3]].iter().any(|&t| {
                    t < first
                        && self.d.known[t]
                        && self.d.dc[t] == c.rec.rd[0]
                        && same_ac(parts(&self.d.ac, t), pattern)
                })
            {
                continue;
            }
            let win =
                window.get_or_insert_with(|| self.make_window(None, result.win.0, result.win.1));
            let Some(orig) = self.seam_patch(best, win, ids) else {
                continue;
            };
            let Some(alt) = self.seam_patch(c, win, ids) else {
                continue;
            };
            let noise = (median32(&self.qt[self.geo().blk_comp[g]]) / 8.).max(1.5);
            let (a, ag, av) = seam_stats(&orig, noise);
            let (b, bg, bv) = seam_stats(&alt, noise);
            if (0..4).any(|i| b[i] + 1. >= a[i])
                || 2. * sum32(&b) > sum32(&a)
                || 2. * bg > ag
                || av - bv < 64.
            {
                continue;
            }
            if pick.is_some() {
                return None;
            }
            pick = Some(c);
        }
        pick.cloned()
    }

    pub(crate) fn prefer_sync_peer(&self, best: &Cand, peer: &Cand, win: &Window) -> bool {
        if !(0.0..=4.).contains(&(peer.rk() - best.rk()))
            || (peer.sc() - best.sc()).abs() > 64.
            || best.shift == 0
            || best.g0 != peer.g0
            || best.g_sync != peer.g_sync
            || best.shift != peer.shift
            || best.delta != peer.delta
            || best.rec.rd.is_empty()
            || best.rec.rd != peer.rec.rd
        {
            return false;
        }
        let g = best.g0() as usize;
        let (a, b) = (&best.rec.ra, &peer.rec.ra);
        if a[a.partition_point(|&x| x >> 17 <= g as i64)..]
            != b[b.partition_point(|&x| x >> 17 <= g as i64)..]
        {
            return false;
        }
        let (ids, pixels) = self.changed_blocks(best, win);
        if ids.is_empty() || ids[0] != g || ids[ids.len() - 1] != g + ids.len() - 1 {
            return false;
        }
        let geo = self.geo();
        let si = geo.blk_comp[g];
        let mut coef = [0.; 64];
        coef[0] = peer.rec.rd[0] as f32;
        for &ac in parts(b, g) {
            coef[ZIGZAG[((ac >> 11) & 63) as usize]] = ((ac & 2047) - 1024) as f32
        }
        let candidate = idct_block(&coef, &self.qt[si]);
        let before = block_variation(&pixels[0]);
        let after = block_variation(&candidate);
        if after >= before || self.conflict(g, &candidate) {
            return false;
        }
        if si != 0 {
            let Some((h, v)) = self.standard_sampling() else {
                return false;
            };
            let slot = g % self.ns;
            if pixels.len() < self.ns - slot {
                return false;
            }
            let mut frame = self.pix[g - slot..g - slot + self.ns].to_vec();
            frame[slot..].copy_from_slice(&pixels[..self.ns - slot]);
            let old = rgb_overflow(&frame, h, v);
            frame[slot] = candidate;
            let new = rgb_overflow(&frame, h, v);
            return old - new >= 16. && new * 4. < old && before - after >= 64.;
        }
        let Some([_, top, below, left, right]) = self.interior_neighbors(g) else {
            return false;
        };
        if below.max(right) - g >= pixels.len() {
            return false;
        }
        let reference = [
            borders(&self.pix[top])[1],
            borders(&pixels[below - g])[0],
            borders(&self.pix[left])[3],
            borders(&pixels[right - g])[2],
        ];
        let level = median32(reference.as_flattened()).round_ties_even();
        let spread = reference.map(|row| sum_by(8, |i| (row[i] - level).abs()) / 8.);
        let side = argmax32(&spread);
        if spread[side] < 8. || spread.iter().filter(|&&x| x > 1.).count() > 1 {
            return false;
        }
        edge_gap(&pixels[0], &self.qt[si], level, side) > 2.
            && edge_gap(&candidate, &self.qt[si], level, side) <= 0.
    }
}
