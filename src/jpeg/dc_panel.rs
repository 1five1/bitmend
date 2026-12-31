use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, motifs, repeated_scan,
    scan::{ext, Block},
    Repairer,
};

#[derive(Clone, Copy, PartialEq)]
struct Jump {
    first: usize,
    delta: i64,
    offset: usize,
    bit: u8,
}

struct Search<'a> {
    r: &'a Repairer,
    blocks: Vec<Block>,
    winner: Option<Jump>,
    remaining: usize,
}

impl Search<'_> {
    fn consider(&mut self, first: usize, delta: i64) -> Option<()> {
        let (end, width) = self.r.dc_amplitude(first);
        if width == 0 || width > 11 || delta == 0 {
            return Some(());
        }
        let start = end.checked_sub(width)?;
        let code = (start..end).fold(0i64, |w, p| {
            2 * w + i64::from((self.r.d.buf[p / 8] >> (7 - p % 8)) & 1)
        });
        for k in 0..width {
            if ext(code ^ (1 << k), width as u32) - ext(code, width as u32) != delta {
                continue;
            }
            let p = end - 1 - k;
            let offset = self.r.d.start + *self.r.raw_index().get(p / 8)?;
            let bit = (p % 8) as u8;
            if self.r.data[offset] == 255 || self.r.data[offset] ^ (128 >> bit) == 255 {
                continue;
            }
            let jump = Jump {
                first,
                delta,
                offset,
                bit,
            };
            if self.winner.replace(jump).is_some_and(|old| old != jump) {
                return None;
            }
        }
        Some(())
    }

    fn matches(&self, m: usize, donor: usize, si: usize, delta: i64) -> bool {
        let r = self.r;
        (0..r.ns).all(|s| {
            let a = &self.blocks[m * r.ns + s];
            let b = &self.blocks[donor * r.ns + s];
            a[0] + if r.geo().slot_comp[s] == si {
                delta as f32
            } else {
                0.
            } == b[0]
                && a[1..] == b[1..]
        })
    }

    fn crossing(&mut self, start: usize, above: bool) -> Option<()> {
        let r = self.r;
        let geo = r.geo();
        let w = geo.mcux;
        let left = if above { start - w } else { start + w };
        let right = if above { start + w } else { start - w };
        for si in 0..3 {
            let slot = geo.slot_comp.iter().position(|&s| s == si)?;
            let first = start * r.ns + slot;
            let delta = r.d.dc[left * r.ns + slot] - r.d.dc[first];
            if delta.abs() < 2
                || r.d.dc[(right + w - 1) * r.ns + slot] - r.d.dc[(start + w - 1) * r.ns + slot]
                    != delta
            {
                continue;
            }
            let supported = |x: usize, up: bool| {
                (1..=3).all(|d| {
                    let j = if up { start - d * w } else { start + d * w };
                    self.matches(start + x, j + x, si, delta)
                })
            };
            if !supported(0, above)
                || !supported(w - 1, !above)
                || supported(0, !above)
                || supported(w - 1, above)
            {
                continue;
            }
            let mut supported_columns = 0;
            let mut crossing = false;
            for x in 0..w {
                if supported(x, true) || supported(x, false) {
                    supported_columns += 1;
                } else {
                    let g = (start + x) * r.ns;
                    crossing |= (0..r.ns).any(|s| {
                        geo.slot_comp[s] != si
                            && self.blocks[g + s][8..].iter().any(|v| v.abs() >= 3.)
                    });
                }
            }
            if crossing && supported_columns >= 3 && 2 * supported_columns >= w {
                self.consider(first, delta)?;
            }
        }
        Some(())
    }

    fn ramp(&mut self, m: usize) -> Option<()> {
        let r = self.r;
        let geo = r.geo();
        let w = geo.mcux;
        let (x, y) = (m % w, m / w);
        if x == 0 || x + 2 >= geo.x / (8 * geo.hmax) || y == 0 || y + 2 >= geo.y / 8 {
            return Some(());
        }
        for si in 1..3 {
            let slot = geo.slot_comp.iter().position(|&s| s == si)?;
            let g = m * r.ns + slot;
            let left = r.d.dc[g - r.ns];
            let right = r.d.dc[g + r.ns];
            if (left + right) % 2 != 0 {
                continue;
            }
            let expected = (left + right) / 2;
            let step = expected - left;
            let delta = expected - r.d.dc[g];
            if delta == 0
                || step.abs() < 8
                || (r.d.dc[g + 2 * r.ns] - right - step).abs() > 1
                || r.d.dc[g - w * r.ns] != expected
            {
                continue;
            }
            let wave = self.blocks[g][1];
            let error = wave * r.qt[si][1] + 0.2847 * step as f32 * r.qt[si][0];
            if wave.abs() < 3. || error.abs() > 0.5 * r.qt[si][1] + 0.15 * r.qt[si][0] + 0.5 {
                continue;
            }
            if !(m - 1..=m + 2).all(|i| {
                let b = &self.blocks[i * r.ns + slot];
                b[1] == wave
                    && b[2..].iter().all(|&v| v == 0.)
                    && [i - w, i + w, i + 2 * w]
                        .into_iter()
                        .all(|j| self.matches(i, j, si, if i == m { delta } else { 0 }))
            }) {
                continue;
            }
            self.consider(g, delta)?;
        }
        Some(())
    }

    fn restarted(&mut self) -> Option<()> {
        let geo = self.r.geo();
        if geo.vmax != 1 {
            return Some(());
        }
        let w = geo.mcux;
        for iv in &self.r.d.iv {
            let stop = iv.m1 as usize;
            if stop == self.r.d.n {
                continue;
            }
            self.ramp(stop - 1)?;
            if stop % w == 0
                && stop >= 4 * w
                && stop + 3 * w <= self.r.d.n
                && stop - iv.m0 as usize > w
            {
                self.crossing(stop - w, true)?;
                self.crossing(stop - w, false)?;
            }
        }
        Some(())
    }

    fn partial(&self, grid: &[usize], stride: usize, y: usize, p: usize, delta: i64) -> bool {
        let r = self.r;
        let geo = r.geo();
        let height = geo.y % 8;
        if height < 4 || p < 2 || (y + 1) * 8 + height != geo.y {
            return false;
        }
        let amount = delta as f32 * r.qdc[0];
        let mut supported = 0;
        let width = geo.x / 8;
        for x in 0..width {
            let j = (y + 1) * stride + x;
            let (a, b, c) = (grid[j], grid[j - p * stride], grid[j - 2 * p * stride]);
            if self.blocks[b] != self.blocks[c] {
                continue;
            }
            let mut shifted = self.blocks[a];
            shifted[0] += delta as f32;
            if !repeated_scan::shared_rows(&self.blocks[b], &shifted, &r.qt[0], height) {
                continue;
            }
            let n = height * 8;
            let error = (0..n).map(|k| r.pix[a][k] - r.pix[b][k]).sum::<f32>() / (n as f32);
            if (error + amount).abs() < 0.4 * amount.abs() {
                supported += 1;
            }
        }
        supported >= 4 && supported * 2 > width
    }

    fn split(&mut self) -> Option<()> {
        let r = self.r;
        let geo = r.geo();
        if geo.hmax != 2 || geo.y < 40 {
            return Some(());
        }
        let (stride, _, grid) = r.comp_grid(0);
        let width = geo.x.div_ceil(8);
        for y in (2..geo.y / 8).step_by(geo.vmax) {
            for x in (1..width).step_by(2) {
                if geo.x - x * 8 < 4 {
                    continue;
                }
                let j = y * stride + x;
                let g = grid[j];
                for pitch in 1..=8.min(y / 2) {
                    let dist = pitch * stride;
                    let donor = grid[j - dist];
                    let delta = r.d.dc[donor] - r.d.dc[g];
                    if delta.abs() < 4
                        || (delta as f32 * r.qdc[0]).abs() < 0.9
                        || r.d.dc[grid[j - 2 * dist]] != r.d.dc[donor]
                    {
                        continue;
                    }
                    if (r.d.dc[grid[j - 1]] - r.d.dc[grid[j - 1 - dist]]).abs() > 1 {
                        continue;
                    }
                    self.remaining = self.remaining.checked_sub(width)?;
                    let similar = |i: usize| {
                        let a = &self.blocks[grid[i]];
                        let expected = a[0] + if i >= j { delta as f32 } else { 0. };
                        [i - dist, i - 2 * dist].into_iter().all(|k| {
                            let b = &self.blocks[grid[k]];
                            (expected - b[0]).abs() <= 1.
                                && a[1..8]
                                    .iter()
                                    .zip(&b[1..8])
                                    .map(|(u, v)| (u - v).abs())
                                    .sum::<f32>()
                                    <= 3.
                        })
                    };
                    if !similar(j - 1)
                        || !similar(j)
                        || (0..width).filter(|&k| similar(y * stride + k)).count() * 4 < 3 * width
                    {
                        continue;
                    }
                    let enough = if x + 1 == width {
                        geo.vmax == 1
                            && self.blocks[g - 1] == self.blocks[donor - 1]
                            && self.blocks[g][1..].iter().filter(|&&v| v != 0.).count() >= 4
                            && self.blocks[g][1..] == self.blocks[donor][1..]
                            && self.blocks[donor] == self.blocks[grid[j - 2 * dist]]
                            && self.partial(&grid, stride, y, pitch, delta)
                    } else {
                        if geo.vmax != 2
                            || y < 4
                            || width - x < 4
                            || geo.y > (y + 6) * 8
                            || (y * stride..y * stride + width)
                                .filter(|&k| self.blocks[grid[k]][1..8].iter().any(|&v| v != 0.))
                                .count()
                                < 4
                            || (y + 2) * 8 > geo.y
                            || delta.abs() < 8
                        {
                            continue;
                        }
                        self.remaining = self.remaining.checked_sub(width * y)?;
                        (0..y)
                            .filter(|&row| {
                                let first = x - 1;
                                (first..width)
                                    .filter(|&k| {
                                        let a = grid[(y + 1) * stride + k];
                                        let b = grid[row * stride + k];
                                        (r.d.dc[a] + delta - r.d.dc[b]).abs() <= 1
                                            && self.blocks[a][1..8]
                                                .iter()
                                                .zip(&self.blocks[b][1..8])
                                                .map(|(u, v)| (u - v).abs())
                                                .sum::<f32>()
                                                <= 3.
                                    })
                                    .count()
                                    * 4
                                    >= 3 * (width - first)
                            })
                            .take(2)
                            .count()
                            == 2
                    };
                    if enough {
                        self.consider(g, delta)?;
                    }
                }
            }
        }
        Some(())
    }
}

pub(super) fn repair(r: &Repairer, tries: &mut i64) -> Option<Correction> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || *tries >= r.max_tries
        || r.pix.len() > 1024
        || r.d.buf.len() > 16384
        || r.data.len() > 512 << 10
        || geo.ncomp != 3
        || !r.d.hdr().allow_ycbcr
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || geo.hv[1..] != [(1, 1), (1, 1)]
        || !matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
        || geo.mcux < 4
        || geo.mcuy < 5
        || (r.d.hdr().ri == 0 && geo.hmax == 1)
    {
        return None;
    }
    let mut search = Search {
        r,
        blocks: r.d.coef_array(),
        winner: None,
        remaining: 16384,
    };
    if r.d.hdr().ri > 0 {
        search.restarted()?;
    } else {
        search.split()?;
    }
    let jump = search.winner?;
    *tries += 1;
    let mut blocks = search.blocks;
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    let end = r.iv_end_block(jump.first);
    for g in jump.first..end {
        if geo.blk_comp[g] == geo.blk_comp[jump.first] {
            blocks[g][0] += jump.delta as f32;
        }
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[jump.offset] ^= 128 >> jump.bit;
    if motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.ac != r.d.ac
        || fixed.d.coef_array() != blocks
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
    {
        return None;
    }
    if byte_evidence::score(&fixed)? >= byte_evidence::score(r)? {
        return None;
    }
    Some(Correction {
        bytes,
        offset: jump.offset,
        bit: jump.bit,
    })
}
