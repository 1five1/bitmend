use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible, motifs,
    scan::{ext, Block},
    Repairer,
};

#[derive(Clone, Copy, PartialEq, Eq)]
struct Jump {
    first: usize,
    end: usize,
    offset: usize,
    bit: u8,
    delta: i64,
}

impl Jump {
    fn covers(self, g: usize) -> bool {
        (self.first..self.end).contains(&g)
    }
}

fn choices(r: &Repairer) -> Option<Vec<Vec<Jump>>> {
    let raw = r.raw_index();
    let mut budget = r.max_tries;
    let mut edits = vec![Vec::new(); r.pix.len()];
    for (g, group) in edits.iter_mut().enumerate() {
        let (stop, width) = r.dc_amplitude(g);
        if width == 0 {
            continue;
        }
        budget -= width as i64;
        if budget < 0 || width > 11 {
            return None;
        }
        let start = stop.checked_sub(width)?;
        let value = (start..stop).fold(0i64, |v, p| {
            (v << 1) | i64::from((r.d.buf[p / 8] >> (7 - p % 8)) & 1)
        });
        let end = r.iv_end_block(g);
        for pos in start..stop {
            let offset = r.d.start + *raw.get(pos / 8)?;
            let bit = (pos % 8) as u8;
            if r.data[offset] == 255 || r.data[offset] ^ (128 >> bit) == 255 {
                continue;
            }
            let changed = value ^ (1 << (stop - pos - 1));
            let delta = ext(changed, width as u32) - ext(value, width as u32);
            group.push(Jump {
                first: g,
                end,
                offset,
                bit,
                delta,
            });
        }
    }
    Some(edits)
}

#[derive(Default, Clone, Copy)]
struct Mean {
    n: f64,
    x: f64,
    y: f64,
}

impl Mean {
    fn add(&mut self, x: f64, y: f64) {
        self.n += 1.;
        self.x += (x - self.x) / self.n;
        self.y += (y - self.y) / self.n;
    }
}

#[derive(Clone, Copy)]
struct Point {
    line: usize,
    x: f64,
    y: f64,
    block: usize,
}

struct Grid<'a> {
    r: &'a Repairer,
    si: usize,
    width: usize,
    height: usize,
    stride: usize,
    grid: Vec<usize>,
    unit: f64,
}

fn enough_lines(seen: &[bool], pitch: usize) -> bool {
    seen.chunks_exact(pitch)
        .filter(|phases| phases.contains(&true))
        .take(3)
        .count()
        == 3
}

impl Grid<'_> {
    fn lines(&self, vertical: bool, pitch: usize) -> (Vec<Point>, usize) {
        let (along, across) = if vertical {
            (self.height, self.width)
        } else {
            (self.width, self.height)
        };
        let mut points = Vec::new();
        for i in 0..across.div_ceil(8) {
            for j in 0..along.div_ceil(8) {
                let pad = ((j + 1) * 8).saturating_sub(along);
                if pad > 0 && pitch > 1 {
                    continue;
                }
                let x = (j / pitch) as f64 - (pad * (pad + 1)) as f64 / 128.;
                let (col, row) = if vertical { (i, j) } else { (j, i) };
                let block = self.grid[row * self.stride + col];
                points.push(Point {
                    line: i * pitch + j % pitch,
                    x,
                    y: self.r.d.dc[block] as f64,
                    block,
                });
            }
        }
        (points, across.div_ceil(8) * pitch)
    }

    fn fit(&self, edits: &[Vec<Jump>], points: &[Point], count: usize) -> Option<Jump> {
        let mut lines = vec![Mean::default(); count];
        for p in points {
            lines[p.line].add(p.x, p.y);
        }
        let mut xx = 0.;
        let mut xy = 0.;
        for p in points {
            let mean = lines[p.line];
            xx += (p.x - mean.x).powi(2);
            xy += (p.x - mean.x) * (p.y - mean.y);
        }
        if xx <= 0. {
            return None;
        }
        let mut by_block = vec![None; self.r.pix.len()];
        let mut error = 0.;
        for p in points {
            let mean = lines[p.line];
            let x = p.x - mean.x;
            let residual = p.y - mean.y - x * xy / xx;
            error += residual * residual;
            by_block[p.block] = Some((p.line, x, residual));
        }
        let noise = 1. / 12. + (0.16 / self.unit).powi(2);
        if error < 36. * noise {
            return None;
        }
        let mut best = error;
        let mut rival = error;
        let mut pick = None;
        let mut affected = vec![0.; count];
        for &(begin, end) in &self.r.d.iv_mcus {
            let range = begin as usize * self.r.ns..end as usize * self.r.ns;
            let (mut power, mut axis, mut sum) = (0., 0., 0.);
            for g in range.clone().rev() {
                if self.r.geo().blk_comp[g] != self.si {
                    continue;
                }
                if let Some((line, x, residual)) = by_block[g] {
                    power += 1. - (2. * affected[line] + 1.) / lines[line].n;
                    affected[line] += 1.;
                    axis += x;
                    sum += residual;
                }
                let information = power - axis * axis / xx;
                if information < 1.5 {
                    continue;
                }
                for &edit in &edits[g] {
                    let d = edit.delta as f64;
                    let cost = (error + d * (2. * sum + d * information)).max(0.);
                    if cost < best {
                        rival = best;
                        best = cost;
                        pick = Some(edit);
                    } else {
                        rival = rival.min(cost);
                    }
                }
            }
            for g in range {
                if let Some((line, ..)) = by_block[g] {
                    affected[line] = 0.;
                }
            }
        }
        let variance = best / (points.len() - count - 1) as f64;
        if variance > 3. * noise
            || best * 2. > error
            || error - best < 36. * noise
            || rival - best < 12. * noise.max(variance)
        {
            return None;
        }
        pick
    }

    fn corroborated(
        &self,
        pick: Jump,
        points: &[Point],
        n: usize,
        pitch: usize,
        coeff: &[Block],
    ) -> bool {
        let mut refs = vec![Mean::default(); n];
        let mut anchors = vec![Vec::new(); n];
        let (mut xx, mut xy) = (0., 0.);
        for p in points.iter().filter(|p| !pick.covers(p.block)) {
            let line = &mut refs[p.line];
            let x = p.x - line.x;
            line.add(p.x, p.y);
            xx += x * (p.x - line.x);
            xy += x * (p.y - line.y);
            anchors[p.line].push(p.block);
        }
        if xx < 4. {
            return false;
        }
        let slope = xy / xx;
        let mut seen = vec![false; n];
        let (mut count, mut supported, mut first) = (0, 0, false);
        for p in points.iter().filter(|p| pick.covers(p.block)) {
            count += 1;
            let mean = refs[p.line];
            let residual = (p.y + pick.delta as f64 - mean.y - slope * (p.x - mean.x)).abs();
            if mean.n < 2.
                || residual > 1. + 0.35 / self.unit
                || 2. * residual >= (pick.delta as f64).abs()
            {
                continue;
            }
            let block = &coeff[p.block];
            if !block[1..].iter().any(|&v| v != 0.) {
                continue;
            }
            let matches = anchors[p.line]
                .iter()
                .filter(|&&g| {
                    let mut energy = 0.;
                    let mut shared = false;
                    for k in 1..64 {
                        let a = block[k];
                        let b = coeff[g][k];
                        shared |= a * b > 0.;
                        let gap = ((a - b).abs() - 1.).max(0.) * self.r.qt[self.si][k];
                        energy += gap * gap;
                        if energy > 64. {
                            return false;
                        }
                    }
                    shared
                })
                .take(2)
                .count();
            if matches < 2 {
                continue;
            }
            first |= p.block == pick.first;
            supported += 1;
            seen[p.line] = true;
        }
        first && enough_lines(&seen, pitch) && supported * 4 >= count * 3
    }

    fn seams(&self, pick: Jump) -> bool {
        let mut gain = [0f64; 2];
        let mut samples = 0;
        let mut strong = 0;
        let mut split_row = false;
        let shift = pick.delta as f64 * self.unit;
        for y in 0..self.height.div_ceil(8) {
            for x in 0..self.width.div_ceil(8) {
                let i = y * self.stride + x;
                let g = self.grid[i];
                let w = (self.width - 8 * x).min(8);
                let h = (self.height - 8 * y).min(8);
                for (present, stride, offset, len) in [
                    (x > 0 && w >= 2, 1, 1, h),
                    (y > 0 && h >= 2, 8, self.stride, w),
                ] {
                    if !present {
                        continue;
                    }
                    let j = self.grid[i - offset];
                    if pick.covers(j) == pick.covers(g) {
                        continue;
                    }
                    let delta = if pick.covers(g) { shift } else { -shift };
                    let (a, b) = (&self.r.pix[j], &self.r.pix[g]);
                    let mut edge = [0.; 2];
                    for k in 0..len {
                        let right = k * (8 / stride);
                        let left = right + 7 * stride;
                        let jump = f64::from(b[right] - a[left]);
                        let slope = 0.5
                            * f64::from(
                                (a[left] - a[left - stride]) + (b[right + stride] - b[right]),
                            );
                        for (v, d) in edge.iter_mut().zip([jump, jump - slope]) {
                            *v += d.abs() - (d + delta).abs();
                        }
                    }
                    if stride == 1 {
                        let tolerance = (self.unit + 0.05 * shift.abs()).min(0.25 * shift.abs());
                        if edge.iter().any(|&v| v < -tolerance * len as f64) {
                            return false;
                        }
                        split_row |= len >= 4;
                    }
                    if len >= 4 && edge.iter().all(|&v| v >= 0.4 * len as f64 * shift.abs()) {
                        strong += 1;
                    }
                    gain[0] += edge[0];
                    gain[1] += edge[1];
                    samples += len;
                }
            }
        }
        strong >= 3
            && gain
                .iter()
                .all(|&v| v >= 0.25 * samples as f64 * shift.abs())
            && (split_row || edit_vote::contradiction(self.r))
    }
}

pub(super) fn repair(r: &Repairer) -> Option<Correction> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || !matches!(geo.ncomp, 1 | 3)
        || r.d.ac.is_empty()
        || r.data.len() > 2 << 20
        || r.pix.len() > 1536
        || r.max_tries <= 0
    {
        return None;
    }
    let edits = choices(r)?;
    let mut blocks = None;
    let mut winner = None;
    for si in 0..geo.ncomp {
        let (h, v) = geo.hv[si];
        let (mx, my) = if geo.ncomp == 1 {
            (1, 1)
        } else {
            (geo.hmax, geo.vmax)
        };
        let (width, height) = ((geo.x * h).div_ceil(mx), (geo.y * v).div_ceil(my));
        let unit = f64::from(r.qdc[si]);
        if width.min(height) < 24 || width * height < 1024 || unit <= 0. {
            continue;
        }
        let (stride, _, grid) = r.comp_grid(si);
        let plane = Grid {
            r,
            si,
            width,
            height,
            stride,
            grid,
            unit,
        };
        for vertical in [true, false] {
            let n = if vertical { height } else { width };
            for pitch in 1..=(n / 24).min(6) {
                let (points, lines) = plane.lines(vertical, pitch);
                let Some(pick) = plane.fit(&edits, &points, lines) else {
                    continue;
                };
                if winner == Some(pick)
                    || !plane.seams(pick)
                    || !plane.corroborated(
                        pick,
                        &points,
                        lines,
                        pitch,
                        blocks.get_or_insert_with(|| r.d.coef_array()),
                    )
                {
                    continue;
                }
                if winner.replace(pick).is_some() {
                    return None;
                }
            }
        }
    }
    let pick = winner?;
    let mut blocks = blocks?;
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    for (g, b) in blocks
        .iter_mut()
        .enumerate()
        .take(pick.end)
        .skip(pick.first)
    {
        if geo.blk_comp[g] == geo.blk_comp[pick.first] {
            b[0] += pick.delta as f32;
        }
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[pick.offset] ^= 128 >> pick.bit;
    if motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.ac != r.d.ac
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    let cost = byte_evidence::score(&fixed)?;
    if r.first_conflict().is_none()
        && byte_evidence::score(r)? - cost < byte_evidence::MIN_MARGIN / 4.
    {
        return None;
    }
    Some(Correction {
        bytes,
        offset: pick.offset,
        bit: pick.bit,
    })
}
