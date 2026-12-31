use super::{
    byte_evidence, byte_repair,
    edge_extension::Pair,
    edit_vote, motifs,
    scan::{ext, Block},
    Repairer,
};

type Measures = [f64; 3];

#[derive(Clone, Copy)]
struct Border {
    inside: usize,
    outside: usize,
    horizontal: bool,
    len: usize,
    modes: usize,
    mean: Measures,
    variance: Measures,
}

fn interior(b: &Block, base: usize, stride: usize, direction: f64) -> f64 {
    let [a, b, c, d] = [2, 3, 4, 5].map(|i| f64::from(b[base + i * stride]));
    let slope = (3. * (d - a) + c - b) / 10.;
    0.25 * (a + b + c + d) + direction * 4. * slope
}

fn borders(r: &Repairer) -> Vec<Vec<Border>> {
    let geo = r.geo();
    let mut sides = vec![vec![]; r.pix.len()];
    let (mx, my) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    for si in 0..geo.ncomp {
        let (h, v) = geo.hv[si];
        let (width, height) = ((geo.x * h).div_ceil(mx), (geo.y * v).div_ceil(my));
        let (pitch, _, grid) = r.comp_grid(si);
        for y in 0..height.div_ceil(8) {
            for x in 0..width.div_ceil(8) {
                let i = y * pitch + x;
                let g = grid[i];
                let w = (width - 8 * x).min(8);
                let t = (height - 8 * y).min(8);
                for (present, step, offset, len, depth) in
                    [(x > 0, 1, 1, t, w), (y > 0, 8, pitch, w, t)]
                {
                    if !present {
                        continue;
                    }
                    let j = grid[i - offset];
                    let (a, b) = (&r.pix[j], &r.pix[g]);
                    let modes = 1 + usize::from(depth >= 2) + usize::from(depth >= 6);
                    let mut mean = [0.; 3];
                    let mut variance = [0.; 3];
                    for k in 0..len {
                        let right = k * (8 / step);
                        let left = right + 7 * step;
                        let jump = f64::from(b[right] - a[left]);
                        let mut values = [jump, 0., 0.];
                        if modes >= 2 {
                            values[1] = jump
                                - 0.5
                                    * f64::from(
                                        a[left] - a[left - step] + (b[right + step] - b[right]),
                                    );
                        }
                        if modes == 3 {
                            values[2] =
                                interior(b, right, step, -1.) - interior(a, right, step, 1.);
                        }
                        for k in 0..modes {
                            mean[k] += values[k];
                            variance[k] += values[k] * values[k];
                        }
                    }
                    for k in 0..modes {
                        mean[k] /= len as f64;
                        variance[k] = (variance[k] / len as f64 - mean[k] * mean[k]).max(0.);
                    }
                    let edge = Border {
                        inside: g,
                        outside: j,
                        horizontal: step == 1,
                        len,
                        modes,
                        mean,
                        variance,
                    };
                    sides[g].push(edge);
                    sides[j].push(Border {
                        inside: j,
                        outside: g,
                        mean: mean.map(|x| -x),
                        ..edge
                    });
                }
            }
        }
    }
    sides
}

#[derive(Clone, Copy)]
struct Jump {
    first: usize,
    end: usize,
    component: usize,
    delta: i64,
    flip: (usize, u8),
    gain: Measures,
}

impl Jump {
    fn covers(self, r: &Repairer, g: usize) -> bool {
        (self.first..self.end).contains(&g) && r.geo().blk_comp[g] == self.component
    }

    fn varied(self, r: &Repairer, blocks: &[Block]) -> bool {
        let geo = r.geo();
        let (h, v) = geo.hv[self.component];
        let (mx, my) = if geo.ncomp == 1 {
            (1, 1)
        } else {
            (geo.hmax, geo.vmax)
        };
        let mut reference = None;
        for g in self.first..self.end {
            if !self.covers(r, g)
                || (geo.blk_bx[g] + 1) * 8 * mx > geo.x * h
                || (geo.blk_by[g] + 1) * 8 * my > geo.y * v
            {
                continue;
            }
            let gradient = [blocks[g][1], blocks[g][8]];
            if gradient == [0.; 2] {
                continue;
            }
            if reference.is_some_and(|v| v != gradient) {
                return true;
            }
            reference = Some(gradient);
        }
        false
    }
}

fn boundary(sides: &[Vec<Border>], r: &Repairer, first: usize, end: usize) -> Vec<Border> {
    let component = r.geo().blk_comp[first];
    (first..end)
        .filter(|&g| r.geo().blk_comp[g] == component)
        .flat_map(|g| sides[g].iter().copied())
        .filter(|s| !(first..end).contains(&s.outside))
        .collect()
}

fn leader(options: &[Jump]) -> Option<Jump> {
    let (i, &winner) = options
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.gain[1].total_cmp(&b.1.gain[1]))?;
    for k in 0..3 {
        let other = options
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != i)
            .map(|(_, v)| v.gain[k])
            .fold(0f64, f64::max);
        if winner.gain[k] - other < byte_evidence::MIN_MARGIN.max(0.15 * winner.gain[k]) {
            return None;
        }
    }
    Some(winner)
}

fn supported(r: &Repairer, pick: Jump, edges: &[Border], textured: &[bool]) -> bool {
    let shift = pick.delta as f64 * f64::from(r.qdc[pick.component]);
    let size = shift.abs();
    if size < 12f64.max(6. * f64::from(r.noise_base(pick.component))) {
        return false;
    }
    let mut axes = [0; 2];
    let mut witnesses = 0;
    let mut previous = None;
    let mut onset = false;
    for edge in edges {
        for k in 0..edge.modes {
            let residual = edge.mean[k] + shift;
            let limit = [8f64, 5., 10.][k].min([0.35, 0.25, 0.35][k] * size);
            if residual * residual + edge.variance[k] > limit * limit {
                return false;
            }
        }
        if edge.len < 4 || edge.modes < 3 || !textured[edge.inside] || !textured[edge.outside] {
            continue;
        }
        axes[usize::from(edge.horizontal)] += 1;
        onset |= edge.inside == pick.first;
        if previous != Some(edge.inside) {
            previous = Some(edge.inside);
            witnesses += 1;
        }
    }
    onset && witnesses >= 2 && axes[0].min(axes[1]) >= 1 && axes[0] + axes[1] >= 4
}

fn find(r: &Repairer) -> Option<[Jump; 2]> {
    let sides = borders(r);
    let mut textured = vec![false; r.pix.len()];
    for &a in &r.d.ac {
        textured[(a >> 17) as usize] = true;
    }
    let mut budget = usize::try_from(r.max_tries).ok()?;
    let mut work = 500_000usize;
    let raw = r.raw_index();
    let mut picks = Vec::new();
    let mut options = Vec::new();
    for &(begin, end) in &r.d.iv_mcus {
        let end = end as usize * r.ns;
        options.clear();
        for first in begin as usize * r.ns..end {
            let (stop, width) = r.dc_amplitude(first);
            if width == 0 {
                continue;
            }
            if width > 11 {
                return None;
            }
            budget = budget.checked_sub(width)?;
            let start = stop.checked_sub(width)?;
            let value = (start..stop).fold(0i64, |v, p| {
                (v << 1) | i64::from((r.d.buf[p / 8] >> (7 - p % 8)) & 1)
            });
            let component = r.geo().blk_comp[first];
            work = work.checked_sub(end - first)?;
            let edges = boundary(&sides, r, first, end);
            work = work.checked_sub(edges.len() * width)?;
            for pos in start..stop {
                let at = r.d.start + *raw.get(pos / 8)?;
                let bit = (pos % 8) as u8;
                if r.data[at] == 255 || r.data[at] ^ (128 >> bit) == 255 {
                    continue;
                }
                let delta =
                    ext(value ^ (1 << (stop - pos - 1)), width as u32) - ext(value, width as u32);
                let shift = delta as f64 * f64::from(r.qdc[component]);
                let mut gain = [0.; 3];
                for edge in &edges {
                    for (k, v) in gain.iter_mut().enumerate().take(edge.modes) {
                        let before = edge.mean[k];
                        *v += edge.len as f64 * (before.abs() - (before + shift).abs());
                    }
                }
                options.push(Jump {
                    first,
                    end,
                    component,
                    delta,
                    flip: (at, bit),
                    gain,
                });
            }
        }
        let Some(pick) = leader(&options) else {
            continue;
        };
        let edges = boundary(&sides, r, pick.first, pick.end);
        if supported(r, pick, &edges, &textured) {
            if picks.len() == 2 {
                return None;
            }
            picks.push(pick);
        }
    }
    let [a, b]: [Jump; 2] = picks.try_into().ok()?;
    if boundary(&sides, r, a.first, a.end)
        .iter()
        .any(|s| b.covers(r, s.outside))
    {
        return None;
    }
    Some([a, b])
}

fn contradiction(r: &Repairer) -> bool {
    r.first_conflict().is_some() || edit_vote::contradiction(r)
}

pub(super) fn repair(r: &Repairer) -> Option<Pair> {
    if !byte_repair::complete(r)
        || r.max_tries <= 0
        || r.d.hdr().ri == 0
        || r.d.iv_mcus.len() < 2
        || !matches!(r.geo().ncomp, 1 | 3)
        || r.pix.len() > 2048
        || r.data.len() > 2 << 20
        || r.d.ac.is_empty()
    {
        return None;
    }
    let pair = find(r)?;
    let flips = pair.map(|p| p.flip);
    let mut bytes = r.data.as_ref().clone();
    let mut blocks = r.d.coef_array();
    let hard = contradiction(r);
    if !hard && !pair.iter().all(|p| p.varied(r, &blocks)) {
        return None;
    }
    if motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    for jump in pair {
        bytes[jump.flip.0] ^= 128 >> jump.flip.1;
        for (g, b) in blocks
            .iter_mut()
            .enumerate()
            .take(jump.end)
            .skip(jump.first)
        {
            if jump.covers(r, g) {
                b[0] += jump.delta as f32;
            }
        }
    }
    if motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.ac != r.d.ac
        || contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
    {
        return None;
    }
    let after = byte_evidence::score(&fixed)?;
    let before = if hard {
        None
    } else {
        Some(byte_evidence::score(r)?)
    };
    let mut trial = r.data.as_ref().clone();
    for (at, bit) in flips {
        trial[at] ^= 128 >> bit;
        let one = byte_repair::decode(&trial).ok()??;
        trial[at] ^= 128 >> bit;
        if !byte_repair::complete(&one) || contradiction(&one) != hard {
            return None;
        }
        if let Some(before) = before {
            let cost = byte_evidence::score(&one)?;
            if before - cost < byte_evidence::MIN_MARGIN || cost - after < byte_evidence::MIN_MARGIN
            {
                return None;
            }
        }
    }
    Some(Pair { bytes, flips })
}
