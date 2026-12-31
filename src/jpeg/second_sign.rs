use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible, motifs,
    scan::{dct_basis, idct_block, Block},
    Repairer,
};

struct Shift {
    weight: [[f32; 16]; 8],
    tolerance: Block,
}

impl Shift {
    fn new(offset: usize, q: &Block) -> Self {
        let basis = dct_basis();
        let mut weight = [[0.; 16]; 8];
        for (u, row) in weight.iter_mut().enumerate() {
            for x in 0..8 {
                let j = x + offset;
                for k in 0..8 {
                    row[(j / 8) * 8 + k] += basis[8 * x + u] * basis[8 * (j % 8) + k];
                }
            }
        }
        let radius = |k| q[k] * 0.5 + 0.375;
        let tolerance = std::array::from_fn(|i| {
            let mut bound = radius(i);
            for j in 0..16 {
                bound += weight[i % 8][j].abs() * radius(i / 8 * 8 + j % 8);
            }
            bound
        });
        Self { weight, tolerance }
    }

    fn project(&self, k: usize, left: &Block, right: &Block) -> f32 {
        let start = k / 8 * 8;
        let row = &self.weight[k % 8];
        let mut sum = 0.;
        for j in 0..8 {
            sum += left[start + j] * row[j] + right[start + j] * row[j + 8];
        }
        sum
    }
}

fn toggle(v: i32) -> i32 {
    v - v.signum() * ((3 << v.unsigned_abs().ilog2()) - 1)
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct Change {
    g: usize,
    k: usize,
    value: i32,
}

struct Strip {
    width: usize,
    height: usize,
    ids: Vec<usize>,
    ok: Vec<bool>,
    active: Vec<u8>,
    coeff: Vec<Block>,
    q: Block,
    shifts: [Shift; 7],
    vertical: bool,
}

fn index(k: usize, vertical: bool) -> usize {
    if vertical {
        k % 8 * 8 + k / 8
    } else {
        k
    }
}

impl Strip {
    fn new(
        r: &Repairer,
        blocks: &[Block],
        si: usize,
        vertical: bool,
        anchor: usize,
    ) -> Option<Self> {
        let geo = r.geo();
        let (h, v) = geo.hv[si];
        let (hm, vm) = if geo.ncomp == 1 {
            (1, 1)
        } else {
            (geo.hmax, geo.vmax)
        };
        let (w, t) = (geo.x * h / (8 * hm), geo.y * v / (8 * vm));
        let (width, height) = if vertical { (t, w) } else { (w, t) };
        if width < 5 || height < 3 {
            return None;
        }
        let (stride, _, grid) = r.comp_grid(si);
        let ids: Vec<_> = (0..width * height)
            .map(|i| {
                let (x, y) = (i % width, i / width);
                grid[if vertical {
                    x * stride + y
                } else {
                    y * stride + x
                }]
            })
            .collect();
        let q: Block = std::array::from_fn(|i| r.qt[si][index(i, vertical)]);
        let coeff: Vec<Block> = ids
            .iter()
            .map(|&g| std::array::from_fn(|i| blocks[g][index(i, vertical)] * q[i]))
            .collect();
        let ok: Vec<_> = ids.iter().map(|&g| g / r.ns != anchor).collect();
        let active = coeff
            .iter()
            .zip(&ok)
            .map(|(c, &usable)| {
                if !usable || c[1..].iter().map(|v| v * v).sum::<f32>() < 1024. {
                    0
                } else {
                    c[1..].iter().filter(|&&x| x != 0.).take(4).count() as u8
                }
            })
            .collect();
        let shifts = std::array::from_fn(|j| Shift::new(j + 1, &q));
        Some(Self {
            width,
            height,
            ids,
            coeff,
            q,
            ok,
            active,
            shifts,
            vertical,
        })
    }

    fn compare(&self, i: usize, window: usize, center: bool) -> Option<(Option<Change>, f32)> {
        let j = i / self.width * self.width + window / 8;
        if !self.ok[i] || !self.ok[j] || !self.ok[j + 1] {
            return None;
        }
        let shift = &self.shifts[window % 8 - 1];
        let (left, right) = (&self.coeff[j], &self.coeff[j + 1]);
        let target = &self.coeff[i];
        let mut change = None;
        let mut error = 0.;
        let mut energy = 0.;
        let mut retained = 0;
        for k in 1..64 {
            let predicted = shift.project(k, left, right);
            let mut diff = target[k] - predicted;
            if diff.abs() > shift.tolerance[k] {
                if !center || k%8==0 || change.is_some() || target[k] == 0. || predicted * target[k] >= 0. {
                    return None;
                }
                let q = self.q[k];
                let value = toggle((target[k] / q).round() as i32);
                diff = value as f32 * q - predicted;
                if diff.abs() > 0.8 * q + 0.375 {
                    return None;
                }
                change = Some(Change {
                    g: self.ids[i],
                    k: index(k, self.vertical),
                    value,
                });
            } else {
                energy += target[k] * target[k];
                retained += usize::from(target[k] != 0.);
            }
            error += diff * diff;
        }
        if center != change.is_some() || retained < 3 || energy < 1024. || error * 16. > energy {
            return None;
        }
        Some((change, target[0] - shift.project(0, left, right)))
    }

    fn witness(&self, i: usize, window: usize) -> Option<Change> {
        let (change, dc) = self.compare(i, window, true)?;
        for neighbor in [i - self.width, i + self.width] {
            let (_, offset) = self.compare(neighbor, window, false)?;
            if (offset - dc).abs() > 2. * self.shifts[window % 8 - 1].tolerance[0] {
                return None;
            }
        }
        change
    }

    fn visit(&self, mut visit: impl FnMut(usize, usize, usize) -> Option<()>) -> Option<()> {
        let last = (self.width - 1) * 8;
        for i in self.width..self.width * (self.height - 1) {
            if self.active[i] < 4
                || self.active[i - self.width] < 3
                || self.active[i + self.width] < 3
            {
                continue;
            }
            let x = (i % self.width * 8) as isize;
            for d in 9..=40.min(last as isize / 2) {
                if d % 8 == 0 {
                    continue;
                }
                for (a, b) in [(x - d, x + d), (x - 2 * d, x - d), (x + d, x + 2 * d)] {
                    if a < 0
                        || b >= last as isize
                        || a % 8 == 0
                        || b % 8 == 0
                        || a % 8 == b % 8
                        || b / 8 - a / 8 < 2
                    {
                        continue;
                    }
                    visit(i, a as usize, b as usize)?;
                }
            }
        }
        Some(())
    }
}

fn seams(old: &Block, new: &Block, neighbors: [&Block; 2], stride: usize) -> bool {
    for (side, other) in neighbors.into_iter().enumerate() {
        let mut movement = 0.;
        let mut gains = [0.; 2];
        for k in 0..8 {
            let lo = k * (8 / stride);
            let hi = lo + 7 * stride;
            let (a, b, c, d) = if side == 0 {
                (lo, lo + stride, hi, hi - stride)
            } else {
                (hi, hi - stride, lo, lo + stride)
            };
            let costs = |p: &Block| {
                let jump = p[a] - other[c];
                let slope = 0.5 * (p[b] - p[a] + other[c] - other[d]);
                [jump.abs(), (jump - slope).abs()]
            };
            movement += (old[a] - new[a]).abs();
            for ((gain, before), after) in gains.iter_mut().zip(costs(old)).zip(costs(new)) {
                *gain += before - after;
            }
        }
        if movement < 12. || gains.iter().any(|&gain| gain < 0.45 * movement) {
            return false;
        }
    }
    true
}

pub(super) fn second(r: &Repairer, at: usize, bit: u8) -> Option<Correction> {
    if !byte_repair::complete(r)
        || bit > 7
        || at < r.d.start
        || at >= r.d.eoi?
        || !matches!(r.geo().ncomp, 1 | 3)
        || r.pix.len() > 768
        || r.data.len() > 2 << 20
        || r.d.ac.len() < 24
        || r.max_tries <= 0
    {
        return None;
    }
    let pos = usize::try_from(r.d.u_of(at)).ok()? * 8 + bit as usize;
    let anchor = r.d.blk_pos[..r.pix.len()]
        .partition_point(|&v| v <= pos as i64)
        .checked_sub(1)?
        / r.ns;
    let mut blocks = r.d.coef_array();
    let mut strips = Vec::new();
    let mut budget = 40_000.min(r.max_tries as usize);
    for si in 0..r.geo().ncomp {
        for vertical in [false, true] {
            if let Some(strip) = Strip::new(r, &blocks, si, vertical, anchor) {
                strip.visit(|_, _, _| {
                    budget = budget.checked_sub(1)?;
                    Some(())
                })?;
                strips.push(strip);
            }
        }
    }
    let mut winner = None;
    let mut flanks = [None; 2];
    for strip in strips {
        strip.visit(|i, a, b| {
            if let Some(hit) = strip.witness(i, a) {
                if strip.witness(i, b) == Some(hit) {
                    if winner.replace(hit).is_some_and(|previous| previous != hit) {
                        return None;
                    }
                    flanks[usize::from(strip.vertical)] =
                        Some([strip.ids[i - strip.width], strip.ids[i + strip.width]]);
                }
            }
            Some(())
        })?;
    }
    let Change { g, k, value } = winner?;
    if blocks.iter().enumerate().any(|(i, b)| {
        i != g && r.geo().blk_comp[i] == r.geo().blk_comp[g] && b[1..] == blocks[g][1..]
    }) {
        return None;
    }
    let mut proposed = blocks[g];
    proposed[k] = value as f32;
    let new = idct_block(&proposed, &r.qt[r.geo().blk_comp[g]]);
    for (pair, stride) in flanks.into_iter().zip([8, 1]) {
        if let Some(ids) = pair {
            if !seams(&r.pix[g], &new, ids.map(|i| &r.pix[i]), stride) {
                return None;
            }
        }
    }
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    blocks[g][k] = value as f32;
    let bytes = motifs::encode(r, &blocks)?;
    if bytes.len() != r.data.len() {
        return None;
    }
    let mut edits = bytes
        .iter()
        .zip(r.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let (offset, (&a, &b)) = edits.next()?;
    let mask = a ^ b;
    if edits.next().is_some() || !mask.is_power_of_two() || offset == at || a == 255 || b == 255 {
        return None;
    }
    let check = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&check)
        || check.d.blk_pos != r.d.blk_pos
        || check.d.coef_array() != blocks
        || check.first_conflict().is_some()
        || (0..check.d.n).any(|m| feasible::conflicts(&check, m))
        || edit_vote::consistency(&check) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&check)?;
    Some(Correction {
        bytes,
        offset,
        bit: mask.leading_zeros() as u8,
    })
}
