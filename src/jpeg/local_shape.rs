use super::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair, competing_slip, edit_vote,
    scan::{dct_basis, ext, idct_block, Block},
    Repairer,
};
use crate::numpy::median64;

type Profile = [f64; 8];
type Sides = [Profile; 4];
type Noise = [Profile; 2];

fn basis() -> Profile {
    let a = dct_basis();
    std::array::from_fn(|n| 1.5 * f64::from(a[n]) - 0.5 * f64::from(a[8 + n]))
}

fn profile(c: &Block, q: &Block, weight: &Profile) -> Sides {
    let mut sides = [[0.; 8]; 4];
    for k in 0..64 {
        let (u, v) = (k % 8, k / 8);
        let z = f64::from(c[k] * q[k]);
        sides[0][v] += weight[u] * z;
        sides[1][v] += if u % 2 == 0 {
            weight[u] * z
        } else {
            -weight[u] * z
        };
        sides[2][u] += weight[v] * z;
        sides[3][u] += if v % 2 == 0 {
            weight[v] * z
        } else {
            -weight[v] * z
        };
    }
    sides
}

struct Field {
    coeff: Vec<Block>,
    sides: Vec<Sides>,
    noise: Noise,
    weight: Profile,
    width: usize,
    height: usize,
    stride: usize,
}

fn smooth(b: &Block, q: &Block) -> bool {
    let (mut power, mut fine) = (0., 0.);
    for k in 1usize..64 {
        let v = f64::from(b[k] * q[k]).powi(2);
        power += v;
        if (k % 8).pow(2) + (k / 8).pow(2) >= 25 {
            fine += v;
        }
    }
    power >= 256. && fine * 5. < power
}

impl Field {
    fn new(r: &Repairer) -> Option<Self> {
        let geo = r.geo();
        let (width, height) = (geo.x / 8, geo.y / 8);
        if !byte_repair::complete(r)
            || geo.ncomp != 1
            || r.ns != 1
            || width.min(height) < 5
            || width * height < 36
            || r.d.n > 512
            || r.data.len() > 2 << 20
            || r.d.ac.len() < width * height
            || r.max_tries <= 0
            || r.qt[0].iter().any(|&q| !(1.0..=255.).contains(&q))
        {
            return None;
        }
        let q = &r.qt[0];
        let coeff = r.d.coef_array();
        let stride = geo.mcux;
        let full = || (0..height).flat_map(|y| (0..width).map(move |x| y * stride + x));
        if full().filter(|&g| smooth(&coeff[g], q)).count() * 4 < 3 * width * height {
            return None;
        }
        let weight = basis();
        let sides: Vec<_> = coeff.iter().map(|b| profile(b, q, &weight)).collect();
        let mut noise = [[0.; 8]; 2];
        for axis in 0..2 {
            let step = if axis == 0 { 1 } else { stride };
            let here = axis * 2;
            for k in 0..8 {
                let values: Vec<_> = full()
                    .filter(|&g| {
                        if axis == 0 {
                            g % stride > 0
                        } else {
                            g >= stride
                        }
                    })
                    .map(|g| (sides[g][here][k] - sides[g - step][here + 1][k]).abs())
                    .collect();
                let floor = (f64::from(q[if axis == 0 { 8 * k } else { k }]) * 0.25).max(0.75);
                noise[axis][k] = (1.4826 * median64(&values)).max(floor);
            }
        }
        Some(Self {
            coeff,
            sides,
            noise,
            weight,
            width,
            height,
            stride,
        })
    }

    fn neighbors(&self, g: usize) -> [Option<usize>; 4] {
        let (x, y) = (g % self.stride, g / self.stride);
        [
            x.checked_sub(1).map(|_| g - 1),
            (x + 1 < self.width).then_some(g + 1),
            y.checked_sub(1).map(|_| g - self.stride),
            (y + 1 < self.height).then_some(g + self.stride),
        ]
    }

    fn residual(&self, g: usize, side: usize, k: usize) -> Option<f64> {
        let j = self.neighbors(g)[side]?;
        Some(self.sides[g][side][k] - self.sides[j][side ^ 1][k])
    }

    fn locate(&self, r: &Repairer, tries: &mut i64) -> Option<Hit> {
        let mut result = None;
        let mut second = 0f64;
        for y in 0..self.height {
            for x in 0..self.width {
                let g = y * self.stride + x;
                let neighbors = self.neighbors(g);
                if neighbors.iter().flatten().count() < 3 || !smooth(&self.coeff[g], &r.qt[0]) {
                    continue;
                }
                for k in 1..64 {
                    let old = self.coeff[g][k] as i64;
                    if old == 0 {
                        continue;
                    }
                    let (u, v) = (k % 8, k / 8);
                    let mut observed = [0.; 4];
                    let mut response = [0.; 4];
                    let mut power = [0f64; 2];
                    for side in 0..4 {
                        let axis = side / 2;
                        let (normal, tangent) = if axis == 0 { (u, v) } else { (v, u) };
                        let Some(value) = self.residual(g, side, tangent) else {
                            continue;
                        };
                        let scale = self.noise[axis][tangent];
                        observed[side] = value / scale;
                        let sign = if side % 2 == 0 || normal % 2 == 0 {
                            1.
                        } else {
                            -1.
                        };
                        response[side] = sign * self.weight[normal] / scale;
                        power[axis] += observed[side].powi(2);
                    }
                    if power[0].min(power[1]) < 9. {
                        continue;
                    }
                    let n = 64 - old.unsigned_abs().leading_zeros();
                    let bits = if old > 0 { old } else { old + (1 << n) - 1 };
                    let mut best = None;
                    for j in 0..n {
                        if *tries >= r.max_tries {
                            return None;
                        }
                        *tries += 1;
                        let value = ext(bits ^ (1 << j), n);
                        let delta = (value - old) as f64 * f64::from(r.qt[0][k]);
                        let mut saved = power;
                        let mut agrees = true;
                        for side in 0..4 {
                            if neighbors[side].is_none() {
                                continue;
                            }
                            let before = observed[side];
                            let after = before + response[side] * delta;
                            saved[side / 2] -= after * after;
                            agrees &= after.abs() < before.abs() && after.abs() <= 3.;
                        }
                        let score = saved[0].min(saved[1]);
                        if score <= 0. {
                            continue;
                        }
                        let hit = Hit {
                            g,
                            k,
                            value: value as f32,
                            score,
                            agrees,
                        };
                        if best.as_ref().is_none_or(|prev: &Hit| score > prev.score) {
                            best = Some(hit);
                        }
                    }
                    let Some(hit) = best else { continue };
                    if result
                        .as_ref()
                        .is_none_or(|prev: &Hit| hit.score > prev.score)
                    {
                        if let Some(prev) = result.replace(hit) {
                            second = second.max(prev.score);
                        }
                    } else {
                        second = second.max(hit.score);
                    }
                }
            }
        }
        let hit = result?;
        if !hit.agrees || hit.score < 18. || hit.score < 2. * second + 4. {
            return None;
        }
        let delta = (hit.value - self.coeff[hit.g][hit.k]).abs();
        if delta < 2. || delta * r.qt[0][hit.k] < 8. {
            return None;
        }
        let similar = self
            .coeff
            .iter()
            .enumerate()
            .filter(|(i, b)| {
                let ratio = b[hit.k] / hit.value;
                *i != hit.g
                    && *i % self.stride < self.width
                    && *i / self.stride < self.height
                    && (0.5..=2.).contains(&ratio)
            })
            .take(2)
            .count();
        (similar == 2).then_some(hit)
    }

    fn cost(&self, g: usize, sides: &Sides) -> f64 {
        let mut total = 0.;
        for (side, j) in self.neighbors(g).into_iter().enumerate() {
            let Some(j) = j else {
                continue;
            };
            for k in 0..8 {
                let residual = sides[side][k] - self.sides[j][side ^ 1][k];
                total += (residual / self.noise[side / 2][k]).powi(2);
            }
        }
        total
    }

    fn choose(&self, r: &Repairer, hit: &Hit, tries: &mut i64) -> Option<(usize, u8, Block)> {
        let g = hit.g;
        let n = r.ac_block_stop(g) - r.d.blk_pos[g];
        if n <= 0 || n > 1024 || n > r.max_tries - *tries {
            return None;
        }
        let (flips, blocks, n) = r.aligned_ac_options(g, r.raw_index());
        *tries += n;
        let mut expected = self.coeff[g];
        expected[hit.k] = hit.value;
        let mut pick = None;
        let mut rival = self.cost(g, &self.sides[g]);
        for ((at, bit), c) in flips.into_iter().zip(blocks) {
            let s = profile(&c, &r.qt[0], &self.weight);
            let loss = self.cost(g, &s);
            if c == expected {
                if pick.replace((at, bit, loss)).is_some() {
                    return None;
                }
            } else {
                rival = rival.min(loss);
            }
        }
        let (offset, bit, score) = pick?;
        let b = r.data[offset];
        if score + 12. >= rival
            || b == 255
            || b ^ (128 >> bit) == 255
            || bit_consensus::amplitudes(r, offset)? & (128 >> bit) == 0
        {
            return None;
        }
        Some((offset, bit, idct_block(&expected, &r.qt[0])))
    }

    fn supports(&self, r: &Repairer, g: usize, p: &Block) -> bool {
        let mut gain = [0.; 2];
        let mut change = [0.; 2];
        for (side, j) in self.neighbors(g).into_iter().enumerate() {
            let Some(j) = j else {
                continue;
            };
            let neighbor = &r.pix[j];
            let step = if side < 2 { 1 } else { 8 };
            for i in 2..6 {
                let lo = i * (8 / step);
                let hi = lo + 7 * step;
                let (a, b, c, d) = if side % 2 == 0 {
                    (lo, lo + step, hi, hi - step)
                } else {
                    (hi, hi - step, lo, lo + step)
                };
                let residual = |block: &Block| {
                    block[a] - neighbor[c] - 0.5 * (block[b] - block[a] + neighbor[c] - neighbor[d])
                };
                let before = f64::from(residual(&r.pix[g]));
                let after = f64::from(residual(p));
                gain[i % 2] += before * before - after * after;
                change[i % 2] += (before - after).powi(2);
            }
        }
        (0..2).all(|k| change[k] > 0. && gain[k] > 0.3 * change[k])
    }
}

struct Hit {
    g: usize,
    k: usize,
    value: f32,
    score: f64,
    agrees: bool,
}

pub(super) fn repair(r: &mut Repairer, tries: &mut i64) -> Option<Correction> {
    let f = Field::new(r)?;
    let hit = f.locate(r, tries)?;
    r.blkpos_init();
    let (offset, bit, p) = f.choose(r, &hit, tries)?;
    if *tries >= r.max_tries || !f.supports(r, hit.g, &p) {
        return None;
    }
    let m = hit.g as i64;
    *tries += 1;
    let c = r.eval_flip(offset, bit, (m, m + 1));
    if competing_slip::veto(r, &c, tries) || *tries > r.max_tries {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.dc != r.d.dc
        || fixed.pix[hit.g] != p
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&fixed)?;
    Some(Correction { bytes, offset, bit })
}
