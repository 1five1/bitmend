use super::*;
use crate::jpeg::{bit_consensus, resize, scan::dct_basis};

type Row = [f64; 64];

fn texture(b: &[Block], q: &[Block], sites: &[usize]) -> Option<f64> {
    let (mut cross, mut y, mut red) = (0., 0., 0.);
    for &m in sites {
        for k in 1..64 {
            let (u, v) = (k % 8, k / 8);
            if u == 0 || v == 0 || u.max(v) < 3 {
                continue;
            }
            let a = f64::from(b[3 * m][k] * q[0][k]);
            let c = f64::from(b[3 * m + 2][k] * q[2][k]);
            let w = ((f64::from(q[0][k]).powi(2) + 1.) / 12. + 0.2).recip();
            cross += w * a * c;
            red += w * c * c;
            y += w * a * a;
        }
    }
    (y > 0. && red > 4. * y && cross * cross > 0.25 * y * red).then(|| cross / red)
}

fn differences(order: usize) -> [[f64; 8]; 8] {
    let basis = dct_basis();
    let mut rows: [[f64; 8]; 8] =
        std::array::from_fn(|i| std::array::from_fn(|j| f64::from(basis[i * 8 + j])));
    for pass in 1..=order {
        for i in 0..8 - pass {
            for j in 0..8 {
                rows[i][j] = rows[i + 1][j] - rows[i][j];
            }
        }
    }
    std::array::from_fn(|i| {
        std::array::from_fn(|j| rows[..8 - order].iter().map(|x| x[i] * x[j]).sum())
    })
}

struct Metric {
    weight: Vec<Row>,
    scale: [Row; 2],
}
impl Metric {
    fn new(q: &[Block], a: f64, order: usize) -> Option<Self> {
        let g = differences(order);
        let scale = [q[0].map(f64::from), q[2].map(|v| -a * f64::from(v))];
        let precision: Row =
            std::array::from_fn(|i| 12. / (scale[0][i].powi(2) + scale[1][i].powi(2) + 1. + a * a));
        let mut h = vec![vec![0.; 64]; 64];
        let mut rhs = vec![[0.; 64]; 64];
        for k in 0..64 {
            h[k][k] = precision[k];
            rhs[k][k] = precision[k];
            for t in 0..8 {
                h[k][8 * (k / 8) + t] += g[k % 8][t];
                h[k][8 * t + k % 8] += g[k / 8][t];
            }
        }
        let mut weight = resize::solve(h, rhs)?;
        for (i, row) in weight.iter_mut().enumerate() {
            for v in row.iter_mut() {
                *v *= -precision[i];
            }
            row[i] += precision[i];
        }
        Some(Self { weight, scale })
    }
    fn cost(&self, y: &Block, red: &Block) -> Option<f64> {
        let d: Row = std::array::from_fn(|i| {
            f64::from(y[i]) * self.scale[0][i] + f64::from(red[i]) * self.scale[1][i]
        });
        let z: f64 = self
            .weight
            .iter()
            .zip(d)
            .map(|(row, x)| x * row.iter().zip(&d).map(|(a, b)| a * b).sum::<f64>())
            .sum();
        (z.is_finite() && z >= -1e-6).then_some(z.max(0.))
    }
}

fn confident(before: f64, after: f64, other: f64, background: &mut [f64]) -> bool {
    if background.len() < 12 {
        return false;
    }
    background.sort_unstable_by(f64::total_cmp);
    let mid = background[background.len() / 2];
    let upper = background[background.len() - 1];
    before > upper
        && before > 4. * mid
        && before > 2. * after
        && before - after > 64.
        && after <= 2. * mid
        && after + 8. < other
}

fn narrow(choices: &[Candidate]) -> Option<(Flip, Flip)> {
    let &[(pick, gain, cost), (rival, second, other)] = choices else {
        return None;
    };
    if cost <= other
        || cost - other > 1.
        || !cost.is_finite()
        || !other.is_finite()
        || !(0..2).all(|i| {
            gain[i].is_finite()
                && second[i].is_finite()
                && gain[i] >= 32.
                && gain[i] >= second[i] + 2.
        })
    {
        return None;
    }
    Some((pick, rival))
}

fn stuffing_clear(r: &Repairer, iv: usize, last: usize, tries: &mut i64) -> Option<()> {
    let bounds = &r.d.iv[iv];
    let start = usize::try_from(bounds.ub).ok()?;
    let end = usize::try_from(r.ac_block_stop(last)).ok()?.div_ceil(8);
    let mut trial = None;
    let mut budget = 128usize;
    for i in start..end {
        let at = r.d.start + *r.raw_index().get(i)?;
        if r.data.get(at + 1) != Some(&0) {
            continue;
        }
        let byte = r.data[at];
        for bit in 0..8 {
            if byte != 255 && byte ^ (128 >> bit) != 255 {
                continue;
            }
            if *tries >= r.max_tries {
                return None;
            }
            budget = budget.checked_sub(1)?;
            *tries += 1;
            let c = r.trial_flip(&mut trial, at, bit, (bounds.m0, bounds.m1));
            if c.status != Status::Invalid {
                return None;
            }
        }
    }
    Some(())
}

pub(super) fn resolve(
    r: &Repairer,
    b: &[Block],
    prior: usize,
    iv: usize,
    choices: &[Candidate],
    tries: &mut i64,
) -> Option<Flip> {
    let (pick, other) = narrow(choices)?;
    let g = containing_block(r, pick.0, pick.1)?;
    let m = g / 3;
    let step = r.d.hdr().ri;
    if g % 3 != 0
        || !full(r, m)
        || m / step != iv
        || prior == iv
        || r.qt.iter().flatten().any(|x| !(1.0..=255.).contains(x))
        || containing_block(r, other.0, other.1) != Some(g)
        || bit_consensus::amplitudes(r, pick.0)? & (128 >> pick.1) != 0
        || !super::super::saturation::unclipped(&r.pix[g..g + 3])
    {
        return None;
    }
    stuffing_clear(r, iv, g + 2, tries)?;
    if tries.checked_add(3)? > r.max_tries {
        return None;
    }
    let replay = |(at, bit): Flip| {
        let mut data = r.data.as_ref().clone();
        data[at] ^= 128 >> bit;
        Repairer::from_shared(data, r.sh.clone(), false)
    };
    *tries += 2;
    let a = replay(pick);
    let z = replay(other);
    for p in [&a, &z] {
        if !byte_repair::complete(p) || p.d.blk_pos != r.d.blk_pos || p.d.dc != r.d.dc {
            return None;
        }
        let v = p.d.coef_array();
        if b[..g] != v[..g] || b[g + 1..] != v[g + 1..] {
            return None;
        }
    }
    if edit_vote::consistency(&a) != Some(true)
        || !super::super::saturation::unclipped(&a.pix[g..g + 3])
    {
        return None;
    }
    let winner = a.d.coef_block(g);
    if (1..64).filter(|&k| b[g][k] != winner[k]).count() < 4 {
        return None;
    }

    let n = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
    if !(1..=1024).contains(&n) || tries.checked_add(n)? > r.max_tries {
        return None;
    }
    let (bits, options, used) = r.aligned_ac_options(g, r.raw_index());
    *tries += used;
    if *tries > r.max_tries
        || bits.len() != options.len()
        || !bits
            .iter()
            .zip(&options)
            .any(|(&p, v)| p == pick && *v == winner)
        || !bits.contains(&other)
    {
        return None;
    }
    let mut groups = [Vec::new(), Vec::new()];
    for j in 0..r.d.n {
        if ![iv, prior].contains(&(j / step))
            && full(r, j)
            && super::super::saturation::unclipped(&r.pix[3 * j..3 * j + 3])
        {
            groups[(j / step) % 2].push(j);
        }
    }
    if groups.iter().any(|group| group.len() < 12) {
        return None;
    }
    let slopes = [
        texture(b, &r.qt, &groups[0])?,
        texture(b, &r.qt, &groups[1])?,
    ];
    if (slopes[0] - slopes[1]).abs() > 0.25 * slopes[0].abs().min(slopes[1].abs()) {
        return None;
    }
    for side in 0..2 {
        for order in [2, 3] {
            let f = Metric::new(&r.qt, slopes[side], order)?;
            let mut bg = groups[1 - side]
                .iter()
                .map(|&j| f.cost(&b[3 * j], &b[3 * j + 2]))
                .collect::<Option<Vec<_>>>()?;
            let cost = |v: &Block| f.cost(v, &b[g + 2]);
            let mut rival = f64::INFINITY;
            for (&bit, v) in bits.iter().zip(&options) {
                if bit != pick {
                    rival = rival.min(cost(v)?);
                }
            }
            if !confident(cost(&b[g])?, cost(&winner)?, rival, &mut bg) {
                return None;
            }
        }
    }
    if *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    Some(pick)
}
