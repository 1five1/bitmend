use super::*;
use crate::jpeg::edit_review::{self, Change};

type Line = [f64; 16];

#[derive(Default)]
struct Loss {
    jump: f64,
    slope: f64,
    curvature: f64,
}
impl Loss {
    fn add(&mut self, line: &Line) {
        for i in [4, 12] {
            let jump = line[i] - line[i - 1];
            let trend = (line[i + 1] - line[i] + line[i - 1] - line[i - 2]) * 0.5;
            self.jump += jump * jump;
            self.slope += (jump - trend).powi(2);
        }
        self.curvature += line
            .windows(3)
            .map(|v| (v[0] - 2. * v[1] + v[2]).powi(2))
            .sum::<f64>();
    }
    fn beats(&self, other: &Self) -> bool {
        self.jump < other.jump
            && self.slope * 1.5 < other.slope
            && self.curvature * 1.1 < other.curvature
    }
}

struct Score {
    mean: Loss,
    all: Loss,
}
impl Score {
    fn new(left: &Block, center: &Block, right: &Block, axis: usize) -> Self {
        let mut mean = [0.; 16];
        let mut all = Loss::default();
        for j in 0..8 {
            let row = |b: &Block, k: usize| f64::from(b[j * (8 / axis) + k * axis]);
            let line = std::array::from_fn(|i| match i {
                0..=3 => row(left, i + 4),
                4..=11 => row(center, i - 4),
                _ => row(right, i - 12),
            });
            all.add(&line);
            for i in 0..16 {
                mean[i] += line[i] / 8.;
            }
        }
        let mut cost = Loss::default();
        cost.add(&mean);
        Self { mean: cost, all }
    }

    fn clear(&self, prior: &Self) -> bool {
        self.mean.jump * 2. < prior.mean.jump
            && self.mean.slope * 4. < prior.mean.slope
            && self.mean.curvature * 2. < prior.mean.curvature
            && self.all.jump < prior.all.jump
            && self.all.slope * 2. < prior.all.slope
            && self.all.curvature * 1.25 < prior.all.curvature
    }
}

pub(super) fn second(
    r: &mut Repairer,
    s: usize,
    previous: usize,
    budget: &mut Budget,
) -> Option<Correction> {
    if previous % 3 == s {
        return None;
    }
    let step = r.d.hdr().ri;
    let held = previous / 3 / step;
    let interval = &r.d.iv[held];
    for side in 0..2 {
        train(r, s, &[held], Some(side))?;
    }
    let geo = r.geo();
    let mut answer = None;
    for m in interval.m0 as usize..interval.m1 as usize {
        if m == previous / 3 || m % geo.mcux >= geo.x / 8 || m / geo.mcux >= geo.y / 8 {
            continue;
        }
        let g = m * 3 + s;
        for (axis, position, extent, offset) in [
            (1, m % geo.mcux, geo.x / 8, 1),
            (8, m / geo.mcux, geo.y / 8, geo.mcux),
        ] {
            if position == 0
                || position + 1 >= extent
                || (m - offset) / step == held
                || (m + offset) / step == held
            {
                continue;
            }
            let left = g - offset * 3;
            let right = g + offset * 3;
            let score = |b: &Block| Score::new(&r.pix[left], b, &r.pix[right], axis);
            let before = score(&r.pix[g]);
            let mut block = r.d.coef_block(g);
            for k in (1..8).map(|i| i * axis) {
                if block[k] == 0. {
                    continue;
                }
                let old = block[k];
                let value = sign::reverse(old as i64) as f32;
                if (old - value).abs() * r.qt[s][k] < 12. {
                    continue;
                }
                budget.fits(1)?;
                *budget.tries += 1;
                block[k] = value;
                let cost = score(&idct_block(&block, &r.qt[s]));
                if cost.clear(&before)
                    && answer
                        .replace((Change { g, k, value }, block, left, right, axis, cost))
                        .is_some()
                {
                    return None;
                }
                block[k] = old;
            }
        }
    }
    let (change, block, left, right, axis, cost) = answer?;
    let (_, options) = budget.options(r, change.g)?;
    let mut matches = 0;
    for other in options {
        if other == block {
            matches += 1;
            continue;
        }
        let alt = Score::new(
            &r.pix[left],
            &idct_block(&other, &r.qt[s]),
            &r.pix[right],
            axis,
        );
        if !cost.mean.beats(&alt.mean) || !cost.all.beats(&alt.all) {
            return None;
        }
    }
    if matches != 1 {
        return None;
    }
    budget.fits(1)?;
    edit_review::replay(r, r.d.coef_array(), change, false, budget.tries)
}
