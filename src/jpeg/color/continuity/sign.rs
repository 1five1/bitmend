use super::*;
use crate::jpeg::{
    edit_review::{self, Change},
    scan::{dct_basis, ext},
};

#[derive(Clone, Copy)]
struct Seams {
    raw: f64,
    errors: [f64; 4],
    sides: usize,
}

impl Seams {
    fn total(self) -> f64 {
        self.errors[..self.sides].iter().sum()
    }
    fn improvement(self, after: Self) -> Option<f64> {
        if self.sides < 3
            || after.sides != self.sides
            || self.raw <= after.raw * 1.05
            || self.total() < after.total() * 1.75
        {
            return None;
        }
        let gain = (0..self.sides)
            .map(|i| self.errors[i] - after.errors[i])
            .fold(f64::INFINITY, f64::min);
        (gain > 0.05 * self.total()).then_some(gain)
    }
}

impl Patch {
    fn seams(&self) -> Seams {
        let mut out = Seams {
            raw: 0.,
            errors: [0.; 4],
            sides: 0,
        };
        for (ok, start, stride, across) in [
            (self.x.start <= 4, 68, 1isize, 16),
            (self.x.end >= 12, 75, -1, 16),
            (self.y.start <= 4, 68, 16, 1),
            (self.y.end >= 12, 180, -16, 1),
        ] {
            if !ok {
                continue;
            }
            for j in 0..8 {
                let at = (start + j * across) as isize;
                let get = |k| self.values[(at + stride * k) as usize] as f64;
                let jump = get(0) - get(-1);
                let bend = jump - 0.5 * (get(1) - get(0) + get(-1) - get(-2));
                out.raw += jump * jump;
                out.errors[out.sides] += bend * bend;
            }
            out.sides += 1;
        }
        out
    }
}

pub(super) fn reverse(v: i64) -> i64 {
    let width = 64 - v.unsigned_abs().leading_zeros();
    let code = if v > 0 { v } else { v + (1i64 << width) - 1 };
    ext(code ^ (1i64 << (width - 1)), width)
}

fn candidate(r: &Repairer, s: usize, held: usize, budget: &mut Budget) -> Option<Change> {
    let d = dct_basis();
    let mut pick = None;
    let mut rival = 0.;
    let mut strongest = 0.;
    let mut work = 4096usize;
    for m in 0..r.d.n {
        if m / r.d.hdr().ri == held {
            continue;
        }
        let Some(mut patch) = Patch::new(r, s, m, Some(held)) else {
            continue;
        };
        let before = patch.seams();
        if before.sides < 3 {
            continue;
        }
        let g = m * 3 + s;
        let b = r.d.coef_block(g);
        for k in 9..64 {
            if k % 8 == 0 || b[k] == 0. {
                continue;
            }
            let value = reverse(b[k] as i64) as f32;
            let scale = (value - b[k]) * r.qt[s][k];
            if scale.abs() < 12. {
                continue;
            }
            budget.require(work > 0)?;
            budget.fits(1)?;
            *budget.tries += 1;
            work -= 1;
            patch.fill(&std::array::from_fn(|i| {
                r.pix[g][i] + scale * d[(i / 8) * 8 + k / 8] * d[(i % 8) * 8 + k % 8]
            }));
            let Some(gain) = before.improvement(patch.seams()) else {
                continue;
            };
            if gain > strongest {
                rival = strongest;
                strongest = gain;
                pick = Some(Change { g, k, value });
            } else {
                rival = f64::max(rival, gain);
            }
        }
    }
    if strongest <= rival * 2. {
        return None;
    }
    pick
}

fn upper_fence(values: &mut [f64]) -> Option<f64> {
    if values.len() < 32 || values.iter().any(|v| !v.is_finite()) {
        return None;
    }
    values.sort_unstable_by(f64::total_cmp);
    let low = values[values.len() / 4];
    let high = values[values.len() * 3 / 4];
    Some(high + 1.5 * (high - low))
}

fn ordinary_residual(
    r: &Repairer,
    s: usize,
    skip: &[usize],
    fits: &[Model; 2],
    loss: [f64; 2],
) -> Option<()> {
    let mut sample = [Vec::new(), Vec::new()];
    for m in 0..r.d.n {
        if let Some(patch) = Patch::excluding(r, s, m, skip) {
            for j in 0..2 {
                sample[j].push(patch.loss(&fits[j], false));
            }
        }
    }
    for j in 0..2 {
        if loss[j] > upper_fence(&mut sample[j])? {
            return None;
        }
    }
    Some(())
}

pub(super) fn second(
    r: &mut Repairer,
    s: usize,
    held: usize,
    budget: &mut Budget,
) -> Option<Correction> {
    budget.fits(1)?;
    let change = candidate(r, s, held, budget)?;
    let g = change.g;
    let m = g / 3;
    let excluded = [m / r.d.hdr().ri, held];
    let fits = [
        train(r, s, &excluded, Some(0))?,
        train(r, s, &excluded, Some(1))?,
    ];
    let mut patch = Patch::new(r, s, m, Some(held))?;
    let before = patch.seams();
    let mut expected = r.d.coef_block(g);
    expected[change.k] = change.value;
    let reference = fits.each_ref().map(|f| patch.loss(f, false));
    patch.fill(&idct_block(&expected, &r.qt[s]));
    let corrected = patch.seams();
    before.improvement(corrected)?;
    let bounds = fits.each_ref().map(|f| patch.loss(f, false));
    if (0..2).any(|j| !bounds[j].is_finite() || bounds[j] >= reference[j]) {
        return None;
    }
    let margin = if bounds.iter().any(|v| *v > 4.) {
        if corrected.sides != 4 || before.total() < 2. * corrected.total() {
            return None;
        }
        ordinary_residual(r, s, &excluded, &fits, bounds)?;
        1.5
    } else {
        1.15
    };
    let (_, options) = budget.options(r, g)?;
    let mut matching = 0;
    for b in options {
        if b == expected {
            matching += 1;
            continue;
        }
        patch.fill(&idct_block(&b, &r.qt[s]));
        let alt = patch.seams();
        if alt.total() <= margin * corrected.total()
            || (before.improvement(alt).is_some()
                && (0..2).all(|j| patch.loss(&fits[j], false) < bounds[j]))
        {
            return None;
        }
    }
    if matching != 1 {
        return None;
    }
    budget.fits(1)?;
    edit_review::replay(r, r.d.coef_array(), change, false, budget.tries)
}
