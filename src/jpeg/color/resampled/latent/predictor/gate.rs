use super::super::{fit::Evidence, screen};
use super::vote::{bins, gaussian, Change};
use crate::jpeg::{scan::Block, Repairer};

pub(super) const DC_FLOOR: f64 = 20.;
pub(super) const AC_ODDS: f64 = 100.;

fn predictor(r: &Repairer, blocks: &[Block], model: &Evidence) -> Option<bool> {
    let q = f64::from(r.qt[2][0]);
    let mut edits = Vec::new();
    let mut scratch = vec![0.; model.n];
    for iv in &r.d.iv {
        let start = usize::try_from(iv.m0).ok()?;
        let end = usize::try_from(iv.m1).ok()?;
        for m in start..end.saturating_sub(1) {
            let (stop, width) = r.dc_amplitude(6 * m + 5);
            if width > 11 {
                return None;
            }
            for p in stop.checked_sub(width)?..stop {
                let one = *r.d.buf.get(p / 8)? & (128 >> (p % 8)) != 0;
                let delta = screen::displacement(width, stop - p - 1, one) as f64;
                edits.clear();
                for j in m..end {
                    let g = 6 * j + 5;
                    let old = f64::from(blocks[g][0]);
                    edits.push(Change {
                        t: 64 * g,
                        old,
                        new: old + delta,
                        q,
                    });
                }
                if gaussian(model, &edits, &mut scratch)? > DC_FLOOR
                    && bins(model, &edits)? > DC_FLOOR
                {
                    return Some(true);
                }
            }
        }
    }
    Some(false)
}

fn low_bit(value: i64) -> Option<i64> {
    (value.abs() >= 2).then(|| value.signum() * (value.abs() ^ 1))
}

fn detail(r: &Repairer, blocks: &[Block], omit: usize, model: &Evidence) -> Option<bool> {
    for (g, block) in blocks.iter().enumerate() {
        if g % 6 >= 4 || g / 6 == omit {
            continue;
        }
        for (k, &old) in block.iter().enumerate().skip(1) {
            let Some(new) = low_bit(old as i64) else {
                continue;
            };
            let edit = Change {
                t: 64 * g + k,
                old: f64::from(old),
                new: new as f64,
                q: f64::from(r.qt[0][k]),
            };
            let one = [edit];
            if gaussian(model, &one, &mut [])? > AC_ODDS.ln() && bins(model, &one)? > AC_ODDS.ln() {
                return Some(true);
            }
        }
    }
    Some(false)
}

pub(super) fn possible(
    r: &Repairer,
    blocks: &[Block],
    omit: Option<usize>,
    model: &Evidence,
) -> bool {
    match omit {
        Some(m) => detail(r, blocks, m, model),
        None => predictor(r, blocks, model),
    }
    .unwrap_or(true)
}
