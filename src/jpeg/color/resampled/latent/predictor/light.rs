use super::*;

fn agrees(rank: &vote::Rank, m: usize, j: usize, new: f64) -> bool {
    let b = rank.best;
    j < 256
        && j % 64 != 0
        && b.g == m * 6 + j / 64
        && b.k == j % 64
        && b.count == 1
        && b.new as f64 == new
        && b.old * b.new > 0
        && b.old.abs_diff(b.new) == 1
        && b.gain > gate::AC_ODDS.ln()
        && b.gain - rank.runner > 2.
}

pub(in crate::jpeg) fn single(r: &Repairer, tries: &mut i64) -> Option<Verified> {
    if !supported(r, *tries) {
        return None;
    }
    let bits = motifs::restart_runs(r)?
        .iter()
        .map(|s| s.len())
        .sum::<usize>()
        * 8;
    if bits > 32768 || tries.checked_add(bits as i64 + 2)? > r.max_tries {
        return None;
    }
    let mut blocks = r.d.coef_array();
    let input = Input::new(r, &blocks, None);
    let mut candidates = Vec::new();
    let grid = grid::detail(&input, |b, coords| {
        candidates = axis::candidates(r, &input, b, coords);
        !candidates.is_empty()
    })?;
    let tiles = tiles(&input, &grid)?;
    let pilot = pilot::learn(&input, &grid, &tiles)?;
    let (m, j, new) = fit::nominate(&input, &grid, &tiles, &pilot)?;
    if !candidates.contains(&(m, j, new)) || motifs::encode(r, &blocks)? != *r.data {
        return None;
    }
    let tau = pilot::high_band(&input, &tiles, &pilot)?;
    let evidence = fit::sensor_fit::estimate(&input, &grid, &tiles, &pilot, tau)?;
    let rank = vote::rank(r, &blocks, &[evidence], None, tries)?;
    if !agrees(&rank, m, j, new) || tries.checked_add(2)? > r.max_tries {
        return None;
    }
    let pick = rank.best;
    blocks[pick.g][pick.k] = new as f32;
    let fixed = apply(r, pick, &blocks, tries)?;
    if fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..r.d.n).any(|i| feasible::conflicts(&fixed, i))
    {
        return None;
    }
    Some(Verified {
        bytes: fixed.data.as_ref().clone(),
        flips: vec![pick.flip],
        why:
            "subsampled color and a joint fit of the rounded samples confirm a brightness amplitude",
    })
}
