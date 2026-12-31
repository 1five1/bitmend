use super::*;
use crate::jpeg::driver::Verified;

mod axis;
mod gate;
pub(in crate::jpeg) mod light;
pub(super) mod sensor;
mod vote;

fn compare(
    r: &Repairer,
    blocks: &[Block],
    omit: Option<usize>,
    tries: &mut i64,
) -> Option<vote::Rank> {
    let input = Input::new(r, blocks, omit);
    let grid = grid::coherent(r, &input)?;
    let tiles = tiles(&input, &grid)?;
    let pilot = pilot::learn(&input, &grid, &tiles)?;
    if omit.is_none() && !screen::plausible(r, &input, &tiles, &pilot) {
        return None;
    }
    let mut models = Vec::with_capacity(4);
    for tau in pilot.scales.into_iter().rev() {
        let mut theta = pilot.theta.clone();
        for _ in 0..2 {
            let model = fit::evidence(&input, &grid, &tiles, &pilot, tau, &mut theta, |partial| {
                gate::possible(r, blocks, omit, partial)
            })?;
            models.push(model);
        }
    }
    models.rotate_left(2);
    vote::rank(r, blocks, &models, omit, tries)
}

fn apply(
    r: &Repairer,
    pick: vote::Reading,
    expected: &[Block],
    tries: &mut i64,
) -> Option<Repairer> {
    let (at, bit) = pick.flip;
    let mask = 128u8.checked_shr(u32::from(bit))?;
    if *tries >= r.max_tries
        || *r.data.get(at)? == 255
        || r.data[at] ^ mask == 255
        || bit_consensus::amplitudes(r, at)? & mask == 0
        || containing_block(r, at, bit)? != pick.g
    {
        return None;
    }
    let mut data = r.data.as_ref().clone();
    data[at] ^= mask;
    if motifs::encode(r, expected)? != data {
        return None;
    }
    *tries += 1;
    let out = Repairer::from_shared(data, r.sh.clone(), false);
    (byte_repair::complete(&out) && out.d.blk_pos == r.d.blk_pos && out.d.coef_array() == expected)
        .then_some(out)
}

fn isolated(rank: &vote::Rank, first: vote::Reading) -> bool {
    let b = rank.best;
    let m = b.g / 6;
    b.g % 6 < 4
        && b.k > 0
        && b.count == 1
        && b.flip.0 != first.flip.0
        && !(first.g / 6..first.g / 6 + first.count).contains(&m)
        && b.old * b.new > 0
        && b.old.abs_diff(b.new) == 1
        && b.gain > gate::AC_ODDS.ln()
        && b.gain - rank.runner > 2.
}

fn supported(r: &Repairer, tries: i64) -> bool {
    !(r.ns != 6
        || unsupported(r, tries)
        || r.d.n > 40
        || r.d.buf.len() > 4096
        || r.geo().mcux.max(r.geo().mcuy) > 8
        || (1..=8).contains(&(r.geo().x % 16))
        || (1..=8).contains(&(r.geo().y % 16)))
}

pub(in crate::jpeg) fn pair(r: &mut Repairer, tries: &mut i64) -> Option<Verified> {
    if !supported(r, *tries) {
        return None;
    }
    let bits = motifs::restart_runs(r)?
        .iter()
        .map(|s| s.len())
        .sum::<usize>()
        * 8;
    if bits > 32768 || tries.checked_add(2 * bits as i64 + 4)? > r.max_tries {
        return None;
    }
    let mut blocks = r.d.coef_array();
    if motifs::encode(r, &blocks)? != *r.data {
        return None;
    }
    let initial = compare(r, &blocks, None, tries)?;
    let a = initial.best;
    let m = a.g / 6;
    let end = usize::try_from(r.d.iv.get(m / r.d.hdr().ri)?.m1).ok()?;
    if a.g % 6 != 5
        || a.k != 0
        || a.count < 2
        || m + a.count != end
        || a.gain <= gate::DC_FLOOR
        || a.gain - initial.runner <= 5.
    {
        return None;
    }
    let (stop, width) = r.dc_amplitude(a.g);
    let p = usize::try_from(r.d.u_of(a.flip.0)).ok()? * 8 + usize::from(a.flip.1);
    if !(stop.checked_sub(width)?..stop).contains(&p) {
        return None;
    }
    let delta = (a.new - a.old) as f32;
    for t in m..end {
        blocks[t * 6 + 5][0] += delta;
    }
    let first = apply(r, a, &blocks, tries)?;
    let residual = compare(&first, &blocks, Some(m), tries)?;
    if !isolated(&residual, a) {
        return None;
    }
    let b = residual.best;
    blocks[b.g][b.k] = b.new as f32;
    let fixed = apply(&first, b, &blocks, tries)?;
    if fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..r.d.n).any(|i| feasible::conflicts(&fixed, i))
    {
        return None;
    }
    let mut solo = r.d.coef_array();
    solo[b.g][b.k] = b.new as f32;
    let separate = apply(r, b, &solo, tries)?;
    let mut reversed = separate.data.as_ref().clone();
    reversed[a.flip.0] ^= 128 >> a.flip.1;
    if reversed != *fixed.data || feasible::conflicts(&separate, b.g / 6) {
        return None;
    }
    Some(Verified {
        bytes: reversed,
        flips: vec![a.flip, b.flip],
        why: "a persistent red chroma shift and an isolated luma amplitude win both color fits",
    })
}
