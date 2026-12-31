use super::*;
use crate::jpeg::scan::{decode_span, toggle_bit as toggle, Kind, Rec};

const MAX_BLOCKS: usize = 4;
const MAX_PAIRS: usize = 16_384;
const MAX_DECODES: usize = 12;

fn supported(r: &Repairer, checks: &Checks, first: usize, last: usize, g: usize) -> bool {
    let si = r.geo().blk_comp[g];
    let b = r.d.coef_block(g);
    checks.sides[si].iter().any(|side| {
        if !side.covers(r, g) {
            return false;
        }
        let mut rows = 0u64;
        for t in &side.tests {
            if t.excess(&b) >= 3. {
                rows |= 1 << t.row;
            }
        }
        rows.count_ones() >= if first == last { 2 } else { 1 }
            && checks
                .edge
                .iter()
                .filter(|&&other| {
                    !(first..=last).contains(&other)
                        && r.geo().blk_comp[other] == si
                        && side.covers(r, other)
                        && r.d.coef_block(other)[1..].iter().any(|&v| v != 0.)
                })
                .take(3)
                .count()
                == 3
    })
}

fn possible(r: &Repairer, checks: &Checks, first: usize, rec: &Rec) -> bool {
    let mut blocks = [[0.; 64]; MAX_BLOCKS];
    for &a in &rec.ra {
        let i = (a >> 17) as usize;
        blocks[i][ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
    }
    for (i, b) in blocks[..rec.rd.len()].iter().enumerate() {
        let g = first + i;
        if checks.edge.binary_search(&g).is_ok()
            && checks.sides[r.geo().blk_comp[g]]
                .iter()
                .any(|s| s.covers(r, g) && s.tests.iter().any(|t| t.excess(b) > 1e-5))
        {
            return false;
        }
    }
    true
}

fn exterior(r: &Repairer, first: usize, last: usize, g: usize, mut candidate: Block) -> Block {
    for other in first..=last {
        if other != g && r.geo().blk_comp[other] == r.geo().blk_comp[g] {
            candidate = paired::isolated(r, g, other, candidate);
        }
    }
    candidate
}

pub(super) fn resolve(
    r: &Repairer,
    checks: &Checks,
    first: usize,
    last: usize,
    tries: &mut i64,
    aligned: Option<Pair>,
) -> Option<Pair> {
    let count = last.checked_sub(first)?.checked_add(1)?;
    if last >= r.pix.len() {
        return None;
    }
    let m = (first / r.ns) as i64;
    let end_mcu = (last / r.ns + 1) as i64;
    let region = r.d.interval_of_mcu(m);
    if count > MAX_BLOCKS || region != r.d.interval_of_mcu(end_mcu - 1) {
        return aligned;
    }

    let iv = &r.d.iv[region];
    let stop = if last + 1 == iv.m1 as usize * r.ns {
        *iv.starts.get((iv.m1 - iv.m0) as usize)?
    } else {
        r.d.blk_pos[last + 1]
    };
    let end = usize::try_from(stop).ok()?;
    let begin = r.dc_amplitude(first).0;
    let limit = if first == last {
        end
    } else {
        usize::try_from(r.d.blk_pos[first + 1]).ok()?
    };
    let width = end.checked_sub(begin)?;
    let n = limit.checked_sub(begin)?;
    if n == 0 || n > width {
        return None;
    }
    if width > 256 {
        return aligned;
    }
    let pairs = n * width - n * (n + 1) / 2;
    if pairs > MAX_PAIRS {
        return aligned;
    }
    if tries.checked_add(pairs as i64)? > r.max_tries {
        return None;
    }
    if aligned.is_none()
        && (!supported(r, checks, first, last, first)
            || (last != first && !supported(r, checks, first, last, last)))
    {
        return None;
    }
    let physical = (first..=last).any(|g| r.impossible_blocks(&[g], &r.pix[g..=g]));
    let mismatch = edit_vote::consistency(r) == Some(false);
    if aligned.is_none() && !physical && !mismatch {
        return None;
    }

    let raw = r.raw_index();
    let mut words = r.d.w.clone();
    let initial = r.preds_at(first);
    let mut predictors = initial.clone();
    let mut rec = Rec::default();
    let mut probes = MAX_DECODES;
    let mut winner = None;
    for p in begin..limit {
        toggle(&mut words, p);
        for q in p + 1..end {
            *tries += 1;
            toggle(&mut words, q);
            if [p / 8, q / 8]
                .iter()
                .any(|&i| r.d.buf[i] == 255 || words[i] >> 24 == 255)
            {
                toggle(&mut words, q);
                continue;
            }
            rec.ra.clear();
            rec.rd.clear();
            rec.rp.clear();
            predictors.copy_from_slice(&initial);
            let result = decode_span(
                &words,
                r.d.blk_pos[first],
                m,
                first % r.ns,
                &mut predictors,
                end_mcu,
                end_mcu,
                stop,
                &r.sh.ctx,
                &mut rec,
                first as i64,
                None,
                count as i64,
                None,
            );
            toggle(&mut words, q);
            if !matches!(result.kind, Kind::End | Kind::Limit)
                || result.pos != stop
                || rec.rd[..] != r.d.dc[first..=last]
                || !possible(r, checks, first, &rec)
            {
                continue;
            }
            probes = probes.checked_sub(1)?;
            let flips = [p, q].map(|pos| (r.d.start + raw[pos / 8], (pos % 8) as u8));
            let mut bytes = r.data.as_ref().clone();
            for (offset, bit) in flips {
                bytes[offset] ^= 128 >> bit;
            }
            let image = byte_repair::decode(&bytes).ok()??;
            if !byte_repair::complete(&image)
                || image.d.dc != r.d.dc
                || image.d.blk_pos[..first] != r.d.blk_pos[..first]
                || image.d.blk_pos[last + 1..] != r.d.blk_pos[last + 1..]
                || image.d.blk_pos[first..=last] != rec.rp[..]
                || image.first_conflict().is_some()
                || edit_vote::contradiction(&image)
                || checks
                    .edge
                    .iter()
                    .any(|&g| checks.excess(&image, g, &image.d.coef_block(g)) > 1e-5)
                || motifs::encode(&image, &image.d.coef_array())? != bytes
            {
                continue;
            }
            let vote = edit_vote::consistency(&image);
            if vote == Some(false) || (mismatch && vote != Some(true)) {
                continue;
            }
            if winner.replace((flips, image)).is_some() {
                return None;
            }
        }
        toggle(&mut words, p);
    }
    let (flips, image) = winner?;
    if let Some(prior) = aligned {
        return (prior.bytes == *image.data).then_some(prior);
    }
    if first != last && image.d.blk_pos == r.d.blk_pos {
        return None;
    }
    let full = byte_repair::Interval {
        offset: r.d.start,
        end: r.d.eoi?,
        mcu: 0,
        count: r.d.n,
    };
    let before = edit_vote::boundaries(r, &full, &r.pix)?;
    let after = edit_vote::boundaries(r, &full, &image.pix)?;
    let cost = byte_evidence::score(&image)?;
    if before.iter().zip(after).any(|(&a, b)| a <= b)
        || before[2] - after[2] < 2.
        || (!physical && byte_evidence::score(r)? - cost < 4.)
    {
        return None;
    }
    let mut scratch = r.pix.clone();
    for g in first..=last {
        if (g != first && g != last) || r.impossible_blocks(&[g], &r.pix[g..=g]) {
            continue;
        }
        scratch[g] = exterior(r, first, last, g, image.pix[g]);
        let local = edit_vote::boundaries(r, &full, &scratch)?;
        scratch[g] = r.pix[g];
        if before[2] - local[2] < 1.
            || before.iter().zip(local).filter(|(a, b)| **a > *b).count() < 4
        {
            return None;
        }
    }
    Some(Pair {
        bytes: image.data.as_ref().clone(),
        flips,
    })
}
