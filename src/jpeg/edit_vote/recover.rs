use super::{category, Histogram};
use crate::jpeg::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair, color, feasible, motifs,
    repair::{Cand, Repairer, Status},
};

fn bump(slot: &mut u32, add: bool) -> Option<()> {
    *slot = if add {
        slot.checked_add(1)?
    } else {
        slot.checked_sub(1)?
    };
    Some(())
}

impl Histogram {
    fn update(
        &mut self,
        r: &Repairer,
        start: usize,
        dc: &[i64],
        mut ac: &[i64],
        add: bool,
    ) -> Option<()> {
        let mut prev = r.preds_at(start);
        for (j, &v) in dc.iter().enumerate() {
            let g = start + j;
            let si = r.geo().blk_comp[g];
            let component = &r.d.hdr().scan[si];
            let n = category(v - prev[si]);
            bump(self.dc[component.td as usize].get_mut(n)?, add)?;
            prev[si] = v;
            let counts = &mut self.ac[component.ta as usize];
            let mut next = 1usize;
            while let Some((&code, rest)) = ac.split_first() {
                if (code >> 17) as usize != g {
                    break;
                }
                ac = rest;
                let k = ((code >> 11) & 63) as usize;
                let zeros = k.checked_sub(next)?;
                for _ in 0..zeros / 16 {
                    bump(&mut counts[240], add)?;
                }
                let size = category((code & 2047) - 1024);
                bump(&mut counts[(zeros % 16) * 16 + size], add)?;
                next = k + 1;
            }
            if next < 64 {
                bump(&mut counts[0], add)?;
            }
        }
        Some(())
    }
    fn replace(&self, r: &Repairer, c: &Cand) -> Option<Self> {
        let start = usize::try_from(c.g0?).ok()?;
        let stop = start.checked_add(c.nrec())?;
        let mut other = self.clone();
        let pos = r.d.ac.partition_point(|s| ((*s >> 17) as usize) < start);
        other.update(r, start, r.d.dc.get(start..stop)?, &r.d.ac[pos..], false)?;
        other.update(r, start, &c.rec.rd, &c.rec.ra, true)?;
        Some(other)
    }
}

pub(in crate::jpeg) fn eligible(r: &Repairer) -> bool {
    byte_repair::complete(r)
        && r.d.buf.len() <= 8192
        && r.data.len() <= 2 << 20
        && r.pix.len() <= 4096
        && matches!(r.geo().ncomp, 1 | 3)
        && super::consistency(r) == Some(false)
}

fn color_contradiction(r: &Repairer) -> bool {
    let geo = r.geo();
    if geo.ncomp != 3
        || !r.d.hdr().allow_ycbcr
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !r.d.hdr().comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || geo.hv[1..] != [(1, 1), (1, 1)]
        || !matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
    {
        return false;
    }
    let (h, v) = geo.hv[0];
    let tables: Vec<_> = geo.slot_comp.iter().map(|&s| r.qt[s]).collect();
    r.pix.chunks_exact(r.ns).enumerate().any(|(m, frame)| {
        (m % geo.mcux + 1) * 8 * h <= geo.x
            && (m / geo.mcux + 1) * 8 * v <= geo.y
            && (feasible::conflicts(r, m) || color::rgb_conflicts(frame, &tables, h, v))
    })
}

fn visible_conflict(image: &Repairer) -> bool {
    let geo = image.geo();
    let (mx, my) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    image.pix.iter().enumerate().any(|(g, p)| {
        let (h, v) = geo.hv[geo.blk_comp[g]];
        (geo.blk_bx[g] + 1) * 8 * mx <= geo.x * h
            && (geo.blk_by[g] + 1) * 8 * my <= geo.y * v
            && image.impossible_blocks(&[g], std::slice::from_ref(p))
    })
}

pub(in crate::jpeg) fn contradiction(r: &Repairer) -> bool {
    visible_conflict(r) || color_contradiction(r)
}

pub(in crate::jpeg) fn recover_hidden(r: &mut Repairer, used: &mut i64) -> Option<Correction> {
    let fix = recover(r, used, None)?;
    let check = byte_repair::decode(&fix.bytes).ok()??;
    if color_contradiction(&check) {
        return None;
    }
    if contradiction(r) {
        return Some(fix);
    }
    let full = byte_repair::Interval {
        offset: r.d.start,
        end: r.d.eoi?,
        mcu: 0,
        count: r.d.n,
    };
    let before = super::boundaries(r, &full, &r.pix)?;
    let after = super::boundaries(r, &full, &check.pix)?;
    before.iter().zip(after).all(|(&a, b)| a > b).then_some(fix)
}

pub(in crate::jpeg) fn recover(
    r: &mut Repairer,
    used: &mut i64,
    incumbent: Option<&Repairer>,
) -> Option<Correction> {
    let base = Histogram::base(r, 0..0)?;
    if !byte_repair::complete(r)
        || base.matches(r)
        || r.d.buf.len() > 8192
        || r.data.len() > 2 << 20
        || r.pix.len() > 4096
    {
        return None;
    }
    if motifs::encode(r, &r.d.coef_array())?.as_slice() != r.data.as_slice() {
        return None;
    }
    let passed = base.table_results(r);
    r.blkpos_init();
    let mut budget = 262144usize;
    let mut checks = 8usize;
    let mut winner = None;
    let mut trial = None;
    for &index in r.raw_index() {
        let at = r.d.start + index;
        let b = r.data[at];
        let amp = bit_consensus::amplitudes(r, at)?;
        for bit in 0..8 {
            let mask = 128 >> bit;
            if amp & mask != 0 && b != 255 && b ^ mask != 255 {
                continue;
            }
            if *used >= r.max_tries {
                return None;
            }
            *used += 1;
            let c = r.trial_flip(&mut trial, at, bit, (0, r.d.n as i64));
            if c.status == Status::Pending {
                return None;
            }
            budget = budget.checked_sub(c.nrec() + 1)?;
            if c.status != Status::Valid {
                continue;
            }
            if c.shift != 0 {
                return None;
            }
            let other = base.replace(r, c)?;
            if (other.dc == base.dc && other.ac == base.ac)
                || !other.matches_changed(r, Some((&base, passed)))
            {
                continue;
            }
            checks = checks.checked_sub(1)?;
            let mut bytes = r.data.as_ref().clone();
            bytes[at] ^= mask;
            let Some(candidate) = byte_repair::decode(&bytes).ok()? else {
                continue;
            };
            if !byte_repair::complete(&candidate)
                || super::consistency(&candidate) != Some(true)
                || candidate.first_conflict().is_some()
                || (0..candidate.d.n).any(|m| feasible::conflicts(&candidate, m))
                || motifs::encode(&candidate, &candidate.d.coef_array())? != bytes
            {
                continue;
            }
            let Some(score) = byte_evidence::score(&candidate) else {
                continue;
            };
            if winner.is_some() {
                return None;
            }
            winner = Some((
                Correction {
                    bytes,
                    offset: at,
                    bit,
                },
                score,
            ));
        }
    }
    let (fix, score) = winner?;
    if !visible_conflict(r) && byte_evidence::score(r)? - score < byte_evidence::MIN_MARGIN / 4. {
        return None;
    }
    if let Some(other) = incumbent {
        if !visible_conflict(other) && score > byte_evidence::score(other)? {
            return None;
        }
    }
    Some(fix)
}
