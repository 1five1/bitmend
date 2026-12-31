use super::{
    byte_repair, color, feasible,
    repair::{Cand, KindTag, Status},
    Repairer,
};

fn energy_span(r: &Repairer, c: &Cand) -> Option<std::ops::Range<usize>> {
    if !byte_repair::complete(r)
        || r.pix.len() > 4096
        || r.data.len() > 2 << 20
        || c.status != Status::Valid
        || c.kind != Some(KindTag::Sync)
        || c.rank.is_none()
        || c.shift != 0
        || c.bit > 7
        || !(r.d.start..r.d.eoi?).contains(&c.rb)
        || !matches!(r.geo().ncomp, 1 | 3)
    {
        return None;
    }
    let first = usize::try_from(c.g0?).ok()?;
    let stop = usize::try_from(c.g_sync?).ok()?;
    if first >= stop || stop > r.pix.len() || stop - first != c.nrec() {
        return None;
    }
    let iv = &r.d.iv[r.d.interval_of_mcu((first / r.ns) as i64)];
    if stop > iv.m1 as usize * r.ns {
        return None;
    }
    let norm = r.qt_norm();
    let suspect = (first..stop).any(|g| {
        let si = r.geo().blk_comp[g];
        let b = r.d.coef_block(g);
        let energy = (1..64)
            .map(|i| f64::from(b[i] * r.qt[si][i]).powi(2))
            .sum::<f64>();
        energy > (1040. + 0.5 * f64::from(norm[si])).powi(2)
    });
    suspect.then_some(iv.m0 as usize..iv.m1 as usize)
}

fn contradiction(
    before: Option<&Repairer>,
    r: &Repairer,
    interval: std::ops::Range<usize>,
) -> bool {
    let geo = r.geo();
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let hdr = r.d.hdr();
    let check_rgb = geo.ncomp == 3
        && hdr.allow_ycbcr
        && geo.hv[1..] == [(1, 1), (1, 1)]
        && matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
        && hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        && hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        && r.data.get(2..4) == Some(&[255, 224])
        && r.data.get(6..11) == Some(b"JFIF\0");
    let tables = check_rgb.then(|| geo.slot_comp.iter().map(|&s| r.qt[s]).collect::<Vec<_>>());
    for m in interval {
        let frame = m * r.ns..(m + 1) * r.ns;
        let mut means_changed = false;
        let mut pixels_changed = false;
        for g in frame.clone() {
            let mean = before.is_none_or(|old| r.d.dc[g] != old.d.dc[g]);
            let pixels = before.is_none_or(|old| r.pix[g] != old.pix[g]);
            if !mean && !pixels {
                continue;
            }
            let si = geo.blk_comp[g];
            let (h, v) = geo.hv[si];
            if (geo.blk_bx[g] + 1) * 8 * hm > geo.x * h || (geo.blk_by[g] + 1) * 8 * vm > geo.y * v
            {
                continue;
            }
            means_changed |= mean;
            pixels_changed |= pixels;
            let unit = f64::from(r.qdc[si]);
            if (mean && (r.d.dc[g] as f64 * unit + 0.5).abs() > 127.5 + 0.5 * unit + 0.25 / 8.)
                || (pixels && r.impossible_blocks(&[g], &r.pix[g..=g]))
            {
                return true;
            }
        }
        if let Some(q) = &tables {
            if (m % geo.mcux + 1) * 8 * hm > geo.x || (m / geo.mcux + 1) * 8 * vm > geo.y {
                continue;
            }
            if (means_changed
                && feasible::conflicts(r, m)
                && before.is_none_or(|old| !feasible::conflicts(old, m)))
                || (pixels_changed
                    && color::rgb_conflicts(&r.pix[frame.clone()], q, hm, vm)
                    && before.is_none_or(|old| !color::rgb_conflicts(&old.pix[frame], q, hm, vm)))
            {
                return true;
            }
        }
    }
    false
}

pub(super) struct Review {
    interval: std::ops::Range<usize>,
    at: usize,
    bit: u8,
}
impl Review {
    pub(super) fn new(r: &Repairer, c: &Cand) -> Option<Self> {
        Some(Self {
            interval: energy_span(r, c)?,
            at: c.rb,
            bit: c.bit,
        })
    }

    pub(super) fn veto(&self, r: &Repairer) -> bool {
        let mut bytes = r.data.as_ref().clone();
        bytes[self.at] ^= 128 >> self.bit;
        let Ok(Some(fixed)) = byte_repair::decode(&bytes) else {
            return false;
        };
        byte_repair::complete(&fixed)
            && fixed.d.iv_mcus == r.d.iv_mcus
            && fixed.ns == r.ns
            && fixed.pix.len() == r.pix.len()
            && contradiction(Some(r), &fixed, self.interval.clone())
    }

    pub(super) fn consistent(&self, r: &Repairer) -> bool {
        byte_repair::complete(r)
            && self.interval.end <= r.d.n
            && !contradiction(None, r, self.interval.clone())
    }

    pub(super) fn unresolved(&self, r: &Repairer, steps: &[super::repair::Step]) -> bool {
        steps
            .iter()
            .any(|s| s.accepted && s.rb == Some(self.at) && s.bit == Some(self.bit))
            && byte_repair::complete(r)
            && self.interval.end <= r.d.n
            && contradiction(None, r, self.interval.clone())
    }
}
