use super::{
    byte_evidence,
    byte_repair::{self, Interval},
    color::rgb_conflicts,
    scan::{outside8, sample_conflicts, Block},
    Repairer,
};
use crate::byte_repair::Edit;

pub(super) mod reversible;

const MAX_INPUT: usize = 16 << 20;
const MAX_INTERVAL: usize = 32 << 10;
const MAX_TILES: usize = 131072;

struct Evidence<'a> {
    r: &'a Repairer,
    tables: Vec<Block>,
    color: bool,
}
impl<'a> Evidence<'a> {
    fn new(r: &'a Repairer) -> Option<Self> {
        let geo = r.geo();
        if !byte_repair::complete(r) || r.pix.len() > MAX_TILES || !matches!(geo.ncomp, 1 | 3) {
            return None;
        }
        let color = geo.ncomp == 3
            && r.d.hdr().allow_ycbcr
            && geo.hv[1..] == [(1, 1), (1, 1)]
            && r.d.hdr().scan.iter().map(|x| x.id).eq([1, 2, 3])
            && matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2));
        let tables = geo.slot_comp.iter().map(|&s| r.qt[s]).collect();
        Some(Self { r, tables, color })
    }
    fn color_conflict(&self, m: usize, blocks: &[Block]) -> bool {
        if !self.color {
            return false;
        }
        let geo = self.r.geo();
        let (h, v) = geo.hv[0];
        (m % geo.mcux + 1) * 8 * h <= geo.x
            && (m / geo.mcux + 1) * 8 * v <= geo.y
            && rgb_conflicts(blocks, &self.tables, h, v)
    }
    fn suspect(&self) -> Option<(Interval, usize)> {
        let r = self.r;
        let mut first = None;
        let mut which = None;
        let mut probes = 0;
        for (g, p) in r.pix.iter().enumerate() {
            if !outside8(p) {
                continue;
            }
            probes += 1;
            if probes > 4096 {
                return None;
            }
            if !sample_conflicts(std::slice::from_ref(p), &self.tables[g % r.ns])[0] {
                continue;
            }
            let geo = r.geo();
            let (h, v) = geo.hv[geo.blk_comp[g]];
            if geo.ncomp > 1
                && (geo.blk_bx[g] * 8 * geo.hmax >= geo.x * h
                    || geo.blk_by[g] * 8 * geo.vmax >= geo.y * v)
            {
                continue;
            }
            let k = r.d.interval_of_mcu((g / r.ns) as i64);
            if which.replace(k).is_some_and(|j| j != k) {
                return None;
            }
            first.get_or_insert(g);
        }
        let (bad, k) = (first?, which?);
        let (begin, end) = r.d.iv_mcus[k];
        let start = r.d.start;
        let eoi = r.d.eoi?;
        let mut markers = r.data[start..eoi]
            .windows(2)
            .enumerate()
            .filter(|(_, x)| x[0] == 255 && (208..=215).contains(&x[1]))
            .map(|(p, _)| start + p);
        let offset = if k > 0 {
            markers.nth(k - 1)? + 2
        } else {
            start
        };
        let limit = markers.next().unwrap_or(eoi);
        let raw = r.data.get(offset..limit)?;
        if raw.len() > MAX_INTERVAL || raw.windows(4).any(|p| p == [0; 4] || p == [255; 4]) {
            return None;
        }
        Some((
            Interval {
                offset,
                end: limit,
                mcu: begin as usize,
                count: (end - begin) as usize,
            },
            bad,
        ))
    }
    fn cost(&self, iv: &Interval, edit: &Edit) -> Option<f64> {
        let r = self.r;
        let (dc, blocks) = iv.decode_interval(r, edit)?;
        let score = byte_evidence::score_patch(r, iv.mcu, &dc, &blocks)?;
        for (i, p) in blocks.iter().enumerate() {
            if outside8(p) && sample_conflicts(std::slice::from_ref(p), &self.tables[i % r.ns])[0] {
                return None;
            }
        }
        if blocks
            .chunks_exact(r.ns)
            .enumerate()
            .any(|(i, p)| self.color_conflict(iv.mcu + i, p))
        {
            return None;
        }
        Some(score)
    }
    fn duplicate(&self, iv: &Interval) -> Option<Edit> {
        let raw = &self.r.data[iv.offset..iv.end];
        let mut probes = 0;
        let mut found = None;
        for i in 0..raw.len() {
            let suffix = &raw[i..];
            for n in 5..=(suffix.len() / 2).min(256) {
                if suffix[0] != suffix[n]
                    || (i > 0 && raw[i - 1] == suffix[n - 1])
                    || suffix[..n] != suffix[n..2 * n]
                {
                    continue;
                }
                probes += 1;
                if probes > 32 {
                    return None;
                }
                let unit = &suffix[..n];
                if unit.windows(2).filter(|w| w[0] != w[1]).count() < 3
                    || raw.windows(n).filter(|&p| p == unit).take(3).count() != 2
                {
                    continue;
                }
                let edit = Edit {
                    offset: iv.offset + i,
                    remove: unit.to_vec(),
                    insert: vec![],
                };
                if self.cost(iv, &edit).is_some() && found.replace(edit).is_some() {
                    return None;
                }
            }
        }
        found
    }
}

pub(super) fn repair_decoded(r: &Repairer) -> Option<Vec<u8>> {
    if r.data.len() > MAX_INPUT {
        return None;
    }
    let evidence = Evidence::new(r)?;
    let (iv, _) = evidence.suspect()?;
    let edit = evidence.duplicate(&iv)?;
    let candidate = edit.apply(&r.data);
    let repaired = byte_repair::decode(&candidate).ok()??;
    if !byte_repair::complete(&repaired) || repaired.first_conflict().is_some() {
        return None;
    }
    byte_evidence::score(&repaired)?;
    Some(candidate)
}
