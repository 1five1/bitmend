use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible,
    scan::{
        dct_basis, decode_span, idct_block, outside8, sample_conflicts, Block, Kind, Rec, ZIGZAG,
    },
    Repairer,
};
use crate::numpy::mm8;

struct Edge {
    bottom: bool,
    real: usize,
}

fn fdct(p: &Block) -> Block {
    let a = dct_basis();
    mm8(&mm8(a, true, p, false), false, a, false)
}

impl Edge {
    fn at(&self, u: usize, v: usize) -> usize {
        if self.bottom {
            8 * u + v
        } else {
            8 * v + u
        }
    }

    fn project(&self, mut p: Block) -> Block {
        for v in 0..8 {
            let tail = self.real - 1..8;
            let mean = tail.clone().map(|u| p[self.at(u, v)]).sum::<f32>() / tail.len() as f32;
            for u in tail {
                p[self.at(u, v)] = mean;
            }
        }
        p
    }

    fn incompatible(&self, p: &Block, q: &Block) -> bool {
        let projected = self.project(*p);
        let residual = std::array::from_fn(|i| p[i] - projected[i]);
        let freq = fdct(&residual);
        let bound: f32 = (0..64).map(|i| freq[i].abs() * (0.5 * q[i] + 0.25)).sum();
        let norm2: f32 = residual.iter().map(|x| x * x).sum();
        norm2 > bound + 2. * norm2.sqrt()
    }

    fn witness(&self, p: &Block, c: &Block, q: &Block) -> bool {
        let mut cur = *p;
        for _ in 0..12 {
            let projected = self.project(cur).map(|x| x.clamp(-128., 127.));
            let integer = projected.map(f32::round);
            let f = fdct(&integer);
            if (0..64).all(|i| (f[i] - c[i] * q[i]).abs() < 0.5 * q[i]) {
                let edge = (0..8).map(|v| integer[self.at(self.real - 1, v)]);
                return edge.clone().fold(-128., f32::max) - edge.fold(127., f32::min) >= 8.;
            }
            let freq = fdct(&projected);
            let clipped = std::array::from_fn(|i| (freq[i] / q[i]).clamp(c[i] - 0.45, c[i] + 0.45));
            cur = idct_block(&clipped, q);
        }
        false
    }

    fn seams(&self, p: &Block, [before, after, inward]: [&Block; 3]) -> [f32; 3] {
        let mut cost = [0.; 3];
        for u in 0..self.real {
            cost[0] += (p[self.at(u, 0)] - before[self.at(u, 7)]).abs() / self.real as f32;
            cost[1] += (p[self.at(u, 7)] - after[self.at(u, 0)]).abs() / self.real as f32;
        }
        for v in 0..8 {
            cost[2] += (p[self.at(0, v)] - inward[self.at(7, v)]).abs() / 8.;
        }
        cost
    }
}

fn unique(r: &Repairer, g: usize) -> Option<(usize, u8, Block)> {
    let d = &r.d;
    let m = (g / r.ns) as i64;
    let iv = &d.iv[d.interval_of_mcu(m)];
    let end = if g + 1 < iv.m1 as usize * r.ns {
        d.blk_pos[g + 1]
    } else {
        *iv.starts.get((iv.m1 - iv.m0) as usize)?
    };
    let stop = usize::try_from(end).ok()?;
    let start = r.dc_amplitude(g).0;
    if stop.checked_sub(start)? > 1024 {
        return None;
    }
    let first = usize::try_from(d.blk_pos[g]).ok()? / 8;
    let mut words = d.w.get(first..stop.div_ceil(8))?.to_vec();
    words.resize(words.len() + 224, 0);
    let raw = r.raw_index();
    let predictors = r.preds_at(g);
    let mut rec = Rec::default();
    let mut possible = None;
    let q = &r.qt[0];
    let base = (8 * first) as i64;
    for pos in start..stop {
        let offset = d.start + *raw.get(pos / 8)?;
        let bit = (pos % 8) as u8;
        let mask = 128u8 >> bit;
        let byte = *r.data.get(offset)?;
        if byte == 255 || byte ^ mask == 255 {
            continue;
        }
        let index = pos / 8 - first;
        let patch = |words: &mut [u32]| {
            for back in 0..=index.min(3) {
                words[index - back] ^= u32::from(mask) << (8 * (3 - back));
            }
        };
        patch(&mut words);
        rec.rd.clear();
        rec.rp.clear();
        rec.ra.clear();
        let state = decode_span(
            &words,
            d.blk_pos[g] - base,
            m,
            g % r.ns,
            &mut predictors.clone(),
            m + 1,
            m + 1,
            end - base,
            &r.sh.ctx,
            &mut rec,
            g as i64,
            None,
            1,
            None,
        );
        patch(&mut words);
        if !matches!(state.kind, Kind::End | Kind::Limit)
            || state.pos != end - base
            || rec.rd.as_slice() != [d.dc[g]]
        {
            continue;
        }
        let mut c = [0.; 64];
        c[0] = d.dc[g] as f32;
        for &a in &rec.ra {
            c[ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
        }
        let p = idct_block(&c, q);
        if outside8(&p) && sample_conflicts(std::slice::from_ref(&p), q)[0] {
            continue;
        }
        if possible.replace((offset, bit, c)).is_some() {
            return None;
        }
    }
    possible
}

pub(super) fn second(r: &Repairer, at: usize, bit: u8) -> Option<Correction> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || r.pix.len() > 8192
        || r.data.len() > 2 << 20
        || bit > 7
        || at < r.d.start
        || at >= r.d.eoi?
        || r.data[at] == 255
        || r.data[at] ^ (128 >> bit) == 255
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !(geo.ncomp == 1
            || (geo.ncomp == 3
                && r.d.hdr().allow_ycbcr
                && r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
                && geo.hv[0] == (geo.hmax, geo.vmax)))
    {
        return None;
    }
    let pos = usize::try_from(r.d.u_of(at)).ok()? * 8 + bit as usize;
    let anchor = r.d.blk_pos[..r.pix.len()]
        .partition_point(|&p| p <= pos as i64)
        .checked_sub(1)?
        / r.ns;
    let g = r.first_conflict()?;
    if geo.blk_comp[g] != 0 || g / r.ns == anchor {
        return None;
    }
    let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
    let (bw, _, grid) = r.comp_grid(0);
    let i = y * bw + x;
    let (w, h) = (geo.x.checked_sub(8 * x)?, geo.y.checked_sub(8 * y)?);
    let (edge, step, inward) = if (1..=6).contains(&w) && x > 0 && y > 0 && h >= 16 {
        (
            Edge {
                bottom: false,
                real: w,
            },
            bw,
            1,
        )
    } else if (1..=6).contains(&h) && x > 0 && y > 0 && w >= 16 {
        (
            Edge {
                bottom: true,
                real: h,
            },
            1,
            bw,
        )
    } else {
        return None;
    };
    let neighbors = [grid[i - step], grid[i + step], grid[i - inward]];
    let q = &r.qt[0];
    if q.iter().any(|&step| !(1.0..=255.0).contains(&step))
        || neighbors.iter().any(|&k| k / r.ns == anchor)
        || !edge.incompatible(&r.pix[g], q)
        || neighbors[..2]
            .iter()
            .any(|&k| !edge.witness(&r.pix[k], &r.d.coef_block(k), q))
    {
        return None;
    }
    let (offset, bit, c) = unique(r, g)?;
    let p = idct_block(&c, q);
    let support = neighbors.map(|k| &r.pix[k]);
    let old = edge.seams(&r.pix[g], support);
    let new = edge.seams(&p, support);
    if offset == at
        || !edge.witness(&p, &c, q)
        || (0..3).any(|i| old[i] - new[i] < 4. || new[i] > 24.)
    {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let checked = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&checked)
        || checked.d.dc != r.d.dc
        || checked.d.blk_pos != r.d.blk_pos
        || checked.d.coef_block(g) != c
        || checked.first_conflict().is_some()
        || (0..checked.d.n).any(|m| feasible::conflicts(&checked, m))
        || edit_vote::consistency(&checked) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&checked)?;
    Some(Correction { bytes, offset, bit })
}
