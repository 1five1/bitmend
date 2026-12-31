use super::{
    byte_evidence,
    byte_repair::{self, Interval},
    edit_vote, motifs,
    scan::{dct_basis, Block},
    Repairer,
};
use crate::byte_repair::Edit;
use crate::numpy::mm8;

fn reversible(edit: &Edit) -> bool {
    let (a, b) = (&edit.remove, &edit.insert);
    let n = a.len();
    n == b.len()
        && a != b
        && ((matches!(n, 2 | 4 | 8 | 16 | 32)
            && a[..n / 2] == b[n / 2..]
            && a[n / 2..] == b[..n / 2])
            || ((2..=8).contains(&n) && a.iter().zip(b).all(|(&x, &y)| x == !y)))
}

#[derive(Clone, Copy)]
struct Detail {
    modes: usize,
    energy: f64,
}

impl Detail {
    fn measure(c: &Block, q: &Block) -> Self {
        let mut result = Self {
            modes: 0,
            energy: 0.,
        };
        for k in 1..64 {
            result.modes += usize::from(c[k] != 0.);
            result.energy += f64::from(c[k] * q[k]).powi(2);
        }
        result
    }

    fn comparable(self, reference: Self) -> bool {
        self.modes * 2 >= reference.modes
            && self.energy * 4. >= reference.energy
            && self.modes <= reference.modes * 2
            && self.energy <= reference.energy * 4.
    }
}

fn unsupported_cut(r: &Repairer, iv: &Interval, e: &Edit) -> bool {
    let n = e.remove.len();
    let at = e.offset;
    e.insert.is_empty()
        && n > 1
        && !(at >= iv.offset + n && r.data[at - n..at] == e.remove)
        && !(at + 2 * n <= iv.end && r.data[at + n..at + 2 * n] == e.remove)
}

fn texture(r: &Repairer, start: usize, dc: &[i64], px: &[Block], cut: bool) -> bool {
    let geo = r.geo();
    if r.d.dc[start..start + dc.len()] != *dc {
        return false;
    }
    let mut changed = px
        .iter()
        .enumerate()
        .filter(|(i, b)| r.pix[start + *i] != **b);
    let Some((index, b)) = changed.next() else {
        return false;
    };
    if changed.next().is_some() {
        return false;
    }
    let g = start + index;
    let si = geo.blk_comp[g];
    let q = &r.qt[si];
    let a = dct_basis();
    let freq = mm8(&mm8(a, true, b, false), false, a, false);
    let other = Detail::measure(&std::array::from_fn(|k| (freq[k] / q[k]).round()), q);
    let proposed = Detail::measure(&r.d.coef_block(g), q);
    if proposed.modes < 4 || proposed.energy < 1024. {
        return false;
    }
    if cut {
        if 3 * other.modes > 2 * proposed.modes || other.energy >= proposed.energy {
            return false;
        }
    } else if !other.comparable(proposed) {
        return false;
    }
    let (h, v) = geo.hv[si];
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let visible = |j: usize, depth| {
        (geo.blk_bx[j] * 8 + depth) * hm <= geo.x * h
            && (geo.blk_by[j] * 8 + depth) * vm <= geo.y * v
    };
    visible(g, 4)
        && (0..r.pix.len())
            .filter(|&j| {
                j != g
                    && geo.blk_comp[j] == si
                    && visible(j, 8)
                    && Detail::measure(&r.d.coef_block(j), q).comparable(proposed)
            })
            .take(2)
            .count()
            == 2
}

pub(super) fn choose(r: &Repairer, iv: &Interval, scored: &[(Edit, f64)]) -> Option<Edit> {
    let d = &r.d;
    if d.valid
        || !(2..=4096).contains(&scored.len())
        || r.data.len() > 2 << 20
        || r.pix.len() > 8192
        || d.iv.iter().filter(|i| !i.valid).count() != 1
        || scored.iter().any(|(_, cost)| !cost.is_finite())
    {
        return None;
    }
    let (pick, score) = scored.iter().min_by(|a, b| a.1.total_cmp(&b.1))?;
    if !reversible(pick) {
        return None;
    }
    let margin = byte_evidence::MIN_MARGIN;
    let rivals: Vec<_> = scored
        .iter()
        .filter(|(e, c)| e != pick && *c <= score + margin)
        .collect();
    let blocks = iv.count * r.ns;
    if rivals.is_empty()
        || rivals.len() > 128
        || blocks * rivals.len() > 65536
        || r.pix.len() * rivals.len() > 131072
        || rivals.iter().any(|(_, s)| s - score < margin / 8.)
    {
        return None;
    }
    let bytes = pick.apply(&r.data);
    let candidate = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&candidate)
        || edit_vote::consistency(&candidate) == Some(false)
        || edit_vote::contradiction(&candidate)
        || candidate.first_conflict().is_some()
        || motifs::encode(&candidate, &candidate.d.coef_array())? != bytes
    {
        return None;
    }
    byte_evidence::score(&candidate)?;
    let start = iv.mcu * r.ns;
    let edges = edit_vote::boundaries(r, iv, &candidate.pix[start..start + blocks])?;
    let mut evidence = false;
    for (alternative, cost) in rivals {
        let (dc, pixels) = iv.decode_interval(r, alternative)?;
        let other = edit_vote::boundaries(r, iv, &pixels)?;
        let gain: [f64; 5] = std::array::from_fn(|i| other[i] - edges[i]);
        if [0, 2, 3, 4].iter().any(|&i| gain[i] <= 0.) {
            return None;
        }
        if cost - score < margin / 4. {
            if gain[1] <= 0.
                || gain[2] + gain[3] < 6.
                || !unsupported_cut(r, iv, alternative)
                || !texture(&candidate, start, &dc, &pixels, true)
            {
                return None;
            }
            evidence = true;
        } else if gain[1] <= 0. {
            if cost - score < margin / 2.
                || gain[2] < 8.
                || !reversible(alternative)
                || !texture(&candidate, start, &dc, &pixels, false)
            {
                return None;
            }
            evidence = true;
        }
    }
    evidence.then(|| pick.clone())
}
