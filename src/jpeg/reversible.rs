use super::{
    byte_evidence,
    byte_repair::{self, Interval},
    color::rgb_conflicts,
    edit_vote, motifs,
    scan::Block,
    Repairer,
};
use crate::byte_repair::Edit;

const MARGIN: f64 = byte_evidence::MIN_MARGIN;

fn reversible(edit: &Edit) -> bool {
    let (a, b) = (&edit.remove, &edit.insert);
    let n = a.len();
    if n < 2 || n != b.len() || a == b {
        return false;
    }
    (n <= 8 && a.iter().zip(b).all(|(&x, &y)| x == !y))
        || (matches!(n, 2 | 4 | 8 | 16 | 32)
            && a[..n / 2] == b[n / 2..]
            && a[n / 2..] == b[..n / 2])
}

fn competing(r: &Repairer, iv: &Interval, edit: &Edit) -> bool {
    let n = edit.remove.len();
    let i = edit.offset;
    if edit.insert.is_empty() {
        return (i >= iv.offset + n && r.data[i - n..i] == edit.remove)
            || (i + 2 * n <= iv.end && r.data[i + n..i + 2 * n] == edit.remove);
    }
    n != 1 || edit.insert.len() != 1 || (edit.remove[0] ^ edit.insert[0]).is_power_of_two()
}

fn edge(
    reference: &Block,
    proposed: &Block,
    other: &Block,
    side: usize,
    length: usize,
    noise: f64,
) -> [f64; 2] {
    let mut gain = [0.; 2];
    for k in 0..length.min(8) {
        let (u, v, t) = match side {
            0 => (8 * k + 7, 8 * k + 6, 8 * k),
            1 => (8 * k, 8 * k + 1, 8 * k + 7),
            2 => (56 + k, 48 + k, k),
            _ => (k, k + 8, 56 + k),
        };
        let value = f64::from(reference[u]);
        let slope = value - f64::from(reference[v]);
        let scale = noise + slope.abs();
        for (cost, prediction) in gain.iter_mut().zip([value, value + slope]) {
            let loss = |p: &Block| ((f64::from(p[t]) - prediction).abs() / scale).ln_1p();
            *cost += loss(other) - loss(proposed);
        }
    }
    gain
}

fn corroborated(votes: &mut [(usize, [f64; 2])]) -> bool {
    votes.sort_unstable_by_key(|v| v.0);
    let mut total = [0.; 2];
    let mut largest = [0f64; 2];
    let mut support = 0;
    for group in votes.chunk_by(|a, b| a.0 == b.0) {
        let mut sum = [0.; 2];
        for (_, gain) in group {
            for i in 0..2 {
                sum[i] += gain[i];
            }
        }
        if sum.iter().all(|&x| x > 0.) {
            support += 1;
        }
        for i in 0..2 {
            total[i] += sum[i];
            largest[i] = largest[i].max(sum[i]);
        }
    }
    support >= 2 && (0..2).all(|i| total[i] > largest[i] + 1.) && total[0] + total[1] >= MARGIN / 4.
}

pub(super) fn predicts(r: &Repairer, begin: usize, a: &[Block], b: &[Block]) -> bool {
    let geo = r.geo();
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let noise: Vec<_> = (0..geo.ncomp).map(|s| f64::from(r.noise_base(s))).collect();
    let mut votes = vec![];
    for (i, (p, q)) in a.iter().zip(b).enumerate() {
        if p == q {
            continue;
        }
        let g = begin + i;
        let si = geo.blk_comp[g];
        let (h, v) = geo.hv[si];
        let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
        let width = (geo.x * h).div_ceil(hm).saturating_sub(8 * x);
        let height = (geo.y * v).div_ceil(vm).saturating_sub(8 * y);
        if width == 0 || height == 0 {
            continue;
        }
        let mut compare = |neighbor: usize, side, length| {
            let reference = if (begin..begin + a.len()).contains(&neighbor) {
                let j = neighbor - begin;
                if a[j] != b[j] {
                    return;
                }
                &a[j]
            } else if r.d.known[neighbor] {
                &r.pix[neighbor]
            } else {
                return;
            };
            votes.push((neighbor, edge(reference, p, q, side, length, noise[si])));
        };
        let across = r.ns - h + 1;
        let down = geo.mcux * r.ns - (v - 1) * h;
        if x > 0 {
            compare(g - if x % h == 0 { across } else { 1 }, 0, height);
        }
        if width > 9 {
            compare(g + if (x + 1) % h == 0 { across } else { 1 }, 1, height);
        }
        if y > 0 {
            compare(g - if y % v == 0 { down } else { h }, 2, width);
        }
        if height > 9 {
            compare(g + if (y + 1) % v == 0 { down } else { h }, 3, width);
        }
    }
    corroborated(&mut votes)
}

fn possible_color(r: &Repairer, iv: &Interval, px: &[Block]) -> bool {
    let geo = r.geo();
    if geo.ncomp != 3
        || !r.d.hdr().allow_ycbcr
        || geo.hv[1..] != [(1, 1), (1, 1)]
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))
    {
        return true;
    }
    let (h, v) = geo.hv[0];
    let tables: Vec<_> = geo.slot_comp.iter().map(|&s| r.qt[s]).collect();
    px.chunks_exact(r.ns).enumerate().all(|(i, frame)| {
        let m = iv.mcu + i;
        (m % geo.mcux + 1) * 8 * h > geo.x
            || (m / geo.mcux + 1) * 8 * v > geo.y
            || !rgb_conflicts(frame, &tables, h, v)
    })
}

pub(super) fn choose(r: &Repairer, iv: &Interval, scored: &[(Edit, f64)]) -> Option<Edit> {
    if r.d.valid
        || scored.len() < 2
        || r.pix.len() > 32768
        || r.data.len() > 2 << 20
        || r.d.iv.iter().filter(|v| !v.valid).count() != 1
        || scored.iter().any(|(_, cost)| !cost.is_finite())
    {
        return None;
    }
    let minimum = scored.iter().map(|e| e.1).fold(f64::INFINITY, f64::min);
    let (pick, cost) = scored
        .iter()
        .find(|(e, s)| *s <= minimum + MARGIN / 4. && reversible(e))?;
    let rivals: Vec<_> = scored
        .iter()
        .filter(|(e, s)| e != pick && *s <= cost + MARGIN)
        .collect();
    let blocks = r.ns * iv.count;
    if rivals.is_empty()
        || rivals.len() > 128
        || blocks * rivals.len() > 65536
        || rivals
            .iter()
            .any(|(e, s)| competing(r, iv, e) || (s <= cost && !e.insert.is_empty()))
    {
        return None;
    }
    let candidate = byte_repair::decode(&pick.apply(&r.data)).ok()??;
    if !byte_repair::complete(&candidate)
        || candidate.first_conflict().is_some()
        || edit_vote::consistency(&candidate) == Some(false)
        || motifs::encode(&candidate, &candidate.d.coef_array())? != *candidate.data
    {
        return None;
    }
    let start = iv.mcu * r.ns;
    let proposed = &candidate.pix[start..start + blocks];
    if !possible_color(r, iv, proposed) {
        return None;
    }
    for (other, _) in rivals {
        let (_, alternative) = iv.decode_interval(r, other)?;
        if !predicts(r, start, proposed, &alternative) {
            return None;
        }
    }
    Some(pick.clone())
}
