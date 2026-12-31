use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible, motifs,
    scan::{idct_block, Block},
    Repairer,
};
use std::collections::HashMap;

fn reflect(x: f32, k: usize, axes: usize) -> f32 {
    if (k & axes).count_ones() % 2 == 0 {
        x
    } else {
        -x
    }
}

struct Entry {
    key: (u8, u32, u32),
    label: u32,
    g: usize,
    axes: usize,
    anchors: [Option<usize>; 2],
}

impl Entry {
    fn separate(&self, other: &Self, ns: usize) -> bool {
        self.g / ns != other.g / ns
            && !self.anchors.contains(&Some(other.g))
            && !other.anchors.contains(&Some(self.g))
            && !self
                .anchors
                .iter()
                .flatten()
                .any(|&g| other.anchors.contains(&Some(g)))
    }
}

struct Prediction {
    g: usize,
    expected: Block,
    color: bool,
}

fn labels(r: &Repairer, blocks: &[Block]) -> (Vec<[u32; 4]>, Vec<usize>) {
    let mut index = HashMap::new();
    let mut counts = vec![0];
    let mut labels = vec![[0; 4]; blocks.len()];
    for (g, b) in blocks.iter().enumerate() {
        if b[1..].iter().all(|&v| v == 0.) {
            continue;
        }
        for (i, axes) in [0, 1, 8, 9].into_iter().enumerate() {
            let ac: [i16; 63] = std::array::from_fn(|k| reflect(b[k + 1], k + 1, axes) as i16);
            let id = *index.entry((r.geo().blk_comp[g], ac)).or_insert_with(|| {
                counts.push(0);
                (counts.len() - 1) as u32
            });
            if !labels[g][..i].contains(&id) {
                counts[id as usize] += 1;
            }
            labels[g][i] = id;
        }
    }
    (labels, counts)
}

fn entries(r: &Repairer, si: usize, labels: &[[u32; 4]]) -> Vec<Entry> {
    let geo = r.geo();
    let (h, v) = geo.hv[si];
    let (hm, vm) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let (width, height) = (geo.x * h / (8 * hm), geo.y * v / (8 * vm));
    let (stride, _, ids) = r.comp_grid(si);
    let other: Vec<_> = (0..geo.ncomp)
        .filter(|&s| s != si && geo.hv[s] == (h, v))
        .map(|s| r.comp_grid(s).2)
        .collect();
    let mut entries = Vec::new();
    for y in 0..height {
        for x in 0..width {
            let i = y * stride + x;
            let g = ids[i];
            for (j, axes) in [0, 1, 8, 9].into_iter().enumerate() {
                let label = labels[g][j];
                for (kind, step, mask, inside) in [
                    (0, 1, 1, x > 0 && x + 1 < width),
                    (1, stride, 8, y > 0 && y + 1 < height),
                ] {
                    if !inside {
                        continue;
                    }
                    let mut anchors = [ids[i - step], ids[i + step]];
                    if axes & mask != 0 {
                        anchors.swap(0, 1);
                    }
                    let [a, b] = anchors.map(|n| labels[n][j]);
                    if a != 0 && b != 0 {
                        entries.push(Entry {
                            key: (kind, a, b),
                            label,
                            g,
                            axes,
                            anchors: anchors.map(Some),
                        });
                    }
                }
                if let Some(one) = other.first() {
                    let anchors = [Some(one[i]), other.get(1).map(|grid| grid[i])];
                    let [a, b] = anchors.map(|n| n.map_or(0, |idx| labels[idx][j]));
                    if a != 0 || b != 0 {
                        entries.push(Entry {
                            key: (2, a, b),
                            label,
                            g,
                            axes,
                            anchors,
                        });
                    }
                }
            }
        }
    }
    entries.sort_unstable_by_key(|e| (e.key, e.label, e.g, e.axes));
    entries
}

fn predict(group: &[Entry], counts: &[usize], blocks: &[Block], ns: usize) -> Option<Prediction> {
    if group.len() < 3 {
        return None;
    }
    let label = group[group.len() / 2].label;
    let odd = group.iter().find(|e| e.label != label)?;
    if counts[odd.label as usize] != 1 || group.iter().any(|e| e.label != label && e.g != odd.g) {
        return None;
    }
    let mut donors = group
        .iter()
        .filter(|e| e.label == label && odd.separate(e, ns));
    let first = donors.next()?;
    donors.find(|e| first.separate(e, ns))?;
    let base = &blocks[first.g];
    if base[1..].iter().filter(|&&x| x != 0.).take(4).count() < 4 {
        return None;
    }
    let mut expected = blocks[odd.g];
    for k in 1..64 {
        expected[k] = reflect(base[k], k, first.axes ^ odd.axes);
    }
    if group
        .iter()
        .filter(|e| e.g == odd.g)
        .any(|e| (1..64).any(|k| reflect(base[k], k, first.axes ^ e.axes) != expected[k]))
    {
        return None;
    }
    Some(Prediction {
        g: odd.g,
        expected,
        color: odd.key.0 == 2,
    })
}

#[derive(PartialEq, Eq)]
enum ColorVote {
    Neutral,
    Supports,
    Veto,
}

fn coupled(r: &Repairer, blocks: &[Block], p: &Prediction) -> ColorVote {
    let geo = r.geo();
    let si = geo.blk_comp[p.g];
    let src = &blocks[p.g];
    let mut changed = (1..64).filter(|&k| src[k] != p.expected[k]);
    let Some(k) = changed.next() else {
        return ColorVote::Neutral;
    };
    if changed.next().is_some() || src[k] == 0. || p.expected[k] == 0. {
        return ColorVote::Neutral;
    }
    let mut vote = ColorVote::Neutral;
    for s in 0..geo.ncomp {
        if s == si || geo.hv[si] != geo.hv[s] {
            continue;
        }
        let (w, _, ids) = r.comp_grid(s);
        let neighbor = &blocks[ids[geo.blk_by[p.g] * w + geo.blk_bx[p.g]]];
        let mut xx = 0.;
        let mut xy = 0.;
        let mut yy = 0.;
        let mut common = 0;
        for i in 1..64 {
            if i == k {
                continue;
            }
            let x = neighbor[i] * r.qt[s][i];
            let y = src[i] * r.qt[si][i];
            xx += x * x;
            xy += x * y;
            yy += y * y;
            common += usize::from(x * y != 0.);
        }
        if common < 4 || xy * xy < 0.98 * xx * yy {
            continue;
        }
        let slope = xy / xx;
        let estimate = neighbor[k] * r.qt[s][k] * slope;
        let noise = r.qt[si][k] + slope.abs() * r.qt[s][k] + 0.5;
        let old = (estimate - src[k] * r.qt[si][k]).abs();
        let new = (estimate - p.expected[k] * r.qt[si][k]).abs();
        if old <= noise && new > 4. * noise {
            return ColorVote::Veto;
        }
        if new <= noise && old > 4. * noise {
            vote = ColorVote::Supports;
        }
    }
    vote
}

fn edges(r: &Repairer, p: &Prediction) -> bool {
    let geo = r.geo();
    let si = geo.blk_comp[p.g];
    let (h, v) = geo.hv[si];
    let (w, _, grid) = r.comp_grid(si);
    let (x, y) = (geo.blk_bx[p.g], geo.blk_by[p.g]);
    let i = y * w + x;
    let fixed = idct_block(&p.expected, &r.qt[si]);
    let old = &r.pix[p.g];
    let mut votes = 0;
    for (step, pitch, before, after) in [
        (1, 1, x > 0, (x + 2) * 8 * geo.hmax <= geo.x * h),
        (w, 8, y > 0, (y + 2) * 8 * geo.vmax <= geo.y * v),
    ] {
        for (exists, prev) in [(before, true), (after, false)] {
            if !exists {
                continue;
            }
            let n = &r.pix[grid[if prev { i - step } else { i + step }]];
            let mut cost = [0.; 2];
            for k in 0..8 {
                let lo = k * (8 / pitch);
                let hi = lo + 7 * pitch;
                let (a, b) = if prev { (lo, hi) } else { (hi, lo) };
                cost[0] += (old[a] - n[b]).abs();
                cost[1] += (fixed[a] - n[b]).abs();
            }
            if cost[1] - cost[0] > 8. {
                return false;
            }
            votes += usize::from(cost[0] > 2. * cost[1] + 16.);
        }
    }
    votes >= 3
}

fn single(r: &Repairer, g: usize, bytes: Vec<u8>) -> Option<Correction> {
    if bytes.len() != r.data.len() {
        return None;
    }
    let mut changes = bytes
        .iter()
        .zip(r.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let (offset, (&a, &b)) = changes.next()?;
    let mask = a ^ b;
    if !mask.is_power_of_two() || a == 255 || b == 255 || changes.next().is_some() {
        return None;
    }
    let bit = mask.leading_zeros() as u8;
    let pos = usize::try_from(r.d.u_of(offset)).ok()? * 8 + bit as usize;
    if pos < r.dc_amplitude(g).0 || (g + 1 < r.pix.len() && pos >= r.d.blk_pos[g + 1] as usize) {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}

pub(super) fn repair(r: &Repairer) -> Option<Correction> {
    if !byte_repair::complete(r)
        || r.pix.len() > 2048
        || r.data.len() > 2 << 20
        || r.max_tries <= 0
        || !matches!(r.geo().ncomp, 1 | 3)
        || r.d.ac.len() < 24
    {
        return None;
    }
    let mut blocks = r.d.coef_array();
    let (labels, counts) = labels(r, &blocks);
    if !counts.iter().any(|&v| v == 1) || !counts.iter().any(|&v| v >= 2) {
        return None;
    }
    let mut proposals = Vec::<Prediction>::new();
    let mut flat_conflict = vec![false; blocks.len()];
    for si in 0..r.geo().ncomp {
        let entries = entries(r, si, &labels);
        for group in entries.chunk_by(|a, b| a.key == b.key) {
            if group.iter().any(|e| e.label == 0) {
                for e in group {
                    flat_conflict[e.g] = true;
                }
                continue;
            }
            let Some(p) = predict(group, &counts, &blocks, r.ns) else {
                continue;
            };
            if let Some(old) = proposals.iter_mut().find(|old| old.g == p.g) {
                if old.expected != p.expected {
                    return None;
                }
                old.color |= p.color;
            } else {
                if proposals.len() >= 4 {
                    return None;
                }
                proposals.push(p);
            }
        }
    }
    if proposals.is_empty() || proposals.len() > r.max_tries as usize {
        return None;
    }
    let codes = edit_vote::consistency(r);
    let mut found = None;
    let mut canonical = false;
    for p in proposals {
        let g = p.g;
        if flat_conflict[g] {
            continue;
        }
        let vote = coupled(r, &blocks, &p);
        if vote == ColorVote::Veto {
            continue;
        }
        let physical = r.impossible_blocks(&[g], &r.pix[g..=g]);
        let joint = p.color && vote == ColorVote::Supports && edges(r, &p);
        if !physical && !joint && codes != Some(false) {
            continue;
        }
        if !canonical {
            if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
                return None;
            }
            canonical = true;
        }
        let old = std::mem::replace(&mut blocks[g], p.expected);
        let Some(fix) = motifs::encode(r, &blocks).and_then(|b| single(r, g, b)) else {
            blocks[g] = old;
            continue;
        };
        let check = byte_repair::decode(&fix.bytes).ok()??;
        let restored = edit_vote::consistency(&check);
        let verified = byte_repair::complete(&check)
            && check.d.blk_pos == r.d.blk_pos
            && check.d.coef_array() == blocks
            && check.first_conflict().is_none()
            && !(0..check.d.n).any(|m| feasible::conflicts(&check, m))
            && restored != Some(false)
            && (codes != Some(false) || restored == Some(true))
            && byte_evidence::score(&check).is_some();
        blocks[g] = old;
        if verified && found.replace(fix).is_some() {
            return None;
        }
    }
    found
}
