use super::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair,
    driver::Verified,
    edge_extension::containing_block,
    edit_review::{self, Change},
    edit_vote, motifs,
    scan::Block,
    Repairer,
};

#[derive(Clone, Copy, PartialEq)]
struct Prediction {
    g: usize,
    block: Block,
}

fn close(a: &Block, b: &Block, mut allowance: f32) -> bool {
    for i in 1..64 {
        let d = (a[i] - b[i]).abs();
        allowance -= d;
        if d > 3. || allowance < 0. {
            return false;
        }
    }
    true
}

fn coverage(b: Block) -> Option<Block> {
    let low = b.iter().copied().fold(f32::INFINITY, f32::min);
    let range = b.iter().copied().fold(f32::NEG_INFINITY, f32::max) - low;
    if range < 64. {
        return None;
    }
    let labels = b.map(|z| ((z - low) * 2. / range).round() * 0.5);
    if [0., 0.5, 1.]
        .into_iter()
        .any(|y| labels.iter().filter(|&&v| v == y).count() < 3)
        || (0..64).any(|i| ((b[i] - low) / range - labels[i]).abs() > 0.15)
    {
        return None;
    }
    Some(labels)
}

fn contrast(r: &Repairer, g: usize, k: usize, expected: &Block) -> bool {
    let c = r.geo().blk_comp[g];
    if c == 0 || k < 8 || expected[k].abs() < 3. {
        return false;
    }
    let q = &r.qt[c];
    let Some(m) = coverage(r.pix[g]) else {
        return false;
    };
    if coverage(super::scan::idct_block(expected, q)) != Some(m) {
        return false;
    }
    let basis = super::scan::dct_basis();
    use crate::numpy::mm8;
    let modes = mm8(&mm8(basis, true, &m, false), false, basis, false);
    let (mut power, mut dot, mut n) = (0., 0., 0);
    for i in 8..64 {
        if i != k && i % 8 != 0 {
            power += modes[i] * modes[i];
            dot += modes[i] * expected[i] * q[i];
            n += usize::from(expected[i] != 0.);
        }
    }
    if power < 1. || n < 12 || dot / power < 64. {
        return false;
    }
    let gap = dot / power;
    let loss = (8..64)
        .filter(|&i| i != k && i % 8 != 0)
        .map(|i| {
            ((modes[i] * gap - expected[i] * q[i]).abs() - 0.5 * q[i] - 0.375)
                .max(0.)
                .powi(2)
        })
        .sum::<f32>();
    let predicted = modes[k] * gap / q[k];
    loss < 9. && (predicted - expected[k]).abs() <= 0.45
}

fn footprint(labels: &Block, slot: usize) -> Option<Block> {
    let mut pattern = [0.; 64];
    let mut edges = 0;
    for y in 0..8 {
        for j in 0..4 {
            let x = slot * 4 + j;
            let at = 8 * y + x;
            let pair = if labels[at] == 0.5 {
                if x == 0 || x == 7 || (labels[at - 1] - labels[at + 1]).abs() != 1. {
                    return None;
                }
                edges += 1;
                [labels[at - 1], labels[at + 1]]
            } else {
                [labels[at]; 2]
            };
            pattern[8 * y + 2 * j..8 * y + 2 * j + 2].copy_from_slice(&pair);
        }
    }
    (edges >= 2).then_some(pattern)
}

fn contrast_estimates(modes: &Block, q: &Block, b: &Block, k: usize) -> Option<(f32, f32)> {
    let (mut power, mut dot) = (0., 0.);
    let mut largest = (0., 0.);
    for i in 9..64 {
        if i == k || i % 8 == 0 {
            continue;
        }
        let scaled = modes[i] / (0.25 + q[i] * q[i] / 12.);
        let weight = scaled * modes[i];
        let term = scaled * q[i] * b[i];
        power += weight;
        dot += term;
        if weight > largest.0 {
            largest = (weight, term);
        }
    }
    if power <= 0. || 3. * largest.0 > 2. * power {
        return None;
    }
    Some((dot / power, (dot - largest.1) / (power - largest.0)))
}

fn project(pattern: &Block, q: &Block, samples: [&Block; 4], k: usize, old: f32) -> bool {
    use crate::numpy::mm8;
    let d = super::scan::dct_basis();
    let modes = mm8(&mm8(d, true, pattern, false), false, d, false);
    let mixed = (9..64).filter(|&i| i % 8 != 0 && i != k);
    let power = mixed.clone().map(|i| modes[i].powi(2)).sum::<f32>();
    if power < 1. {
        return false;
    }
    let target = samples[0][k];
    let mut estimates = [0.; 4];
    for (j, b) in samples.into_iter().enumerate() {
        if mixed.clone().filter(|&i| b[i] != 0.).count() < 8 {
            return false;
        }
        let Some((gap, held_out)) = contrast_estimates(&modes, q, b, k) else {
            return false;
        };
        let check = modes[k] * held_out / q[k];
        if (check - target).abs() > 0.65 || (check - old).abs() <= 0.55 {
            return false;
        }
        let loss = mixed
            .clone()
            .map(|i| {
                ((modes[i] * gap - q[i] * b[i]).abs() - q[i] * 0.5 - 0.375)
                    .max(0.)
                    .powi(2)
            })
            .sum::<f32>();
        let v = modes[k] * gap / q[k];
        if gap.abs() < 5. || loss > 4. || (v - b[k]).abs() > 0.75 || (v - old).abs() <= 0.55 {
            return false;
        }
        estimates[j] = v;
    }
    let independent = estimates[1..].iter().sum::<f32>() / 3.;
    (estimates[0] - target).abs() <= 0.65
        && (independent - target).abs() <= 0.65
        && (independent - old).abs() > (independent - target).abs() + 0.15
}

struct Lines<'a> {
    r: &'a Repairer,
    b: &'a [Block],
    excluded: Option<usize>,
    check_original: bool,
    ns: usize,
    width: usize,
    height: usize,
    across: usize,
    down: usize,
}

impl Lines<'_> {
    fn luma(&self, x: usize, y: usize, slot: usize, t: usize, k: usize, expected: &Block) -> bool {
        let r = self.r;
        let geo = r.geo();
        if self.across != 1
            || geo.hv != [(2, 1), (1, 1), (1, 1)]
            || slot >= 2
            || !r.d.hdr().allow_ycbcr
            || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
            || !r.d.hdr().comps.iter().map(|s| s.id).eq([1, 2, 3])
            || r.data.get(2..4) != Some(&[255, 224])
            || r.data.get(6..11) != Some(b"JFIF\0")
            || k < 9
            || k % 8 == 0
            || x + 4 > geo.x / 16
            || expected[k].abs() < 2.
        {
            return false;
        }
        let line = self.strip(x, y, slot);
        let g = line[t];
        let peers = [1, 2, 3].map(|n| &self.b[line[(t + n) % 4]]);
        for b in peers {
            let mut residual = 0.;
            for i in 1..64 {
                let d = (expected[i] - b[i]).abs();
                if i < 8 {
                    if d > 4. {
                        return false;
                    }
                } else {
                    residual += d;
                    if d > 1. || residual > 4. {
                        return false;
                    }
                }
            }
        }
        let base = self.index(x, y, 0);
        let mut copies = 0;
        for row in 0..self.height {
            let other = self.index(x, row, 0);
            if row == y
                || self
                    .excluded
                    .is_some_and(|m| (other..other + 4 * self.ns).contains(&(m * self.ns)))
            {
                continue;
            }
            if (0..4 * self.ns).all(|i| base + i == g || self.b[base + i] == self.b[other + i]) {
                if self.b[other + g - base] != *expected {
                    return false;
                }
                copies += 1;
            }
        }
        if copies < 2 {
            return false;
        }
        let mut supported = false;
        for ch in [2, 3] {
            let Some(mask) = coverage(r.pix[g - slot + ch]) else {
                continue;
            };
            if (0..4).any(|j| coverage(r.pix[line[j] - slot + ch]) != Some(mask)) {
                return false;
            }
            let Some(pattern) = footprint(&mask, slot) else {
                return false;
            };
            if !project(
                &pattern,
                &r.qt[0],
                [expected, peers[0], peers[1], peers[2]],
                k,
                self.b[g][k],
            ) {
                return false;
            }
            supported = true;
        }
        supported
    }

    fn index(&self, x: usize, y: usize, slot: usize) -> usize {
        (x * self.across + y * self.down) * self.ns + slot
    }

    fn strip(&self, x: usize, y: usize, slot: usize) -> [usize; 4] {
        std::array::from_fn(|j| self.index(x + j, y, slot))
    }

    fn predict(&self, x: usize, y: usize, slot: usize, t: usize) -> Option<Prediction> {
        let line = self.strip(x, y, slot);
        let g = line[t];
        let received = &self.b[g];
        let peers = [1, 2, 3].map(|i| line[(t + i) % 4]);
        if peers.iter().any(|&p| self.b[p][1..] == received[1..]) {
            return None;
        }
        let dense = received[1..].iter().filter(|&&v| v != 0.).count() >= 12;
        let mut witnesses = 0;
        let mut anchors = 0;
        let mut copies = 0;
        let mut exact = None;
        let mut nearby = Vec::new();
        for row in 0..self.height {
            if row == y {
                continue;
            }
            let other = self.strip(x, row, slot);
            let mut agreed = 0;
            for j in 0..4 {
                if j == t || Some(other[j] / self.ns) == self.excluded {
                    continue;
                }
                let (a, b) = (&self.b[line[j]], &self.b[other[j]]);
                if (a[0] - b[0]).abs() > 1. || !close(a, b, 1.) {
                    agreed = 0;
                    break;
                }
                agreed += 1;
            }
            if agreed < 2 {
                continue;
            }
            witnesses += 1;
            anchors += agreed;
            if Some(other[t] / self.ns) == self.excluded {
                continue;
            }
            let b = &self.b[other[t]];
            if b == received {
                return None;
            }
            if (b[0] - received[0]).abs() > 8. && !close(b, received, 16.) {
                continue;
            }
            nearby.push(b);
            if dense && b[0] == received[0] {
                if exact.replace(b).is_some_and(|prior| prior != b) {
                    return None;
                }
                copies += 1;
            }
        }
        if witnesses < 2 || anchors < 5 {
            return None;
        }
        let mut expected = *received;
        let mut projected = false;
        if dense && copies >= 2 {
            expected = *exact?;
            let mut diffs = (1..64).filter(|&k| expected[k] != received[k]);
            let first = diffs.next()?;
            let second = diffs.next();
            if diffs.next().is_some() {
                return None;
            }
            if let Some(k) = second {
                if expected[first] != received[k]
                    || expected[k] != received[first]
                    || (expected[first] != 0. && expected[k] != 0.)
                {
                    return None;
                }
            } else {
                if expected[first] == 0. || received[first] == 0. {
                    return None;
                }
                let minor = (expected[first] - received[first]).abs() < 2.;
                if minor || peers.iter().any(|&p| !close(&expected, &self.b[p], 10.)) {
                    projected = self.luma(x, y, slot, t, first, &expected);
                }
                if minor
                    && ((self.across != 1 && first % 8 == 0)
                        || !peers.iter().all(|&p| self.b[p][first] == expected[first])
                        || (!projected && !contrast(self.r, g, first, &expected)))
                {
                    return None;
                }
            }
            for k in [Some(first), second].into_iter().flatten() {
                if peers.iter().any(|&p| {
                    self.b[p][k] == received[k] || (self.b[p][k] - expected[k]).abs() > 1.
                }) || !peers.iter().any(|&p| self.b[p][k] == expected[k])
                {
                    return None;
                }
            }
        } else {
            let mut suspect = None;
            for k in 1..64 {
                let v = self.b[peers[0]][k];
                if received[k] * v >= 0. || !peers.iter().all(|&p| self.b[p][k] == v) {
                    continue;
                }
                if !dense && !matches!(k, 1 | 8) {
                    return None;
                }
                if suspect.replace(k).is_some() {
                    return None;
                }
                expected[k] = v;
            }
            suspect?;
            if !dense {
                if nearby.len() < 2 {
                    return None;
                }
                let si = self.r.geo().blk_comp[g];
                let (h, v) = self.r.geo().hv[si];
                let (axis, pitch) = if self.across == 1 { (1, h) } else { (8, v) };
                let q = &self.r.qt[si];
                let step = (self.b[line[3]][0] - self.b[line[0]][0]) / 3.;
                let predicted = -0.28472 * step * q[0] / (q[axis] * pitch as f32);
                if predicted.abs() < 2.5
                    || (expected[axis] - predicted).abs() > 1.25
                    || peers
                        .iter()
                        .any(|&p| (self.b[p][axis] - predicted).abs() > 1.25)
                {
                    return None;
                }
            }
            if dense && nearby.is_empty() && !self.check_original {
                return None;
            }
        }
        let allowance = if dense { 10. } else { 2. };
        if !projected
            && peers
                .iter()
                .any(|&p| !close(&expected, &self.b[p], allowance))
        {
            return None;
        }
        for b in nearby {
            if !close(b, &expected, 1.)
                || (1..64).any(|k| expected[k] != received[k] && b[k] != expected[k])
            {
                return None;
            }
        }
        Some(Prediction { g, block: expected })
    }

    fn search(&self, choice: &mut Vec<Prediction>) -> Option<()> {
        if self.width < 4 || self.height < 3 {
            return Some(());
        }
        for slot in 0..self.ns {
            for y in 0..self.height {
                for x in 0..=self.width - 4 {
                    let line = self.strip(x, y, slot);
                    if line.iter().any(|g| Some(g / self.ns) == self.excluded) {
                        continue;
                    }
                    let first = self.b[line[0]][0];
                    let step = (self.b[line[3]][0] - first) / 3.;
                    if step.abs() < 4.
                        || (1..3).any(|i| (self.b[line[i]][0] - first - step * i as f32).abs() > 2.)
                    {
                        continue;
                    }
                    for t in 0..4 {
                        if let Some(c) = self.predict(x, y, slot, t) {
                            if !choice.contains(&c) {
                                if choice.len() >= 2 {
                                    return None;
                                }
                                choice.push(c);
                            }
                        }
                    }
                }
            }
        }
        Some(())
    }
}

fn predict(
    r: &Repairer,
    prior: Option<(usize, u8)>,
    check_original: bool,
) -> Option<(Vec<Block>, Prediction)> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || r.data.len() > 2 << 20
        || r.d.buf.len() > 65536
        || geo.mcux.min(geo.mcuy) < 3
        || geo.mcux.max(geo.mcuy) > 24
        || !matches!(geo.ncomp, 1 | 3)
        || r.pix.len() > 768
        || r.d.ac.len() < 12
    {
        return None;
    }
    let excluded = match prior {
        Some((at, bit)) => Some(containing_block(r, at, bit)? / r.ns),
        None => None,
    };
    let b = r.d.coef_array();
    let (dx, dy) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let mut choice = Vec::new();
    for (width, height, across, down) in [
        ((geo.x + 4 * dx) / (8 * dx), geo.y / (8 * dy), 1, geo.mcux),
        ((geo.y + 4 * dy) / (8 * dy), geo.x / (8 * dx), geo.mcux, 1),
    ] {
        Lines {
            r,
            b: &b,
            excluded,
            check_original,
            ns: r.ns,
            width,
            height,
            across,
            down,
        }
        .search(&mut choice)?;
    }
    let p = *choice.first()?;
    if let Some(second) = choice.get(1) {
        for (a, b2) in [(p, *second), (*second, p)] {
            let c = companion(r, &b, a, prior)??;
            let mut predicted = b[c.g];
            predicted[c.k] = c.value;
            if c.g != b2.g || predicted != b2.block {
                return None;
            }
        }
    }
    let (h, v) = geo.hv[geo.blk_comp[p.g]];
    if (geo.x * h).div_ceil(dx) < 8 * geo.blk_bx[p.g] + 4
        || (geo.y * v).div_ceil(dy) < 8 * geo.blk_by[p.g] + 4
    {
        return None;
    }
    Some((b, p))
}

fn companion(
    r: &Repairer,
    b: &[Block],
    p: Prediction,
    prior: Option<(usize, u8)>,
) -> Option<Option<Change>> {
    if r.ns == 1 {
        return Some(None);
    }
    let excluded = match prior {
        Some((at, bit)) => Some(containing_block(r, at, bit)? / r.ns),
        None => None,
    };
    let m = p.g / r.ns;
    let w = r.geo().mcux;
    let mut both = None;
    let mut votes = 0;
    let mut alone = false;
    'donor: for (i, other) in b.chunks_exact(r.ns).enumerate() {
        if i == m
            || Some(i) == excluded
            || (i % w != m % w && i / w != m / w)
            || other[p.g % r.ns] != p.block
        {
            continue;
        }
        let mut difference = None;
        for (s, copy) in other.iter().enumerate() {
            let g = m * r.ns + s;
            if g == p.g || b[g] == *copy {
                continue;
            }
            for k in 0..64 {
                if b[g][k] != copy[k] {
                    if difference.is_some() {
                        continue 'donor;
                    }
                    difference = Some(Change {
                        g,
                        k,
                        value: copy[k],
                    });
                }
            }
        }
        if let Some(change) = difference {
            if both.replace(change).is_some_and(|old| old != change) {
                return None;
            }
            votes += 1;
        } else {
            alone = true;
        }
    }
    if votes < 2 {
        return Some(None);
    }
    if alone || prior.is_some() {
        return None;
    }
    let next = both?;
    let mut first = (1..64).filter(|&k| b[p.g][k] != p.block[k]);
    let k = first.next()?;
    if first.next().is_some() || next.k == 0 || r.geo().blk_comp[p.g] == r.geo().blk_comp[next.g] {
        return None;
    }
    let edits = [
        Change {
            g: p.g,
            k,
            value: p.block[k],
        },
        next,
    ];
    if !corroborated(r, b, edits) {
        return None;
    }
    Some(Some(next))
}

fn corroborated(r: &Repairer, b: &[Block], edits: [Change; 2]) -> bool {
    let geo = r.geo();
    let m = edits[0].g / r.ns;
    let (w, h) = (geo.x / (8 * geo.hmax), geo.y / (8 * geo.vmax));
    let (x, y) = (m % geo.mcux, m / geo.mcux);
    if w < 4 || x >= w || y == 0 || y + 1 >= h {
        return false;
    }
    let mut tile = b[m * r.ns..(m + 1) * r.ns].to_vec();
    for e in edits {
        let block = &mut tile[e.g % r.ns];
        if block[e.k] * e.value == 0.
            || e.value.abs() < 3.
            || block[1..].iter().filter(|&&v| v != 0.).count() < 12
        {
            return false;
        }
        let small = (block[e.k] - e.value).abs() == 1.;
        block[e.k] = e.value;
        if small && !contrast(r, e.g, e.k, block) {
            return false;
        }
    }
    let at = |col, row| (row * geo.mcux + col) * r.ns;
    let mut confirmed = false;
    for left in x.saturating_sub(3)..=x.min(w - 4) {
        let supported = edits.iter().all(|e| {
            let s = e.g % r.ns;
            let origin = b[at(left, y) + s][0];
            let step = (b[at(left + 3, y) + s][0] - origin) / 3.;
            step.abs() >= 4.
                && (left..left + 4).all(|c| {
                    let peer = &b[at(c, y) + s];
                    (peer[0] - origin - (c - left) as f32 * step).abs() <= 2.
                        && (c == x || (peer[e.k] == e.value && close(&tile[s], peer, 10.)))
                })
        });
        if !supported {
            continue;
        }
        let mut above = false;
        let mut below = false;
        for row in 0..h {
            if row == y
                || !(left..left + 4).all(|c| {
                    c == x || b[at(c, row)..at(c, row) + r.ns] == b[at(c, y)..at(c, y) + r.ns]
                })
            {
                continue;
            }
            if b[at(x, row)..at(x, row) + r.ns] != tile[..] {
                return false;
            }
            above |= row < y;
            below |= row > y;
        }
        confirmed |= above && below;
    }
    confirmed
}

pub(super) fn assess(
    r: &Repairer,
    prior: Option<(usize, u8)>,
    tries: &mut i64,
    can_pair: bool,
) -> Option<Verified> {
    let (first, next) = propose(r, prior, false, tries)?;
    let mut flips = vec![(first.offset, first.bit)];
    let Some(change) = next else {
        return Some(Verified {
            bytes: first.bytes,
            flips,
            why: "repeated strips at different brightness levels agree on the missing detail",
        });
    };
    if !can_pair || prior.is_some() || *tries >= r.max_tries {
        return None;
    }
    let mut mid = Repairer::from_shared(first.bytes, r.sh.clone(), false);
    mid.max_tries = r.max_tries;
    let last = edit_review::replay(&mid, mid.d.coef_array(), change, false, tries)?;
    if last.offset == first.offset {
        return None;
    }
    let fixed = Repairer::from_shared(last.bytes, r.sh.clone(), false);
    let m = change.g / r.ns;
    if byte_evidence::score_range(&fixed, m, m + 1)? >= byte_evidence::score_range(r, m, m + 1)? {
        return None;
    }
    flips.push((last.offset, last.bit));
    Some(Verified {
        bytes: fixed.data.as_ref().clone(),
        flips,
        why: "two repeated strips and independent color profiles agree on both AC corrections",
    })
}

fn repair(r: &Repairer, prior: Option<(usize, u8)>, tries: &mut i64) -> Option<Correction> {
    let (fix, extra) = propose(r, prior, false, tries)?;
    extra.is_none().then_some(fix)
}

fn propose(
    r: &Repairer,
    prior: Option<(usize, u8)>,
    check_original: bool,
    tries: &mut i64,
) -> Option<(Correction, Option<Change>)> {
    if *tries >= r.max_tries {
        return None;
    }
    let (mut blocks, Prediction { g, block }) = predict(r, prior, check_original)?;
    let companion = companion(r, &blocks, Prediction { g, block }, prior)?;
    let mut diffs = (1..64).filter(|&k| blocks[g][k] != block[k]);
    let k = diffs.next()?;
    let fix = if diffs.next().is_none() {
        let gain = blocks[g][k] * block[k] > 0.;
        edit_review::replay(
            r,
            blocks,
            Change {
                g,
                k,
                value: block[k],
            },
            gain,
            tries,
        )?
    } else {
        *tries += 1;
        if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
            return None;
        }
        blocks[g] = block;
        let bytes = motifs::encode(r, &blocks)?;
        if bytes.len() != r.data.len() {
            return None;
        }
        let mut edits = bytes
            .iter()
            .zip(r.data.iter())
            .enumerate()
            .filter(|(_, (a, b))| a != b);
        let (offset, (&a, &b)) = edits.next()?;
        let mask = a ^ b;
        let bit = mask.leading_zeros() as u8;
        if edits.next().is_some()
            || !mask.is_power_of_two()
            || a == 255
            || b == 255
            || containing_block(r, offset, bit) != Some(g)
            || bit_consensus::amplitudes(r, offset)? & mask != 0
        {
            return None;
        }
        let q = byte_repair::decode(&bytes).ok()??;
        if !byte_repair::complete(&q)
            || q.d.coef_array() != blocks
            || q.d.blk_pos != r.d.blk_pos
            || q.first_conflict().is_some()
            || edit_vote::consistency(&q) == Some(false)
            || edit_vote::contradiction(&q)
        {
            return None;
        }
        Correction { bytes, offset, bit }
    };
    if prior.is_some_and(|(at, _)| at == fix.offset) {
        return None;
    }
    Some((fix, companion))
}

pub(super) fn second(
    r: &Repairer,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    if prior.1 > 7 || original.len() != r.data.len() {
        return None;
    }
    let ordinary = propose(r, Some(prior), true, tries);
    let displaced = slip(r, prior, tries);
    if ordinary.is_none() && displaced.is_none() {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    *bytes.get_mut(prior.0)? ^= 128 >> prior.1;
    if bytes != original {
        return None;
    }
    let mut before = byte_repair::decode(original).ok()??;
    before.max_tries = r.max_tries;
    if let Some(s) = displaced {
        if ordinary.is_some()
            || !byte_repair::complete(&before)
            || before.d.blk_pos != r.d.blk_pos
            || before.d.dc != r.d.dc
            || before.d.u_of(s.offset) != r.d.u_of(s.offset)
            || bit_consensus::amplitudes(&before, prior.0)? & (128 >> prior.1) == 0
            || displaced_bit(&before, prior)?.0 != (s.offset, s.bit)
        {
            return None;
        }
        return Some(s);
    }
    let (fix, _) = ordinary?;
    let other = repair(&before, None, tries)?;
    let g = containing_block(r, fix.offset, fix.bit)?;
    if (other.offset, other.bit) != (fix.offset, fix.bit)
        || containing_block(&before, fix.offset, fix.bit) != Some(g)
        || before.d.blk_pos[g] != r.d.blk_pos[g]
        || before.d.u_of(fix.offset) != r.d.u_of(fix.offset)
        || before.d.coef_block(g) != r.d.coef_block(g)
    {
        return None;
    }
    Some(fix)
}

fn mismatch(words: &[u32], a: usize, b: usize, n: usize) -> Option<usize> {
    let mut bit = None;
    for i in (0..n).step_by(16) {
        let window = |p: usize| words[p / 8] << (p % 8);
        let diff = (window(a + i) ^ window(b + i)) >> (32 - (n - i).min(16));
        if diff != 0 {
            if bit.is_some() || !diff.is_power_of_two() {
                return None;
            }
            bit = Some(i + (n - i).min(16) - 1 - diff.trailing_zeros() as usize);
        }
    }
    bit
}

fn displaced_bit(r: &Repairer, prior: (usize, u8)) -> Option<((usize, u8), usize)> {
    let geo = r.geo();
    let d = &r.d;
    if !byte_repair::complete(r)
        || d.hdr().ri != 0
        || r.pix.len() > 768
        || r.data.len() > 2 << 20
        || d.buf.len() > 65536
        || !matches!(geo.ncomp, 1 | 3)
        || !(4..=24).contains(&geo.mcux)
        || !(4..=24).contains(&geo.mcuy)
    {
        return None;
    }
    let stride = geo.mcux * r.ns;
    let previous = containing_block(r, prior.0, prior.1)? / stride;
    let rows = geo.y / (8 * if geo.ncomp == 1 { 1 } else { geo.vmax });
    if previous + 1 >= rows {
        return None;
    }
    let blocks = d.coef_array();
    let strip = |i: usize| &blocks[i * stride..(i + 1) * stride];
    let mut choice = None;
    let mut work = 1usize << 18;
    for y in 3.max(previous + 1)..rows {
        let target = strip(y);
        for pitch in 1..=y / 3 {
            let refs = [1, 2, 3].map(|i| y - i * pitch);
            let clean = strip(refs[0]);
            if refs.contains(&previous)
                || target[..2 * r.ns] != clean[..2 * r.ns]
                || target == clean
                || clean != strip(refs[1])
                || clean != strip(refs[2])
                || clean.iter().zip(target).filter(|(a, b)| a != b).count() < 3
            {
                continue;
            }
            let source = refs[0] * stride;
            let dest = y * stride;
            let a = d.blk_pos[source + r.ns] as usize;
            let b = d.blk_pos[dest + r.ns] as usize;
            let n = (r.ac_block_stop(source + stride - 1) as usize).checked_sub(a)?;
            if n < 192 || b + n > d.buf.len() * 8 {
                continue;
            }
            work = work.checked_sub(n)?;
            let Some(i) = mismatch(&d.w, a, b, n) else {
                continue;
            };
            if i < 64 || n - i < 96 {
                continue;
            }
            let p = b + i;
            let at = d.start + *r.raw_index().get(p / 8)?;
            let bit = (p % 8) as u8;
            let g = containing_block(r, at, bit)?;
            if g < dest + 2 * r.ns
                || g >= dest + stride
                || p < r.dc_amplitude(g).0
                || d.blk_pos[g] as usize - b != d.blk_pos[source + g - dest] as usize - a
                || bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0
                || r.data[at] == 255
                || r.data[at] ^ (128 >> bit) == 255
            {
                continue;
            }
            if choice
                .replace(((at, bit), source))
                .is_some_and(|v| v.0 != (at, bit))
            {
                return None;
            }
        }
    }
    choice
}

fn stable_tail(r: &Repairer, q: &Repairer, start: usize) -> bool {
    let from = |v: &Repairer| v.d.ac.partition_point(|&a| (a >> 17) < start as i64);
    if r.d.blk_pos[start..] != q.d.blk_pos[start..] || r.d.ac[from(r)..] != q.d.ac[from(q)..] {
        return false;
    }
    let mut shift = [0; 3];
    let delta = |g: usize| q.d.dc[g] - r.d.dc[g];
    for g in start - r.ns..start {
        shift[r.geo().blk_comp[g]] = delta(g);
    }
    (start..r.pix.len()).all(|g| delta(g) == shift[r.geo().blk_comp[g]])
}

fn slip(r: &Repairer, prior: (usize, u8), tries: &mut i64) -> Option<Correction> {
    if *tries >= r.max_tries {
        return None;
    }
    let ((offset, bit), source) = displaced_bit(r, prior)?;
    if offset <= prior.0 || motifs::encode(r, &r.d.coef_array())?.as_slice() != r.data.as_slice() {
        return None;
    }
    *tries += 1;
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let q = byte_repair::decode(&bytes).ok()??;
    let g = containing_block(r, offset, bit)?;
    let stride = q.geo().mcux * q.ns;
    let dest = g / stride * stride;
    let blocks = q.d.coef_array();
    if !byte_repair::complete(&q)
        || containing_block(&q, offset, bit) != Some(g)
        || q.d.blk_pos[..=g] != r.d.blk_pos[..=g]
        || q.d.blk_pos == r.d.blk_pos
        || blocks[dest..dest + stride] != blocks[source..source + stride]
        || !stable_tail(r, &q, dest + stride)
        || q.first_conflict().is_some()
        || edit_vote::contradiction(&q)
        || edit_vote::consistency(&q) == Some(false)
        || motifs::encode(&q, &blocks)? != bytes
    {
        return None;
    }
    let cost = byte_evidence::score(&q)?;
    if byte_evidence::score(r).is_some_and(|old| old <= cost) {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}
