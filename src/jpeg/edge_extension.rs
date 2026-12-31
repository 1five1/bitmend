use super::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair, edit_vote, feasible, motifs,
    repair::{Cand, Status},
    scan::{Block, ZIGZAG},
    Repairer,
};
use std::sync::OnceLock;

type Weights = [f64; 8];

fn directions(r: usize) -> &'static [Weights] {
    static ALL: OnceLock<[Vec<Weights>; 8]> = OnceLock::new();
    &ALL.get_or_init(|| {
        let c: Weights = std::array::from_fn(|k| (k as f64 * std::f64::consts::PI / 8.).cos());
        let mut result: [Vec<Weights>; 8] = std::array::from_fn(|_| Vec::new());
        for mask in 1u8..128 {
            let has = |k: usize| k != 0 && mask & (1 << (k - 1)) != 0;
            let w: Weights = std::array::from_fn(|k| {
                if !has(k) {
                    return 0.;
                }
                let scale = (k as f64 * std::f64::consts::PI / 16.).cos();
                let product = (1..8)
                    .filter(|&j| j != k && has(j))
                    .map(|j| c[k] - c[j])
                    .product::<f64>();
                1. / (scale * product)
            });
            let norm = w.iter().map(|a| a * a).sum::<f64>().sqrt();
            result[mask.count_ones() as usize].push(w.map(|v| v / norm));
        }
        result
    })[r]
}

struct Test {
    row: usize,
    step: usize,
    weights: Weights,
    radius: f64,
}

impl Test {
    fn excess(&self, b: &Block) -> f64 {
        let mut sum = 0.;
        for i in 1..8 {
            sum += self.weights[i] * f64::from(b[self.row + i * self.step]);
        }
        sum.abs() - self.radius
    }
}

pub(super) struct Side {
    vertical: bool,
    position: usize,
    tests: Vec<Test>,
}

impl Side {
    pub(super) fn new(length: usize, spacing: usize, vertical: bool, q: &Block) -> Option<Self> {
        let pixels = length.div_ceil(spacing);
        if pixels % 8 == 0 {
            return None;
        }
        let r = pixels % 8 + usize::from(spacing == 2 && length % 2 == 0);
        if r >= 8 {
            return None;
        }
        let stride = if vertical { 8 } else { 1 };
        let mut tests = Vec::new();
        for &w in directions(r) {
            for j in 0..8 {
                let row = j * (8 / stride);
                let weights: Weights =
                    std::array::from_fn(|i| w[i] * f64::from(q[row + i * stride]));
                let mut radius = 0.;
                for i in 1..8 {
                    radius += 0.5 * weights[i].abs() + 0.375 * w[i].abs();
                }
                if spacing == 2 {
                    radius += 4.;
                }
                tests.push(Test {
                    row,
                    step: stride,
                    weights,
                    radius,
                });
            }
        }
        Some(Self {
            vertical,
            position: pixels / 8,
            tests,
        })
    }
    pub(super) fn covers(&self, r: &Repairer, g: usize) -> bool {
        let geo = r.geo();
        (if self.vertical {
            geo.blk_by[g]
        } else {
            geo.blk_bx[g]
        }) == self.position
    }
    pub(super) fn excess(&self, b: &Block) -> f64 {
        self.tests.iter().map(|t| t.excess(b)).fold(0., f64::max)
    }
}

struct Checks {
    sides: Vec<Vec<Side>>,
    edge: Vec<usize>,
}
impl Checks {
    fn new(r: &Repairer) -> Option<Self> {
        let geo = r.geo();
        if !byte_repair::complete(r)
            || r.d.ac.is_empty()
            || r.pix.len() > 4096
            || r.d.buf.len() > 8192
            || r.data.len() > 2 << 20
            || r.max_tries <= 0
            || r.data.get(2..4) != Some(&[255, 224])
            || r.data.get(6..11) != Some(b"JFIF\0")
            || !(geo.ncomp == 1
                || (geo.ncomp == 3
                    && r.d.hdr().allow_ycbcr
                    && r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
                    && geo.hv[1..] == [(1, 1), (1, 1)]
                    && matches!(geo.hv[0], (1, 1) | (2, 1) | (2, 2))))
        {
            return None;
        }
        let mut sides = Vec::new();
        let mut edge = Vec::new();
        for si in 0..geo.ncomp {
            let (dx, dy) = if si == 0 { (1, 1) } else { geo.hv[0] };
            let q = &r.qt[si];
            let list: Vec<_> = [
                Side::new(geo.x, dx, false, q),
                Side::new(geo.y, dy, true, q),
            ]
            .into_iter()
            .flatten()
            .collect();
            sides.push(list);
        }
        if sides.iter().all(Vec::is_empty) {
            return None;
        }
        for (g, &si) in geo.blk_comp.iter().enumerate() {
            if sides[si].is_empty() {
                continue;
            }
            let (dx, dy) = if si == 0 { (1, 1) } else { geo.hv[0] };
            if geo.blk_bx[g] * 8 * dx < geo.x
                && geo.blk_by[g] * 8 * dy < geo.y
                && sides[si].iter().any(|t| t.covers(r, g))
            {
                edge.push(g);
            }
        }
        (!edge.is_empty() && edge.len() <= 384).then_some(Self { sides, edge })
    }
    fn excess(&self, r: &Repairer, g: usize, b: &Block) -> f64 {
        self.sides[r.geo().blk_comp[g]]
            .iter()
            .filter(|s| s.covers(r, g))
            .map(|s| s.excess(b))
            .fold(0., f64::max)
    }

    fn suspect(&self, r: &Repairer) -> Option<(usize, usize, Vec<usize>)> {
        let mut bad = Vec::new();
        let mut strongest = None;
        let mut peak = 0.;
        for &g in &self.edge {
            let b = r.d.coef_block(g);
            for side in &self.sides[r.geo().blk_comp[g]] {
                if !side.covers(r, g) {
                    continue;
                }
                let excess = side.excess(&b);
                if excess > peak {
                    peak = excess;
                    strongest = Some((g, side));
                }
                if excess > 1e-5 && bad.last() != Some(&g) {
                    bad.push(g);
                }
            }
            if bad.len() > 8 {
                return None;
            }
        }
        let first = *bad.first()?;
        let last = *bad.last()?;
        if peak < 3. || last - first > 16 {
            return None;
        }
        let (pivot, side) = strongest?;
        let si = r.geo().blk_comp[pivot];
        let peers: Vec<_> = self
            .edge
            .iter()
            .copied()
            .filter(|&g| {
                if r.geo().blk_comp[g] != si || !side.covers(r, g) || bad.contains(&g) {
                    return false;
                }
                let c = r.d.coef_block(g);
                c[1..].iter().any(|v| *v != 0.)
            })
            .collect();
        (peers.len() >= 3).then_some((first, last, peers))
    }

    fn clears(&self, r: &Repairer, c: &Cand, first: usize, last: usize) -> bool {
        let Some(g0) = c.g0.and_then(|g| usize::try_from(g).ok()) else {
            return false;
        };
        if g0 > first {
            return false;
        }
        if c.shift != 0 {
            return true;
        }
        if g0 + c.nrec() <= last {
            return false;
        }
        let possible = |g: usize| {
            let mut b = [0.; 64];
            let i = c
                .rec
                .ra
                .partition_point(|&code| ((code >> 17) as usize) < g);
            for &code in &c.rec.ra[i..] {
                if (code >> 17) as usize != g {
                    break;
                }
                b[ZIGZAG[((code >> 11) & 63) as usize]] = ((code & 2047) - 1024) as f32;
            }
            self.excess(r, g, &b) <= 1e-5
        };
        possible(first) && (first == last || possible(last))
    }
}

fn dominates(pool: &[(f64, [f64; 5])], cost: f64, edges: [f64; 5]) -> bool {
    let mut winners = 0;
    for (c, rival) in pool {
        if *c == cost {
            winners += 1;
            continue;
        }
        if c - cost < byte_evidence::MIN_MARGIN || edges.iter().zip(rival).any(|(a, b)| a >= b) {
            return false;
        }
    }
    winners == 1
}

pub(super) struct Pair {
    pub bytes: Vec<u8>,
    pub flips: [(usize, u8); 2],
}

mod consensus;
mod paired;
mod slip;
use paired::paired;

pub(super) fn containing_block(r: &Repairer, offset: usize, bit: u8) -> Option<usize> {
    if bit >= 8 || offset < r.d.start || offset >= r.d.eoi? {
        return None;
    }
    let byte = usize::try_from(r.d.u_of(offset)).ok()?;
    let position = (byte * 8 + usize::from(bit)) as i64;
    r.d.blk_pos[..r.pix.len()]
        .partition_point(|&p| p <= position)
        .checked_sub(1)
}

pub(super) fn independent(
    r: &Repairer,
    original: &[u8],
    previous: usize,
    bit: u8,
    at: usize,
) -> bool {
    let Ok(Some(before)) = byte_repair::decode(original) else {
        return false;
    };
    if r.d.start != before.d.start
        || r.pix.len() != before.pix.len()
        || ![previous, at].iter().all(|&p| {
            p >= before.d.start
                && p - before.d.start < before.d.r2u.len()
                && p - r.d.start < r.d.r2u.len()
        })
    {
        return false;
    }
    let Some(checks) = Checks::new(&before) else {
        return false;
    };
    let Some((first, last, _)) = checks.suspect(&before) else {
        return false;
    };
    if before.d.blk_pos[first..=last] != r.d.blk_pos[first..=last]
        || before.d.u_of(at) != r.d.u_of(at)
    {
        return false;
    }
    let Some(g) = containing_block(&before, previous, bit) else {
        return false;
    };
    let region = first / r.ns..=last / r.ns;
    !region.contains(&(g / r.ns))
        && (first..=last).all(|g| before.d.coef_block(g) == r.d.coef_block(g))
}

fn bracketed_sign(side: &Side, old: &Block, fixed: &Block) -> bool {
    let mut changed = (0..64).filter(|&i| old[i] != fixed[i]);
    let Some(k) = changed.next() else {
        return false;
    };
    let (v, u) = (k / 8, k % 8);
    if changed.next().is_some()
        || !(2..=6).contains(&v)
        || u == 0
        || old[k].abs() != 1.
        || fixed[k] != -old[k]
        || side.excess(fixed) > 1e-5
    {
        return false;
    }
    let mut lower = false;
    let mut higher = false;
    for t in &side.tests {
        if t.step != 8 || t.row != u || t.weights[v] == 0. || t.excess(old) < 3. {
            continue;
        }
        let mut others = (1..8).filter(|&i| i != v && t.weights[i] != 0.);
        let Some(i) = others.next() else {
            continue;
        };
        if others.next().is_some() || old[8 * i + u] * fixed[k] <= 0. {
            continue;
        }
        lower |= i < v;
        higher |= i > v;
    }
    lower && higher
}

fn two_row_sign(
    r: &Repairer,
    fixed: &Repairer,
    checks: &Checks,
    g: usize,
    fix: &Correction,
    tries: &mut i64,
) -> bool {
    let geo = r.geo();
    if r.ns != 1
        || geo.ncomp != 1
        || geo.y % 8 != 2
        || geo.x % 8 != 0
        || geo.mcux < 5
        || geo.blk_bx[g] == 0
        || geo.blk_bx[g] + 1 >= geo.mcux
        || r.d.dc != fixed.d.dc
        || r.d.blk_pos != fixed.d.blk_pos
        || containing_block(r, fix.offset, fix.bit) != Some(g)
        || bit_consensus::amplitudes(r, fix.offset).is_none_or(|bits| bits & (128 >> fix.bit) == 0)
        || edit_vote::consistency(r) != Some(true)
        || edit_vote::consistency(fixed) != Some(true)
    {
        return false;
    }
    let Some(side) = checks.sides[0]
        .iter()
        .find(|s| s.vertical && s.covers(r, g))
    else {
        return false;
    };
    let expected = fixed.d.coef_block(g);
    if !bracketed_sign(side, &r.d.coef_block(g), &expected) {
        return false;
    }
    let mut witnesses = 0;
    for &peer in &checks.edge {
        if peer == g {
            continue;
        }
        let b = r.d.coef_block(peer);
        if b != fixed.d.coef_block(peer) || side.excess(&b) > 1e-5 {
            return false;
        }
        let informative =
            (0..8).any(|u| (1..8).filter(|&v| b[8 * v + u] != 0.).take(2).count() == 2);
        if peer.abs_diff(g) == 1 && !informative {
            return false;
        }
        witnesses += usize::from(informative);
    }
    let bits = r.ac_block_stop(g) - r.d.blk_pos[g];
    if witnesses < 3 || !(1..=512).contains(&bits) || bits > r.max_tries - *tries {
        return false;
    }
    let (sites, blocks, cost) = r.aligned_ac_options(g, r.raw_index());
    *tries += cost;
    if *tries > r.max_tries {
        return false;
    }
    let mut survivors = sites
        .into_iter()
        .zip(blocks)
        .filter(|(_, b)| side.excess(b) <= 1e-5);
    survivors.next() == Some(((fix.offset, fix.bit), expected)) && survivors.next().is_none()
}

pub(super) fn assess(
    r: &mut Repairer,
    prior: Option<usize>,
    tries: &mut i64,
    pair: &mut Option<Pair>,
    can_pair: bool,
) -> Option<Correction> {
    *pair = None;
    let checks = Checks::new(r)?;
    let (first, last, peers) = checks.suspect(r)?;
    let region = r.d.interval_of_mcu((first / r.ns) as i64);
    if motifs::encode(r, &r.d.coef_array())?.as_slice() != r.data.as_slice() {
        return None;
    }
    r.blkpos_init();
    if region != r.d.interval_of_mcu((last / r.ns) as i64) {
        if can_pair && prior.is_none() {
            *pair = paired(r, &checks, first, last, tries);
        }
        return None;
    }
    let iv = &r.d.iv[region];
    let stop = if first + 1 == iv.m1 as usize * r.ns {
        *iv.starts.get((iv.m1 - iv.m0) as usize)?
    } else {
        r.d.blk_pos[first + 1]
    };
    let stop = usize::try_from(stop).ok()?;
    let affected = usize::try_from(r.d.blk_pos[first]).ok()?;
    let mut work = 262144usize;
    let mut probes = (65536 / r.pix.len()).clamp(16, 96);
    let mut pool = Vec::new();
    let mut explanation = None;
    let full = byte_repair::Interval {
        offset: r.d.start,
        end: r.d.eoi?,
        mcu: 0,
        count: r.d.n,
    };
    let raw = r.raw_index();
    let mut test: Option<Repairer> = None;
    let mut trial = None;
    for i in iv.ub as usize..stop.div_ceil(8) {
        let at = r.d.start + *raw.get(i)?;
        let free = bit_consensus::amplitudes(r, at)?;
        for bit in 0..8u8 {
            let mask = 128 >> bit;
            let p = i * 8 + usize::from(bit);
            let stuffing = r.data[at] == 255 || r.data[at] ^ mask == 255;
            if p >= stop || (p < affected && free & mask != 0 && !stuffing) {
                continue;
            }
            if *tries >= r.max_tries {
                return None;
            }
            *tries += 1;
            let c = r.trial_flip(&mut trial, at, bit, (iv.m0, iv.m1));
            work = work.checked_sub(c.nrec() + 1)?;
            if c.status == Status::Pending {
                return None;
            }
            if c.status != Status::Valid || !checks.clears(r, c, first, last) {
                continue;
            }
            if probes == 0 {
                return None;
            }
            probes -= 1;
            let mut bytes = r.data.as_ref().clone();
            bytes[at] ^= mask;
            let image = match &mut test {
                Some(t) => {
                    t.load(bytes);
                    t
                }
                None => test.insert(byte_repair::decode(&bytes).ok()??),
            };
            if !byte_repair::complete(image)
                || checks
                    .edge
                    .iter()
                    .any(|&g| checks.excess(image, g, &image.d.coef_block(g)) > 1e-5)
                || edit_vote::contradiction(image)
                || image.first_conflict().is_some()
                || (0..image.d.n).any(|m| feasible::conflicts(image, m))
                || edit_vote::consistency(image) == Some(false)
                || motifs::encode(image, &image.d.coef_array())?.as_slice() != image.data.as_slice()
            {
                continue;
            }
            let Some(cost) = byte_evidence::score(image) else {
                continue;
            };
            let edges = edit_vote::boundaries(r, &full, &image.pix)?;
            if pool.iter().all(|(v, _)| cost < *v) {
                explanation = Some((
                    Correction {
                        bytes: image.data.as_ref().clone(),
                        offset: at,
                        bit,
                    },
                    cost,
                    edges,
                    !stuffing && image.d.blk_pos[..r.pix.len()] != r.d.blk_pos[..r.pix.len()],
                ));
            }
            pool.push((cost, edges));
        }
    }
    if can_pair && explanation.is_none() && prior.is_none() {
        let aligned = paired(r, &checks, first, last, tries);
        *pair = slip::resolve(r, &checks, first, last, tries, aligned);
        if pair.is_none() {
            return consensus::repair(r, &checks, first, last, tries);
        }
    }
    let (fix, cost, edges, realigned) = explanation?;
    if pool.len() > 1 {
        if !realigned || edit_vote::consistency(r).is_none() || !dominates(&pool, cost, edges) {
            return None;
        }
    }
    if Some(fix.offset) == prior {
        return None;
    }
    let fixed = byte_repair::decode(&fix.bytes).ok()??;
    if peers
        .iter()
        .filter(|&&g| fixed.d.coef_block(g)[1..] == r.d.coef_block(g)[1..])
        .take(3)
        .count()
        < 3
    {
        return None;
    }
    if !edit_vote::contradiction(r) && edit_vote::consistency(r) != Some(false) {
        let before = edit_vote::boundaries(r, &full, &r.pix)?;
        let after = edges;
        if byte_evidence::score(r)? - cost < 2.
            || before.iter().zip(after).filter(|(a, b)| **a > *b).count() < 4
        {
            if first != last
                || cost > byte_evidence::score(r)? + byte_evidence::MIN_MARGIN
                || (2..5).any(|j| after[j] > before[j] + 12.)
                || pool.len() != 1
                || realigned
                || prior.is_some()
                || !two_row_sign(r, &fixed, &checks, first, &fix, tries)
            {
                return None;
            }
        }
    }
    Some(fix)
}
