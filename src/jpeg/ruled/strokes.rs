use super::{carrier, checked, means, Hold, Plane};
use crate::jpeg::{
    bit_consensus, byte_evidence,
    driver::Verified,
    edge_extension::containing_block,
    motifs,
    scan::{dct_basis, Block},
    Repairer,
};

#[derive(Clone, Copy)]
struct Range(f64, f64);
impl Range {
    const FREE: Self = Self(f64::NEG_INFINITY, f64::INFINITY);

    fn intersect(&mut self, other: Self) -> bool {
        self.0 = self.0.max(other.0);
        self.1 = self.1.min(other.1);
        self.0 <= self.1
    }

    fn add(
        &mut self,
        position: usize,
        mode: usize,
        value: f32,
        q: f32,
        background: Option<f32>,
    ) -> bool {
        let factor = f64::from(dct_basis()[8 * position + mode]);
        let target = f64::from((value - background.unwrap_or(0.)) * q);
        let radius = (f64::from(q) * 0.5 + 0.375) * if background.is_some() { 2. } else { 1. };
        let (a, b) = ((target - radius) / factor, (target + radius) / factor);
        self.intersect(Self(a.min(b), a.max(b)))
    }
}

fn axial(b: &Block) -> bool {
    (1..8).all(|v| b[v * 8 + 1..v * 8 + 8].iter().all(|&x| x == 0.))
}

fn at_row(b: &Block, q: &Block, y: usize) -> Option<Range> {
    let mut s = Range::FREE;
    (1..8)
        .all(|v| s.add(y, v, b[8 * v], q[8 * v], None))
        .then_some(s)
}

fn row(b: &Block, q: &Block) -> Option<(usize, Range)> {
    if !axial(b) || (1..8).filter(|v| b[8 * v] != 0.).count() < 4 {
        return None;
    }
    let mut result = None;
    for y in 0..8 {
        if let Some(s) = at_row(b, q, y) {
            if result.replace((y, s)).is_some() {
                return None;
            }
        }
    }
    result
}

struct Site {
    g: usize,
    k: usize,
    value: f32,
}

fn discrepancy(b: &Block, donor: &Block, stride: usize) -> Option<(usize, f32)> {
    let mut diff = (1..8).map(|v| stride * v).filter(|&k| b[k] != donor[k]);
    let k = diff.next()?;
    (diff.next().is_none() && donor[k] * b[k] > 0.).then_some((k, donor[k]))
}

struct Horizontal {
    site: Site,
    position: usize,
    strength: Range,
}
impl Horizontal {
    fn fits(&self, b: &Block, q: &Block) -> bool {
        let mut s = self.strength;
        axial(b) && (1..8).all(|v| s.add(self.position, v, b[v * 8], q[v * 8], None))
    }

    fn predict(r: &Repairer, b: &[Block], plane: &Plane, x: usize, y: usize) -> Option<Self> {
        let g = plane.g(x, y);
        let original = &b[g];
        if !axial(original)
            || (1..8).filter(|v| original[v * 8] != 0.).count() < 4
            || (0..8).any(|pos| at_row(original, &plane.q, pos).is_some())
        {
            return None;
        }
        let mut anchor: Option<usize> = None;
        let mut count = 0;
        for i in 0..plane.w {
            let j = plane.g(i, y);
            if plane.lines[i].is_some() || j / r.ns == g / r.ns {
                continue;
            }
            if !axial(&b[j]) {
                return None;
            }
            if let Some(prev) = anchor {
                if (1..8).any(|k| b[prev][8 * k] != b[j][8 * k]) {
                    return None;
                }
            }
            anchor = Some(j);
            count += 1;
        }
        if count < 4 {
            return None;
        }
        let donor = &b[anchor?];
        let (k, value) = discrepancy(original, donor, 8)?;
        let (position, range) = row(donor, &plane.q)?;

        let mut phases = [false; 8];
        let mut strength = Range::FREE;
        for i in 0..plane.h {
            let j = plane.g(x, i);
            if j / r.ns == g / r.ns {
                continue;
            }
            let Some((phase, other)) = row(&b[j], &plane.q) else {
                continue;
            };
            if phase == position {
                continue;
            }
            if !strength.intersect(other) {
                return None;
            }
            phases[phase] = true;
        }
        if phases.into_iter().filter(|&v| v).count() < 3 || !strength.intersect(range) {
            return None;
        }
        let mut old = strength;
        if old.add(position, k / 8, original[k], plane.q[k], None) {
            return None;
        }
        Some(Self {
            site: Site { g, k, value },
            position,
            strength,
        })
    }

    fn find(r: &Repairer, b: &[Block], plane: &Plane) -> Option<Self> {
        let mut result = None;
        for x in 0..(r.geo().x + 4) / 8 {
            if plane.lines.get(x).is_some_and(Option::is_some) {
                continue;
            }
            for y in 0..plane.h {
                if let Some(site) = Self::predict(r, b, plane, x, y) {
                    if result.replace(site).is_some() {
                        return None;
                    }
                }
            }
        }
        result
    }
}

fn constrain(b: &Block, flat: &Block, q: &Block, x: usize, ranges: &mut [Range; 8]) -> bool {
    (0..8).all(|v| {
        (0..8).all(|u| {
            let k = 8 * v + u;
            k == 0 || ranges[v].add(x, u, b[k], q[k], (v == 0 || u == 0).then_some(flat[k]))
        })
    })
}

struct Vertical {
    site: Site,
    x: usize,
    flat: Block,
    ranges: [Range; 8],
}
impl Vertical {
    fn fits(&self, b: &Block, q: &Block) -> bool {
        let mut ranges = self.ranges;
        constrain(b, &self.flat, q, self.x, &mut ranges)
    }
    fn predict(r: &Repairer, b: &[Block], plane: &Plane, x: usize, y: usize) -> Option<Self> {
        let mark = plane.lines[x]?;
        let g = plane.g(x, y);
        let current = &b[g];
        if current[1..8].iter().filter(|&&v| v != 0.).count() < 4
            || (1..8).filter(|v| current[v * 8] != 0.).count() < 2
        {
            return None;
        }
        let mut plain: Option<Block> = None;
        for i in 0..plane.w {
            if plane.lines[i].is_some() {
                continue;
            }
            let p = b[plane.g(i, y)];
            if !axial(&p) || plain.replace(p).is_some_and(|a| a[1..] != p[1..]) {
                return None;
            }
        }
        let flat = plain?;
        let mut support = 0;
        for i in 0..plane.w {
            if plane.lines[i].is_some() {
                continue;
            }
            for j in 0..plane.h {
                let other = &b[plane.g(i, j)];
                if j != y && axial(other) && other[1..8] == flat[1..8] {
                    support += 1;
                }
            }
        }
        if support < 3 || constrain(current, &flat, &plane.q, mark, &mut [Range::FREE; 8]) {
            return None;
        }

        let mut ranges = [Range::FREE; 8];
        let mut seen = [false; 8];
        for i in 0..plane.w {
            let Some(pos) = plane.lines[i] else {
                continue;
            };
            if i == x || pos == mark {
                continue;
            }
            let peer = &b[plane.g(i, y)];
            if !(1..8).all(|v| peer[8 * v] == current[8 * v]) {
                continue;
            }
            if !constrain(peer, &flat, &plane.q, pos, &mut ranges) {
                return None;
            }
            seen[pos] = true;
        }
        if seen.into_iter().filter(|&v| v).count() < 2 {
            return None;
        }
        let mut pick = None;
        let mut votes = 0;
        for i in 0..plane.h {
            let j = plane.g(x, i);
            if j / r.ns == g / r.ns {
                continue;
            }
            if b[j][1..8] == current[1..8] {
                return None;
            }
            if let Some(candidate) = discrepancy(current, &b[j], 1) {
                if pick.replace(candidate).is_some_and(|p| p != candidate) {
                    return None;
                }
                votes += 1;
            }
        }
        let (k, value) = pick?;
        if votes < 2 {
            return None;
        }
        let mut old = ranges[0];
        if old.add(mark, k, current[k], plane.q[k], Some(flat[k])) {
            return None;
        }
        let mut predicted = *current;
        predicted[k] = value;
        let candidate = Self {
            site: Site { g, k, value },
            x: mark,
            flat,
            ranges,
        };
        candidate.fits(&predicted, &plane.q).then_some(candidate)
    }

    fn find(r: &Repairer, b: &[Block], plane: &Plane) -> Option<Self> {
        let mut result = None;
        let height = (r.geo().y.div_ceil(2) + 4) / 8;
        for x in 0..plane.w {
            for y in 0..height {
                if let Some(site) = Self::predict(r, b, plane, x, y) {
                    if result.replace(site).is_some() {
                        return None;
                    }
                }
            }
        }
        result
    }
}

fn unique(
    r: &Repairer,
    b: &[Block],
    s: &Site,
    tries: &mut i64,
    fits: impl Fn(&Block) -> bool,
) -> Option<(usize, u8)> {
    let length = r.ac_block_stop(s.g).checked_sub(r.d.blk_pos[s.g])?;
    if !(1..=1024).contains(&length) || tries.checked_add(length)? > r.max_tries {
        return None;
    }
    let (bits, options, count) = r.aligned_ac_options(s.g, r.raw_index());
    *tries += count;
    let mut winner = None;
    for (site, block) in bits.into_iter().zip(options) {
        if !fits(&block) {
            continue;
        }
        if winner.is_some()
            || block[s.k] != s.value
            || (0..64).any(|k| k != s.k && block[k] != b[s.g][k])
        {
            return None;
        }
        let (at, bit) = site;
        if r.data[at] == 255
            || r.data[at] ^ (128 >> bit) == 255
            || containing_block(r, at, bit) != Some(s.g)
            || bit_consensus::amplitudes(r, at)? & (128 >> bit) == 0
        {
            return None;
        }
        winner = Some(site);
    }
    winner
}

pub(in crate::jpeg) fn pair(r: &mut Repairer, tries: &mut i64) -> Option<Verified> {
    let main = carrier(r, Hold::default(), *tries)?;
    let chroma = Plane::learn(r, main, Hold::default())?;
    let luma = Plane::learn(r, 0, Hold::default())?;
    if chroma.positions()
        != luma
            .positions()
            .into_iter()
            .map(|p| p / 2)
            .collect::<Vec<_>>()
    {
        return None;
    }
    let mut blocks = r.d.coef_array();
    let y = Horizontal::find(r, &blocks, &luma)?;
    let c = Vertical::find(r, &blocks, &chroma)?;
    let (a, b) = (y.site.g / r.ns, c.site.g / r.ns);
    let w = r.geo().mcux;
    if a / w == b / w || a % w == b % w {
        return None;
    }
    let hold = Hold {
        first: a,
        end: a + 1,
        prior: Some(b),
    };
    if carrier(r, hold, *tries)? != main
        || !means(r, &r.d.dc, main, hold)
        || Plane::learn(r, 0, hold)?.lines != luma.lines
        || Plane::learn(r, main, hold)?.lines != chroma.lines
    {
        return None;
    }
    r.blkpos_init();
    let first = unique(r, &blocks, &y.site, tries, |t| y.fits(t, &luma.q))?;
    let second = unique(r, &blocks, &c.site, tries, |t| c.fits(t, &chroma.q))?;
    if *tries >= r.max_tries
        || first.0 == second.0
        || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    *tries += 1;
    blocks[y.site.g][y.site.k] = y.site.value;
    blocks[c.site.g][c.site.k] = c.site.value;
    let mut bytes = r.data.as_ref().clone();
    for (at, bit) in [first, second] {
        bytes[at] ^= 128 >> bit;
    }
    if motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !checked(&fixed, main, hold)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.dc != r.d.dc
        || fixed.d.coef_array() != blocks
    {
        return None;
    }
    for i in [a, b] {
        if byte_evidence::score_range(&fixed, i, i + 1)?
            > byte_evidence::score_range(r, i, i + 1)? + byte_evidence::MIN_MARGIN / 8.
        {
            return None;
        }
    }
    Some(Verified{bytes,flips:vec![first,second],why:"two independent stroke profiles and their quantization intervals identify both amplitude errors"})
}
