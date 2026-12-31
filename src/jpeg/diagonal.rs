use super::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair,
    driver::Verified,
    edge_extension::containing_block,
    edit_vote, feasible, motifs,
    scan::{dct_basis, Block},
    Repairer,
};
use crate::numpy::mm8;

fn frequencies(p: &Block) -> Block {
    let d = dct_basis();
    mm8(&mm8(d, true, p, false), false, d, false)
}

fn horizontal(dx: usize, visible: usize, step: f32) -> Block {
    let center = (dx - 1) as f32 / 2.;
    frequencies(&std::array::from_fn(|k| {
        let base = (k % 8) * dx;
        let mean = (0..dx)
            .map(|s| (base + s).min(visible - 1) as f32)
            .sum::<f32>()
            / dx as f32;
        (mean - center) * step / dx as f32
    }))
}

#[derive(Clone, Copy, PartialEq, Debug)]
struct Line {
    count: [usize; 8],
    reversed: bool,
    slope: usize,
}

fn line(p: &Block, above: &Block, below: &Block, dx: usize) -> Option<(Line, Block)> {
    let gap = (0..8).map(|x| above[x] - below[x]).sum::<f32>() / 8.;
    if gap.abs() < 72. || (0..8).any(|x| ((above[x] - below[x]) / gap - 1.).abs() > 0.12) {
        return None;
    }
    let mut count = [0usize; 8];
    let mut interior = Vec::new();
    for y in 0..8 {
        let amount = (0..8)
            .map(|x| f64::from(p[8 * y + x]) - f64::from(below[x]))
            .sum::<f64>()
            * dx as f64
            / f64::from(gap);
        let n = amount.round().clamp(0., (8 * dx) as f64);
        if (amount - n).abs() > 0.55 {
            return None;
        }
        count[y] = n as usize;
        if n > 0. && n < (8 * dx) as f64 {
            interior.push(y);
        }
    }
    if interior.len() < 2 {
        return None;
    }
    let y = interior[0];
    let slope = count[y].checked_sub(count[y + 1])?;
    let origin = count[y] + y * slope;
    if slope == 0
        || count
            .iter()
            .enumerate()
            .any(|(i, &n)| n != origin.saturating_sub(slope * i).min(8 * dx))
    {
        return None;
    }
    let mut pick = None;
    for reversed in [false, true] {
        let model = std::array::from_fn(|i| {
            let x = i % 8;
            let j = if reversed { 7 - x } else { x };
            let w = count[i / 8].saturating_sub(j * dx).min(dx) as f32 / dx as f32;
            below[x] + w * (above[x] - below[x])
        });
        if model
            .iter()
            .zip(p)
            .any(|(a, b)| (a - b).abs() > 0.34 * gap.abs())
        {
            continue;
        }
        if pick
            .replace((
                Line {
                    count,
                    reversed,
                    slope,
                },
                frequencies(&model),
            ))
            .is_some()
        {
            return None;
        }
    }
    pick
}

struct Crossing {
    g: usize,
    shape: Line,
    spectrum: Block,
    suspect: Option<usize>,
}

fn crossing(r: &Repairer, g: usize, top: usize, bottom: usize, b: &Block) -> Option<Crossing> {
    let (shape, spectrum) = line(&r.pix[g], &r.pix[top], &r.pix[bottom], r.geo().hmax)?;
    let q = &r.qt[r.geo().blk_comp[g]];
    let mut suspect = None;
    let mut strength = 0;
    let mut residual = 0.;
    for k in 0..64 {
        let mixed = k >= 8 && k % 8 != 0;
        let mut v = b[k] * q[k];
        let t = spectrum[k];
        if mixed && t.abs() > 0.75 * q[k] && b[k] != 0. {
            strength += 1;
        }
        if mixed && v * t < 0. && t.abs() >= 0.35 * q[k] && v.abs() >= 10. {
            if b[k].abs() != 1. || suspect.replace(k).is_some() {
                return None;
            }
            v = -v;
        }
        residual += ((v - t).abs() - 0.5 * q[k] - 0.5).max(0.).powi(2);
    }
    if strength < 4 || residual > 64. {
        return None;
    }
    if let Some(k) = suspect {
        let mut fixed = *b;
        fixed[k] = -fixed[k];
        let pixels = super::scan::idct_block(&fixed, q);
        if line(&pixels, &r.pix[top], &r.pix[bottom], r.geo().hmax)?.0 != shape {
            return None;
        }
    }
    Some(Crossing {
        g,
        shape,
        spectrum,
        suspect,
    })
}

struct Field<'a> {
    r: &'a Repairer,
    b: Vec<Block>,
    held: usize,
    displaced: Option<usize>,
}
impl Field<'_> {
    fn free(&self, m: usize) -> bool {
        m / self.r.d.hdr().ri != self.held
    }
    fn anchor(&self, g: usize, up: bool) -> Option<usize> {
        let r = self.r;
        let width = r.geo().mcux;
        let row = g / r.ns / width;
        let mut first: Option<usize> = None;
        for d in 1..r.geo().mcuy {
            let y = if up { row.checked_sub(d)? } else { row + d };
            if y >= r.geo().y / 8 {
                break;
            }
            let k = g % (r.ns * width) + y * r.ns * width;
            if !self.free(k / r.ns)
                || self.displaced == Some(k / r.ns / r.d.hdr().ri)
                || self.b[k][8..].iter().any(|&v| v != 0.)
            {
                continue;
            }
            if first.is_some_and(|j| self.b[j] == self.b[k]) {
                return first;
            }
            first = Some(k);
        }
        None
    }

    fn crossings(&self, si: usize) -> Vec<Crossing> {
        let r = self.r;
        let slot = r.ns - 3 + si;
        let mut result = Vec::new();
        for m in 0..r.d.n {
            let g = m * r.ns + slot;
            if !self.free(m)
                || m / r.geo().mcux >= r.geo().y / 8
                || self.b[g][8..].iter().filter(|&&v| v != 0.).take(6).count() < 6
            {
                continue;
            }
            let (Some(a), Some(b)) = (self.anchor(g, true), self.anchor(g, false)) else {
                continue;
            };
            if let Some(t) = crossing(r, g, a, b, &self.b[g]) {
                result.push(t);
            }
        }
        result
    }

    fn confirms(&self, t: &Crossing, peer: &Crossing) -> bool {
        let r = self.r;
        let (a, b) = (t.g / r.ns, peer.g / r.ns);
        let geo = r.geo();
        let (x, y) = (a % geo.mcux, a / geo.mcux);
        let (u, v) = (b % geo.mcux, b / geo.mcux);
        if t.shape != peer.shape
            || x == u
            || y == v
            || !self.free(b)
            || a / r.d.hdr().ri == b / r.d.hdr().ri
            || x.abs_diff(u) * geo.hmax != y.abs_diff(v) * t.shape.slope
            || ((x < u) == (y < v)) != t.shape.reversed
        {
            return false;
        }
        let mut distance = 0.;
        for k in 1..64 {
            if Some(k) == t.suspect {
                continue;
            }
            distance += (self.b[t.g][k] - self.b[peer.g][k]).abs();
            if distance > 6. {
                return false;
            }
        }
        true
    }

    fn edge(&self, m: usize, si: usize) -> Option<Block> {
        let r = self.r;
        let geo = r.geo();
        let n = geo.x.div_ceil(geo.hmax) % 8;
        if !(3..=6).contains(&n) || m % geo.mcux + 1 != geo.mcux || m / geo.mcux >= geo.y / 8 {
            return None;
        }
        let g = m * r.ns + r.ns - 3 + si;
        let a = &self.b[g];
        if a[8..].iter().filter(|&&v| v != 0.).count() != 1 {
            return None;
        }
        let mut votes = 0;
        let mut pick = None;
        for row in 0..geo.y / 8 {
            let other = row * geo.mcux + m % geo.mcux;
            if m == other || !self.free(other) {
                continue;
            }
            let j = other * r.ns + g % r.ns;
            if (0..3 * r.ns).any(|k| {
                let (s, d) = (m * r.ns + k - 2 * r.ns, other * r.ns + k - 2 * r.ns);
                s != g && (self.b[s] != self.b[d] || !self.free(s / r.ns) || !self.free(d / r.ns))
            }) {
                continue;
            }
            if self.b[j] == *a {
                return None;
            }
            if pick.replace(self.b[j]).is_some_and(|p| p != self.b[j]) {
                return None;
            }
            votes += 1;
        }
        let b = pick?;
        if votes < 2 || b[0] != a[0] || b[8..].iter().any(|&v| v != 0.) {
            return None;
        }
        let mut changed = (1..64).filter(|&k| b[k] != a[k]);
        let (i, j) = (changed.next()?, changed.next()?);
        if i >= 8 || j < 8 || changed.next().is_some() || a[i] != 0. || b[i] != a[j] {
            return None;
        }
        let left = |k: usize| &self.b[g - k * r.ns];
        let step = (left(1)[0] - left(3)[0]) / 2.;
        let q = &r.qt[si];
        if !self.free(m - 3)
            || step.abs() < 8.
            || (left(2)[0] + step - left(1)[0]).abs() > 1.
            || (1..=3).any(|d| left(d)[2..].iter().any(|&v| v != 0.))
        {
            return None;
        }
        let slope = step * q[0] / 64.;
        let full = horizontal(geo.hmax, 8 * geo.hmax, slope);
        let edge = horizontal(geo.hmax, geo.x % (8 * geo.hmax), slope);
        if (1..=3).any(|d| (left(d)[1] * q[1] - full[1]).abs() > 0.5 * q[1] + 1.)
            || (1..8).any(|k| (b[k] * q[k] - edge[k]).abs() > 0.5 * q[k] + 1.)
            || (edge[i] - a[i] * q[i]).abs() <= q[i] * 0.5 + 1.
        {
            return None;
        }
        Some(b)
    }
}

fn displaced(
    field: &Field<'_>,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    let r = field.r;
    let geo = r.geo();
    let ri = r.d.hdr().ri;
    if geo.hv[0] != (2, 1) || r.d.buf.len() > 8192 || *tries >= r.max_tries {
        return None;
    }
    let mut failure = None;
    let mut impossible = 0;
    for m in 0..r.d.n {
        if m % geo.mcux >= geo.x / 16 || m / geo.mcux >= geo.y / 8 {
            continue;
        }
        if (1..3).any(|s| {
            let mean = r.d.dc[m * r.ns + r.ns - 3 + s] as f32 * r.qdc[s];
            (mean + 0.5).abs() > 127.5 + 0.5 * r.qdc[s] + 0.25 / 8.
        }) {
            if !field.free(m) || failure.is_some_and(|j: usize| m / ri != j / ri) {
                return None;
            }
            failure.get_or_insert(m);
            impossible += 1;
        }
    }
    let first = failure?;
    if impossible < 2 || !edit_vote::eligible(r) {
        return None;
    }
    let prev = containing_block(r, prior.0, prior.1)?;
    if r.d.u_of(prior.0) * 8 + i64::from(prior.1) >= r.dc_amplitude(prev).0 as i64
        || bit_consensus::amplitudes(r, prior.0)? & (128 >> prior.1) == 0
    {
        return None;
    }
    let m = prev / r.ns;
    let tile = |i: usize| &field.b[i * r.ns..(i + 1) * r.ns];
    let mut witnesses = Vec::new();
    for i in (m % geo.mcux..geo.y / 8 * geo.mcux).step_by(geo.mcux) {
        if field.free(i)
            && i / ri != first / ri
            && tile(i) == tile(m)
            && !witnesses.contains(&(i / ri))
        {
            witnesses.push(i / ri);
        }
    }
    if witnesses.len() < 2 {
        return None;
    }
    let input = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    if !byte_repair::complete(&input) || input.d.blk_pos != r.d.blk_pos || input.d.ac != r.d.ac {
        return None;
    }
    compare_codes(field, first, tries)
}

struct Alternative {
    at: usize,
    bit: u8,
    score: f64,
    blocks: Vec<Block>,
}

fn compare_codes(field: &Field<'_>, first: usize, tries: &mut i64) -> Option<Correction> {
    use super::repair::Status;
    let r = field.r;
    let region = first / r.d.hdr().ri;
    let iv = &r.d.iv[region];
    let start = iv.m0 as usize * r.ns;
    let end = iv.m1 as usize * r.ns;
    let octets = iv.ub as usize..iv.ue as usize;
    if octets.len() > 1024
        || end - start > 128
        || motifs::encode(r, &field.b)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    let mut scan = Repairer::from_shared(r.data.as_ref().clone(), r.sh.clone(), false);
    scan.blkpos_init();
    let mut trial = None;
    let mut work = 1usize << 19;
    let mut checks = 128usize.min((32 << 20) / (r.data.len() + r.pix.len() * 256));
    let mut candidates = Vec::new();
    let mut winner = None;
    for i in octets {
        let at = r.d.start + *r.raw_index().get(i)?;
        let amp = bit_consensus::amplitudes(r, at)?;
        for bit in 0..8 {
            let mask = 128 >> bit;
            if amp & mask != 0 && r.data[at] != 255 && r.data[at] ^ mask != 255 {
                continue;
            }
            if *tries >= r.max_tries {
                return None;
            }
            *tries += 1;
            let c = scan.trial_flip(&mut trial, at, bit, (iv.m0, iv.m1));
            work = work.checked_sub(1 + c.nrec() + c.rec.ra.len())?;
            if c.status == Status::Pending || (c.status == Status::Valid && c.shift != 0) {
                return None;
            }
            if c.status != Status::Valid {
                continue;
            }
            let a = usize::try_from(c.g0?).ok()?;
            let z = a + c.nrec();
            if a < start || z > end {
                return None;
            }
            let mut invalid = false;
            for j in first * r.ns..end {
                let s = r.geo().blk_comp[j];
                let dc = if j < a {
                    r.d.dc[j]
                } else if j < z {
                    c.rec.rd[j - a]
                } else {
                    r.d.dc[j] + c.delta.as_ref()?[s]
                };
                let q = r.qdc[s];
                if (dc as f32 * q + 0.5).abs() > 127.5 + 0.5 * q + 0.25 / 8. {
                    invalid = true;
                    break;
                }
            }
            if invalid {
                continue;
            }
            checks = checks.checked_sub(1)?;
            let mut bytes = r.data.as_ref().clone();
            bytes[at] ^= mask;
            let fixed = Repairer::from_shared(bytes, r.sh.clone(), false);
            if !byte_repair::complete(&fixed)
                || !edit_vote::consistency(&fixed)?
                || fixed.first_conflict().is_some()
                || edit_vote::contradiction(&fixed)
                || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
            {
                continue;
            }
            let blocks = fixed.d.coef_array();
            if motifs::encode(&fixed, &blocks)?.as_slice() != fixed.data.as_slice() {
                return None;
            }
            let Some(score) = byte_evidence::score(&fixed) else {
                continue;
            };
            if candidates.len() >= 16 {
                return None;
            }
            if let Some((g, spectrum)) = explains(field, &fixed, first, at, bit) {
                if winner.replace((candidates.len(), g, spectrum)).is_some() {
                    return None;
                }
            }
            candidates.push(Alternative {
                at,
                bit,
                score,
                blocks: blocks[start..end].to_vec(),
            });
        }
    }
    let (index, g, spectrum) = winner?;
    let q = &r.qt[r.geo().blk_comp[g]];
    if !dominates(&candidates, index, g - start, &spectrum, q) {
        return None;
    }
    let Alternative { at, bit, .. } = candidates[index];
    let mut bytes = r.data.as_ref().clone();
    bytes[at] ^= 128 >> bit;
    Some(Correction {
        bytes,
        offset: at,
        bit,
    })
}

fn dominates(
    choices: &[Alternative],
    index: usize,
    local: usize,
    spectrum: &Block,
    q: &Block,
) -> bool {
    let loss = |c: &Alternative| {
        (0..64)
            .map(|k| {
                ((c.blocks[local][k] * q[k] - spectrum[k]).abs() - 0.5 * q[k] - 0.5)
                    .max(0.)
                    .powi(2)
            })
            .sum::<f32>()
    };
    let selected = &choices[index];
    let residual = loss(selected);
    residual <= 64.
        && choices
            .iter()
            .enumerate()
            .all(|(i, c)| i == index || (c.score > selected.score && loss(c) > residual + 64.))
}

fn explains(
    field: &Field<'_>,
    fixed: &Repairer,
    first: usize,
    at: usize,
    bit: u8,
) -> Option<(usize, Block)> {
    let r = field.r;
    let geo = r.geo();
    let ri = r.d.hdr().ri;
    let g = containing_block(r, at, bit)?;
    if g / r.ns / ri != first / ri
        || g / r.ns >= first
        || geo.blk_comp[g] == 0
        || r.data[at] == 255
        || fixed.data[at] == 255
        || r.d.u_of(at) * 8 + i64::from(bit) < r.dc_amplitude(g).0 as i64
        || bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0
        || bit_consensus::amplitudes(fixed, at)? & (128 >> bit) != 0
    {
        return None;
    }
    if fixed.d.blk_pos[..=g] != r.d.blk_pos[..=g] || fixed.d.blk_pos == r.d.blk_pos {
        return None;
    }
    let corrected = Field {
        r: fixed,
        b: fixed.d.coef_array(),
        held: field.held,
        displaced: Some(first / ri),
    };
    let crossings = corrected.crossings(geo.blk_comp[g]);
    let t = crossings.iter().find(|t| t.g == g)?;
    let changed: Vec<_> = (0..64)
        .filter(|&k| corrected.b[g][k] != field.b[g][k])
        .collect();
    if t.suspect.is_some() || changed.len() < 3 || changed.iter().any(|&k| k < 8 || k % 8 == 0) {
        return None;
    }
    let mut supported = false;
    for peer in &crossings {
        if !corrected.confirms(t, peer) {
            continue;
        }
        if peer.suspect.is_some()
            || changed.iter().any(|&k| {
                let v = corrected.b[g][k];
                v != corrected.b[peer.g][k] || v * t.spectrum[k] <= 0.
            })
        {
            return None;
        }
        supported = true;
    }
    supported.then_some((g, t.spectrum))
}

pub(super) fn second(
    r: &Repairer,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || *tries >= r.max_tries
        || r.data.len() != original.len()
        || r.data.len() > 512 << 10
        || r.d.buf.len() > 16384
        || r.d.n > 256
        || geo.mcux < 4
        || geo.mcuy < 6
        || r.d.hdr().ri == 0
        || r.d.iv.len() < 4
        || geo.ncomp != 3
        || !matches!(geo.hv[0], (1, 1) | (2, 1))
        || geo.hv[1..] != [(1, 1), (1, 1)]
        || !r.d.hdr().allow_ycbcr
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !r.d.hdr().comps.iter().map(|s| s.id).eq([1, 2, 3])
    {
        return None;
    }
    let (at, bit) = prior;
    let held = containing_block(r, at, bit)? / r.ns / r.d.hdr().ri;
    if original[at] == 255
        || r.data[at] == 255
        || original[at] ^ r.data[at] != 128 >> bit
        || original[..at] != r.data[..at]
        || original[at + 1..] != r.data[at + 1..]
    {
        return None;
    }
    let mut field = Field {
        r,
        b: r.d.coef_array(),
        held,
        displaced: None,
    };
    let mut winner = None;
    for si in 1..=2 {
        let crossings = field.crossings(si);
        for t in &crossings {
            let Some(k) = t.suspect else {
                continue;
            };
            let b = field.b[t.g];
            let mut donors = 0;
            for peer in &crossings {
                if !field.confirms(t, peer) {
                    continue;
                }
                if peer.suspect.is_some()
                    || field.b[peer.g][k] != -b[k]
                    || t.spectrum[k] * peer.spectrum[k] <= 0.
                {
                    return None;
                }
                donors += 1;
            }
            if donors > 0 {
                let mut expected = b;
                expected[k] = -b[k];
                if winner.replace((t.g, expected, true)).is_some() {
                    return None;
                }
            }
        }
        for m in (geo.mcux - 1..r.d.n).step_by(geo.mcux) {
            if !field.free(m) {
                continue;
            }
            if let Some(expected) = field.edge(m, si) {
                if winner
                    .replace((m * r.ns + r.ns - 3 + si, expected, false))
                    .is_some()
                {
                    return None;
                }
            }
        }
    }
    let code = displaced(&field, original, prior, tries);
    if winner.is_none() {
        return code;
    }
    if code.is_some() || *tries >= r.max_tries {
        return None;
    }
    let (g, expected, sign) = winner?;
    *tries += 1;
    if motifs::encode(r, &field.b)?.as_slice() != r.data.as_slice() {
        return None;
    }
    field.b[g] = expected;
    let bytes = motifs::encode(r, &field.b)?;
    if bytes.len() != r.data.len() {
        return None;
    }
    let mut changes = bytes
        .iter()
        .zip(r.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let (offset, (&x, &y)) = changes.next()?;
    let mask = x ^ y;
    let bit = mask.leading_zeros() as u8;
    if changes.next().is_some()
        || x == 255
        || y == 255
        || !mask.is_power_of_two()
        || containing_block(r, offset, bit) != Some(g)
        || (bit_consensus::amplitudes(r, offset)? & mask != 0) != sign
    {
        return None;
    }
    let q = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !byte_repair::complete(&q)
        || q.d.blk_pos != r.d.blk_pos
        || q.d.coef_array() != field.b
        || q.first_conflict().is_some()
        || edit_vote::contradiction(&q)
        || edit_vote::consistency(&q) == Some(false)
        || (bit_consensus::amplitudes(&q, offset)? & mask != 0) != sign
        || byte_evidence::score(&q).is_none()
    {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}

fn ramp(r: &Repairer, b: &[Block]) -> Option<usize> {
    let geo = r.geo();
    let (w, h) = (geo.x / 16, geo.y / 8);
    if w < 4 {
        return None;
    }
    let mut answer = None;
    for si in 1..3 {
        let q = &r.qt[si];
        for y in 0..h {
            for x in 0..=w - 4 {
                let start = (y * geo.mcux + x) * r.ns;
                let indices: [usize; 4] = std::array::from_fn(|i| start + i * r.ns + r.ns - 3 + si);
                let slope = (b[indices[3]][0] - b[indices[0]][0]) / 3.;
                if slope.abs() < 2.
                    || indices.iter().enumerate().any(|(i, &j)| {
                        (b[j][0] - b[indices[0]][0] - slope * i as f32).abs() > 1.
                            || b[j][1].abs() != 1.
                            || b[j][2..].iter().any(|&v| v != 0.)
                    })
                {
                    continue;
                }
                let expected = horizontal(2, 16, slope * q[0] / 64.)[1] / q[1];
                if (expected.abs() - 1.).abs() > 0.35 {
                    continue;
                }
                let mut bad = indices.into_iter().filter(|&j| b[j][1] * expected < 0.);
                let Some(g) = bad.next() else {
                    continue;
                };
                if bad.next().is_some() {
                    continue;
                }
                let mut copies = 0;
                for row in 0..h {
                    if row == y {
                        continue;
                    }
                    let other = (row * geo.mcux + x) * r.ns;
                    if !(0..4 * r.ns).all(|s| start + s == g || b[start + s] == b[other + s]) {
                        continue;
                    }
                    let mut required = b[g];
                    required[1] *= -1.;
                    if b[other + g - start] != required {
                        return None;
                    }
                    copies += 1;
                }
                if copies >= 3 && answer.replace(g).is_some_and(|other| other != g) {
                    return None;
                }
            }
        }
    }
    answer
}

fn supports_luma(
    shape: Line,
    slot: usize,
    upper: &Block,
    lower: &Block,
    q: &Block,
    old: &Block,
    new: &Block,
) -> bool {
    let predicted = frequencies(&std::array::from_fn(|p| {
        let col = slot * 8 + p % 8;
        let j = if shape.reversed { 15 - col } else { col };
        if j < shape.count[p / 8] {
            upper[p % 8]
        } else {
            lower[p % 8]
        }
    }));
    let cost = |b: &Block| {
        (0..64)
            .map(|k| {
                ((b[k] * q[k] - predicted[k]).abs() - q[k] * 0.5 - 0.5)
                    .max(0.)
                    .powi(2)
            })
            .sum::<f32>()
    };
    cost(new) <= 9. && cost(old) >= 36.
}

fn translated(field: &Field<'_>, si: usize) -> Option<(usize, Block)> {
    let r = field.r;
    let geo = r.geo();
    let crossings = field.crossings(si);
    let mut winner = None;
    for t in &crossings {
        if t.suspect.is_some() {
            continue;
        }
        let m = t.g / r.ns;
        let y = m / geo.mcux;
        for peer in &crossings {
            if !field.confirms(t, peer) || peer.suspect.is_some() {
                continue;
            }
            let other = peer.g / r.ns / geo.mcux;
            if y.abs_diff(other) < 2 {
                continue;
            }
            let dy = if other > y { 1isize } else { -1 };
            let dx = dy * (if t.shape.reversed { 1 } else { -1 }) * t.shape.slope as isize;
            for slot in 0..2 {
                let x = m % geo.mcux * 2 + slot;
                if x >= geo.x / 8 {
                    continue;
                }
                let g = m * r.ns + slot;
                let witness = |i: isize| {
                    let u = x.checked_add_signed(i * dx)?;
                    let v = y.checked_add_signed(i * dy)?;
                    let j = v * geo.mcux + u / 2;
                    (u < geo.x / 8
                        && v < geo.y / 8
                        && field.free(j)
                        && j / r.d.hdr().ri != m / r.d.hdr().ri)
                        .then_some(j * r.ns + u % 2)
                };
                let (Some(a), Some(b)) = (witness(1), witness(2)) else {
                    continue;
                };
                let original = field.b[g];
                let mut expected = field.b[a];
                if expected[1..] != field.b[b][1..]
                    || (original[0] + field.b[b][0] - 2. * expected[0]).abs() > 1.
                    || expected[1..].iter().filter(|&&v| v != 0.).count() < 6
                    || (1..64).filter(|&k| original[k] != expected[k]).count() < 3
                {
                    continue;
                }
                expected[0] = original[0];
                let (Some(up), Some(down)) = (field.anchor(g, true), field.anchor(g, false)) else {
                    continue;
                };
                if !supports_luma(
                    t.shape,
                    slot,
                    &r.pix[up],
                    &r.pix[down],
                    &r.qt[0],
                    &original,
                    &expected,
                ) {
                    continue;
                }
                if winner
                    .replace((g, expected))
                    .is_some_and(|old| old != (g, expected))
                {
                    return None;
                }
            }
        }
    }
    winner
}

pub(super) fn pair(r: &Repairer, tries: &mut i64) -> Option<Verified> {
    let geo = r.geo();
    let hdr = r.d.hdr();
    if !byte_repair::complete(r)
        || *tries >= r.max_tries
        || geo.hv != [(2, 1), (1, 1), (1, 1)]
        || r.ns != 4
        || geo.mcux < 4
        || geo.mcuy < 6
        || r.d.n > 256
        || r.data.len() > 512 << 10
        || r.d.buf.len() > 16384
        || hdr.ri == 0
        || r.d.iv.len() < 4
        || !hdr.allow_ycbcr
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|c| c.id).eq([1, 2, 3])
    {
        return None;
    }
    let blocks = r.d.coef_array();
    let sign = ramp(r, &blocks)?;
    if edit_vote::consistency(r) != Some(true)
        || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    let mut field = Field {
        r,
        b: blocks,
        held: sign / r.ns / hdr.ri,
        displaced: None,
    };
    let (code, expected) = translated(&field, geo.blk_comp[sign])?;
    field.b[code] = expected;
    if ramp(r, &field.b) != Some(sign) {
        return None;
    }
    field.b[sign][1] *= -1.;
    let bytes = motifs::encode(r, &field.b)?;
    if bytes.len() != r.data.len() {
        return None;
    }
    let mut flips = Vec::new();
    let mut seen = [false; 2];
    for (at, (&a, &b)) in bytes.iter().zip(r.data.iter()).enumerate() {
        if a == b {
            continue;
        }
        let mask = a ^ b;
        if flips.len() >= 2 || !mask.is_power_of_two() || a == 255 || b == 255 {
            return None;
        }
        let bit = mask.leading_zeros() as u8;
        let amplitude = bit_consensus::amplitudes(r, at)? & mask != 0;
        let g = containing_block(r, at, bit)?;
        if g != if amplitude { sign } else { code }
            || std::mem::replace(&mut seen[amplitude as usize], true)
            || r.d.u_of(at) * 8 + i64::from(bit) < r.dc_amplitude(g).0 as i64
        {
            return None;
        }
        flips.push((at, bit));
    }
    if flips.len() != 2 {
        return None;
    }
    *tries += 1;
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.dc != r.d.dc
        || fixed.d.coef_array() != field.b
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) != Some(true)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    for &(at, bit) in &flips {
        let g = containing_block(&fixed, at, bit)?;
        let m = g / r.ns;
        if (bit_consensus::amplitudes(&fixed, at)? & (128 >> bit) != 0) != (g == sign)
            || byte_evidence::score_range(&fixed, m, m + 1)?
                >= byte_evidence::score_range(r, m, m + 1)?
        {
            return None;
        }
    }
    Some(Verified {
        bytes,
        flips,
        why: "a translated color boundary and a repeated ramp confirm two separate AC errors",
    })
}
