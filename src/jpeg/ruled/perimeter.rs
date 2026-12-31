use super::*;
use crate::jpeg::edge_extension::Side;

fn dummy(left: &Block, right: &Block) -> bool {
    right[0] == left[0] && right[1..].iter().all(|&v| v == 0.)
}

fn excessive(b: &Block, q: &Block) -> bool {
    (1..64)
        .map(|k| ((b[k].abs() - 0.5) * q[k] - 0.375).max(0.).powi(2))
        .sum::<f32>()
        > 1024. * 1024.
}

pub(super) fn separate_faults(r: &Repairer, main: usize) -> bool {
    let geo = r.geo();
    if !(1..=8).contains(&(geo.x % 16)) || geo.y % 16 < 9 {
        return false;
    }
    let slot = 3 + main;
    let mut edge = None;
    for y in 0..geo.y / 16 {
        let m = (y + 1) * geo.mcux - 1;
        if excessive(&r.d.coef_block(m * r.ns + slot), &r.qt[main]) && edge.replace(m).is_some() {
            return false;
        }
    }
    let (Some(m), Some(g)) = (edge, r.first_conflict()) else {
        return false;
    };
    g % r.ns == slot
        && g / r.ns + 1 < m
        && (g / r.ns) % geo.mcux < geo.x / 16
        && spike(&r.d.coef_block(g), &r.qt[main])
}

fn spike(b: &Block, q: &Block) -> bool {
    (1..64).any(|k| (b[k].abs() - 0.5) * q[k] > 256.)
}

fn continuation(r: &Repairer, edge: usize, end: usize, before: &[Block], after: &[Block]) -> bool {
    let geo = r.geo();
    let q = r.qdc[0];
    let impossible = |dc: f32| (dc * q + 0.5).abs() > 127.5 + 0.5 * q + 0.25 / 8.;
    for m in edge + 1..end.div_ceil(r.ns) {
        let start = m * r.ns;
        if (start..start + r.ns).all(|g| before[g][1..] == after[g][1..]) {
            continue;
        }
        if m / geo.mcux < geo.y / 16
            || !(start..start + 4).any(|g| {
                geo.blk_bx[g] * 8 < geo.x
                    && geo.blk_by[g] * 8 < geo.y
                    && impossible(before[g][0])
                    && !impossible(after[g][0])
            })
        {
            return false;
        }
    }
    true
}

struct Border {
    x: Option<Side>,
    y: Option<Side>,
}

impl Border {
    fn new(r: &Repairer) -> Self {
        Self {
            x: Side::new(r.geo().x, 1, false, &r.qt[0]),
            y: Side::new(r.geo().y, 1, true, &r.qt[0]),
        }
    }

    fn agrees(&self, r: &Repairer, g: usize, b: &Block) -> bool {
        [&self.x, &self.y]
            .into_iter()
            .flatten()
            .all(|side| !side.covers(r, g) || side.excess(b) <= 1e-5)
    }

    fn clear(&self, r: &Repairer, blocks: &[Block]) -> bool {
        let geo = r.geo();
        for m in 0..r.d.n {
            let start = m * r.ns;
            if m % geo.mcux + 1 == geo.mcux {
                for j in [start + 1, start + 3] {
                    if !dummy(&blocks[j - 1], &blocks[j]) {
                        return false;
                    }
                }
            }
            for j in start..start + 4 {
                if geo.blk_bx[j] * 8 < geo.x && !self.agrees(r, j, &blocks[j]) {
                    return false;
                }
            }
        }
        true
    }
}

fn interior(
    r: &Repairer,
    main: usize,
    old: &[Block],
    edge: usize,
    tries: &mut i64,
) -> Result<Option<(Flip, Block, usize)>, SignVeto> {
    let geo = r.geo();
    let mut spikes = (0..edge.saturating_sub(1)).filter(|&m| {
        if m % geo.mcux >= geo.x / 16 {
            return false;
        }
        let b = &old[m * r.ns + 3 + main];
        spike(b, &r.qt[main])
    });
    let Some(m) = spikes.next() else {
        return Ok(None);
    };
    if spikes.next().is_some() {
        return Ok(None);
    }
    let g = m * r.ns + 3 + main;
    let hold = Hold {
        first: m,
        end: m + 1,
        prior: None,
    };
    let Some(profile) = Profile::new(r, old, main, hold) else {
        return Ok(None);
    };
    let Some(goal) = profile.goals[g].as_ref() else {
        return Ok(None);
    };
    if loss(&old[g], goal) < 64. {
        return Ok(None);
    }
    let bits = r.ac_block_stop(g) - r.d.blk_pos[g];
    if !(1..=1024).contains(&bits) || bits > r.max_tries - *tries {
        return Err(SignVeto::Limit);
    }
    let (sites, blocks, used) = r.aligned_ac_options(g, r.raw_index());
    *tries += used;
    if *tries > r.max_tries {
        return Err(SignVeto::Limit);
    }
    let mut found = None;
    for (site, b) in sites.into_iter().zip(blocks) {
        let (at, bit) = site;
        if b[0] != old[g][0]
            || loss(&b, goal) > 3.5
            || r.data[at] == 255
            || r.data[at] ^ (128 >> bit) == 255
            || b[1..]
                .iter()
                .zip(&old[g][1..])
                .filter(|(a, b)| a != b)
                .count()
                < 8
        {
            continue;
        }
        if found.replace((site, b, g)).is_some() {
            return Err(SignVeto::Conflict);
        }
    }
    Ok(found)
}

fn code(r: &Repairer, (at, bit): Flip) -> bool {
    let Some(g) = containing_block(r, at, bit) else {
        return false;
    };
    let p = r.d.u_of(at) * 8 + i64::from(bit);
    p >= r.dc_amplitude(g).0 as i64
        && p < r.ac_block_stop(g)
        && bit_consensus::amplitudes(r, at).is_some_and(|v| v & (128 >> bit) == 0)
}

fn downstream(r: &Repairer, other: &Repairer, prior: Flip, m: usize) -> bool {
    let start = m * r.ns;
    let previous = start - r.ns;
    owner(r, prior) == Some(m)
        && owner(other, prior) == Some(m)
        && code(r, prior)
        && code(other, prior)
        && r.first_conflict().is_some_and(|g| g / r.ns == m)
        && r.d.blk_pos[previous..=start] == other.d.blk_pos[previous..=start]
        && (previous..start).all(|g| r.d.coef_block(g) == other.d.coef_block(g))
        && [r, other].iter().all(|q| {
            [start + 1, start + 3]
                .iter()
                .all(|&g| !dummy(&q.d.coef_block(g - 1), &q.d.coef_block(g)))
        })
}

fn harmonics(b: &Block, goal: &Block, peers: &[&Block]) -> bool {
    if peers.len() < 4 || loss(b, goal) > 0. || b[1..8].iter().filter(|&&v| v != 0.).count() < 3 {
        return false;
    }
    let mut unanimous = false;
    for k in 1..8 {
        let votes = peers.iter().filter(|p| p[k] == b[k]).count();
        if votes < 2 {
            return false;
        }
        unanimous |= k >= 4 && b[k] != 0. && votes == peers.len();
    }
    unanimous
}

fn onset(r: &Repairer, profile: &Profile, old: &[Block], g: usize, b: &Block) -> bool {
    let geo = r.geo();
    let x = geo.blk_bx[g];
    let p = &profile.luma;
    if geo.blk_comp[g] != 0 || p.lines[x].is_none() {
        return false;
    }
    let peers: Vec<_> = (0..p.h)
        .map(|y| p.g(x, y))
        .filter(|&i| i / r.ns != g / r.ns)
        .map(|i| &old[i])
        .collect();
    profile.goals[g].is_some_and(|goal| harmonics(b, &goal, &peers))
}

struct Plain {
    index: usize,
    expected: [Block; 2],
}

fn corroborated(
    expected: &[Block; 2],
    marked: &[(usize, &[Block])],
    main: usize,
    q: &Block,
) -> bool {
    let quiet = 2 - main;
    if marked.len() < 3
        || marked
            .iter()
            .filter(|(_, b)| b[quiet][8..] == expected[quiet][8..])
            .count()
            < 2
    {
        return false;
    }
    let basis = dct_basis();
    let radius = |k: usize| 0.5 * q[k] + 0.375 + 4.;
    let mut strong = 0;
    for v in 1..8 {
        let k = 8 * v;
        let (mut lo, mut hi) = (f32::NEG_INFINITY, f32::INFINITY);
        for &(pos, channels) in marked {
            let b = &channels[main - 1];
            let (mut low, mut high) = (f32::NEG_INFINITY, f32::INFINITY);
            for u in 1..8 {
                let d = basis[pos * 8 + u];
                let p = k + u;
                let center = b[p] * q[p] / d;
                let half = radius(p) / d.abs();
                low = low.max(center - half);
                high = high.min(center + half);
            }
            if low > high {
                return false;
            }
            lo = lo.max(b[k] * q[k] - radius(k) - basis[0] * high);
            hi = hi.min(b[k] * q[k] + radius(k) - basis[0] * low);
        }
        let observed = expected[main - 1][k] * q[k];
        if lo > hi || observed + radius(k) < lo || observed - radius(k) > hi {
            return false;
        }
        strong += usize::from((lo > 0. && observed > 0.) || (hi < 0. && observed < 0.));
    }
    strong >= 2
}

impl Plain {
    fn infer(r: &Repairer, old: &[Block], m: usize, inner: usize, main: usize) -> Option<Self> {
        let omit = Hold {
            first: inner / r.ns,
            end: inner / r.ns + 1,
            prior: None,
        };
        let field = Plane::learn(r, main, omit)?;
        let x = r.geo().mcux - 1;
        let y = m / r.geo().mcux;
        let index = m * r.ns + 4;
        let mut expected = [[0.; 64]; 2];
        let mut plain = 0;
        for (channel, target) in expected.iter_mut().enumerate() {
            let slot = 4 + channel;
            let mut vertical = None;
            for col in 0..field.w {
                let j = y * r.geo().mcux + col;
                if field.lines[col].is_some() || omit.skips(j) {
                    continue;
                }
                plain += usize::from(channel == 0);
                let anchor = &old[j * r.ns + slot];
                if (8..64).any(|k| k % 8 != 0 && anchor[k] != 0.) {
                    return None;
                }
                if vertical
                    .replace(&anchor[8..])
                    .is_some_and(|v| v != &anchor[8..])
                {
                    return None;
                }
            }
            target[8..].copy_from_slice(vertical?);
            let mut horizontal = None;
            let mut count = 0;
            for row in 0..y {
                let other = &old[(row * r.geo().mcux + x) * r.ns + slot];
                if (8..64).any(|k| k % 8 != 0 && other[k] != 0.) {
                    continue;
                }
                if horizontal
                    .replace(&other[1..8])
                    .is_some_and(|v| v != &other[1..8])
                {
                    return None;
                }
                count += 1;
            }
            if count < 2 {
                return None;
            }
            target[1..8].copy_from_slice(horizontal?);
            target[0] = old[index + channel][0];
        }
        let quiet = 2 - main;
        if expected[quiet] != old[index + quiet]
            || expected[main - 1][8..].iter().filter(|&&v| v != 0.).count() < 2
        {
            return None;
        }
        if plain == 1 {
            let mut marked = Vec::new();
            for (col, &line) in field.lines.iter().enumerate() {
                let Some(pos) = line else {
                    continue;
                };
                let j = y * r.geo().mcux + col;
                if omit.skips(j) {
                    continue;
                }
                let k = j * r.ns + 4;
                marked.push((pos, &old[k..k + 2]));
            }
            if !corroborated(&expected, &marked, main, &field.q) {
                return None;
            }
        }
        Some(Self { index, expected })
    }

    fn agrees(&self, blocks: &[Block]) -> bool {
        blocks[self.index..self.index + 2] == self.expected
    }
}

pub(super) fn pair(
    r: &mut Repairer,
    main: usize,
    incumbent: Option<(&Repairer, Flip)>,
    tries: &mut i64,
) -> SignResult {
    let geo = r.geo();
    if !(1..=8).contains(&(geo.x % 16)) || geo.y % 16 < 9 || r.d.buf.len() > 16384 {
        return Ok(None);
    }
    let width = geo.mcux;
    let n = r.ns;
    let old = r.d.coef_array();
    let mut pivot = None;
    for y in 0..geo.y / 16 {
        let m = (y + 1) * width - 1;
        let lo = m * n;
        let missing = [lo + 1, lo + 3]
            .into_iter()
            .filter(|&j| !dummy(&old[j - 1], &old[j]))
            .count();
        let impossible = excessive(&old[lo + 3 + main], &r.qt[main]);
        if missing == 0 && !impossible {
            continue;
        }
        if missing < 2 && !impossible || pivot.replace(m).is_some() {
            return Ok(None);
        }
    }
    let Some(m) = pivot else {
        return Ok(None);
    };
    let border = Border::new(r);
    r.blkpos_init();
    let mut start = m * n;
    let mut blocks = old.clone();
    let hold = Hold {
        first: m - 1,
        end: m,
        prior: None,
    };
    let mut strip = None;
    let mut inner = None;
    let mut plain = None;
    if let Some((other, prior)) = incumbent {
        if means(r, &r.d.dc, main, hold)
            || (owner(other, prior) != Some(m - 1)
                && (!downstream(r, other, prior, m) || means(other, &other.d.dc, main, hold)))
        {
            return Ok(None);
        }
        let Some(profile) = Profile::new(r, &old, main, hold) else {
            return Ok(None);
        };
        let base = (m - 1) * n;
        if !(base..base + n).any(|g| profile.goals[g].is_some_and(|t| loss(&old[g], &t) > 32.)) {
            return Ok(None);
        }
        strip = Some(profile);
        start = base;
    } else {
        if !((m + 1) * n..blocks.len()).any(|g| {
            r.geo().blk_comp[g] == 0
                && r.geo().blk_bx[g] * 8 < r.geo().x
                && border
                    .y
                    .as_ref()
                    .is_some_and(|s| s.covers(r, g) && s.excess(&old[g]) >= 3.)
        }) {
            return Ok(None);
        }
        let Some((site, b, g)) = interior(r, main, &old, m, tries)? else {
            return Ok(None);
        };
        if !code(r, site) {
            return Ok(None);
        }
        let Some(edge) = Plain::infer(r, &old, m, g, main) else {
            return Ok(None);
        };
        plain = Some(edge);
        blocks[g] = b;
        inner = Some((site, g));
    }
    let stop = if incumbent.is_some() {
        m * n
    } else {
        (m + 1) * n
    };
    let mut work = 1usize << 19;
    let mut checks = 24usize;
    let mut trial = None;
    let mut winner = None;
    let mut memory = 64usize << 20;
    let mut patch = blocks.clone();
    for g in start..stop {
        let first = r.dc_amplitude(g).0;
        let end = r.ac_block_stop(g) as usize;
        if end.saturating_sub(first) > 1024 {
            return Err(SignVeto::Limit);
        }
        for p in first..end {
            let Some(site) = ordinary(r, p) else {
                continue;
            };
            if !code(r, site) || incumbent.is_some_and(|(_, prior)| prior.0 == site.0) {
                continue;
            }
            charge(tries, r.max_tries)?;
            let c = r.trial_flip(&mut trial, site.0, site.1, (0, r.d.n as i64));
            work = work
                .checked_sub(1 + c.nrec() + c.rec.ra.len())
                .ok_or(SignVeto::Limit)?;
            if c.status == Status::Pending {
                return Err(SignVeto::Limit);
            }
            let end = g + c.nrec();
            if c.status != Status::Valid
                || c.shift != 0
                || c.g0() != g as i64
                || end <= m * n
                || end > (m + 3) * n
                || end > blocks.len()
            {
                continue;
            }
            memory = memory
                .checked_sub(std::mem::size_of_val(blocks.as_slice()))
                .ok_or(SignVeto::Limit)?;
            patch.copy_from_slice(&blocks);
            for (b, &dc) in patch[g..end].iter_mut().zip(&c.rec.rd) {
                *b = [0.; 64];
                b[0] = dc as f32;
            }
            for &v in &c.rec.ra {
                patch[(v >> 17) as usize][ZIGZAG[((v >> 11) & 63) as usize]] =
                    ((v & 2047) - 1024) as f32;
            }
            if let Some(delta) = &c.delta {
                for j in end..patch.len() {
                    patch[j][0] += delta[r.geo().blk_comp[j]] as f32;
                }
            }
            if !continuation(r, m, end, &old, &patch) || !border.clear(r, &patch) {
                continue;
            }
            if strip
                .as_ref()
                .is_some_and(|s| !onset(r, s, &old, g, &patch[g]))
                || plain.as_ref().is_some_and(|p| !p.agrees(&patch))
            {
                continue;
            }
            let mut bytes = r.data.as_ref().clone();
            bytes[site.0] ^= 128 >> site.1;
            if let Some(((at, b), _)) = inner {
                bytes[at] ^= 128 >> b;
            }
            checks = checks.checked_sub(1).ok_or(SignVeto::Limit)?;
            let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
            if !byte_repair::complete(&fixed)
                || fixed.d.coef_array() != patch
                || !code(&fixed, site)
            {
                continue;
            }
            let fix = if let Some((first, j)) = inner {
                let omit = Hold {
                    first: j / n,
                    end: j / n + 1,
                    prior: None,
                };
                if !code(&fixed, first)
                    || !checked(&fixed, main, omit)
                    || r.d.blk_pos[j..=j + 1] != fixed.d.blk_pos[j..=j + 1]
                {
                    continue;
                }
                Verified {
                    bytes,
                    flips: vec![first, site],
                    why: "separate stroke and edge constraints restore two AC code bits",
                }
            } else {
                let Some(model) = strip.as_ref() else {
                    continue;
                };
                let Some((other, _)) = incumbent else {
                    continue;
                };
                let span = (m - 1) * n..m * n;
                if !means(&fixed, &fixed.d.dc, main, hold)
                    || !checked(&fixed, main, hold)
                    || !span
                        .clone()
                        .all(|j| model.goals[j].is_some_and(|t| loss(&patch[j], &t) <= 3.5))
                    || !span.clone().any(|j| {
                        model.goals[j].is_some_and(|t| loss(&other.d.coef_block(j), &t) > 32.)
                    })
                {
                    continue;
                }
                let Some(pair) = tail(r, &fixed, main, hold, site, tries)? else {
                    continue;
                };
                pair
            };
            if winner.is_some() {
                return Err(SignVeto::Conflict);
            }
            winner = Some(fix);
        }
    }
    Ok(winner)
}
