use super::{
    bit_consensus, byte_evidence, byte_repair,
    driver::Verified,
    edge_extension::containing_block,
    edit_vote, feasible, motifs,
    repair::Status,
    scan::{dct_basis, decode_span, toggle_bit as toggle, Block, Kind, Rec, FAR, ZIGZAG},
    Repairer,
};

pub(super) mod line_level;
mod perimeter;
mod strip_review;
pub(super) mod strokes;

fn median(mut values: Vec<f32>) -> Option<f32> {
    if values.is_empty() {
        return None;
    }
    values.sort_unstable_by(f32::total_cmp);
    Some(0.5 * (values[(values.len() - 1) / 2] + values[values.len() / 2]))
}

#[derive(Clone, Copy, Default)]
struct Hold {
    prior: Option<usize>,
    first: usize,
    end: usize,
}

impl Hold {
    fn skips(self, m: usize) -> bool {
        self.prior == Some(m) || (self.first..self.end).contains(&m)
    }
    fn target(self, m: usize) -> bool {
        self.prior != Some(m) && (self.end == self.first || (self.first..self.end).contains(&m))
    }
}

struct Plane {
    w: usize,
    h: usize,
    stride: usize,
    grid: Vec<usize>,
    lines: Vec<Option<usize>>,
    q: Block,
}

impl Plane {
    fn g(&self, x: usize, y: usize) -> usize {
        self.grid[y * self.stride + x]
    }

    fn learn(r: &Repairer, c: usize, hold: Hold) -> Option<Self> {
        let (stride, _, grid) = r.comp_grid(c);
        let scale = if c == 0 { 2 } else { 1 };
        let w = r.geo().x / 16 * scale;
        let h = r.geo().y / 16 * scale;
        let min_peak = if c == 0 { 3.5 } else { 28. };
        let mut lines = Vec::new();
        for x in 0..w {
            let mut samples = Vec::new();
            for y in 0..h {
                let g = grid[y * stride + x];
                if hold.skips(g / r.ns) {
                    continue;
                }
                let b = &r.pix[g];
                let mean = b.iter().sum::<f32>() / 64.;
                let profile: [f32; 8] =
                    std::array::from_fn(|i| (0..8).map(|j| b[j * 8 + i]).sum::<f32>() / 8. - mean);
                samples.push(profile);
            }
            if samples.len() < 3 {
                return None;
            }
            let mut peaks = Vec::new();
            for i in 0..8 {
                let v = median(samples.iter().map(|p| p[i]).collect())?;
                peaks.push((v.abs(), i, v.signum()));
            }
            peaks.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
            let (height, index, sign) = peaks[0];
            let line = if height >= min_peak {
                if peaks[1].0 > 0.65 * height
                    || samples
                        .iter()
                        .filter(|p| p[index] * sign >= min_peak * 0.6)
                        .count()
                        * 3
                        < 2 * samples.len()
                {
                    return None;
                }
                Some(index)
            } else {
                None
            };
            lines.push(line);
        }
        let count = lines.iter().flatten().count();
        if count < 3 || count == w {
            return None;
        }
        Some(Self {
            w,
            h,
            stride,
            grid,
            lines,
            q: r.qt[c],
        })
    }

    fn positions(&self) -> Vec<usize> {
        self.lines
            .iter()
            .enumerate()
            .filter_map(|(x, p)| p.map(|u| x * 8 + u))
            .collect()
    }

    fn bias(&self, blocks: &[Block], ns: usize, hold: Hold) -> Option<[f32; 8]> {
        let mut bias = [0.; 8];
        for u in 1..8 {
            let mut flat = Vec::new();
            for x in 0..self.w {
                if self.lines[x].is_some() {
                    continue;
                }
                for y in 0..self.h {
                    let g = self.g(x, y);
                    if !hold.skips(g / ns) {
                        flat.push(blocks[g][u]);
                    }
                }
            }
            bias[u] = median(flat)? * self.q[u];
        }
        Some(bias)
    }
    fn predict(
        &self,
        blocks: &[Block],
        out: &mut [Option<Block>],
        ns: usize,
        hold: Hold,
    ) -> Option<()> {
        let basis = dct_basis();
        let bias = self.bias(blocks, ns, hold)?;
        for y in 0..self.h {
            if !(0..self.w).any(|x| hold.target(self.g(x, y) / ns)) {
                continue;
            }
            let mut amplitudes = vec![[0.; 8]; self.w];
            for (x, &mark) in self.lines.iter().enumerate() {
                let Some(i) = mark else {
                    continue;
                };
                if hold.skips(self.g(x, y) / ns) {
                    continue;
                }
                let b = &blocks[self.g(x, y)];
                for v in 0..8 {
                    let mut num = 0.;
                    let mut den = 0.;
                    for u in 1..8 {
                        let k = v * 8 + u;
                        let slope = if v == 0 { bias[u] } else { 0. };
                        let direction = basis[i * 8 + u];
                        num += direction * (b[k] - slope / self.q[k]);
                        den += direction * direction / self.q[k];
                    }
                    amplitudes[x][v] = num / den;
                }
            }
            for x in 0..self.w {
                let g = self.g(x, y);
                if !hold.target(g / ns) {
                    continue;
                }
                let peers = (0..self.w).filter(|&i| i != x && !hold.skips(self.g(i, y) / ns));
                let mut goal = [0.; 64];
                for v in 0..8 {
                    let mut pulses = Vec::new();
                    let mut plain = Vec::new();
                    for i in peers.clone() {
                        if self.lines[i].is_some() {
                            pulses.push(amplitudes[i][v]);
                        }
                        plain.push(
                            blocks[self.g(i, y)][8 * v] * self.q[8 * v]
                                - basis[0] * amplitudes[i][v],
                        );
                    }
                    if pulses.len() < 2 || plain.len() < 3 {
                        return None;
                    }
                    let pulse = median(pulses)?;
                    let base = median(plain)?;
                    for u in 0..8 {
                        let background = if u == 0 {
                            base
                        } else if v == 0 {
                            bias[u]
                        } else {
                            0.
                        };
                        let stripe = self.lines[x].map_or(0., |i| pulse * basis[i * 8 + u]);
                        goal[8 * v + u] = (background + stripe) / self.q[8 * v + u];
                    }
                }
                out[g] = Some(goal);
            }
        }
        Some(())
    }
}

fn means(r: &Repairer, dc: &[i64], main: usize, hold: Hold) -> bool {
    let geo = r.geo();
    let (w, h) = (geo.x / 16, geo.y / 16);
    let secondary = 3 - main;
    let coeff = if secondary == 1 { 1.772 } else { 1.402 };
    let a = r.qdc[0];
    let b = coeff * r.qdc[secondary];
    let color = |x: usize, y: usize| {
        let i = (y * geo.mcux + x) * 6;
        a * dc[i..i + 4].iter().sum::<i64>() as f32 / 4. + b * dc[i + 3 + secondary] as f32
    };
    let contrast = |x: usize, y: usize| dc[(y * geo.mcux + x) * 6 + 3 + main] as f32;
    let excluded = |x, y| hold.skips(y * geo.mcux + x);
    let Some(x0) = (0..w).find(|&x| (0..h).all(|y| !excluded(x, y))) else {
        return false;
    };
    let Some(y0) = (0..h).find(|&y| (0..w).all(|x| !excluded(x, y))) else {
        return false;
    };
    let (mut sum, mut sx, mut xx, mut xz, mut count) = (0., 0., 0., 0., 0.);
    for y in 0..h {
        for x in 0..w {
            if excluded(x, y) {
                continue;
            }
            let z = color(x, y);
            sum += z;
            sx += x as f32;
            xx += (x * x) as f32;
            xz += x as f32 * z;
            count += 1.;
        }
    }
    if count < 12. {
        return false;
    }
    let (center, mid) = (sum / count, sx / count);
    let slope = (xz - mid * sum) / (xx - mid * sx);
    let radius = 0.7 * (a + b) + 2.;
    if !slope.is_finite() || slope.abs() < 2. * radius {
        return false;
    }
    for y in 0..h {
        for x in 0..w {
            if Some(y * geo.mcux + x) == hold.prior {
                continue;
            }
            let expected = center + (x as f32 - mid) * slope;
            if (color(x, y) - expected).abs() > radius {
                return false;
            }
            let diff = contrast(x, y) - contrast(x, y0) - contrast(x0, y) + contrast(x0, y0);
            if diff.abs() > 4. {
                return false;
            }
        }
    }
    true
}

fn loss(b: &Block, goal: &Block) -> f32 {
    (1..64)
        .map(|k| ((b[k] - goal[k]).abs() - 0.8).max(0.).powi(2))
        .sum()
}

struct Profile {
    luma: Plane,
    goals: Vec<Option<Block>>,
}

impl Profile {
    fn new(r: &Repairer, blocks: &[Block], main: usize, hold: Hold) -> Option<Self> {
        let geo = r.geo();
        let chroma = Plane::learn(r, main, hold)?;
        let luma = Plane::learn(r, 0, hold)?;
        if chroma.positions()
            != luma
                .positions()
                .into_iter()
                .map(|p| p / 2)
                .collect::<Vec<_>>()
        {
            return None;
        }
        let mut goals = vec![None; r.pix.len()];
        chroma.predict(blocks, &mut goals, r.ns, hold)?;
        luma.predict(blocks, &mut goals, r.ns, hold)?;
        let quiet = 6 - main;
        for y in 0..chroma.h {
            for x in 0..chroma.w {
                let m = y * geo.mcux + x;
                if !hold.target(m) {
                    continue;
                }
                let mut goal = [0.; 64];
                for k in 1..64 {
                    let peers = (0..chroma.w).filter(|&i| i != x && !hold.skips(y * geo.mcux + i));
                    goal[k] = median(
                        peers
                            .map(|i| blocks[(y * geo.mcux + i) * 6 + quiet][k])
                            .collect(),
                    )?;
                }
                goals[m * 6 + quiet] = Some(goal);
            }
        }
        Some(Self { luma, goals })
    }

    fn support(&self, original: &[Block], fixed: &[Block], drift: bool) -> bool {
        let mut gain = 0.;
        for ((old, new), goal) in original.iter().zip(fixed).zip(&self.goals) {
            if old[1..] == new[1..] {
                continue;
            }
            let Some(target) = goal else {
                return false;
            };
            let a = loss(old, target);
            let b = loss(new, target);
            if b > 3.5 || b > a + 0.5 {
                return false;
            }
            gain += a - b;
        }
        gain >= if drift { 0.1 } else { 3. }
    }
}

type Flip = (usize, u8);

fn owner(r: &Repairer, (at, bit): Flip) -> Option<usize> {
    if let Some(g) = containing_block(r, at, bit) {
        return Some(g / r.ns);
    }
    if bit >= 8 || at <= r.d.start || at >= r.d.eoi? || r.data[at - 1..=at] != [255, 0] {
        return None;
    }
    let a = containing_block(r, at - 1, 0)? / r.ns;
    let b = containing_block(r, at - 1, 7)? / r.ns;
    (a == b).then_some(a)
}

fn carrier(r: &Repairer, initial: Hold, tries: i64) -> Option<usize> {
    let geo = r.geo();
    if !byte_repair::complete(r)
        || r.ns != 6
        || geo.hv != [(2, 2), (1, 1), (1, 1)]
        || !(4..=12).contains(&(geo.x / 16))
        || !(4..=12).contains(&(geo.y / 16))
        || !r.d.hdr().allow_ycbcr
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !r.d.hdr().comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || r.d.hdr().ri != 0
        || r.data.len() > 1 << 20
        || r.d.buf.len() > 8192
        || tries >= r.max_tries
    {
        return None;
    }
    let energy = |slot: usize| {
        r.pix
            .chunks_exact(6)
            .enumerate()
            .filter(|(j, m)| {
                if initial.skips(*j) {
                    return false;
                }
                let p = m[slot];
                p.iter().copied().fold(f32::NEG_INFINITY, f32::max)
                    - p.iter().copied().fold(f32::INFINITY, f32::min)
                    > 64.
            })
            .count()
    };
    let mut carriers = (1..=2).filter(|&i| energy(i + 3) * 2 >= r.d.n);
    let main = carriers.next()?;
    if carriers.next().is_some() || (0..4).map(energy).sum::<usize>() > r.d.n {
        return None;
    }
    Some(main)
}

pub(super) fn retryable(r: &Repairer) -> bool {
    let Some(main) = carrier(r, Hold::default(), 0) else {
        return false;
    };
    perimeter::separate_faults(r, main)
}

pub(super) fn border_pair(r: &mut Repairer, tries: &mut i64) -> Option<Verified> {
    let hold = Hold::default();
    let main = carrier(r, hold, *tries)?;
    let border = perimeter::pair(r, main, None, tries).ok()??;
    let other = regular(r, None, true, tries, hold, main).ok()?;
    agree(Some(border), other).ok().flatten()
}

fn agree(a: Option<Verified>, b: Option<Verified>) -> Result<Option<Verified>, ()> {
    match (a, b) {
        (Some(x), Some(y)) if x.bytes != y.bytes => Err(()),
        (Some(x), _) | (_, Some(x)) => Ok(Some(x)),
        _ => Ok(None),
    }
}

pub(super) fn assess(
    r: &mut Repairer,
    prior: Option<Flip>,
    can_pair: bool,
    tries: &mut i64,
) -> Result<Option<Verified>, ()> {
    if !byte_repair::complete(r) {
        return Ok(None);
    }
    let skip = match prior {
        Some(p) => Some(owner(r, p).ok_or(())?),
        None => None,
    };
    let initial = Hold {
        prior: skip,
        ..Hold::default()
    };
    let Some(main) = carrier(r, initial, *tries) else {
        return Ok(None);
    };
    let edge = if can_pair && prior.is_none() {
        perimeter::pair(r, main, None, tries).map_err(|_| ())?
    } else {
        None
    };
    let ordinary = regular(r, prior, can_pair, tries, initial, main).map_err(|_| ())?;
    agree(edge, ordinary)
}

fn regular(
    r: &mut Repairer,
    prior: Option<Flip>,
    can_pair: bool,
    tries: &mut i64,
    initial: Hold,
    main: usize,
) -> SignResult {
    let skip = initial.prior;
    let quiet = 6 - main;
    let blocks = r.d.coef_array();
    let Some(profile) = Profile::new(r, &blocks, main, initial) else {
        return Ok(None);
    };
    let goals = &profile.goals;
    let drift = !means(r, &r.d.dc, main, initial);
    let errors: Vec<_> = goals
        .iter()
        .zip(&blocks)
        .map(|(goal, b)| goal.as_ref().map_or(0., |t| loss(b, t)))
        .collect();
    let bad = errors.iter().filter(|&&e| e > 4.).count();
    if bad > 6 || (!drift && bad == 0) {
        return Ok(None);
    }

    r.blkpos_init();
    let mut trial = None;
    let mut work = 1usize << 18;
    let mut mask_work = 16384usize;
    let mut symbols = 1usize << 22;
    let mut candidates = Vec::new();
    let mut dc = r.d.dc.clone();
    for g in 0..blocks.len() {
        if goals[g].is_none() || g % 6 == quiet || (!drift && errors[g] <= 4.) {
            continue;
        }
        let start = r.dc_amplitude(g).0;
        let stop = usize::try_from(r.ac_block_stop(g)).map_err(|_| SignVeto::Limit)?;
        let mut seen = None;
        for p in start..stop {
            let at = r.d.start + *r.raw_index().get(p / 8).ok_or(SignVeto::Limit)?;
            let bit = (p % 8) as u8;
            if prior.is_some_and(|v| v.0 == at)
                || r.data[at] == 255
                || r.data[at] ^ (128 >> bit) == 255
            {
                continue;
            }
            if seen.is_none_or(|(pos, _)| pos != at) {
                mask_work = mask_work.checked_sub(1).ok_or(SignVeto::Limit)?;
                seen = Some((at, bit_consensus::amplitudes(r, at).ok_or(SignVeto::Limit)?));
            }
            if seen.ok_or(SignVeto::Limit)?.1 & (128 >> bit) != 0 {
                continue;
            }
            charge(tries, r.max_tries)?;
            let c = r.trial_flip(&mut trial, at, bit, (0, r.d.n as i64));
            work = work.checked_sub(1 + c.nrec()).ok_or(SignVeto::Limit)?;
            symbols = symbols.checked_sub(c.rec.ra.len()).ok_or(SignVeto::Limit)?;
            if c.status == Status::Pending {
                return Err(SignVeto::Limit);
            }
            if c.status != Status::Valid
                || c.shift != 0
                || c.nrec() == 0
                || c.nrec() > 12
                || c.g0() != g as i64
            {
                continue;
            }
            let end = g + c.nrec();
            if end > blocks.len() || goals[g..end].iter().any(Option::is_none) {
                continue;
            }
            let mut ac = c.rec.ra.iter().copied().peekable();
            let mut gain = 0.;
            let mut differences = 0;
            let mut ok = true;
            for j in g..end {
                let mut block = [0.; 64];
                while let Some(&value) = ac.peek() {
                    if (value >> 17) as usize != j {
                        break;
                    }
                    ac.next();
                    block[ZIGZAG[(value as usize >> 11) & 63]] = ((value & 2047) - 1024) as f32;
                }
                if block[1..] == blocks[j][1..] {
                    continue;
                }
                differences += block[1..]
                    .iter()
                    .zip(&blocks[j][1..])
                    .filter(|(a, b)| a != b)
                    .count();
                let after = loss(&block, goals[j].as_ref().ok_or(SignVeto::Limit)?);
                if after > 3.5 || after > errors[j] + 0.5 {
                    ok = false;
                    break;
                }
                gain += errors[j] - after;
            }
            if !ok || differences < 3 || gain < if drift { 0.1 } else { 3. } {
                continue;
            }
            dc.copy_from_slice(&r.d.dc);
            dc[g..end].copy_from_slice(&c.rec.rd);
            if let Some(offset) = &c.delta {
                for j in end..dc.len() {
                    dc[j] += offset[r.geo().blk_comp[j]];
                }
            }
            let hold = Hold {
                prior: skip,
                first: g / r.ns,
                end: end.div_ceil(r.ns),
            };
            if hold.end - hold.first > 2 || !means(r, &dc, main, hold) {
                continue;
            }
            if candidates.len() >= 24 {
                return Err(SignVeto::Limit);
            }
            let aligned = (c.nrec() == 1 && !c.any_delta()).then_some(g);
            candidates.push((at, bit, gain, hold, aligned));
        }
    }
    candidates.sort_by(|a, b| b.2.total_cmp(&a.2));
    let Some(&(at, bit, gain, hold, aligned)) = candidates.first() else {
        return Ok(None);
    };
    if candidates
        .get(1)
        .is_some_and(|other| gain - other.2 < 2. || gain < 1.4 * other.2)
    {
        if candidates.len() != 2
            || aligned.is_none()
            || candidates[1].4 != aligned
            || prior.and_then(|p| strip_review::after_stuffing(r, main, p, tries))
                != Some((at, bit))
        {
            return Err(SignVeto::Conflict);
        }
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[at] ^= 128 >> bit;
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !byte_repair::complete(&fixed)
        || !means(&fixed, &fixed.d.dc, main, hold)
        || bit_consensus::amplitudes(&fixed, at).is_none_or(|v| v & (128 >> bit) != 0)
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
        || motifs::encode(&fixed, &fixed.d.coef_array()).as_deref() != Some(bytes.as_slice())
    {
        return Ok(None);
    }
    let Some(independent) = Profile::new(r, &blocks, main, hold) else {
        return Ok(None);
    };
    let fixed_blocks = fixed.d.coef_array();
    if independent.luma.lines != profile.luma.lines
        || !independent.support(&blocks, &fixed_blocks, drift)
    {
        return Ok(None);
    }
    if can_pair && prior.is_none() && !drift {
        if let Some(pair) = companion(
            r,
            &fixed,
            &blocks,
            &fixed_blocks,
            &profile,
            main,
            hold,
            (at, bit),
            tries,
        )? {
            return Ok(Some(pair));
        }
    }
    Ok(Some(Verified {
        bytes,
        flips: vec![(at, bit)],
        why: "independent stroke profiles and color gradients identify an AC code error",
    }))
}

enum SignVeto {
    Conflict,
    Limit,
}
type SignResult = Result<Option<Verified>, SignVeto>;

fn charge(tries: &mut i64, limit: i64) -> Result<(), SignVeto> {
    if *tries >= limit {
        return Err(SignVeto::Limit);
    }
    *tries += 1;
    Ok(())
}

fn local_sign(b: &Block, q: &Block, bias: &[f32; 8], at: usize, k: usize) -> bool {
    let basis = dct_basis();
    let (mut num, mut den, mut support) = (0., 0., 0);
    for u in 1..8 {
        if u == k {
            continue;
        }
        let slope = basis[at * 8 + u];
        let effect = b[u] - bias[u] / q[u];
        num += slope * effect;
        den += slope * slope / q[u];
        support += usize::from(effect.abs() >= 0.75);
    }
    let expected = (num / den * basis[at * 8 + k] + bias[k]) / q[k];
    support >= 3 && (expected + b[k]).abs() < 0.5
}

#[allow(clippy::too_many_arguments)]
fn companion(
    r: &Repairer,
    fixed: &Repairer,
    original: &[Block],
    blocks: &[Block],
    profile: &Profile,
    main: usize,
    hold: Hold,
    first: (usize, u8),
    tries: &mut i64,
) -> SignResult {
    if hold.end != hold.first + 1 {
        return Ok(None);
    }
    if *tries >= r.max_tries {
        return Err(SignVeto::Limit);
    }
    let plane = &profile.luma;
    let mut site = None;
    for (x, &line) in plane.lines.iter().enumerate() {
        let Some(mark) = line else {
            continue;
        };
        for y in 0..plane.h {
            let g = plane.g(x, y);
            if hold.skips(g / r.ns) {
                continue;
            }
            let b = &blocks[g];
            for k in 2..8 {
                if b[k].abs() != 1. {
                    continue;
                }
                let mut count = 0;
                let unanimous = (0..plane.h)
                    .map(|j| plane.g(x, j))
                    .filter(|&j| j / r.ns != g / r.ns && !hold.skips(j / r.ns))
                    .all(|j| {
                        count += 1;
                        original[j][k] == -b[k]
                    });
                if !unanimous || count < 4 {
                    continue;
                }
                if site.replace((g, k, mark)).is_some() {
                    return Err(SignVeto::Conflict);
                }
            }
        }
    }
    let Some((g, k, mark)) = site else {
        return Ok(None);
    };
    charge(tries, r.max_tries)?;
    let both = Hold {
        prior: Some(g / r.ns),
        ..hold
    };
    let target = Hold {
        first: g / r.ns,
        end: g / r.ns + 1,
        prior: Some(hold.first),
    };
    let Some(refit) = Profile::new(r, original, main, both) else {
        return Ok(None);
    };
    let Some(across) = Profile::new(r, original, main, target) else {
        return Ok(None);
    };
    if refit.luma.lines != plane.lines
        || across.luma.lines != plane.lines
        || !refit.support(original, blocks, false)
        || !means(r, &fixed.d.dc, main, both)
    {
        return Ok(None);
    }
    let Some(goal) = across.goals[g].as_ref() else {
        return Ok(None);
    };
    let mut patched = blocks.to_vec();
    patched[g][k] *= -1.;
    let Some(bias) = plane.bias(original, r.ns, both) else {
        return Ok(None);
    };
    if (goal[k] - patched[g][k]).abs() > 0.55
        || loss(&patched[g], goal) > 1.5
        || !local_sign(&blocks[g], &plane.q, &bias, mark, k)
    {
        return Ok(None);
    }
    let Some(bytes) = motifs::encode(fixed, &patched) else {
        return Ok(None);
    };
    if bytes.len() != fixed.data.len() {
        return Ok(None);
    }
    let mut changes = bytes
        .iter()
        .zip(fixed.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let Some((at, (&a, &b))) = changes.next() else {
        return Ok(None);
    };
    let mask = a ^ b;
    if changes.next().is_some() || a == 255 || b == 255 || !mask.is_power_of_two() || at == first.0
    {
        return Ok(None);
    }
    let bit = mask.leading_zeros() as u8;
    if containing_block(fixed, at, bit) != Some(g)
        || bit_consensus::amplitudes(fixed, at).is_none_or(|bits| bits & mask == 0)
    {
        return Ok(None);
    }
    let checked = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !byte_repair::complete(&checked)
        || checked.d.blk_pos != fixed.d.blk_pos
        || checked.d.coef_array() != patched
        || checked.first_conflict().is_some()
        || edit_vote::contradiction(&checked)
        || edit_vote::consistency(&checked) == Some(false)
        || feasible::conflicts(&checked, g / r.ns)
    {
        return Ok(None);
    }
    Ok(Some(Verified {
        bytes,
        flips: vec![first, (at, bit)],
        why: "a ruled pattern and independent harmonics restore an AC code and a separate sign",
    }))
}

fn checked(r: &Repairer, main: usize, hold: Hold) -> bool {
    byte_repair::complete(r)
        && means(r, &r.d.dc, main, hold)
        && r.first_conflict().is_none()
        && !edit_vote::contradiction(r)
        && edit_vote::consistency(r) != Some(false)
        && !(0..r.d.n).any(|m| feasible::conflicts(r, m))
        && motifs::encode(r, &r.d.coef_array()).as_deref() == Some(r.data.as_slice())
}

fn intact_ac(r: &Repairer, fixed: &Repairer, g: usize) -> bool {
    fixed.d.blk_pos[g] == r.d.blk_pos[g]
        && fixed.ac_block_stop(g) == r.ac_block_stop(g)
        && fixed.d.coef_block(g)[1..] == r.d.coef_block(g)[1..]
}

fn tail(
    r: &Repairer,
    fixed: &Repairer,
    main: usize,
    hold: Hold,
    first: Flip,
    tries: &mut i64,
) -> SignResult {
    let geo = fixed.geo();
    let visible = geo.y.div_ceil(2) % 8;
    if visible < 4 {
        return Ok(None);
    }
    if *tries >= r.max_tries {
        return Err(SignVeto::Limit);
    }
    let Some(plane) = Plane::learn(r, main, hold) else {
        return Ok(None);
    };
    let g = |x: usize| plane.g(x, plane.h);
    let b = fixed.d.coef_array();
    let intact: Vec<bool> = (0..plane.w).map(|i| intact_ac(r, fixed, g(i))).collect();
    let marked = |x: usize| plane.lines[x].is_some();
    let basis = dct_basis();
    let mut site = None;
    for x in 0..plane.w {
        let Some(stroke) = plane.lines[x] else {
            continue;
        };
        let j = g(x);
        if !intact[x] {
            continue;
        }
        for v in 1..8 {
            let k = 8 * v;
            let old = b[j][k];
            if old.abs() < 1. {
                continue;
            }
            let (mut num, mut den, mut votes) = (0., 0., 0);
            for u in 1..8 {
                let d = basis[8 * stroke + u];
                num += d * b[j][k + u];
                den += d * d / plane.q[k + u];
                votes += usize::from(d * b[j][k + u] * old < 0.);
            }
            let predicted = num / den * basis[0] / plane.q[k];
            if votes < 2 || predicted * old >= 0. || predicted.abs() < 1. {
                continue;
            }
            let mut support = 0;
            let mut target = None;
            for i in 0..plane.w {
                if i == x || !intact[i] || !marked(i) {
                    continue;
                }
                let other = &b[g(i)];
                if !(1..8).all(|u| u == v || b[j][8 * u] == other[8 * u]) {
                    continue;
                }
                if target.replace(other[k]).is_some_and(|t| t != other[k]) {
                    return Err(SignVeto::Conflict);
                }
                support += 1;
            }
            let Some(value) = target else {
                continue;
            };
            if support < 2
                || old * value >= 0.
                || (old - value).abs() < 4.
                || !(0..plane.w)
                    .any(|i| intact[i] && !marked(i) && (1..8).all(|u| b[g(i)][8 * u] == 0.))
            {
                continue;
            }
            if (predicted - value).abs() > 1. {
                continue;
            }
            if site.replace((j, k, value)).is_some() {
                return Err(SignVeto::Conflict);
            }
        }
    }
    let Some((j, k, value)) = site else {
        return Ok(None);
    };
    charge(tries, r.max_tries)?;
    let mut expected = b;
    expected[j][k] = value;
    let Some(bytes) = motifs::encode(fixed, &expected) else {
        return Ok(None);
    };
    if bytes.len() != fixed.data.len() {
        return Ok(None);
    }
    let mut diff = bytes
        .iter()
        .zip(fixed.data.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b);
    let Some((at, (&a, &b))) = diff.next() else {
        return Ok(None);
    };
    let mask = a ^ b;
    if !mask.is_power_of_two() || diff.next().is_some() || at == first.0 || a == 255 || b == 255 {
        return Ok(None);
    }
    let bit = mask.leading_zeros() as u8;
    if containing_block(fixed, at, bit) != Some(j)
        || bit_consensus::amplitudes(fixed, at).is_none_or(|bits| bits & mask == 0)
    {
        return Ok(None);
    }
    let validated = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !checked(&validated, main, hold)
        || validated.d.blk_pos != fixed.d.blk_pos
        || validated.d.coef_array() != expected
    {
        return Ok(None);
    }
    Ok(Some(Verified {
        bytes,
        flips: vec![first, (at, bit)],
        why: "independent ruling profiles recover a code and an axial sign at the frame edge",
    }))
}

fn ordinary(r: &Repairer, p: usize) -> Option<Flip> {
    let at = r.d.start + *r.raw_index().get(p / 8)?;
    let bit = (p % 8) as u8;
    (r.data[at] != 255 && r.data[at] ^ (128 >> bit) != 255).then_some((at, bit))
}

fn adjacent(
    r: &Repairer,
    received: &Repairer,
    main: usize,
    prior: Flip,
    tries: &mut i64,
) -> SignResult {
    let Some(last) = containing_block(r, prior.0, prior.1) else {
        return Ok(None);
    };
    let m = last / r.ns;
    let geo = r.geo();
    if m % geo.mcux == 0
        || m % geo.mcux >= geo.x / 16
        || m / geo.mcux >= geo.y / 16
        || r.d.r2u != received.d.r2u
        || !received.d.bogus.is_empty()
    {
        return Ok(None);
    }
    let hold = Hold {
        first: m - 1,
        end: m + 1,
        prior: None,
    };
    let old = r.d.coef_array();
    let Some(shape) = Profile::new(r, &old, main, hold) else {
        return Ok(None);
    };
    let (lo, hi) = ((m - 1) * r.ns, (m + 1) * r.ns);
    let targets: Vec<_> = shape.goals[lo..hi]
        .iter()
        .map(Option::as_ref)
        .collect::<Option<_>>()
        .ok_or(SignVeto::Limit)?;
    let error = |g: usize| loss(&old[g], targets[g - lo]);
    let mut suspicious = (lo..m * r.ns).filter(|&g| error(g) > 12.);
    let Some(first) = suspicious.next() else {
        return Ok(None);
    };
    if suspicious.next().is_some() || means(r, &r.d.dc, main, hold) {
        return Ok(None);
    }
    let begin = r.d.blk_pos[lo];
    let stop = r.ac_block_stop(hi - 1);
    let earlier = r.dc_amplitude(first).0
        ..usize::try_from(r.ac_block_stop(first)).map_err(|_| SignVeto::Limit)?;
    let later = usize::try_from(r.d.blk_pos[last])
        .map_err(|_| SignVeto::Limit)?
        .saturating_sub(16)
        .max(earlier.end)
        ..(usize::try_from(r.ac_block_stop(last)).map_err(|_| SignVeto::Limit)? + 16)
            .min(stop as usize);
    let work = earlier
        .len()
        .checked_mul(later.len())
        .ok_or(SignVeto::Limit)?;
    if work > 16384 || tries.checked_add(work as i64).ok_or(SignVeto::Limit)? > r.max_tries {
        return Err(SignVeto::Limit);
    }
    let mut words = received.d.w.clone();
    let mut rec = Rec::default();
    let start = r.preds_at(lo);
    let mut checks = 12usize;
    let mut budget = 1usize << 22;
    let mut winner = None;
    for p in earlier {
        let Some(a) = ordinary(received, p) else {
            continue;
        };
        toggle(&mut words, p);
        for q in later.clone() {
            let Some(b) = ordinary(received, q) else {
                continue;
            };
            if a.0 == b.0 || a == prior || b == prior {
                continue;
            }
            *tries += 1;
            let mut preds = [start[0], start[1], start[2]];
            rec.rp.clear();
            rec.rd.clear();
            rec.ra.clear();
            toggle(&mut words, q);
            let result = decode_span(
                &words,
                begin,
                (m - 1) as i64,
                0,
                &mut preds,
                (m + 1) as i64,
                (m + 1) as i64,
                stop,
                &r.sh.ctx,
                &mut rec,
                lo as i64,
                None,
                FAR,
                None,
            );
            toggle(&mut words, q);
            budget = budget
                .checked_sub(rec.rd.len() + rec.ra.len())
                .ok_or(SignVeto::Limit)?;
            if !matches!(result.kind, Kind::End) || result.pos != stop {
                continue;
            }
            let at = |v: usize| lo + rec.rp.partition_point(|&pos| pos <= v as i64) - 1;
            if at(p) != first || at(q) != last {
                continue;
            }
            let mut patch = [[0.; 64]; 12];
            for &v in &rec.ra {
                patch[(v >> 17) as usize][ZIGZAG[((v >> 11) & 63) as usize]] =
                    ((v & 2047) - 1024) as f32;
            }
            if !(lo..hi).all(|g| loss(&patch[g - lo], targets[g - lo]) <= 3.5)
                || [first, last].iter().any(|&g| {
                    patch[g - lo][1..]
                        .iter()
                        .zip(&old[g][1..])
                        .filter(|(x, y)| x != y)
                        .count()
                        < 3
                })
            {
                continue;
            }
            checks = checks.checked_sub(1).ok_or(SignVeto::Limit)?;
            let mut bytes = received.data.as_ref().clone();
            bytes[a.0] ^= 128 >> a.1;
            bytes[b.0] ^= 128 >> b.1;
            let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
            if !checked(&fixed, main, hold) || !shape.support(&old, &fixed.d.coef_array(), true) {
                continue;
            }
            if [(a, first), (b, last)].into_iter().any(|((i, k), g)| {
                containing_block(&fixed, i, k) != Some(g)
                    || fixed.d.u_of(i) * 8 + i64::from(k) < fixed.dc_amplitude(g).0 as i64
                    || bit_consensus::amplitudes(&fixed, i).is_none_or(|v| v & (128 >> k) != 0)
            }) {
                continue;
            }
            if winner.is_some() {
                return Err(SignVeto::Conflict);
            }
            winner = Some(Verified {
                bytes,
                flips: vec![a, b],
                why: "two AC codes recover adjacent ruled tiles and restore the color gradient",
            });
        }
        toggle(&mut words, p);
    }
    Ok(winner)
}

pub(super) fn revisit(
    r: &Repairer,
    original: &[u8],
    edits: &[Flip],
    tries: &mut i64,
) -> Result<Option<Verified>, ()> {
    let &[prior] = edits else {
        return Ok(None);
    };
    let Some(main) = carrier(r, Hold::default(), *tries) else {
        return Ok(None);
    };
    if original.len() != r.data.len()
        || prior.1 >= 8
        || prior.0 < r.d.start
        || prior.0 >= r.d.eoi.ok_or(())?
        || original[prior.0] ^ r.data[prior.0] != 128 >> prior.1
        || original[..prior.0] != r.data[..prior.0]
        || original[prior.0 + 1..] != r.data[prior.0 + 1..]
    {
        return Ok(None);
    }
    *tries += 1;
    let mut input = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    input.max_tries = r.max_tries;
    let better = |proposal: Verified| {
        let candidate = Repairer::from_shared(proposal.bytes.clone(), r.sh.clone(), false);
        (byte_evidence::score(&candidate)? < byte_evidence::score(r)?).then_some(proposal)
    };
    if !input.d.valid {
        return Ok(adjacent(r, &input, main, prior, tries)
            .map_err(|_| ())?
            .and_then(better));
    }
    if *tries >= r.max_tries {
        return Err(());
    }
    if carrier(&input, Hold::default(), *tries) != Some(main) {
        return Ok(None);
    }
    let edge = perimeter::pair(&mut input, main, Some((r, prior)), tries).map_err(|_| ())?;
    let ordinary =
        regular(&mut input, None, false, tries, Hold::default(), main).map_err(|_| ())?;
    if edge.is_some() {
        return Ok(agree(edge, ordinary)?.and_then(better));
    }
    let Some(fix) = ordinary else {
        return Ok(None);
    };
    let &[first] = fix.flips.as_slice() else {
        return Err(());
    };
    if fix.bytes == *r.data || first.0 == prior.0 {
        return Ok(None);
    }
    let a = owner(r, prior).ok_or(())?;
    let b = owner(&input, first).ok_or(())?;
    if a.abs_diff(b) > 1 {
        return Ok(None);
    }
    let hold = Hold {
        first: a.min(b),
        end: a.max(b) + 1,
        prior: None,
    };
    let fixed = Repairer::from_shared(fix.bytes.clone(), r.sh.clone(), false);
    let old = r.d.coef_array();
    let Some(model) = Profile::new(r, &old, main, hold) else {
        return Ok(None);
    };
    if !model.support(&old, &fixed.d.coef_array(), false) || !means(&fixed, &fixed.d.dc, main, hold)
    {
        return Ok(None);
    }
    let tail = tail(&input, &fixed, main, hold, first, tries).map_err(|_| ())?;
    let step = strip_review::second(&fixed, &input, main, first, tries).map_err(|_| ())?;
    let pair = agree(tail, step)?;
    Ok(better(pair.unwrap_or(fix)))
}
