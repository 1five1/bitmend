use super::fdct;
use crate::jpeg::{
    ac_repeat::Correction, bit_consensus, byte_repair, driver::Verified,
    edge_extension::containing_block, edit_vote, feasible, motifs, repair::Status, scan::Block,
    surface, Repairer,
};

mod order;

struct Samples {
    w: usize,
    h: usize,
    pixels: Vec<f64>,
}

fn median(values: &mut [f64]) -> f64 {
    let n = values.len();
    let (lower, v, _) = values.select_nth_unstable_by(n / 2, f64::total_cmp);
    if n % 2 != 0 {
        *v
    } else {
        (*v + lower.iter().copied().fold(f64::NEG_INFINITY, f64::max)) * 0.5
    }
}

impl Samples {
    fn from(r: &Repairer, slot: usize) -> Self {
        let w = r.geo().x.div_ceil(2);
        let h = r.geo().y.div_ceil(2);
        let pixels = (0..w * h)
            .map(|i| {
                let (x, y) = (i % w, i / w);
                f64::from(r.pix[(y / 8 * r.geo().mcux + x / 8) * r.ns + slot][y % 8 * 8 + x % 8])
            })
            .collect();
        Self { w, h, pixels }
    }

    fn pitch(&self, vertical: bool, skip: &[usize]) -> Option<(usize, f64)> {
        let (n, stride) = if vertical {
            (self.h, self.w)
        } else {
            (self.w, 1)
        };
        let ignored =
            |i: usize| skip.contains(&(i / self.w / 8 * self.w.div_ceil(8) + i % self.w / 8));
        let mut values = Vec::with_capacity(self.pixels.len());
        let mut costs = Vec::new();
        let mut best = f64::INFINITY;
        for p in 2..=(n / 2).min(32) {
            values.clear();
            for (i, &z) in self.pixels.iter().enumerate() {
                if i / stride % n >= p && !ignored(i) && !ignored(i - p * stride) {
                    values.push(z - self.pixels[i - p * stride]);
                }
            }
            if values.len() < self.pixels.len() / 4 {
                return None;
            }
            let tilt = median(&mut values);
            let cost = values
                .iter()
                .map(|&v| (v - tilt).abs().min(32.))
                .sum::<f64>()
                / values.len() as f64;
            best = best.min(cost);
            costs.push((p, tilt / p as f64, cost));
        }
        if best > 12. {
            return None;
        }
        costs
            .into_iter()
            .find(|a| a.2 <= best * 1.25)
            .map(|(p, t, _)| (p, t))
    }

    fn palette(&self, skip: &[usize], pitch: [(usize, f64); 2]) -> Option<Palette> {
        let [(w, dx), (h, dy)] = pitch;
        if w * h * 8 > self.pixels.len() || w.min(h) < 3 {
            return None;
        }
        let mut votes = vec![Vec::new(); w * h];
        for (i, &p) in self.pixels.iter().enumerate() {
            let (x, y) = (i % self.w, i / self.w);
            if skip.contains(&(y / 8 * self.w.div_ceil(8) + x / 8)) {
                continue;
            }
            votes[y % h * w + x % w].push(p - dx * x as f64 - dy * y as f64);
        }
        let mut levels = Vec::with_capacity(votes.len());
        for v in &mut votes {
            if v.len() < 3 {
                return None;
            }
            levels.push(median(v));
        }
        let mut sorted = levels.clone();
        sorted.sort_unstable_by(f64::total_cmp);
        let low = sorted[sorted.len() / 8];
        let high = sorted[sorted.len() - 1 - sorted.len() / 8];
        let step = (high - low) * 0.5;
        if step < 32. {
            return None;
        }
        let mut mask = Vec::with_capacity(w * h);
        for p in levels {
            let f = (p - low) / step;
            let z = f.round().clamp(0., 2.);
            if (z - f).abs() > 0.32 {
                return None;
            }
            mask.push(z as u8);
        }
        let value = |x: usize, y: usize| mask[y % h * w + x % w];
        let mut axes = [true; 2];
        let mut half = 0;
        for y in 0..h {
            for x in 0..w {
                if value(x, y) != 1 {
                    continue;
                }
                half += 1;
                axes[0] &= value(x + w - 1, y).abs_diff(value(x + 1, y)) == 2;
                axes[1] &= value(x, y + h - 1).abs_diff(value(x, y + 1)) == 2;
            }
        }
        if half * 16 < w * h || axes[0] == axes[1] {
            return None;
        }
        Some(Palette {
            w,
            h,
            mask,
            vertical: axes[1],
        })
    }
}

#[derive(PartialEq)]
struct Palette {
    w: usize,
    h: usize,
    mask: Vec<u8>,
    vertical: bool,
}

type Fit = [f64; 4];
fn predict(f: Fit, row: Fit) -> f64 {
    f.iter().zip(row).map(|(a, b)| a * b).sum()
}

impl Palette {
    fn variables(&self, c: usize, x: usize, y: usize) -> Fit {
        let (mut i, mut j) = if c == 0 { (x / 2, y / 2) } else { (x, y) };
        let level = |i: usize, j: usize| self.mask[j % self.h * self.w + i % self.w];
        if c == 0 && level(i, j) == 1 {
            if self.vertical {
                j += if y % 2 == 0 { self.h - 1 } else { 1 };
            } else {
                i += if x % 2 == 0 { self.w - 1 } else { 1 };
            }
        }
        [1., x as f64, y as f64, f64::from(level(i, j))]
    }

    fn fit(
        &self,
        r: &Repairer,
        c: usize,
        width: usize,
        height: usize,
        skip: &[usize],
        clip: f64,
    ) -> Option<Fit> {
        let (stride, _, grid) = r.comp_grid(c);
        let mut f = None;
        for _ in 0..4 {
            let mut gram = [[0.; 6]; 6];
            let mut rhs = [0.; 4];
            let mut used = 0;
            for y in 0..height {
                for x in 0..width {
                    let g = grid[y / 8 * stride + x / 8];
                    if skip.contains(&(g / r.ns)) {
                        continue;
                    }
                    let z = f64::from(r.pix[g][y % 8 * 8 + x % 8]);
                    let row = self.variables(c, x, y);
                    if f.is_some_and(|t| (z - predict(t, row)).abs() > clip) {
                        continue;
                    }
                    used += 1;
                    for j in 0..4 {
                        for k in 0..4 {
                            gram[j][k] += row[j] * row[k];
                        }
                        rhs[j] += row[j] * z;
                    }
                }
            }
            if used * 4 < width * height * 3 {
                return None;
            }
            gram[4][4] = 1.;
            gram[5][5] = 1.;
            let inv = surface::inverse(gram)?;
            f = Some(std::array::from_fn(|i| {
                (0..4).map(|j| inv[i][j] * rhs[j]).sum()
            }));
        }
        f
    }

    fn targets(&self, r: &Repairer, main: usize, skip: &[usize]) -> Option<Vec<Block>> {
        self.extrapolate(r, main, skip, r.geo().x, r.geo().y)
    }

    fn consensus(&self, r: &Repairer, main: usize, skip: &[usize]) -> Option<Vec<Block>> {
        let geo = r.geo();
        let (w, h) = (geo.x / 16, geo.y / 16);
        if w < 3 || h < 3 || w * h < 16 {
            return None;
        }
        let mut omitted = skip.to_vec();
        let slot = r.ns - 3 + main;
        let mut full = Vec::new();
        for pass in 0..2 {
            let strong = self.fit(r, main, w * 8, h * 8, &omitted, 22.)?;
            let mut disputed = Vec::new();
            full.clear();
            for y in 0..h {
                for x in 0..w {
                    let m = y * geo.mcux + x;
                    if omitted.contains(&m) {
                        continue;
                    }
                    let g = m * r.ns + slot;
                    let tile = std::array::from_fn(|i| {
                        predict(strong, self.variables(main, 8 * x + i % 8, 8 * y + i / 8)) as f32
                    });
                    let target = fdct(&tile);
                    let b = r.d.coef_block(g);
                    let q = &r.qt[main];
                    let dc = ((b[0] * q[0] - target[0]).abs() - q[0] * 0.5) / 8.;
                    let ac = error(&b, q, &target).1 / 2.5;
                    let severity = dc.max(ac);
                    if severity > 1. {
                        disputed.push((m, severity));
                    } else {
                        full.push(m);
                    }
                }
            }
            if disputed.is_empty() {
                break;
            }
            if pass == 0 {
                let peak = disputed.iter().map(|v| v.1).fold(0., f32::max);
                omitted.extend(
                    disputed
                        .into_iter()
                        .filter_map(|(m, v)| (v == peak).then_some(m)),
                );
            } else {
                omitted.extend(disputed.into_iter().map(|(m, _)| m));
            }
        }
        if full.len() * 4 < 3 * w * h {
            return None;
        }
        for c in (0..3).filter(|&c| c != main) {
            let first = if c == 0 { 0 } else { r.ns - 3 + c };
            let count = if c == 0 { 4 } else { 1 };
            let means: Vec<_> = full
                .iter()
                .map(|&m| {
                    let start = m * r.ns + first;
                    let mean = r.d.dc[start..start + count]
                        .iter()
                        .map(|&v| v as f64)
                        .sum::<f64>()
                        * f64::from(r.qt[c][0])
                        / (8 * count) as f64;
                    ((m % geo.mcux) as f64, (m / geo.mcux) as f64, mean)
                })
                .collect();
            let mut across = Vec::new();
            let mut down = Vec::new();
            for (i, &(x, y, z)) in means.iter().enumerate() {
                for &(u, v, f) in &means[..i] {
                    if y == v {
                        across.push((z - f) / (x - u));
                    }
                    if x == u {
                        down.push((z - f) / (y - v));
                    }
                }
            }
            if across.len() < 8 || down.len() < 8 {
                return None;
            }
            let (dx, dy) = (median(&mut across), median(&mut down));
            let offset = |(x, y, z): (f64, f64, f64)| z - dx * x - dy * y;
            let mut values: Vec<_> = means.iter().copied().map(offset).collect();
            let level = median(&mut values);
            for (&m, &sample) in full.iter().zip(&means) {
                if (offset(sample) - level).abs() > 6. && !omitted.contains(&m) {
                    omitted.push(m);
                }
            }
        }
        self.extrapolate(r, main, &omitted, 16 * w, 16 * h)
    }

    fn extrapolate(
        &self,
        r: &Repairer,
        main: usize,
        skip: &[usize],
        width: usize,
        height: usize,
    ) -> Option<Vec<Block>> {
        let geo = r.geo();
        let mut targets = vec![[0.; 64]; r.pix.len()];
        for c in 0..3 {
            let d = if c == 0 { 1 } else { 2 };
            let (w, h) = (geo.x.div_ceil(d), geo.y.div_ceil(d));
            let fit = self.fit(
                r,
                c,
                width.div_ceil(d),
                height.div_ceil(d),
                skip,
                if c == main { 22. } else { 6. },
            )?;
            if (c == main && fit[3].abs() < 32.) || (c == 0 && fit[3].abs() < 1.) {
                return None;
            }
            for (g, b) in targets.iter_mut().enumerate() {
                if geo.blk_comp[g] != c {
                    continue;
                }
                let x = geo.blk_bx[g] * 8;
                let y = geo.blk_by[g] * 8;
                if x >= w || y >= h {
                    continue;
                }
                let tile = std::array::from_fn(|k| {
                    predict(
                        fit,
                        self.variables(c, (x + k % 8).min(w - 1), (y + k / 8).min(h - 1)),
                    ) as f32
                });
                *b = fdct(&tile);
            }
        }
        Some(targets)
    }
}

fn error(b: &Block, q: &Block, goal: &Block) -> (f32, f32) {
    let mut energy = 0.;
    let mut peak = 0f32;
    for k in 1..64 {
        let e = ((b[k] * q[k] - goal[k]).abs() - q[k] * 0.5 - 0.375).max(0.);
        energy += e * e;
        peak = peak.max(e);
    }
    (energy.sqrt(), peak)
}

fn locate(r: &Repairer, b: &[Block], targets: &[Block], main: usize) -> Option<Vec<usize>> {
    let geo = r.geo();
    let mut marked = 0;
    let mut strong = false;
    let mut out = vec![];
    for m in 0..r.d.n {
        let group = (m * r.ns..(m + 1) * r.ns).filter(|&g| {
            let d = if geo.blk_comp[g] == 0 { 1 } else { 2 };
            8 * geo.blk_bx[g] * d < geo.x && 8 * geo.blk_by[g] * d < geo.y
        });
        if group.clone().any(|g| {
            let q = r.qt[geo.blk_comp[g]][0];
            (b[g][0] * q - targets[g][0]).abs() > q * 0.5 + 8.
        }) {
            marked += 1;
            continue;
        }
        for g in group {
            let c = geo.blk_comp[g];
            let (norm, peak) = error(&b[g], &r.qt[c], &targets[g]);
            if peak > 3.25 && norm > 3.5 {
                if out.len() == 2 {
                    return None;
                }
                strong |= peak >= 5.;
                out.push(g);
            } else if norm > 4. || (c == main && peak > 2.5) {
                return None;
            }
        }
    }
    (marked * 8 <= r.d.n && strong).then_some(out)
}

fn source(r: &Repairer, tries: i64) -> Option<usize> {
    let geo = r.geo();
    if r.ns != 6
        || geo.hv != [(2, 2), (1, 1), (1, 1)]
        || !(24..=128).contains(&r.d.n)
        || geo.mcux.min(geo.mcuy) < 4
        || r.d.ac.len() < 12 * r.d.n
        || r.d.buf.len() > 32768
        || r.data.len() > 1 << 20
        || tries >= r.max_tries
        || !byte_repair::complete(r)
        || !r.d.hdr().allow_ycbcr
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !r.d.hdr().comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
    {
        return None;
    }
    let energy = |slot: usize| {
        r.pix
            .chunks_exact(6)
            .filter(|group| {
                let b = &group[slot];
                b.iter().copied().fold(f32::NEG_INFINITY, f32::max)
                    - b.iter().copied().fold(f32::INFINITY, f32::min)
                    > 64.
            })
            .count()
    };
    let mut sources = (4..6).filter(|&s| energy(s) * 4 >= r.d.n * 3);
    let slot = sources.next()?;
    if sources.next().is_some() || (0..4).map(energy).sum::<usize>() > r.d.n {
        return None;
    }
    Some(slot)
}

type Flip = (usize, u8);

pub(in crate::jpeg) fn assess(
    r: &mut Repairer,
    prior: Option<Flip>,
    can_pair: bool,
    tries: &mut i64,
) -> Option<Verified> {
    let slot = source(r, *tries)?;
    let mut skip = Vec::new();
    if let Some((p, k)) = prior {
        skip.push(containing_block(r, p, k)? / r.ns);
    }
    let main = r.geo().slot_comp[slot];
    let field = Samples::from(r, slot);
    let pitch = [field.pitch(false, &skip)?, field.pitch(true, &skip)?];
    let pattern = field.palette(&skip, pitch)?;
    let blocks = r.d.coef_array();
    let first = pattern.targets(r, main, &skip);
    let steady = first.as_ref().and_then(|goals| {
        aligned(
            r, main, can_pair, tries, &field, &pattern, &blocks, goals, skip,
        )
    });
    let slipped = prior.and_then(|p| {
        let check = Evidence::new(r, p, slot, &field, pattern, blocks, first)?;
        check.slip(r, p, tries)
    });
    match (steady, slipped) {
        (Some(a), Some(b)) if a.bytes != b.bytes => None,
        (Some(fix), _) | (_, Some(fix)) => Some(fix),
        _ => None,
    }
}

#[allow(clippy::too_many_arguments)]
fn aligned(
    r: &mut Repairer,
    main: usize,
    can_pair: bool,
    tries: &mut i64,
    field: &Samples,
    pattern: &Palette,
    blocks: &[Block],
    first: &[Block],
    mut skip: Vec<usize>,
) -> Option<Verified> {
    let sites = locate(r, blocks, first, main)?;
    if sites.len() > 1 && !can_pair {
        return None;
    }
    for &g in &sites {
        if skip.contains(&(g / r.ns)) {
            return None;
        }
        skip.push(g / r.ns);
    }
    let held_out = [field.pitch(false, &skip)?, field.pitch(true, &skip)?];
    if &field.palette(&skip, held_out)? != pattern {
        return None;
    }
    let second = pattern.targets(r, main, &skip)?;
    if locate(r, blocks, &second, main)? != sites
        || motifs::encode(r, blocks)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    r.blkpos_init();
    let mut bytes = r.data.as_ref().clone();
    let mut expected = blocks.to_vec();
    let mut flips = vec![];
    for g in sites {
        let c = r.geo().blk_comp[g];
        let q = &r.qt[c];
        let length = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
        if !(1..=1024).contains(&length) || tries.checked_add(length)? > r.max_tries {
            return None;
        }
        let (positions, choices, n) = r.aligned_ac_options(g, r.raw_index());
        *tries += n;
        if *tries > r.max_tries {
            return None;
        }
        let mut pick = None;
        for ((at, bit), b) in positions.into_iter().zip(choices) {
            if b[0] != expected[g][0]
                || [first[g], second[g]].iter().any(|goal| {
                    let (norm, peak) = error(&b, q, goal);
                    norm > if c == main { 2. } else { 3.5 }
                        || peak > if c == main { 1.75 } else { 2.5 }
                })
            {
                continue;
            }
            if pick.replace((at, bit, b)).is_some() {
                return None;
            }
        }
        let (at, bit, b) = pick?;
        if bytes[at] == 255
            || bytes[at] ^ (128 >> bit) == 255
            || !(1..64).any(|k| expected[g][k] != b[k] && b[k] != 0. && second[g][k] * b[k] > 0.)
        {
            return None;
        }
        bytes[at] ^= 128 >> bit;
        flips.push((at, bit));
        expected[g] = b;
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.coef_array() != expected
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || edit_vote::contradiction(&fixed)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
        || motifs::encode(&fixed, &expected)? != bytes
    {
        return None;
    }
    Some(Verified {
        bytes,
        flips,
        why: "repeated color boundaries and independent shading fits identify the damaged detail",
    })
}

struct Evidence {
    main: usize,
    pattern: Palette,
    blocks: Vec<Block>,
    goals: [Vec<Block>; 2],
    protected: Vec<bool>,
    sites: Vec<usize>,
    drift_only: bool,
}

fn visible(r: &Repairer, g: usize) -> bool {
    let geo = r.geo();
    let d = if geo.blk_comp[g] == 0 { 1 } else { 2 };
    8 * geo.blk_bx[g] * d < geo.x && 8 * geo.blk_by[g] * d < geo.y
}

fn scan_weak(
    r: &Repairer,
    slot: usize,
    blocks: &[Block],
    goal: &[Block],
) -> Option<(Vec<bool>, Vec<usize>)> {
    let main = r.geo().slot_comp[slot];
    let mut protected = vec![false; r.d.n];
    let mut sites = Vec::new();
    for (m, mark) in protected.iter_mut().enumerate() {
        let start = m * r.ns;
        let g = start + slot;
        let q = &r.qt[main];
        let (energy, peak) = error(&blocks[g], q, &goal[g]);
        if (blocks[g][0] * q[0] - goal[g][0]).abs() > q[0] * 0.5 + 8. && peak > 12. {
            *mark = true;
            continue;
        }
        if energy > 4. || peak > 2.5 {
            return None;
        }
        for j in start..start + r.ns {
            if j == g || !visible(r, j) {
                continue;
            }
            let c = r.geo().blk_comp[j];
            let (norm, high) = error(&blocks[j], &r.qt[c], &goal[j]);
            if high > 6. && norm > 7. {
                if sites.len() == 2 {
                    return None;
                }
                sites.push(j);
            } else if norm > 4. || high > 3.25 {
                return None;
            }
        }
    }
    (!sites.is_empty() && protected.iter().filter(|&&v| v).count() * 8 <= r.d.n)
        .then_some((protected, sites))
}

fn flip_at(r: &Repairer, p: usize) -> Option<Flip> {
    let at = r.d.start + *r.raw_index().get(p / 8)?;
    let k = (p % 8) as u8;
    (r.data[at] != 255 && r.data[at] ^ (128 >> k) != 255).then_some((at, k))
}

fn certified(r: &Repairer, blocks: &[Block]) -> bool {
    byte_repair::complete(r)
        && edit_vote::consistency(r) == Some(true)
        && r.first_conflict().is_none()
        && !edit_vote::contradiction(r)
        && !(0..r.d.n).any(|m| feasible::conflicts(r, m))
        && motifs::encode(r, blocks).as_deref() == Some(r.data.as_slice())
}

impl Evidence {
    fn learn(r: &Repairer, prior: Flip, tries: i64) -> Option<Self> {
        let slot = source(r, tries)?;
        let skip = [containing_block(r, prior.0, prior.1)? / r.ns];
        let field = Samples::from(r, slot);
        let pitch = [field.pitch(false, &skip)?, field.pitch(true, &skip)?];
        let pattern = field.palette(&skip, pitch)?;
        let first = pattern.targets(r, r.geo().slot_comp[slot], &skip)?;
        Self::new(
            r,
            prior,
            slot,
            &field,
            pattern,
            r.d.coef_array(),
            Some(first),
        )
    }

    fn new(
        r: &Repairer,
        prior: Flip,
        slot: usize,
        field: &Samples,
        pattern: Palette,
        blocks: Vec<Block>,
        first: Option<Vec<Block>>,
    ) -> Option<Self> {
        if r.d.buf.len() > 8192 {
            return None;
        }
        let main = r.geo().slot_comp[slot];
        let drift_only = first.is_none();
        if edit_vote::consistency(r)? && drift_only {
            return None;
        }
        let mut skip = vec![containing_block(r, prior.0, prior.1)? / r.ns];
        let first = match first {
            Some(regular) => regular,
            None => pattern.consensus(r, main, &skip)?,
        };
        let (protected, sites) = scan_weak(r, slot, &blocks, &first)?;
        for &g in &sites {
            if !skip.contains(&(g / r.ns)) {
                skip.push(g / r.ns);
            }
        }
        let held = [field.pitch(false, &skip)?, field.pitch(true, &skip)?];
        if field.palette(&skip, held)? != pattern {
            return None;
        }
        let second = if drift_only {
            pattern.consensus(r, main, &skip)?
        } else {
            pattern.targets(r, main, &skip)?
        };
        let (again, other) = scan_weak(r, slot, &blocks, &second)?;
        if protected != again
            || sites != other
            || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice()
        {
            return None;
        }
        Some(Self {
            main,
            pattern,
            blocks,
            goals: [first, second],
            protected,
            sites,
            drift_only,
        })
    }

    fn fits(&self, r: &Repairer, g: usize, b: &Block) -> bool {
        let q = &r.qt[r.geo().blk_comp[g]];
        self.goals.iter().all(|goal| {
            let (norm, peak) = error(b, q, &goal[g]);
            norm <= 3.5 && peak <= 2.5
        })
    }

    fn span(&self, r: &Repairer) -> Option<(usize, usize)> {
        match self.sites.as_slice() {
            &[g] => Some((g, g)),
            &[a, b] if self.drift_only && a + 1 == b && a / r.ns == b / r.ns => {
                let geo = r.geo();
                let m = a / r.ns;
                if (m % geo.mcux + 1) * 16 > geo.x
                    || (m / geo.mcux + 1) * 16 > geo.y
                    || geo.blk_comp[a] == geo.blk_comp[b]
                    || geo.blk_comp[a] == self.main
                    || geo.blk_comp[b] == self.main
                    || self.protected[m]
                {
                    return None;
                }
                Some((a, b))
            }
            _ => None,
        }
    }

    fn displaced(&self, r: &Repairer, after: &[Block], a: usize, b: usize) -> bool {
        let iv = &r.d.iv[r.d.interval_of_mcu((a / r.ns) as i64)];
        [a, b].into_iter().all(|g| {
            let c = r.geo().blk_comp[g];
            let q = r.qt[c][0];
            let shift = after[g][0] - self.blocks[g][0];
            if shift.abs() * q <= 8. + 1.5 * q
                || !self.fits(r, g, &after[g])
                || !self.goals.iter().all(|target| {
                    (1..64).any(|k| {
                        after[g][k] != self.blocks[g][k] && after[g][k] * target[g][k] > 0.
                    })
                })
            {
                return false;
            }
            let mut count = 0;
            for j in b + 1..iv.m1 as usize * r.ns {
                if r.geo().blk_comp[j] != c {
                    continue;
                }
                if after[j][0] - self.blocks[j][0] != shift {
                    return false;
                }
                if visible(r, j) && !self.protected[j / r.ns] {
                    count += 1;
                }
            }
            count >= 4
        })
    }

    fn repeated_row(
        &self,
        r: &Repairer,
        after: &[Block],
        from: usize,
        a: usize,
        prior_mcu: usize,
    ) -> bool {
        let geo = r.geo();
        let y = geo.blk_by[a];
        if from + 1 != a
            || geo.blk_comp[from] != 0
            || geo.blk_comp[a] != 0
            || geo.blk_by[from] != y
            || self.blocks[from][0] != after[from][0]
            || self.blocks[from] == after[from]
        {
            return false;
        }
        let (stride, _, grid) = r.comp_grid(0);
        let mut found = false;
        for old in 0..y {
            if old / 2 == y / 2 || (y - old) * 8 % (2 * self.pattern.h) != 0 {
                continue;
            }
            let mut witnesses = 0;
            for x in 0..2 * (geo.x / 16) {
                let donor = grid[old * stride + x];
                let site = grid[y * stride + x];
                if [donor, site]
                    .into_iter()
                    .any(|g| g / r.ns == prior_mcu || self.protected[g / r.ns])
                    || self.blocks[donor] != after[donor]
                    || self.blocks[donor] != after[site]
                {
                    return false;
                }
                if site / r.ns != a / r.ns
                    && after[site] == self.blocks[site]
                    && after[site][1..]
                        .iter()
                        .filter(|&&v| v != 0.)
                        .take(4)
                        .count()
                        == 4
                {
                    witnesses += 1;
                }
            }
            if witnesses < 4 {
                return false;
            }
            found = true;
        }
        found
    }

    fn consistent(
        &self,
        r: &Repairer,
        fixed: &Repairer,
        g: usize,
        from: usize,
        prior_mcu: usize,
    ) -> bool {
        if !byte_repair::complete(fixed) {
            return false;
        }
        let after = fixed.d.coef_array();
        if let &[a, b] = self.sites.as_slice() {
            if !self.displaced(r, &after, a, b) || !self.repeated_row(r, &after, from, a, prior_mcu)
            {
                return false;
            }
        }
        let c = r.geo().blk_comp[g];
        if !self.fits(r, g, &after[g]) || after[g][1..] == self.blocks[g][1..] || c == self.main {
            return false;
        }
        let mut altered = 0;
        let mut drift = false;
        for (i, (prev, b)) in self.blocks.iter().zip(&after).enumerate() {
            if b == prev {
                continue;
            }
            if i < from || r.geo().blk_comp[i] == self.main {
                return false;
            }
            if b[1..] != prev[1..] {
                if i > g || !visible(r, i) || !self.fits(r, i, b) {
                    return false;
                }
                altered += b[1..]
                    .iter()
                    .zip(&prev[1..])
                    .filter(|(a, z)| a != z)
                    .count();
            }
            drift |= b[0] != prev[0];
        }
        if altered < 2 || !certified(fixed, &after) {
            return false;
        }
        if !drift {
            return !self.drift_only
                && from == g
                && self.goals.iter().all(|goal| {
                    (1..64)
                        .any(|k| after[g][k] != self.blocks[g][k] && after[g][k] * goal[g][k] > 0.)
                })
                && (0..r.ns).all(|s| {
                    let j = g / r.ns * r.ns + s;
                    let q = r.qt[r.geo().blk_comp[j]][0];
                    !visible(r, j)
                        || self
                            .goals
                            .iter()
                            .all(|t| (after[j][0] * q - t[j][0]).abs() <= 0.5 * q + 8.)
                });
        }
        self.coherent_tail(fixed, &after, g)
    }

    fn coherent_tail(&self, r: &Repairer, after: &[Block], g: usize) -> bool {
        let Some(refit) = self.pattern.targets(r, self.main, &[g / r.ns]) else {
            return false;
        };
        let mut support = [0usize; 3];
        for (j, b) in after.iter().enumerate() {
            if !visible(r, j) || self.protected[j / r.ns] {
                continue;
            }
            let q = r.qt[r.geo().blk_comp[j]][0];
            let expected = refit[j][0];
            let margin = q * 0.5 + 8.;
            if (b[0] * q - expected).abs() > margin {
                return false;
            }
            if j > g && (self.blocks[j][0] * q - expected).abs() > margin + q {
                support[r.geo().blk_comp[j]] += 1;
            }
        }
        if self.sites.len() == 2 {
            self.sites
                .iter()
                .all(|&i| support[r.geo().blk_comp[i]] >= 4)
        } else {
            support.iter().sum::<usize>() >= 4
        }
    }

    fn slip(&self, r: &mut Repairer, prior: Flip, tries: &mut i64) -> Option<Verified> {
        let (first, g) = self.span(r)?;
        let m = g / r.ns;
        let prior_mcu = containing_block(r, prior.0, prior.1)? / r.ns;
        if prior_mcu == m {
            return None;
        }
        let start = usize::try_from(r.d.blk_pos[m * r.ns]).ok()?;
        let end = usize::try_from(r.ac_block_stop(first)).ok()?;
        if end.checked_sub(start)? > 1536 || tries.checked_add((end - start) as i64)? > r.max_tries
        {
            return None;
        }
        r.blkpos_init();
        let mut work = 1usize << 20;
        let mut checks = 32usize.min((16 << 20) / (r.data.len() + r.pix.len() * 256));
        let mut samples = 1usize << 20;
        let mut trial = None;
        let mut answer = None;
        let mut local = None;
        let mut resolved = false;
        for p in start..end {
            let Some((at, bit)) = flip_at(r, p) else {
                continue;
            };
            if at == prior.0 || bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0 {
                continue;
            }
            *tries += 1;
            let cand = r.trial_flip(&mut trial, at, bit, (0, r.d.n as i64));
            work = work.checked_sub(1 + cand.nrec() + cand.rec.ra.len())?;
            if cand.status == Status::Pending {
                return None;
            }
            if cand.status != Status::Valid || cand.shift != 0 {
                continue;
            }
            let from = usize::try_from(cand.g0?).ok()?;
            if from > first || from + cand.nrec() <= g {
                continue;
            }
            let mut block = [0.; 64];
            for &a in &cand.rec.ra {
                if (a >> 17) as usize == g {
                    let k = crate::jpeg::scan::ZIGZAG[((a >> 11) & 63) as usize];
                    block[k] = ((a & 2047) - 1024) as f32;
                }
            }
            if !self.fits(r, g, &block) {
                continue;
            }
            checks = checks.checked_sub(1)?;
            let mut bytes = r.data.as_ref().clone();
            bytes[at] ^= 128 >> bit;
            let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
            if fixed.d.dc != r.d.dc {
                samples = samples.checked_sub(4 * fixed.pix.len() * 64)?;
            }
            if !self.consistent(r, &fixed, g, from, prior_mcu) {
                continue;
            }
            let alternate = (from == g
                && cand.nrec() == 1
                && self.sites == [g]
                && fixed.d.blk_pos == r.d.blk_pos
                && fixed.d.dc == r.d.dc)
                .then(|| fixed.d.coef_block(g));
            if answer.is_some() {
                if resolved {
                    return None;
                }
                resolved = true;
                if !order::prefer_second(
                    r,
                    &self.blocks,
                    &self.protected,
                    self.main,
                    prior_mcu,
                    g,
                    [&local?, &alternate?],
                )? {
                    continue;
                }
            }
            local = alternate;
            answer = Some(Verified {
                bytes,
                flips: vec![(at, bit)],
                why:
                    "repeated screen detail and restored predictor values confirm a code correction",
            });
        }
        if resolved {
            answer.as_mut()?.why =
                "repeated screen detail and independent chroma order identify an AC code";
        }
        answer
    }
}

fn replayed(r: &Repairer, original: &[u8], (p, k): Flip) -> bool {
    original.len() == r.data.len()
        && p < original.len()
        && k < 8
        && original[p] ^ r.data[p] == 128 >> k
        && original[..p] == r.data[..p]
        && original[p + 1..] == r.data[p + 1..]
}

pub(in crate::jpeg) fn second(
    r: &mut Repairer,
    original: &[u8],
    prior: Flip,
    tries: &mut i64,
) -> Option<Correction> {
    if source(r, *tries).is_none() || !replayed(r, original, prior) {
        return None;
    }
    let evidence = Evidence::learn(r, prior, *tries)?;
    let fix = evidence.slip(r, prior, tries)?;
    let &(offset, bit) = fix.flips.first()?;
    if offset >= prior.0 {
        return None;
    }
    let input = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    let site = evidence.sites[0];
    if !byte_repair::complete(&input)
        || input.d.blk_pos[..=site] != r.d.blk_pos[..=site]
        || input.d.coef_block(site) != evidence.blocks[site]
    {
        return None;
    }
    Some(Correction {
        bytes: fix.bytes,
        offset,
        bit,
    })
}

pub(in crate::jpeg) fn alternative(
    r: &mut Repairer,
    original: &[u8],
    prior: Flip,
    tries: &mut i64,
) -> Option<Verified> {
    if source(r, *tries).is_none()
        || !replayed(r, original, prior)
        || original[prior.0] == 255
        || r.data[prior.0] == 255
        || edit_vote::consistency(r) != Some(false)
    {
        return None;
    }
    let evidence = Evidence::learn(r, prior, *tries)?;
    let &[a, b] = evidence.sites.as_slice() else {
        return None;
    };
    if b / r.ns <= a / r.ns + 1
        || containing_block(r, prior.0, prior.1)? != b
        || r.d.u_of(prior.0) * 8 + i64::from(prior.1) < r.dc_amplitude(b).0 as i64
    {
        return None;
    }
    for &g in &[a, b] {
        for j in g / r.ns * r.ns..(g / r.ns + 1) * r.ns {
            let q = r.qt[r.geo().blk_comp[j]][0];
            if visible(r, j)
                && evidence
                    .goals
                    .iter()
                    .any(|t| (evidence.blocks[j][0] * q - t[j][0]).abs() > q * 0.5 + 8.)
            {
                return None;
            }
        }
    }
    let first = r.dc_amplitude(b).0;
    let last = usize::try_from(r.ac_block_stop(b)).ok()?;
    let length = last.checked_sub(first)?;
    let earlier = r.ac_block_stop(a).checked_sub(r.d.blk_pos[a])?;
    if earlier <= 0
        || earlier > 1024
        || length > 128
        || tries.checked_add(earlier + length as i64)? > r.max_tries
        || length.checked_mul(r.data.len() + r.pix.len() * 512)? > 32 << 20
    {
        return None;
    }
    r.blkpos_init();
    let (locations, options, n) = r.aligned_ac_options(a, r.raw_index());
    *tries += n;
    let mut pick = None;
    for (site, block) in locations.into_iter().zip(options) {
        if evidence.fits(r, a, &block) && pick.replace((site, block)).is_some() {
            return None;
        }
    }
    let ((p, k), earlier) = pick?;
    if p >= prior.0
        || r.data[p] == 255
        || r.data[p] ^ (128 >> k) == 255
        || bit_consensus::amplitudes(r, p)? & (128 >> k) == 0
    {
        return None;
    }
    let Some(mode) = (1..64).find(|&j| earlier[j] != evidence.blocks[a][j]) else {
        return None;
    };
    if earlier[mode] == 0.
        || !evidence
            .goals
            .iter()
            .all(|t| t[a][mode] * earlier[mode] > 0.)
    {
        return None;
    }
    let input = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    if input.d.valid {
        return None;
    }
    let mut expected = evidence.blocks;
    expected[a] = earlier;
    let before = expected[b];
    let mut answer = None;
    for pos in first..last {
        let Some((offset, bit)) = flip_at(r, pos) else {
            continue;
        };
        if offset == prior.0 {
            continue;
        }
        if *tries >= r.max_tries {
            return None;
        }
        *tries += 1;
        let mut bytes = original.to_vec();
        bytes[p] ^= 128 >> k;
        bytes[offset] ^= 128 >> bit;
        let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
        if !byte_repair::complete(&fixed) || fixed.d.blk_pos != r.d.blk_pos {
            continue;
        }
        let changed = fixed.d.coef_block(b);
        if changed[0] != expected[b][0]
            || evidence.goals.iter().any(|goal| {
                let (norm, peak) = error(&changed, &r.qt[r.geo().blk_comp[b]], &goal[b]);
                norm > 3.5 || peak > 2.5
            })
        {
            continue;
        }
        expected[b] = changed;
        if fixed.d.coef_array() != expected || !certified(&fixed, &expected) {
            continue;
        }
        if bit_consensus::amplitudes(&fixed, offset)? & (128 >> bit) != 0
            || !evidence
                .goals
                .iter()
                .all(|t| (1..64).any(|i| changed[i] * t[b][i] > 0. && changed[i] != before[i]))
            || answer.is_some()
        {
            return None;
        }
        answer = Some(Verified {
            bytes,
            flips: vec![(offset, bit), (p, k)],
            why: "independent screen amplitudes and restored codebook reject an earlier code edit",
        });
    }
    answer
}
