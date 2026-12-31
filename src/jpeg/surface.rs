use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, edit_vote, feasible, motifs,
    repair::Status,
    scan::{dct_basis, Block, ZIGZAG},
    Repairer,
};

pub(super) mod chroma;

type Basis = [f64; 6];
type Matrix = [Basis; 6];

fn dot(a: Basis, b: Basis) -> f64 {
    (0..6).map(|i| a[i] * b[i]).sum()
}

pub(super) fn inverse(mut g: Matrix) -> Option<Matrix> {
    let mut v = [[0.; 6]; 6];
    for i in 0..6 {
        v[i][i] = 1.;
    }
    for i in 0..6 {
        let pivot = (i..6).max_by(|&a, &b| g[a][i].abs().total_cmp(&g[b][i].abs()))?;
        g.swap(i, pivot);
        v.swap(i, pivot);
        let scale = g[i][i];
        if scale.abs() < 1e-8 {
            return None;
        }
        for k in 0..6 {
            g[i][k] /= scale;
            v[i][k] /= scale;
        }
        for j in 0..6 {
            if i == j {
                continue;
            }
            let s = g[j][i];
            for k in 0..6 {
                g[j][k] -= s * g[i][k];
                v[j][k] -= s * v[i][k];
            }
        }
    }
    Some(v)
}

fn axis(start: usize, size: usize) -> [[f64; 3]; 8] {
    std::array::from_fn(|k| {
        let mut coeff = [0.; 3];
        for p in 0..8 {
            let x = (2 * (start + p).min(size - 1) + 1) as f64 / size as f64 - 1.;
            let w = f64::from(dct_basis()[p * 8 + k]);
            coeff[0] += w;
            coeff[1] += x * w;
            coeff[2] += x * x * w;
        }
        if k != 0 {
            coeff[0] = 0.;
        }
        coeff
    })
}

struct Model {
    terms: Vec<[Basis; 64]>,
    inv: Matrix,
}

struct Loss {
    dc: f64,
    outside: f64,
    worst: f64,
    range: f64,
}

impl Loss {
    fn cost(&self) -> f64 {
        self.dc + 0.25 * self.outside
    }

    fn fits(&self, n: f64) -> bool {
        self.dc <= 0.125 * n && self.outside <= 0.25 * n && self.worst <= 16. && self.range >= 8.
    }
}

impl Model {
    fn new(w: usize, h: usize) -> Option<Self> {
        let xs: Vec<_> = (0..w).step_by(8).map(|x| axis(x, w)).collect();
        let ys: Vec<_> = (0..h).step_by(8).map(|y| axis(y, h)).collect();
        let mut gram = [[0.; 6]; 6];
        let mut terms = Vec::with_capacity(xs.len() * ys.len());
        for y in &ys {
            for x in &xs {
                let t: [Basis; 64] = std::array::from_fn(|k| {
                    let (a, b) = (x[k % 8], y[k / 8]);
                    [
                        a[0] * b[0],
                        a[1] * b[0],
                        a[0] * b[1],
                        a[2] * b[0],
                        a[0] * b[2],
                        a[1] * b[1],
                    ]
                });
                for i in 0..6 {
                    for j in 0..6 {
                        gram[i][j] += t[0][i] * t[0][j];
                    }
                }
                terms.push(t);
            }
        }
        Some(Self {
            terms,
            inv: inverse(gram)?,
        })
    }

    fn fit_dc(&self, blocks: &[Block], q: &Block) -> (Basis, f64) {
        let mut rhs = [0.; 6];
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for (a, b) in self.terms.iter().zip(blocks) {
            let mean = f64::from(b[0] * q[0]);
            lo = lo.min(mean);
            hi = hi.max(mean);
            for i in 0..6 {
                rhs[i] += a[0][i] * mean;
            }
        }
        let beta = self.inv.map(|row| dot(row, rhs));
        (beta, (hi - lo) / f64::from(q[0]))
    }

    fn dc_loss(&self, blocks: &[Block], q: &Block, cut: bool) -> Option<(Loss, Basis)> {
        let (beta, range) = self.fit_dc(blocks, q);
        let n = blocks.len() as f64;
        let mut loss = Loss {
            dc: 0.,
            outside: 0.,
            worst: 0.,
            range,
        };
        for (a, b) in self.terms.iter().zip(blocks) {
            loss.dc += ((dot(a[0], beta) - f64::from(b[0] * q[0])) / f64::from(q[0])).powi(2);
            if cut && loss.dc > 0.3 * n {
                return None;
            }
        }
        Some((loss, beta))
    }

    fn loss(&self, blocks: &[Block], q: &Block, cut: bool) -> Option<Loss> {
        self.measure(blocks, q, cut, |_| {}).map(|(loss, _)| loss)
    }

    fn measure(
        &self,
        blocks: &[Block],
        q: &Block,
        cut: bool,
        save: impl FnMut(f64),
    ) -> Option<(Loss, Basis)> {
        let fit = self.dc_loss(blocks, q, cut)?;
        self.ac_loss(blocks, q, fit, cut, save)
    }

    fn ac_loss(
        &self,
        blocks: &[Block],
        q: &Block,
        (mut loss, beta): (Loss, Basis),
        cut: bool,
        mut save: impl FnMut(f64),
    ) -> Option<(Loss, Basis)> {
        let n = blocks.len() as f64;
        for (a, b) in self.terms.iter().zip(blocks) {
            let mut energy = 0.;
            for k in 0..64 {
                let predicted = if k >= 8 && k % 8 != 0 {
                    a[k][5] * beta[5]
                } else {
                    dot(a[k], beta)
                };
                let err = (predicted - f64::from(b[k] * q[k])).abs();
                let step = f64::from(q[k]);
                energy += (err - 0.5 * step - 0.375).max(0.).powi(2);
            }
            save(energy);
            loss.worst = loss.worst.max(energy);
            loss.outside += energy;
            if cut && loss.cost() > 0.3 * n {
                return None;
            }
        }
        Some((loss, beta))
    }
}

struct Trials {
    maxima: [Basis; 64],
    masks: Vec<u64>,
    recoded: Vec<u64>,
    energies: Vec<f64>,
    original_fit: Basis,
    original_modes: u64,
}

impl Trials {
    fn mask(b: &Block) -> u64 {
        (1..64).fold(1, |mask, k| mask | (u64::from(b[k] != 0.) << k))
    }

    fn new(model: &Model, blocks: &[Block], q: &Block, beta: Basis, energies: Vec<f64>) -> Self {
        let mut maxima = [[0f64; 6]; 64];
        for a in &model.terms {
            for k in 1..64 {
                let start = if k >= 8 && k % 8 != 0 { 5 } else { 0 };
                for j in start..6 {
                    maxima[k][j] = maxima[k][j].max(a[k][j].abs());
                }
            }
        }
        Self {
            masks: blocks.iter().map(Self::mask).collect(),
            recoded: vec![0; blocks.len()],
            energies,
            original_fit: beta,
            original_modes: Self::possible_modes(&maxima, beta, q),
            maxima,
        }
    }

    fn possible_modes(maxima: &[Basis; 64], beta: Basis, q: &Block) -> u64 {
        let abs = beta.map(f64::abs);
        let mut modes = 1;
        for k in 1..64 {
            let bound = if k >= 8 && k % 8 != 0 {
                maxima[k][5] * abs[5]
            } else {
                dot(maxima[k], abs)
            };
            if bound - 0.5 * f64::from(q[k]) - 0.375 > 0. {
                modes |= 1 << k;
            }
        }
        modes
    }

    fn loss(
        &self,
        model: &Model,
        blocks: &[Block],
        q: &Block,
        initial: &Loss,
        same_dc: bool,
        cut: bool,
    ) -> Option<Loss> {
        let n = blocks.len() as f64;
        let (mut loss, beta, modes) = if same_dc {
            if cut && initial.dc > 0.3 * n {
                return None;
            }
            let loss = Loss {
                dc: initial.dc,
                range: initial.range,
                worst: 0.,
                outside: 0.,
            };
            (loss, self.original_fit, self.original_modes)
        } else {
            let (loss, beta) = model.dc_loss(blocks, q, cut)?;
            (loss, beta, Self::possible_modes(&self.maxima, beta, q))
        };
        for (i, b) in blocks.iter().enumerate() {
            let changed = self.recoded[i];
            let energy = if same_dc && changed == 0 {
                self.energies[i]
            } else {
                let mut active = modes | if changed == 0 { self.masks[i] } else { changed };
                let a = &model.terms[i];
                let mut energy = 0.;
                while active != 0 {
                    let k = active.trailing_zeros() as usize;
                    active &= active - 1;
                    let predicted = if k >= 8 && k % 8 != 0 {
                        a[k][5] * beta[5]
                    } else {
                        dot(a[k], beta)
                    };
                    let err = (predicted - f64::from(b[k] * q[k])).abs();
                    energy += (err - 0.5 * f64::from(q[k]) - 0.375).max(0.).powi(2);
                }
                energy
            };
            loss.worst = loss.worst.max(energy);
            loss.outside += energy;
            if cut && loss.cost() > 0.3 * n {
                return None;
            }
        }
        Some(loss)
    }
}

fn extrapolates(
    model: &Model,
    observed: &[Block],
    restored: &[Block],
    train_changed: bool,
) -> bool {
    let mut normal = [[0.; 6]; 6];
    let mut rhs = [0.; 6];
    let mut train = 0;
    for (t, (a, b)) in model.terms.iter().zip(observed.iter().zip(restored)) {
        if (a[0] != b[0]) != train_changed {
            continue;
        }
        let x = t[0].map(|v| v / 8.);
        for i in 0..6 {
            rhs[i] += x[i] * f64::from(a[0]);
            for j in 0..6 {
                normal[i][j] += x[i] * x[j];
            }
        }
        train += 1;
    }
    let test = observed.len() - train;
    if train.min(test) < 18 {
        return false;
    }
    let Some(inv) = inverse(normal) else {
        return false;
    };
    let fit = inv.map(|row| dot(row, rhs));
    if fit[3..].iter().map(|x| x * x).sum::<f64>() < 4. {
        return false;
    }
    let delta = observed
        .iter()
        .zip(restored)
        .find_map(|(a, b)| (a[0] != b[0]).then_some(f64::from(b[0] - a[0])))
        .unwrap_or(0.);
    if delta.abs() != 1. {
        return false;
    }
    let mut bias = 0.;
    let (mut training, mut before, mut after) = (0., 0., 0.);
    for (t, (a, b)) in model.terms.iter().zip(observed.iter().zip(restored)) {
        let moved = a[0] != b[0];
        if moved && f64::from(b[0] - a[0]) != delta {
            return false;
        }
        let prediction = dot(t[0], fit) / 8.;
        let residual = f64::from(a[0]) - prediction;
        if moved == train_changed {
            training += residual * residual;
        } else {
            let error = residual + if train_changed { -delta } else { delta };
            before += residual * residual;
            after += error * error;
            bias += error;
        }
    }
    training <= 0.35f64.powi(2) * train as f64
        && before >= 0.75f64.powi(2) * test as f64
        && after <= 0.55f64.powi(2) * test as f64
        && bias.abs() < 0.25 * test as f64
}

fn independent_step(model: &Model, r: &Repairer, fixed: &Repairer) -> bool {
    if r.geo().ncomp != 1 || r.d.blk_pos != fixed.d.blk_pos || r.d.ac != fixed.d.ac {
        return false;
    }
    let (observed, restored) = (r.d.coef_array(), fixed.d.coef_array());
    if observed.len() != model.terms.len() {
        return false;
    }
    [true, false]
        .into_iter()
        .all(|train| extrapolates(model, &observed, &restored, train))
}

fn plausible(b: &[Block]) -> bool {
    let mut fine = 0;
    let mut gradient = 0;
    for p in b {
        if p[1] != 0. || p[8] != 0. {
            gradient += 1;
        }
        if (1..64).any(|k| k / 8 + k % 8 >= 5 && p[k] != 0.) {
            fine += 1;
        }
    }
    gradient * 2 >= b.len() && fine * 4 <= b.len()
}

pub(super) fn repair(
    r: &mut Repairer,
    previous: Option<usize>,
    tries: &mut i64,
) -> Option<Correction> {
    if !byte_repair::complete(r)
        || !matches!(r.geo().ncomp, 1 | 3)
        || r.data.len() > 2 << 20
        || r.d.buf.len() > 8192
        || r.pix.len() > 2048
        || r.max_tries <= 0
        || r.d.ac.is_empty()
        || r.qt.iter().flatten().any(|q| !(1.0..=255.0).contains(q))
        || r.data.get(6..11) != Some(b"JFIF\0")
    {
        return None;
    }
    let (w, h) = (r.geo().x, r.geo().y);
    let count = w.div_ceil(8) * h.div_ceil(8);
    if w.min(h) < 33 || !(36..=512).contains(&count) {
        return None;
    }
    let mut fine = [0usize; 4];
    for &a in &r.d.ac {
        let k = ZIGZAG[((a >> 11) & 63) as usize];
        if k / 8 + k % 8 >= 5 {
            fine[r.geo().blk_comp[(a >> 17) as usize]] += 1;
        }
    }
    if fine[..r.geo().ncomp].iter().all(|&n| n > count) {
        return None;
    }
    let mut model = None;
    let mut best = None;
    let mut work = 24usize << 20;
    let mut symbols = 131072usize;
    let mut verified_input = false;
    r.blkpos_init();
    let geo = r.geo();
    for si in 0..geo.ncomp {
        if fine[si] > count || (geo.ncomp > 1 && geo.hv[si] != (geo.hmax, geo.vmax)) {
            continue;
        }
        let (stride, _, grid) = r.comp_grid(si);
        let ids: Vec<_> = (0..count)
            .map(|i| grid[i / w.div_ceil(8) * stride + i % w.div_ceil(8)])
            .collect();
        let q = &r.qt[si];
        let original: Vec<_> = ids.iter().map(|&g| r.d.coef_block(g)).collect();
        if !plausible(&original) {
            continue;
        }
        if model.is_none() {
            model = Some(Model::new(w, h)?);
        }
        let shape = model.as_ref()?;
        let n = count as f64;
        let fit = shape.dc_loss(&original, q, false)?;
        if fit.0.dc > n * 9. || fit.0.range < 8. {
            continue;
        }
        let mut energies = Vec::with_capacity(count);
        let (initial, beta) =
            shape.ac_loss(&original, q, fit, false, |energy| energies.push(energy))?;
        if initial.fits(n) || (initial.worst < 16. && initial.outside < n * 0.5) {
            continue;
        }
        if !verified_input {
            if motifs::encode(r, &r.d.coef_array())?.as_slice() != r.data.as_slice() {
                return None;
            }
            verified_input = true;
        }
        let mut order = vec![usize::MAX; r.pix.len()];
        for (i, &g) in ids.iter().enumerate() {
            order[g] = i;
        }
        let mut cache = Trials::new(shape, &original, q, beta, energies);
        let mut staged = original.clone();
        let mut winner: Option<(f64, usize, u8)> = None;
        let mut rival = f64::INFINITY;
        for &g in &ids {
            let iv = &r.d.iv[r.d.interval_of_mcu((g / r.ns) as i64)];
            let end = iv.m1 as usize * r.ns;
            let stop = if g + 1 == end {
                *iv.starts.get((iv.m1 - iv.m0) as usize)?
            } else {
                r.d.blk_pos[g + 1]
            };
            for pos in r.d.blk_pos[g] as usize..usize::try_from(stop).ok()? {
                let at = r.d.start + *r.raw_index().get(pos / 8)?;
                let bit = (pos % 8) as u8;
                if r.data[at] == 255 || r.data[at] ^ (128 >> bit) == 255 {
                    continue;
                }
                if *tries >= r.max_tries {
                    return None;
                }
                *tries += 1;
                let c = r.eval_flip(at, bit, (iv.m0, iv.m1));
                symbols = symbols.checked_sub(c.nrec() + 1)?;
                if c.status == Status::Pending {
                    return None;
                }
                if c.status != Status::Valid
                    || c.shift != 0
                    || c.g0 != Some(g as i64)
                    || c.nrec() == 0
                {
                    continue;
                }
                let done = g + c.nrec();
                if done > end || order[g..done].contains(&usize::MAX) {
                    continue;
                }
                let changes = c.delta.as_deref().map_or(0, |d| d[si]);
                let same_dc = changes == 0 && c.rec.rd.as_slice() == &r.d.dc[g..done];
                if same_dc && initial.dc > 0.3 * n {
                    continue;
                }
                work = work.checked_sub(count * 64)?;
                for (j, &dc) in c.rec.rd.iter().enumerate() {
                    let i = order[g + j];
                    cache.recoded[i] = 1;
                    let block = &mut staged[i];
                    *block = [0.; 64];
                    block[0] = dc as f32;
                }
                for &a in &c.rec.ra {
                    let k = (a >> 17) as usize;
                    if !(g..done).contains(&k) {
                        return None;
                    }
                    let mode = ZIGZAG[((a >> 11) & 63) as usize];
                    cache.recoded[order[k]] |= 1 << mode;
                    staged[order[k]][mode] = ((a & 2047) - 1024) as f32;
                }
                if changes != 0 {
                    for &j in &order[done..end] {
                        if j != usize::MAX {
                            staged[j][0] += changes as f32;
                        }
                    }
                }
                let result = cache.loss(shape, &staged, q, &initial, same_dc, true);
                for &i in &order[g..done] {
                    staged[i] = original[i];
                    cache.recoded[i] = 0;
                }
                if changes != 0 {
                    for &i in &order[done..end] {
                        if i != usize::MAX {
                            staged[i][0] = original[i][0];
                        }
                    }
                }
                let Some(loss) = result else { continue };
                let cost = loss.cost();
                if loss.fits(n) && winner.is_none_or(|(prior, _, _)| cost < prior) {
                    if let Some((old, _, _)) = winner {
                        rival = rival.min(old);
                    }
                    winner = Some((cost, at, bit));
                } else {
                    rival = rival.min(cost);
                }
            }
        }
        if let Some((cost, at, bit)) = winner {
            if best.is_some()
                || Some(at) == previous
                || cost + 2. > rival
                || 1.5 * cost > rival
                || initial.cost() < 2. * cost
                || initial.cost() - cost < 6.
            {
                return None;
            }
            best = Some((si, at, bit));
        }
    }
    let (plane, offset, bit) = best?;
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
        || (0..r.pix.len()).any(|g| geo.blk_comp[g] != plane && fixed.pix[g] != r.pix[g])
        || motifs::encode(&fixed, &fixed.d.coef_array())? != bytes
    {
        return None;
    }
    let after = byte_evidence::score(&fixed)?;
    if r.first_conflict().is_none() {
        let gain = byte_evidence::score(r)? - after;
        if r.d.dc == fixed.d.dc {
            if gain <= 0. {
                return None;
            }
            let a = r.d.coef_array();
            let b = fixed.d.coef_array();
            let visible = |i: usize| {
                geo.blk_comp[i] == plane && geo.blk_bx[i] * 8 < geo.x && geo.blk_by[i] * 8 < geo.y
            };
            let supported = (0..a.len()).filter(|&i| a[i] != b[i]).all(|i| {
                visible(i)
                    && (1..64).any(|k| {
                        if b[i][k] == 0. || b[i][k] == a[i][k] {
                            return false;
                        }
                        let mut first = None;
                        for j in 0..a.len() {
                            if !visible(j)
                                || j / r.ns == i / r.ns
                                || a[j] != b[j]
                                || a[j][k] != b[i][k]
                            {
                                continue;
                            }
                            if first.is_some_and(|m| m != j / r.ns) {
                                return true;
                            }
                            first = Some(j / r.ns);
                        }
                        false
                    })
            });
            if !supported {
                return None;
            }
            let iv = byte_repair::Interval {
                offset: r.d.start,
                end: r.d.eoi?,
                mcu: 0,
                count: r.d.n,
            };
            let old = edit_vote::boundaries(r, &iv, &r.pix)?;
            let new = edit_vote::boundaries(r, &iv, &fixed.pix)?;
            if [0, 3, 4].into_iter().any(|k| new[k] >= old[k]) {
                return None;
            }
        } else if r.d.ac == fixed.d.ac {
            let mut changed = (0..r.pix.len()).filter(|&g| {
                r.d.dc[g] != fixed.d.dc[g] && geo.blk_bx[g] * 8 < geo.x && geo.blk_by[g] * 8 < geo.y
            });
            if changed.clone().count() < 4 {
                return None;
            }
            let first = changed.next()?;
            let last = changed.last().unwrap_or(first);
            let row_end = (geo.blk_bx[last] + 1) * 8 >= geo.x;
            if geo.blk_bx[first] == 0 && row_end {
                return None;
            }
            let step = (r.d.dc[first] - fixed.d.dc[first]).abs();
            if step == 1 {
                if gain < -byte_evidence::MIN_MARGIN / 2.
                    || !independent_step(model.as_ref()?, r, &fixed)
                {
                    return None;
                }
            } else if gain < 4. {
                return None;
            }
        } else {
            let iv = byte_repair::Interval {
                offset: r.d.start,
                end: r.d.eoi?,
                mcu: 0,
                count: r.d.n,
            };
            let old = edit_vote::boundaries(r, &iv, &r.pix)?;
            let new = edit_vote::boundaries(r, &iv, &fixed.pix)?;
            if old.iter().zip(new).any(|(&x, y)| x <= y) || gain < byte_evidence::MIN_MARGIN {
                return None;
            }
        }
    }
    Some(Correction { bytes, offset, bit })
}

pub(super) fn independent(
    r: &Repairer,
    original: &[u8],
    prior: (usize, u8),
    fix: &Correction,
) -> bool {
    let Ok(Some(before)) = byte_repair::decode(original) else {
        return false;
    };
    if !byte_repair::complete(&before)
        || before.ns != r.ns
        || before.pix.len() != r.pix.len()
        || before.d.start != r.d.start
        || before.d.eoi != r.d.eoi
    {
        return false;
    }
    let Some(anchor) = super::edge_extension::containing_block(&before, prior.0, prior.1) else {
        return false;
    };
    let Some(target) = super::edge_extension::containing_block(&before, fix.offset, fix.bit) else {
        return false;
    };
    if anchor / before.ns == target / before.ns
        || super::edge_extension::containing_block(r, fix.offset, fix.bit) != Some(target)
        || before.d.u_of(fix.offset) != r.d.u_of(fix.offset)
        || before.d.blk_pos[target] != r.d.blk_pos[target]
        || before.d.coef_block(target) != r.d.coef_block(target)
    {
        return false;
    }
    let geo = before.geo();
    let si = geo.blk_comp[target];
    let Some(model) = Model::new(geo.x, geo.y) else {
        return false;
    };
    let (stride, _, grid) = before.comp_grid(si);
    let width = geo.x.div_ceil(8);
    let mut blocks = Vec::new();
    for j in 0..model.terms.len() {
        let Some(&g) = grid.get(j / width * stride + j % width) else {
            return false;
        };
        blocks.push(before.d.coef_block(g));
    }
    model
        .loss(&blocks, &before.qt[si], false)
        .is_some_and(|loss| !loss.fits(blocks.len() as f64))
}
