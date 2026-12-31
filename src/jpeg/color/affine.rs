use crate::jpeg::{
    byte_evidence, byte_repair,
    driver::Verified as Fix,
    edit_vote, feasible, motifs,
    repair::Status,
    scan::{dct_basis, Block, ZIGZAG},
    surface::inverse,
    Repairer,
};

fn axes(width: usize) -> Vec<[f64; 8]> {
    (0..width)
        .step_by(8)
        .map(|start| {
            std::array::from_fn(|k| {
                (0..8)
                    .map(|i| {
                        let x = (start + i).min(width - 1) as f64 - (width - 1) as f64 / 2.;
                        x * f64::from(dct_basis()[i * 8 + k])
                    })
                    .sum::<f64>()
                    / 8f64.sqrt()
            })
        })
        .collect()
}

struct Field {
    x: Vec<[f64; 8]>,
    y: Vec<[f64; 8]>,
    rows: Vec<[f64; 6]>,
}

impl Field {
    fn new(r: &Repairer) -> Self {
        let geo = r.geo();
        let x = axes(geo.x);
        let y = axes(geo.y);
        let rows = (0..r.d.n)
            .map(|m| {
                let dc = |c: usize| r.d.dc[3 * m + c] as f64 * f64::from(r.qt[c][0]);
                [
                    1.,
                    x[m % geo.mcux][0],
                    y[m / geo.mcux][0],
                    dc(0),
                    dc(1),
                    dc(2),
                ]
            })
            .collect();
        Self { x, y, rows }
    }

    fn fit(
        &self,
        r: &Repairer,
        exclude: &[usize],
        fold: Option<usize>,
        target: Option<usize>,
    ) -> Option<Model> {
        let mut gram = [[0.; 6]; 6];
        let mut n = 0usize;
        for (m, row) in self.rows.iter().enumerate() {
            let iv = r.d.interval_of_mcu(m as i64);
            if exclude.contains(&iv) || fold.is_some_and(|side| iv % 2 != side) {
                continue;
            }
            n += 1;
            for i in 0..6 {
                for j in 0..6 {
                    gram[i][j] += row[i] * row[j];
                }
            }
        }
        if n < 18 {
            return None;
        }
        let mut best = None;
        for c in 3..6 {
            if target.is_some_and(|i| i != c) {
                continue;
            }
            let mut sub = gram;
            let mut rhs = gram[c];
            rhs[c] = 0.;
            for i in 0..6 {
                sub[i][c] = 0.;
                sub[c][i] = 0.;
            }
            sub[c][c] = 1.;
            let Some(inv) = inverse(sub) else {
                continue;
            };
            if (3..6).any(|j| {
                j != c
                    && (inv[j][j] <= 0.
                        || inv[j][j] * (n as f64) * (3. * f64::from(r.qt[j - 3][0])).powi(2) > 1.)
            }) {
                continue;
            }
            let mut beta = inv.map(|row| -(0..6).map(|i| row[i] * rhs[i]).sum::<f64>());
            beta[c] = 1.;
            if beta[3..]
                .iter()
                .any(|v| !(0.0125..=1.15).contains(&v.abs()))
            {
                continue;
            }
            let norm = beta[3..].iter().map(|v| v * v).sum::<f64>().sqrt();
            let beta = beta.map(|v| v / norm);
            let e = (0..6)
                .map(|i| beta[i] * (0..6).map(|j| gram[i][j] * beta[j]).sum::<f64>())
                .sum::<f64>()
                / n as f64;
            if !e.is_finite() || e > 100. || best.as_ref().is_some_and(|b: &Model| b.error <= e) {
                continue;
            }
            let weights = std::array::from_fn(|k| {
                std::array::from_fn(|i| beta[3 + i] * f64::from(r.qt[i][k]))
            });
            let radius =
                weights.map(|v: [f64; 3]| 0.75 + 0.5 * v.iter().map(|x| x.abs()).sum::<f64>());
            best = Some(Model {
                error: e,
                target: c,
                beta,
                weights,
                radius,
            });
        }
        best
    }

    fn trend(&self, model: &Model, m: usize, k: usize) -> f64 {
        if k == 0 {
            model.beta[0] + self.rows[m][1] * model.beta[1] + self.rows[m][2] * model.beta[2]
        } else if k < 8 {
            model.beta[1] * self.x[m % self.x.len()][k]
        } else if k % 8 == 0 {
            model.beta[2] * self.y[m / self.x.len()][k / 8]
        } else {
            0.
        }
    }
}

struct Model {
    error: f64,
    target: usize,
    beta: [f64; 6],
    weights: [[f64; 3]; 64],
    radius: [f64; 64],
}

#[derive(Default)]
struct Loss {
    energy: f64,
    worst: f64,
    high: f64,
    violations: usize,
}

impl Model {
    fn measure(&self, field: &Field, m: usize, b: &[Block], cut: f64) -> Loss {
        let mut loss = Loss::default();
        for k in 0..64 {
            let w = self.weights[k];
            let d = field.trend(self, m, k)
                + w[0] * f64::from(b[0][k])
                + w[1] * f64::from(b[1][k])
                + w[2] * f64::from(b[2][k]);
            let excess = (d.abs() - self.radius[k]).max(0.);
            loss.energy += excess * excess;
            loss.worst = loss.worst.max(excess);
            if k > 0 {
                loss.high = loss.high.max(excess);
            }
            loss.violations += usize::from(excess > 1.5);
            if loss.energy > cut {
                break;
            }
        }
        loss
    }
}

fn suspect(r: &Repairer, f: &Field, blocks: &[Block], can_pair: bool) -> Option<Vec<usize>> {
    let mut exclude = Vec::new();
    for _ in 0..=2 {
        let model = f.fit(r, &exclude, None, None)?;
        let mut scores = vec![0.; r.d.iv.len()];
        for (m, b) in blocks.chunks_exact(3).enumerate() {
            let id = r.d.interval_of_mcu(m as i64);
            if exclude.contains(&id) {
                continue;
            }
            scores[id] += model.measure(f, m, b, f64::INFINITY).energy;
        }
        let (k, &peak) = scores
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))?;
        if peak <= 9. {
            return (!exclude.is_empty()).then_some(exclude);
        }
        if peak < 16. || !can_pair && !exclude.is_empty() {
            return None;
        }
        exclude.push(k);
    }
    None
}

fn learn(r: &Repairer, f: &Field, blocks: &[Block], suspects: &[usize]) -> Option<[Model; 2]> {
    let best = f.fit(r, suspects, None, None)?;
    let folds = [
        f.fit(r, suspects, Some(0), Some(best.target))?,
        f.fit(r, suspects, Some(1), Some(best.target))?,
    ];
    for model in &folds {
        if model.error > 0.75 * model.radius[0].powi(2)
            || (3..6).any(|i| (model.beta[i] - best.beta[i]).abs() > 0.05)
        {
            return None;
        }
        let mut noise = 0.;
        let mut support = 0;
        for (m, b) in blocks.chunks_exact(3).enumerate() {
            if suspects.contains(&r.d.interval_of_mcu(m as i64)) {
                continue;
            }
            let e = model.measure(f, m, b, 9.);
            noise += e.energy;
            if e.energy > 9. || noise > 0.4 * r.d.n as f64 {
                return None;
            }
            if (1..64).any(|k| {
                if b.iter().filter(|a| a[k] != 0.).count() < 2 {
                    return false;
                }
                let w = model.weights[k];
                let term: [f64; 3] = std::array::from_fn(|s| w[s] * f64::from(b[s][k]));
                let residual = f.trend(model, m, k) + term.iter().sum::<f64>();
                residual.abs() <= model.radius[k]
                    && term.iter().any(|v| (residual - v).abs() > model.radius[k])
            }) {
                support += 1;
            }
        }
        if support < 24 {
            return None;
        }
    }
    Some(folds)
}

pub(in crate::jpeg) struct MeanCheck {
    field: Field,
    models: [Model; 2],
    limit: [f64; 2],
}
impl MeanCheck {
    pub(in crate::jpeg) fn learn(r: &Repairer, sites: [usize; 2]) -> Option<Self> {
        if r.ns != 3 || r.geo().hv != [(1, 1); 3] {
            return None;
        }
        let field = Field::new(r);
        let models = [
            field.fit(r, &sites, Some(0), Some(3))?,
            field.fit(r, &sites, Some(1), Some(3))?,
        ];
        if (3..6).any(|i| (models[0].beta[i] - models[1].beta[i]).abs() > 0.05) {
            return None;
        }
        let mut limit = [0.; 2];
        for (i, model) in models.iter().enumerate() {
            if model.error > model.radius[0].powi(2) {
                return None;
            }
            let mut peak = 0f64;
            for (m, row) in field.rows.iter().enumerate() {
                if !sites.contains(&r.d.interval_of_mcu(m as i64)) {
                    let err = (0..6).map(|j| row[j] * model.beta[j]).sum::<f64>();
                    peak = peak.max(err.abs());
                }
            }
            if peak > 2. * model.radius[0] {
                return None;
            }
            limit[i] = peak.max(model.radius[0]);
        }
        Some(Self {
            field,
            models,
            limit,
        })
    }
    pub(in crate::jpeg) fn rejects(&self, r: &Repairer, sites: [usize; 2]) -> bool {
        sites.into_iter().any(|i| {
            let iv = &r.d.iv[i];
            let mut count = 0;
            for m in iv.m0 as usize..iv.m1 as usize {
                if self.models.iter().enumerate().all(|(j, model)| {
                    let trend = self.field.trend(model, m, 0);
                    let value = (0..3)
                        .map(|s| model.weights[0][s] * r.d.dc[m * 3 + s] as f64)
                        .sum::<f64>();
                    (value + trend).abs() > self.limit[j] + 0.25
                }) {
                    count += 1;
                }
            }
            count >= 2
        })
    }
}

struct Pick {
    flip: (usize, u8),
    blocks: Vec<Block>,
    violations: usize,
}

fn check_interval(
    r: &Repairer,
    field: &Field,
    models: &[Model; 2],
    blocks: &[Block],
    id: usize,
    tries: &mut i64,
    work: &mut usize,
) -> Option<Pick> {
    let iv = &r.d.iv[id];
    let lo = iv.m0 as usize;
    let hi = iv.m1 as usize;
    let original = &blocks[lo * 3..hi * 3];
    let mut violations = usize::MAX;
    for model in models {
        let mut before = Loss::default();
        for (m, g) in original.chunks_exact(3).enumerate() {
            let e = model.measure(field, m + lo, g, f64::INFINITY);
            before.energy += e.energy;
            before.high = before.high.max(e.high);
            before.violations += e.violations;
        }
        if before.high < 3. || before.energy < 16. {
            return None;
        }
        violations = violations.min(before.violations);
    }

    let first = usize::try_from(iv.ub).ok()? * 8;
    let last = usize::try_from(*iv.starts.get(hi - lo)?).ok()?;
    let bits = last.checked_sub(first)?;
    if bits > 8192 || tries.checked_add(bits as i64)? > r.max_tries {
        return None;
    }
    let raw = r.raw_index();
    let mut staged = original.to_vec();
    let mut found = None;
    let limit = 4. + 0.3 * (hi - lo) as f64;
    'trial: for p in first..last {
        let at = r.d.start + *raw.get(p / 8)?;
        let bit = (p % 8) as u8;
        if r.data[at] == 255 || r.data[at] ^ (128 >> bit) == 255 {
            continue;
        }
        *tries += 1;
        let c = r.eval_flip(at, bit, (iv.m0, iv.m1));
        *work = work.checked_sub(c.nrec() + c.rec.ra.len() + 1)?;
        if c.status == Status::Pending {
            return None;
        }
        if c.status != Status::Valid || c.shift != 0 || c.nrec() == 0 {
            continue;
        }
        let from = usize::try_from(c.g0?).ok()?.checked_sub(lo * 3)?;
        let end = from + c.nrec();
        if end > staged.len() {
            return None;
        }
        *work = work.checked_sub(64 * staged.len())?;
        staged.copy_from_slice(original);
        for (b, &dc) in staged[from..end].iter_mut().zip(&c.rec.rd) {
            *b = [0.; 64];
            b[0] = dc as f32;
        }
        for &a in &c.rec.ra {
            let k = usize::try_from(a >> 17).ok()?.checked_sub(lo * 3)?;
            if !(from..end).contains(&k) {
                return None;
            }
            staged[k][ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
        }
        if let Some(ref delta) = c.delta {
            for k in end..staged.len() {
                staged[k][0] += delta[k % 3] as f32;
            }
        }
        let mut remaining = 0;
        for model in models {
            let mut count = 0;
            let mut loss = 0.;
            for (i, g) in staged.chunks_exact(3).enumerate() {
                *work = work.checked_sub(64)?;
                let e = model.measure(field, i + lo, g, limit - loss);
                count += e.violations;
                loss += e.energy;
                if loss > limit {
                    continue 'trial;
                }
            }
            remaining = remaining.max(count);
        }
        if found.is_some() {
            return None;
        }
        found = Some(Pick {
            flip: (at, bit),
            blocks: staged.clone(),
            violations: violations.saturating_sub(remaining),
        });
    }
    found
}

pub(in crate::jpeg) fn assess(
    r: &mut Repairer,
    prior: Option<usize>,
    can_pair: bool,
    tries: &mut i64,
) -> Option<Fix> {
    if r.geo().hv != [(1, 1); 3]
        || !(48..=512).contains(&r.d.n)
        || !(1..=16).contains(&r.d.hdr().ri)
        || r.d.iv.len() < 8
        || r.max_tries <= 0
        || r.d.ac.len() < 64
        || r.d.buf.len() > 32768
        || r.data.len() > 2 << 20
        || !r.d.hdr().allow_ycbcr
        || !r.d.hdr().comps.iter().map(|q| q.id).eq([1, 2, 3])
        || !r.d.hdr().scan.iter().map(|q| q.id).eq([1, 2, 3])
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !byte_repair::complete(r)
        || r.qt.iter().flatten().any(|q| !(1.0..=255.).contains(q))
    {
        return None;
    }
    let field = Field::new(r);
    let mut blocks = r.d.coef_array();
    let ids = suspect(r, &field, &blocks, can_pair && prior.is_none())?;
    if let Some(at) = prior {
        let p = usize::try_from(*r.d.r2u.get(at.checked_sub(r.d.start)?)?).ok()?;
        if ids
            .iter()
            .any(|&i| (r.d.iv[i].ub as usize..r.d.iv[i].ue as usize).contains(&p))
        {
            return None;
        }
    }
    let models = learn(r, &field, &blocks, &ids)?;
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    r.blkpos_init();
    let mut work = 4usize << 20;
    let mut bytes = r.data.as_ref().clone();
    let mut flips = Vec::new();
    let mut checks = Vec::new();
    for &id in &ids {
        let pick = check_interval(r, &field, &models, &blocks, id, tries, &mut work)?;
        let (at, bit) = pick.flip;
        let iv = &r.d.iv[id];
        let (lo, hi) = (iv.m0 as usize, iv.m1 as usize);
        let group = &mut blocks[lo * 3..hi * 3];
        if !group
            .iter()
            .zip(&pick.blocks)
            .any(|(a, b)| (1..64).any(|k| b[k] != 0. && a[k] != b[k]))
        {
            return None;
        }
        group.copy_from_slice(&pick.blocks);
        flips.push(pick.flip);
        bytes[at] ^= 128 >> bit;
        checks.push((lo, hi, pick.violations));
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.coef_array() != blocks
        || edit_vote::consistency(&fixed) == Some(false)
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
        || motifs::encode(&fixed, &blocks)? != bytes
    {
        return None;
    }

    for (lo, hi, violations) in checks {
        let span = lo * 3..hi * 3;
        let after =
            byte_evidence::score_patch(r, lo, &fixed.d.dc[span.clone()], &fixed.pix[span.clone()])?;
        if r.impossible_blocks(&span.clone().collect::<Vec<_>>(), &r.pix[span.clone()]) {
            continue;
        }
        let gain = byte_evidence::score_range(r, lo, hi)? - after;
        if gain > 1. {
            continue;
        }
        if flips.len() != 1
            || violations < 3
            || edit_vote::consistency(r) != Some(false)
            || edit_vote::consistency(&fixed) != Some(true)
        {
            return None;
        }
    }
    Some(Fix {
        bytes,
        flips,
        why: "two independent estimates of the color relationship agree on the restart repair",
    })
}
