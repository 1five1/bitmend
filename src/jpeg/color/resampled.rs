use super::{fdct, Block};
use crate::jpeg::{
    byte_evidence, byte_repair,
    driver::Verified,
    edit_vote, feasible, motifs,
    repair::Status,
    scan::{dct_basis, ZIGZAG},
    surface, Repairer,
};
use crate::numpy::mm8;

pub(in crate::jpeg) mod across;
pub(in crate::jpeg) mod broken;
pub(in crate::jpeg) mod contrast;
pub(in crate::jpeg) mod coupled;
pub(in crate::jpeg) mod covariance;
pub(in crate::jpeg) mod latent;
pub(in crate::jpeg) mod predictor_pair;
mod single_cr;
mod spatial;

type Components = [Block; 3];
type Vector = [f64; 6];

fn axis(factor: usize, visible: usize, slot: usize) -> Block {
    let d = dct_basis();
    std::array::from_fn(|k| {
        let (out, f) = (k / 8, k % 8);
        let mut sum = 0.;
        for i in 0..8 {
            for j in 0..factor {
                let p = (i * factor + j).min(visible - 1);
                if p / 8 == slot {
                    sum += d[i * 8 + out] * d[p % 8 * 8 + f];
                }
            }
        }
        sum / factor as f32
    })
}

struct Map {
    kernels: Vec<(Block, Block)>,
    var: Block,
}

impl Map {
    fn new(q: &Block, h: usize, v: usize, w: usize, height: usize) -> Self {
        let mut kernels = Vec::new();
        let mut var = [0.; 64];
        for j in 0..v {
            for i in 0..h {
                let a = axis(v, height, j);
                let b = axis(h, w, i);
                let first = mm8(&a.map(|x| x * x), false, &q.map(|x| x * x), false);
                let squared = mm8(&first, false, &b.map(|x| x * x), true);
                for k in 0..64 {
                    var[k] += squared[k];
                }
                kernels.push((a, b));
            }
        }
        Self { kernels, var }
    }
    fn project(&self, b: &[Block], q: &[Block]) -> Components {
        let mut y = [0.; 64];
        for ((a, t), block) in self.kernels.iter().zip(b) {
            let input = std::array::from_fn(|k| block[k] * q[0][k]);
            let part = mm8(&mm8(a, false, &input, false), false, t, true);
            for k in 0..64 {
                y[k] += part[k];
            }
        }
        [
            y,
            std::array::from_fn(|k| b[b.len() - 2][k] * q[1][k]),
            std::array::from_fn(|k| b[b.len() - 1][k] * q[2][k]),
        ]
    }
}

struct Tile {
    x: Block,
    y: Block,
    data: Components,
    map: usize,
}

impl Tile {
    fn observation(&self, b: &Components, k: usize) -> Vector {
        [
            self.x[k] as f64,
            self.y[k] as f64,
            if k == 0 { 8. } else { 0. },
            b[1][k] as f64,
            b[2][k] as f64,
            b[0][k] as f64,
        ]
    }
}
fn dot(a: Vector, b: Vector) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

struct Field {
    tiles: Vec<Tile>,
    maps: Vec<Map>,
    step: usize,
    chroma: [Block; 2],
}

fn fold_index(i: usize, width: Option<usize>) -> usize {
    width.map_or(i, |w| i + i / w) % 2
}

struct Model {
    beta: Vector,
    precision: Vec<[f64; 64]>,
}

impl Model {
    fn loss(&self, t: &Tile, b: &Components, limit: f64) -> f64 {
        let mut score = 0.;
        for k in 0..64 {
            let err = dot(t.observation(b, k), self.beta).abs() * self.precision[t.map][k];
            score += (err - 1.7).max(0.).powi(2);
            if score > limit {
                break;
            }
        }
        score
    }
}
impl Field {
    fn reproject(&self, m: usize, old: &[Block], b: &[Block], q: &[Block]) -> Components {
        let tile = &self.tiles[m];
        let n = b.len() - 2;
        if b[..n] != old[..n] {
            return self.maps[tile.map].project(b, q);
        }
        let mut data = tile.data;
        for c in 1..=2 {
            let i = n + c - 1;
            if b[i] != old[i] {
                data[c] = std::array::from_fn(|k| b[i][k] * q[c][k]);
            }
        }
        data
    }

    fn new(r: &Repairer, b: &[Block]) -> Self {
        let geo = r.geo();
        let (h, v) = (geo.hmax, geo.vmax);
        let (w, height) = (geo.x.div_ceil(h), geo.y.div_ceil(v));
        let mut shapes = Vec::new();
        let mut maps = Vec::new();
        let mut tiles = Vec::new();
        for (m, blocks) in b.chunks_exact(r.ns).enumerate() {
            let (x, y) = (m % geo.mcux * 8, m / geo.mcux * 8);
            let shape = ((geo.x - x * h).min(8 * h), (geo.y - y * v).min(8 * v));
            let map = shapes.iter().position(|&s| s == shape).unwrap_or_else(|| {
                shapes.push(shape);
                maps.push(Map::new(&r.qt[0], h, v, shape.0, shape.1));
                maps.len() - 1
            });
            tiles.push(Tile {
                x: fdct(&std::array::from_fn(|k| (x + k % 8).min(w - 1) as f32)),
                y: fdct(&std::array::from_fn(|k| (y + k / 8).min(height - 1) as f32)),
                data: maps[map].project(blocks, &r.qt),
                map,
            });
        }
        Self {
            tiles,
            maps,
            step: r.d.hdr().ri,
            chroma: [r.qt[1], r.qt[2]],
        }
    }

    fn model(&self, beta: Vector) -> Model {
        let precision = self
            .maps
            .iter()
            .map(|map| {
                std::array::from_fn(|k| {
                    let noise = f64::from(map.var[k])
                        + (beta[3] * self.chroma[0][k] as f64).powi(2)
                        + (beta[4] * self.chroma[1][k] as f64).powi(2);
                    1. / (0.35 + noise / 12.).sqrt()
                })
            })
            .collect();
        Model { beta, precision }
    }

    fn fit(&self, exclude: &[usize], fold: Option<usize>) -> Option<Model> {
        self.fit_grid(exclude, fold, None)
    }

    fn fit_grid(
        &self,
        exclude: &[usize],
        fold: Option<usize>,
        width: Option<usize>,
    ) -> Option<Model> {
        let keep = |i: usize| {
            let side = fold_index(i, width);
            !exclude.contains(&(i / self.step)) && fold.is_none_or(|s| s == side)
        };
        if (0..self.tiles.len()).filter(|&i| keep(i)).count() < 6 {
            return None;
        }
        let mut f = self.model([0., 0., 0., 0.5, 0.5, 1.]);
        for round in 0..4 {
            let mut gram = [[0.; 6]; 6];
            for (m, t) in self.tiles.iter().enumerate() {
                if !keep(m) {
                    continue;
                }
                let wt = if round > 0 && fold.is_none() {
                    let error = f.loss(t, &t.data, f64::INFINITY);
                    (32. / (error + 1.)).min(1.).powi(2)
                } else {
                    1.
                };
                for k in 0..64 {
                    let row = t.observation(&t.data, k);
                    let scale = wt * f.precision[t.map][k].powi(2);
                    for i in 0..6 {
                        for j in 0..=i {
                            gram[i][j] += scale * row[i] * row[j];
                        }
                    }
                }
            }
            for i in 0..6 {
                for j in 0..i {
                    gram[j][i] = gram[i][j];
                }
            }
            let mut rhs = gram[5];
            rhs[5] = 0.;
            for row in &mut gram {
                row[5] = 0.;
            }
            gram[5] = [0.; 6];
            gram[5][5] = 1.;
            let inv = surface::inverse(gram)?;
            let mut beta = inv.map(|v| -dot(v, rhs));
            beta[5] = 1.;
            if !beta.iter().all(|x| x.is_finite()) {
                return None;
            }
            f = self.model(beta);
        }
        Some(f)
    }

    fn losses(&self, f: &Model) -> Vec<f64> {
        self.tiles
            .chunks(self.step)
            .map(|row| row.iter().map(|t| f.loss(t, &t.data, f64::INFINITY)).sum())
            .collect()
    }

    fn locate(&self, pair: bool, held: Option<usize>) -> Option<Vec<usize>> {
        let mut exclude = Vec::from(held.as_slice());
        for _ in 0..=usize::from(pair) {
            let fit = self.fit(&exclude, None)?;
            let scores = self.losses(&fit);
            let (i, &p) = scores
                .iter()
                .enumerate()
                .filter(|(i, _)| !exclude.contains(i))
                .max_by(|a, b| a.1.total_cmp(b.1))?;
            if p < 64. {
                break;
            }
            exclude.push(i);
        }
        if held.is_some() {
            exclude.remove(0);
        }
        (!exclude.is_empty()).then_some(exclude)
    }
    fn learn(&self, sites: &[usize], held: Option<usize>) -> Option<[Model; 2]> {
        self.learn_grid(sites, held, None)
    }
    fn learn_grid(
        &self,
        sites: &[usize],
        held: Option<usize>,
        width: Option<usize>,
    ) -> Option<[Model; 2]> {
        let mut excluded = sites.to_vec();
        excluded.extend(held);
        let models = [
            self.fit_grid(&excluded, Some(0), width)?,
            self.fit_grid(&excluded, Some(1), width)?,
        ];
        for i in [3, 4] {
            if (models[0].beta[i] - models[1].beta[i]).abs() > 0.09 {
                return None;
            }
        }
        for f in &models {
            if !(0.01..=2.).contains(&f.beta[3].abs()) || !(0.01..=2.).contains(&f.beta[4].abs()) {
                return None;
            }
            let losses = self.losses(f);
            if losses
                .iter()
                .enumerate()
                .any(|(i, &s)| if sites.contains(&i) { s < 64. } else { s > 25. })
            {
                return None;
            }
        }
        Some(models)
    }
}

#[derive(Clone)]
struct Choice {
    flip: (usize, u8),
    residual: [f64; 2],
    square: [f64; 2],
}

fn best(mut choices: Vec<Choice>) -> Option<(usize, u8)> {
    choices.sort_by(|a, b| a.residual[0].total_cmp(&b.residual[0]));
    let first = choices.first()?;
    for i in 0..2 {
        let value = first.residual[i];
        if !value.is_finite()
            || value > 25.
            || choices[1..].iter().any(|c| {
                let margin = c.residual[i] - value;
                let gain = c.square[i] - first.square[i];
                !margin.is_finite()
                    || margin < 0.
                    || (margin < 12. && (!gain.is_finite() || gain < 16.))
            })
        {
            return None;
        }
    }
    Some(first.flip)
}

struct Selection {
    flip: (usize, u8),
    conflict: Option<usize>,
}

impl Field {
    fn choose(
        &self,
        r: &Repairer,
        blocks: &[Block],
        site: usize,
        f: &[Model; 2],
        spatial: bool,
        tries: &mut i64,
    ) -> Option<Selection> {
        let iv = r.d.iv.get(site)?;
        let (a, z) = (iv.m0 as usize, iv.m1 as usize);
        let ns = r.ns;
        let mut order: Vec<_> = (a..z)
            .map(|m| {
                let t = &self.tiles[m];
                let score =
                    f[0].loss(t, &t.data, f64::INFINITY)
                        .min(f[1].loss(t, &t.data, f64::INFINITY));
                (m, score)
            })
            .collect();
        order.sort_by(|a, b| b.1.total_cmp(&a.1));
        let &(peak, score) = order.first()?;
        if score < 37. {
            return None;
        }
        let start = usize::try_from(iv.ub).ok()? * 8;
        let end = usize::try_from(r.ac_block_stop((peak + 1) * ns - 1)).ok()?;
        let count = end.checked_sub(start)?;
        if count > 12288 || tries.checked_add(count as i64)? > r.max_tries {
            return None;
        }
        let mut trial = None;
        let mut work = 1usize << 19;
        let mut comparisons = 16384usize;
        let mut options = Vec::new();
        let mut tile = [[0.; 64]; 6];
        'candidate: for p in start..end {
            let offset = r.d.start + *r.raw_index().get(p / 8)?;
            let bit = (p % 8) as u8;
            if r.data[offset] == 255 || r.data[offset] ^ (128 >> bit) == 255 {
                continue;
            }
            *tries += 1;
            let c = r.trial_flip(&mut trial, offset, bit, (iv.m0, iv.m1));
            work = work.checked_sub(c.rec.ra.len() + c.nrec() + 1)?;
            if c.status == Status::Pending {
                return None;
            }
            if c.status != Status::Valid {
                continue;
            }
            if c.shift != 0 {
                return None;
            }
            let from = usize::try_from(c.g0?).ok()?;
            let to = from + c.nrec();
            if from < a * ns || to > z * ns {
                return None;
            }
            if to <= peak * ns && !c.any_delta() {
                continue;
            }
            let mut residual = [0.; 2];
            let mut square = [0.; 2];
            for &(m, _) in &order {
                let t = &self.tiles[m];
                let begin = m * ns;
                let end = begin + ns;
                let updated;
                let data = if end <= from || (to <= begin && !c.any_delta()) {
                    &t.data
                } else {
                    comparisons = comparisons.checked_sub(1)?;
                    tile[..ns].copy_from_slice(&blocks[begin..end]);
                    for g in begin.max(from)..end.min(to) {
                        tile[g - begin] = [0.; 64];
                        tile[g - begin][0] = c.rec.rd[g - from] as f32;
                    }
                    if to > begin {
                        let start = c.rec.ra.partition_point(|v| (*v >> 17) < begin as i64);
                        for &val in &c.rec.ra[start..] {
                            let g = (val >> 17) as usize;
                            if g >= end {
                                break;
                            }
                            let k = ZIGZAG[(val as usize >> 11) & 63];
                            tile[g - begin][k] = ((val & 2047) - 1024) as f32;
                        }
                    }
                    if let Some(ds) = &c.delta {
                        for g in begin.max(to)..end {
                            tile[g - begin][0] += ds[r.geo().blk_comp[g]] as f32;
                        }
                    }
                    updated = self.maps[t.map].project(&tile[..ns], &r.qt);
                    &updated
                };
                for i in 0..2 {
                    if residual[i] <= 40. {
                        for k in 0..64 {
                            let err = dot(t.observation(data, k), f[i].beta).abs()
                                * f[i].precision[t.map][k];
                            residual[i] += (err - 1.7).max(0.).powi(2);
                            square[i] += err * err;
                            if residual[i] > 40. {
                                break;
                            }
                        }
                    }
                }
                if residual[0].min(residual[1]) > 40. {
                    continue 'candidate;
                }
            }
            if options.len() >= 32 {
                return None;
            }
            options.push(Choice {
                flip: (offset, bit),
                residual,
                square,
            });
        }
        let ordinary = |flip| Selection {
            flip,
            conflict: None,
        };
        if spatial
            && score > 40.
            && (2..=8).contains(&options.len())
            && f.iter().all(|fit| self.losses(fit)[site] > 1024.)
        {
            if let Some(flip) = best(options.clone()) {
                let conflict = r
                    .first_conflict()
                    .filter(|g| (a * ns..z * ns).contains(g))
                    .filter(|_| single_cr::corroborated(r, site, &options, flip, tries));
                return Some(Selection { flip, conflict });
            }
            let conflict = r.first_conflict()?;
            if !(a * ns..z * ns).contains(&conflict) {
                return None;
            }
            let flip = spatial::resolve(r, site, &options, tries)?;
            return Some(Selection {
                flip,
                conflict: Some(conflict),
            });
        }
        best(options).map(ordinary)
    }
}

fn unsupported(r: &Repairer, tries: i64) -> bool {
    let hdr = r.d.hdr();
    !byte_repair::complete(r)
        || !hdr.allow_ycbcr
        || !matches!(r.geo().hv.as_slice(), [(2, 1) | (2, 2), (1, 1), (1, 1)])
        || !matches!(r.ns, 4 | 6)
        || !(20..=160).contains(&r.d.n)
        || !(2..=16).contains(&hdr.ri)
        || r.d.iv.len() < 3
        || r.d.iv.len() != r.d.n.div_ceil(hdr.ri)
        || r.data.len() > 1 << 20
        || r.d.buf.len() > 32768
        || tries >= r.max_tries
        || r.d.ac.len() < 20 * r.d.n
        || r.geo().mcux.min(r.geo().mcuy) < 4
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        || r.qt.iter().flatten().any(|&v| !(1.0..=255.).contains(&v))
}

pub(in crate::jpeg) fn assess(
    r: &mut Repairer,
    prior: Option<(usize, u8)>,
    can_pair: bool,
    tries: &mut i64,
) -> Option<Verified> {
    if unsupported(r, *tries) {
        return None;
    }
    let hdr = r.d.hdr();
    let held = match prior {
        Some((at, bit)) => {
            Some(super::super::edge_extension::containing_block(r, at, bit)? / r.ns / hdr.ri)
        }
        None => None,
    };
    let blocks = r.d.coef_array();
    let field = Field::new(r, &blocks);
    let mut sites = field.locate(can_pair, held)?;
    if held.is_some_and(|h| sites.contains(&h)) {
        return None;
    }
    let models = field.learn(&sites, held).or_else(|| {
        if r.d.iv.len() > 4 {
            return None;
        }
        let mut found = None;
        for i in 0..r.d.iv.len() {
            if Some(i) == held {
                continue;
            }
            if let Some(f) = field.learn(&[i], held) {
                if found.replace((i, f)).is_some() {
                    return None;
                }
            }
        }
        let (i, f) = found?;
        sites = vec![i];
        Some(f)
    })?;
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    r.blkpos_init();
    let mut flips = vec![];
    let mut bytes = r.data.as_ref().clone();
    let mut resolved = None;
    for &site in &sites {
        let Selection {
            flip: (p, k),
            conflict,
        } = field.choose(
            r,
            &blocks,
            site,
            &models,
            prior.is_none() && sites.len() == 1,
            tries,
        )?;
        resolved = resolved.or(conflict);
        bytes[p] ^= 128 >> k;
        flips.push((p, k));
    }
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || edit_vote::contradiction(&fixed)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    let repaired = fixed.d.coef_array();
    if motifs::encode(&fixed, &repaired)? != bytes {
        return None;
    }
    for (m, group) in repaired.chunks_exact(r.ns).enumerate() {
        let current = &blocks[m * r.ns..(m + 1) * r.ns];
        if !sites.contains(&(m / field.step)) && current != group {
            return None;
        }
    }
    for &site in &sites {
        let iv = &r.d.iv[site];
        let (a, z) = (iv.m0 as usize, iv.m1 as usize);
        let idx = a * r.ns..z * r.ns;
        let before = match byte_evidence::score_range(r, a, z) {
            Some(cost) => cost,
            None if resolved.is_some_and(|g| idx.contains(&g) && blocks[g] != repaired[g]) => {
                f64::INFINITY
            }
            None => return None,
        };
        let after =
            byte_evidence::score_patch(r, a, &fixed.d.dc[idx.clone()], &fixed.pix[idx.clone()])?;
        if after >= before || !after.is_finite() {
            return None;
        }
        if sites.len() > 1 {
            let joint = byte_evidence::score_range(&fixed, a, z)?;
            let reversed =
                byte_evidence::score_patch(&fixed, a, &r.d.dc[idx.clone()], &r.pix[idx.clone()])?;
            if !joint.is_finite() || joint >= before || joint >= reversed {
                return None;
            }
        }
        let changed = idx
            .clone()
            .map(|g| (0..64).filter(|&k| blocks[g][k] != repaired[g][k]).count())
            .sum::<usize>();
        if changed < 4 {
            return None;
        }
        for f in &models {
            let mut energy = 0.;
            for m in a..z {
                let tile = &field.tiles[m];
                let b = field.maps[tile.map].project(&repaired[m * r.ns..(m + 1) * r.ns], &r.qt);
                energy += f.loss(tile, &b, 25.);
            }
            if energy > 25. {
                return None;
            }
        }
    }
    Some(Verified {
        bytes,
        flips,
        why: "independent color estimates on the subsampled grid confirm an interval correction",
    })
}

pub(in crate::jpeg) fn revisit(
    r: &Repairer,
    original: &[u8],
    edits: &[(usize, u8)],
    tries: &mut i64,
) -> Option<Verified> {
    if unsupported(r, *tries) || r.data.len() != original.len() || !(1..=2).contains(&edits.len()) {
        return None;
    }
    let current = Field::new(r, &r.d.coef_array());
    let sites = current.locate(true, None)?;
    if current.learn(&sites, None).is_none() {
        return None;
    }
    *tries += 1;
    let mut input = byte_repair::decode(original).ok()??;
    input.max_tries = r.max_tries;
    let mut keep = None;
    if let (&[bad], &[first, second]) = (sites.as_slice(), edits) {
        let region = |(at, bit)| {
            Some(super::super::edge_extension::containing_block(r, at, bit)? / r.ns / r.d.hdr().ri)
        };
        match (region(first)?, region(second)?) {
            (a, b) if a != b && a == bad => keep = Some(second),
            (a, b) if a != b && b == bad => keep = Some(first),
            _ => {}
        }
    }
    if let Some((at, bit)) = keep {
        let mut partial = original.to_vec();
        partial[at] ^= 128 >> bit;
        input.load(partial);
        if !byte_repair::complete(&input) {
            return None;
        }
    }
    let mut fix = assess(&mut input, keep, keep.is_none(), tries)?;
    if let Some(prior) = keep {
        fix.flips.insert(0, prior);
    }
    if fix.bytes == *r.data {
        return None;
    }
    let fixed = Repairer::from_shared(fix.bytes.clone(), r.sh.clone(), false);
    if byte_evidence::score(&fixed)? >= byte_evidence::score(r)? {
        return None;
    }
    Some(fix)
}
