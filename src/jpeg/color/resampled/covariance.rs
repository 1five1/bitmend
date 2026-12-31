use super::{coupled::Restart, dot, unsupported, Block, Field, Map, Repairer, Tile, Vector};
use crate::jpeg::{
    ac_repeat::Correction, bit_consensus, byte_evidence, byte_repair,
    edge_extension::containing_block, edit_review, feasible, motifs, resize, surface,
};

type Row = [f64; 64];
type Matrix = Vec<Row>;
const SLOTS: usize = 6;

struct Sampling {
    columns: Matrix,
    covariance: Matrix,
}

fn product(x: &Row, y: &Row) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

impl Sampling {
    fn new(map: &Map, q: &Block) -> Self {
        let mut columns = Vec::new();
        let mut covariance = vec![[0.; 64]; 64];
        for (a, b) in &map.kernels {
            for j in 0..64 {
                let col: Row = std::array::from_fn(|k| {
                    f64::from(a[k / 8 * 8 + j / 8]) * f64::from(b[k % 8 * 8 + j % 8])
                });
                let variance = f64::from(q[j]).powi(2) / 12.;
                for (row, &x) in covariance.iter_mut().zip(&col) {
                    let scale = x * variance;
                    for (p, &y) in row.iter_mut().zip(&col) {
                        *p += scale * y;
                    }
                }
                columns.push(col);
            }
        }
        Self {
            columns,
            covariance,
        }
    }
    fn precision(&self, field: &Field, beta: Vector) -> Option<Matrix> {
        let mut cov = Vec::with_capacity(64);
        let mut identity = vec![[0.; 64]; 64];
        for (k, row) in self.covariance.iter().enumerate() {
            let mut v = row.to_vec();
            v[k] += 0.35
                + (0..2)
                    .map(|c| (beta[c + 3] * f64::from(field.chroma[c][k])).powi(2) / 12.)
                    .sum::<f64>();
            cov.push(v);
            identity[k][k] = 1.;
        }
        let p = resize::solve(cov, identity)?;
        (0..64).all(|k| p[k][k] > 0.).then_some(p)
    }
    fn radius(&self, v: &Row, q: &[Block], beta: Vector) -> f64 {
        let allowance = |t: f32| 0.5 * (f64::from(t) + 1.);
        let y = self
            .columns
            .iter()
            .enumerate()
            .map(|(j, b)| product(v, b).abs() * allowance(q[0][j % 64]))
            .sum::<f64>();
        y + (1..=2)
            .map(|c| {
                beta[c + 2].abs()
                    * v.iter()
                        .zip(&q[c])
                        .map(|(v, &t)| v.abs() * allowance(t))
                        .sum::<f64>()
            })
            .sum::<f64>()
    }
}

struct Fit {
    beta: Vector,
    precision: Vec<Matrix>,
}

impl Fit {
    fn learn(f: &Field, maps: &[Sampling], held: usize, prior: usize, side: usize) -> Option<Self> {
        let train: Vec<_> = f
            .tiles
            .iter()
            .enumerate()
            .filter_map(|(m, t)| (m / f.step != held && m != prior && m % 2 == side).then_some(t))
            .collect();
        if train.len() < 6 {
            return None;
        }
        let weights = |b| {
            maps.iter()
                .map(|m| m.precision(f, b))
                .collect::<Option<Vec<_>>>()
        };
        let mut beta = [0., 0., 0., 0.5, 0., 1.];
        for _ in 0..6 {
            let p = weights(beta)?;
            let mut gram = [[0.; 6]; 6];
            for t in &train {
                let observations: [Vector; 64] = std::array::from_fn(|k| t.observation(&t.data, k));
                for (a, row) in observations.iter().zip(&p[t.map]) {
                    let mut b = [0.; 6];
                    for (x, &v) in observations.iter().zip(row) {
                        for j in 0..6 {
                            b[j] += x[j] * v;
                        }
                    }
                    for i in 0..5 {
                        for j in 0..6 {
                            gram[i][j] += a[i] * b[j];
                        }
                    }
                }
            }
            let rhs = std::array::from_fn(|i| -gram[i][5]);
            for row in &mut gram {
                row[5] = 0.;
            }
            gram[5][5] = 1.;
            beta = surface::inverse(gram)?.map(|a| dot(a, rhs));
            beta[5] = 1.;
            if !beta.iter().all(|x| x.is_finite()) {
                return None;
            }
        }
        if (3..=4).any(|i| !(0.01..=2.).contains(&beta[i].abs())) {
            return None;
        }
        Some(Self {
            beta,
            precision: weights(beta)?,
        })
    }
    fn residual(&self, t: &Tile, data: &[Block; 3]) -> Row {
        std::array::from_fn(|k| dot(t.observation(data, k), self.beta))
    }
    fn cost(&self, t: &Tile, data: &[Block; 3]) -> f64 {
        let e = self.residual(t, data);
        self.precision[t.map]
            .iter()
            .zip(e)
            .map(|(row, u)| product(row, &e) * u)
            .sum()
    }
    fn supports(
        &self,
        t: &Tile,
        map: &Sampling,
        q: &[Block],
        c: usize,
        k: usize,
        delta: f64,
    ) -> bool {
        let v = &self.precision[t.map][k];
        let signed = product(v, &self.residual(t, &t.data));
        let before = signed.abs();
        let after = (signed + v[k] * delta * self.beta[c + 2]).abs();
        let radius = map.radius(v, q, self.beta);
        let sigma = v[k].sqrt();
        before > 5. * sigma && before > radius && after < 2.5 * sigma && 2. * after < radius
    }
}

#[derive(Clone, Copy)]
struct Reading {
    g: usize,
    bit: (usize, u8),
    block: Block,
    cost: [f64; 2],
}

fn unique(initial: [f64; 2], other: [f64; 2], rows: &[Reading]) -> Option<&Reading> {
    let pick = rows.iter().min_by(|a, b| a.cost[0].total_cmp(&b.cost[0]))?;
    for j in 0..2 {
        let gain = initial[j] - pick.cost[j];
        if !gain.is_finite()
            || gain < 24.
            || pick.cost[j] > 24.
            || gain <= other[j] + 8.
            || rows
                .iter()
                .any(|v| v.bit != pick.bit && v.cost[j] <= pick.cost[j] + 8.)
        {
            return None;
        }
    }
    Some(pick)
}

fn restart_bits(
    r: &Repairer,
    blocks: &[Block],
    site: usize,
    tries: &mut i64,
    mut inspect: impl FnMut((usize, u8), &[Block]) -> Option<()>,
) -> Option<()> {
    let runs = motifs::restart_runs(r)?;
    let raw = *runs.get(site)?;
    let at = r.d.start + runs[..site].iter().map(|b| b.len() + 2).sum::<usize>();
    let iv = r.d.iv.get(site)?;
    let count = usize::try_from(iv.m1 - iv.m0).ok()?;
    let bits = raw.len() * 8;
    let n = count * SLOTS;
    if !(1..=16).contains(&count)
        || !(1..=4096).contains(&bits)
        || tries.checked_add(bits as i64 + 3)? > r.max_tries
        || 2 * bits * (raw.len() + 64 * n) > 48 << 20
    {
        return None;
    }
    let mut restart = Restart::new(r, site, raw, blocks);
    let mut decoded = vec![[0.; 64]; n];
    for i in 0..raw.len() {
        let u = usize::try_from(r.d.u_of(at + i) - iv.ub).ok();
        for bit in 0..8 {
            *tries += 1;
            if restart.trial(r, i, bit, u, count, &mut decoded)? {
                inspect((at + i, bit), &decoded)?;
            }
        }
    }
    Some(())
}

fn interval_clear(
    r: &Repairer,
    blocks: &[Block],
    field: &Field,
    fits: &[Fit; 2],
    pick: &Reading,
    tries: &mut i64,
) -> Option<()> {
    let site = pick.g / SLOTS / field.step;
    let iv = r.d.iv.get(site)?;
    let (lo, hi) = (iv.m0 as usize, iv.m1 as usize);
    let current = blocks.get(lo * SLOTS..hi * SLOTS)?;
    let mut expected = current.to_vec();
    expected[pick.g - lo * SLOTS] = pick.block;
    let score = |m: usize, data: &[Block; 3]| {
        let cost = fits.each_ref().map(|f| f.cost(&field.tiles[m], data));
        cost.iter()
            .all(|&v| v.is_finite() && v >= 0.)
            .then_some(cost)
    };
    let mut base = Vec::new();
    let mut before = [0.; 2];
    let mut target = [0.; 2];
    for m in lo..hi {
        let original = score(m, &field.tiles[m].data)?;
        let accepted = if m == pick.g / SLOTS {
            pick.cost
        } else {
            original
        };
        base.push(original);
        for k in 0..2 {
            before[k] += original[k];
            target[k] += accepted[k];
        }
    }
    if (0..2)
        .any(|k| !target[k].is_finite() || !before[k].is_finite() || target[k] + 8. >= before[k])
    {
        return None;
    }
    let mut found = false;
    let mut projects = 4096usize;
    let mut changed = Vec::with_capacity(hi - lo);
    restart_bits(r, current, site, tries, |bit, decoded| {
        if bit == pick.bit {
            if decoded != expected.as_slice() {
                return None;
            }
            found = true;
            return Some(());
        }
        changed.clear();
        let mut lower = [0.; 2];
        for (j, tile) in decoded.chunks_exact(SLOTS).enumerate() {
            if tile == &current[j * SLOTS..(j + 1) * SLOTS] {
                for k in 0..2 {
                    lower[k] += base[j][k];
                }
            } else {
                changed.push(j);
            }
        }
        for &j in &changed {
            if (0..2).all(|k| lower[k] > target[k] + 8.) {
                return Some(());
            }
            projects = projects.checked_sub(1)?;
            let m = lo + j;
            let range = j * SLOTS..(j + 1) * SLOTS;
            let data = field.reproject(m, &current[range.clone()], &decoded[range], &r.qt);
            let cost = score(m, &data)?;
            for k in 0..2 {
                lower[k] += cost[k];
            }
        }
        (0..2)
            .all(|k| lower[k].is_finite() && lower[k] > target[k] + 8.)
            .then_some(())
    })?;
    found.then_some(())
}

fn select(
    r: &mut Repairer,
    blocks: &[Block],
    prior: usize,
    tries: &mut i64,
) -> Option<(Reading, usize)> {
    let field = Field::new(r, blocks);
    let pilot = field.fit(&[prior / field.step], None)?;
    let (m, loss) = field
        .tiles
        .iter()
        .enumerate()
        .filter(|(i, _)| i / field.step != prior / field.step)
        .map(|(i, t)| (i, pilot.loss(t, &t.data, f64::INFINITY)))
        .max_by(|a, b| a.1.total_cmp(&b.1))?;
    let geo = r.geo();
    if loss < 4.
        || field.maps.len() > 2
        || (m % geo.mcux + 1) * 16 > geo.x
        || (m / geo.mcux + 1) * 16 > geo.y
    {
        return None;
    }
    let maps: Vec<_> = field
        .maps
        .iter()
        .map(|map| Sampling::new(map, &r.qt[0]))
        .collect();
    let held = m / field.step;
    let fits = [
        Fit::learn(&field, &maps, held, prior, 0)?,
        Fit::learn(&field, &maps, held, prior, 1)?,
    ];
    if (3..=4).any(|j| (fits[0].beta[j] - fits[1].beta[j]).abs() > 0.09) {
        return None;
    }
    let tile = &field.tiles[m];
    let initial = fits.each_ref().map(|f| f.cost(tile, &tile.data));
    let mut other = [0_f64; 2];
    for (i, t) in field.tiles.iter().enumerate() {
        if i == m {
            continue;
        }
        for j in 0..2 {
            let value = fits[j].cost(t, &t.data);
            if !value.is_finite() || value < 0. || value + 8. >= initial[j] {
                return None;
            }
            other[j] = other[j].max(value);
        }
    }
    let mut rows = Vec::new();
    r.blkpos_init();
    let start = m * SLOTS;
    let mut patch = blocks[start..start + SLOTS].to_vec();
    for s in 0..SLOTS {
        let g = start + s;
        let count = r.ac_block_stop(g) - r.d.blk_pos[g];
        if !(1..=512).contains(&count) || tries.checked_add(count)? > r.max_tries {
            return None;
        }
        let (bits, options, used) = r.aligned_ac_options(g, r.raw_index());
        *tries += used;
        if *tries > r.max_tries || bits.len() != options.len() || rows.len() + bits.len() > 1024 {
            return None;
        }
        for (bit, block) in bits.into_iter().zip(options) {
            patch[s] = block;
            let data = field.reproject(m, &blocks[start..start + SLOTS], &patch, &r.qt);
            let cost = fits.each_ref().map(|f| f.cost(tile, &data));
            if cost.iter().any(|v| !v.is_finite() || *v < 0.) {
                return None;
            }
            rows.push(Reading {
                g,
                bit,
                block,
                cost,
            });
        }
        patch[s] = blocks[g];
    }
    let pick = *unique(initial, other, &rows)?;
    let c = r.geo().blk_comp[pick.g];
    let old = &blocks[pick.g];
    let mut changed = (1..64).filter(|&k| old[k] != pick.block[k]);
    let k = changed.next()?;
    let delta = f64::from((pick.block[k] - old[k]) * r.qt[c][k]);
    if c == 0
        || changed.next().is_some()
        || old[k] * pick.block[k] >= 0.
        || !fits
            .iter()
            .all(|fit| fit.supports(tile, &maps[tile.map], &r.qt, c, k, delta))
    {
        return None;
    }
    interval_clear(r, blocks, &field, &fits, &pick, tries)?;
    Some((pick, k))
}

pub(in crate::jpeg) fn second(
    r: &mut Repairer,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    if unsupported(r, *tries)
        || r.ns != SLOTS
        || r.d.n > 48
        || r.d.buf.len() > 4096
        || original.len() != r.data.len()
        || tries.checked_add(4)? > r.max_tries
    {
        return None;
    }
    let (at, bit) = prior;
    let g = containing_block(r, at, bit)?;
    if g % SLOTS < 4 || bit_consensus::amplitudes(r, at)? & (128 >> bit) != 0 {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[at] ^= 128 >> bit;
    if bytes != original || bytes[at] == 255 || r.data[at] == 255 {
        return None;
    }
    *tries += 1;
    let source = Repairer::from_shared(bytes, r.sh.clone(), false);
    if !byte_repair::complete(&source)
        || source.d.blk_pos != r.d.blk_pos
        || source.d.dc != r.d.dc
        || bit_consensus::amplitudes(&source, at)? & (128 >> bit) != 0
    {
        return None;
    }
    let mut prior_blocks = source.d.coef_array();
    let blocks = r.d.coef_array();
    if prior_blocks[..g] != blocks[..g]
        || prior_blocks[g + 1..] != blocks[g + 1..]
        || (1..64)
            .filter(|&k| prior_blocks[g][k] != blocks[g][k])
            .count()
            < 4
        || motifs::encode(&source, &prior_blocks)? != original
    {
        return None;
    }
    let (pick, k) = select(r, &blocks, g / SLOTS, tries)?;
    let (offset, b) = pick.bit;
    if offset == at || tries.checked_add(3)? > r.max_tries {
        return None;
    }
    let change = edit_review::Change {
        g: pick.g,
        k,
        value: pick.block[k],
    };
    let fix = edit_review::replay(r, blocks, change, true, tries)?;
    if (fix.offset, fix.bit) != pick.bit {
        return None;
    }
    *tries += 2;
    let mut alone = original.to_vec();
    alone[offset] ^= 128 >> b;
    let separate = Repairer::from_shared(alone, r.sh.clone(), false);
    let final_scan = Repairer::from_shared(fix.bytes.clone(), r.sh.clone(), false);
    prior_blocks[pick.g] = pick.block;
    let m = pick.g / SLOTS;
    if !byte_repair::complete(&separate)
        || separate.d.blk_pos != source.d.blk_pos
        || separate.d.coef_array() != prior_blocks
        || motifs::encode(&separate, &prior_blocks)? != *separate.data
        || byte_evidence::score_range(&separate, m, m + 1)?
            >= byte_evidence::score_range(&source, m, m + 1)?
        || feasible::conflicts(&separate, m)
        || (0..r.d.n).any(|i| feasible::conflicts(&final_scan, i))
    {
        return None;
    }
    Some(fix)
}
