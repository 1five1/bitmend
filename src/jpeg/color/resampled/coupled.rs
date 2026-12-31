use super::{broken::Power, dot, unsupported, Block, Field, Model, Repairer};
use crate::jpeg::{
    bit_consensus, byte_evidence, byte_repair, byte_restarts,
    driver::Verified,
    edge_extension::containing_block,
    edit_vote, feasible, motifs,
    scan::{decode_span, idct_block, padding_ok, toggle_bit, windows32, Kind, Rec, FAR, ZIGZAG},
    surface,
};

type Flip = (usize, u8);
const NS: usize = 6;
const LAST: usize = NS - 1;
fn cr(m: usize) -> usize {
    m * NS + LAST
}

fn locate(r: &Repairer) -> Option<[usize; 2]> {
    let mut points = Vec::new();
    for m in 0..r.d.n {
        let b = r.d.coef_block(cr(m));
        if (1..64)
            .any(|k| k / 8 + k % 8 >= 5 && b[k].abs() >= 6. && (b[k] * r.qt[2][k]).abs() >= 128.)
        {
            if points.len() >= 2 {
                return None;
            }
            points.push(m);
        }
    }
    let [a, b] = <[usize; 2]>::try_from(points).ok()?;
    let step = r.d.hdr().ri;
    if a / step == b / step {
        return None;
    }
    for m in [a, b] {
        let (x, y) = (m % r.geo().mcux, m / r.geo().mcux);
        if (x + 1) * 16 > r.geo().x
            || (y + 1) * 16 > r.geo().y
            || m + 1 >= r.d.iv[m / step].m1 as usize
        {
            return None;
        }
    }
    Some([a, b])
}

struct Fold {
    color: Model,
    power: Power,
}

fn learn(field: &Field, blocks: &[Block], sites: [usize; 2], side: usize) -> Option<Fold> {
    let mut power = Power::default();
    let mut used = 0;
    let keep = |m: usize| m % 2 == side && !sites.contains(&(m / field.step));
    for m in (0..field.tiles.len()).filter(|&m| keep(m)) {
        let b = &blocks[cr(m)];
        power.add(b);
        used += b[1..].iter().filter(|&&x| x != 0.).count();
    }
    if power.n < 5 || used < 4 * power.n {
        return None;
    }
    let mut model = field.model([0., 0., 0., 0.5, 0.5, 1.]);
    for _ in 0..5 {
        let mut gram = [[0.; 6]; 6];
        let mut rhs = [0.; 6];
        for (m, tile) in field.tiles.iter().enumerate() {
            if !keep(m) {
                continue;
            }
            for k in 0..64 {
                let obs = tile.observation(&tile.data, k);
                let weight = model.precision[tile.map][k].powi(2);
                for i in 0..5 {
                    rhs[i] -= weight * obs[i] * obs[5];
                    for j in 0..5 {
                        gram[i][j] += weight * obs[i] * obs[j];
                    }
                }
            }
        }
        gram[5][5] = 1.;
        rhs[5] = 1.;
        let beta = surface::inverse(gram)?.map(|row| dot(row, rhs));
        if beta.iter().any(|v| !v.is_finite()) {
            return None;
        }
        model = field.model(beta);
    }
    if (3..=4).any(|i| !(0.01..=2.).contains(&model.beta[i].abs())) {
        return None;
    }
    for (i, loss) in field.losses(&model).into_iter().enumerate() {
        if !loss.is_finite()
            || if sites.contains(&i) {
                loss < 40.
            } else {
                loss > 25.
            }
        {
            return None;
        }
    }
    Some(Fold {
        color: model,
        power,
    })
}

#[derive(Default, Clone, Copy)]
pub(super) struct Spatial {
    peak: f64,
    extrapolated: f64,
    curvature: f64,
}

impl Spatial {
    pub(super) fn measure(p: &Block, neighbors: &[Option<Block>; 4]) -> Self {
        let mut s = Self::default();
        for (adj, (start, across, step)) in
            neighbors
                .iter()
                .zip([(0, 8, 1isize), (7, 8, -1), (0, 1, 8), (56, 1, -8)])
        {
            let Some(adj) = adj else {
                continue;
            };
            let mut raw = 0.;
            for n in 0..8 {
                let i = (start + n * across) as isize;
                let j = i + 7 * step;
                let a = f64::from(p[i as usize]);
                let b = f64::from(adj[j as usize]);
                let slope = (f64::from(p[(i + step) as usize]) - a + b
                    - f64::from(adj[(j - step) as usize]))
                    * 0.5;
                raw += (a - b).powi(2);
                s.extrapolated += (a - b - slope).powi(2);
            }
            s.peak = s.peak.max(raw);
        }
        for y in 1..7 {
            for x in 1..7 {
                let i = 8 * y + x;
                for d in [1, 8] {
                    s.curvature +=
                        (f64::from(p[i - d]) - 2. * f64::from(p[i]) + f64::from(p[i + d])).powi(2);
                }
            }
        }
        s
    }
    pub(super) fn continues(self, rival: Self) -> bool {
        self.extrapolated <= rival.extrapolated
    }

    pub(super) fn leads(self, rival: Self) -> bool {
        self.peak * 1.03 < rival.peak
            && self.extrapolated * 1.03 < rival.extrapolated
            && self.curvature * 1.1 < rival.curvature
    }
}

struct Reading {
    flip: Flip,
    spatial: Spatial,
    plausible: bool,
}

fn select(rows: &[Reading]) -> Option<Flip> {
    let win = rows
        .iter()
        .min_by(|a, b| a.spatial.extrapolated.total_cmp(&b.spatial.extrapolated))?;
    (win.plausible
        && rows.iter().filter(|v| v.plausible).count() >= 2
        && rows
            .iter()
            .all(|v| v.flip == win.flip || win.spatial.leads(v.spatial)))
    .then_some(win.flip)
}

fn trajectory(before: &[Block], after: &[Block], g: usize) -> bool {
    let Some(next) = after.get(g + 1) else {
        return false;
    };
    let delta = next[0] - before[g + 1][0];
    delta != 0.
        && before[g][0] == after[g][0]
        && (1..64)
            .filter(|&k| before[g][k] != after[g][k])
            .take(3)
            .count()
            == 3
        && next[1..] != before[g + 1][1..]
        && before.iter().zip(after).enumerate().all(|(j, (a, b))| {
            if j > g && j % NS < 4 {
                b[0] - a[0] == delta && (j == g + 1 || a[1..] == b[1..])
            } else {
                j == g || a == b
            }
        })
}

struct Budget {
    work: usize,
    projects: usize,
}

pub(in crate::jpeg) struct Restart<'a> {
    bytes: Vec<u8>,
    words: Vec<u32>,
    starts: Vec<usize>,
    predictors: Vec<[i64; 3]>,
    raw: Vec<u8>,
    full: byte_restarts::Interval,
    rec: Rec,
    original: &'a [Block],
}

impl<'a> Restart<'a> {
    pub(in crate::jpeg) fn new(
        r: &Repairer,
        index: usize,
        raw: &[u8],
        original: &'a [Block],
    ) -> Self {
        let iv = &r.d.iv[index];
        let bytes = r.d.buf[iv.ub as usize..iv.ue as usize].to_vec();
        let mut starts = Vec::with_capacity(original.len());
        let mut predictors = Vec::with_capacity(original.len() + 1);
        let mut dc = [0; 3];
        for i in 0..original.len() {
            let g = iv.m0 as usize * NS + i;
            starts.push((r.d.blk_pos[g] - 8 * iv.ub) as usize);
            predictors.push(dc);
            dc[r.geo().blk_comp[g]] = r.d.dc[g];
        }
        predictors.push(dc);
        Self {
            words: windows32(&bytes),
            bytes,
            starts,
            predictors,
            raw: raw.to_vec(),
            full: byte_restarts::Interval::default(),
            rec: Rec::default(),
            original,
        }
    }

    fn record(&mut self, r: &Repairer, first: usize, p: usize) -> Option<usize> {
        let count = (self.original.len() / NS) as i64;
        let start = (first / NS) as i64;
        let after = (start + 1) as usize * NS;
        let mut preds = self.predictors[first];
        let bits = (8 * self.bytes.len()) as i64;
        let mut end = decode_span(
            &self.words,
            self.starts[first] as i64,
            start,
            first % NS,
            &mut preds,
            count,
            start + 1,
            bits,
            &r.sh.ctx,
            &mut self.rec,
            0,
            None,
            FAR,
            None,
        );
        if end.kind != Kind::End {
            return None;
        }
        if start + 1 < count {
            if end.pos == self.starts[after] as i64 {
                return Some(after);
            }
            end = decode_span(
                &self.words,
                end.pos,
                start + 1,
                0,
                &mut preds,
                count,
                count,
                bits,
                &r.sh.ctx,
                &mut self.rec,
                0,
                None,
                FAR,
                None,
            );
            if end.kind != Kind::End {
                return None;
            }
        }
        let ok = if p / 8 + 1 == self.bytes.len() {
            let tail = self.bytes[p / 8] ^ (128 >> (p % 8));
            padding_ok(&[tail], end.pos - bits + 8, 8)
        } else {
            padding_ok(&self.bytes, end.pos, bits)
        };
        ok.then_some(self.original.len())
    }

    pub(in crate::jpeg) fn trial(
        &mut self,
        r: &Repairer,
        i: usize,
        bit: u8,
        u: Option<usize>,
        limit: usize,
        out: &mut [Block],
    ) -> Option<bool> {
        let plain = if self.raw[i] != 255 && self.raw[i] ^ (128 >> bit) != 255 {
            if let Some(u) = u {
                let p = 8 * u + usize::from(bit);
                let first = self.starts.partition_point(|&v| v <= p).checked_sub(1)?;
                if first / NS >= limit {
                    return Some(false);
                }
                Some((p, first))
            } else {
                None
            }
        } else {
            None
        };
        self.decode(r, i, bit, plain, out)
    }

    fn decode(
        &mut self,
        r: &Repairer,
        i: usize,
        bit: u8,
        plain: Option<(usize, usize)>,
        out: &mut [Block],
    ) -> Option<bool> {
        self.rec.rd.clear();
        self.rec.ra.clear();
        self.rec.rp.clear();
        let (first, stop) = if let Some((p, first)) = plain {
            toggle_bit(&mut self.words, p);
            let stop = self.record(r, first, p);
            toggle_bit(&mut self.words, p);
            let Some(stop) = stop else {
                return Some(false);
            };
            (first, stop)
        } else {
            self.raw[i] ^= 128 >> bit;
            let count = self.original.len() / NS;
            let ok = self.full.boundary(&self.raw, &r.sh, count) == Some(self.raw.len());
            self.raw[i] ^= 128 >> bit;
            if !ok {
                return Some(false);
            }
            let end = decode_span(
                &self.full,
                0,
                0,
                0,
                &mut [0; 3],
                count as i64,
                count as i64,
                (8 * self.raw.len()) as i64,
                &r.sh.ctx,
                &mut self.rec,
                0,
                None,
                FAR,
                None,
            );
            if end.kind != Kind::End {
                return None;
            }
            (0, self.original.len())
        };
        if self.rec.rd.len() != stop - first {
            return None;
        }
        out[..first].copy_from_slice(&self.original[..first]);
        out[stop..].copy_from_slice(&self.original[stop..]);
        out[first..stop].fill([0.; 64]);
        for (b, &dc) in out[first..stop].iter_mut().zip(&self.rec.rd) {
            b[0] = dc as f32;
        }
        for &v in &self.rec.ra {
            out[(v >> 17) as usize][ZIGZAG[((v >> 11) & 63) as usize]] = ((v & 2047) - 1024) as f32;
        }
        if stop < out.len() {
            let mut shift = [0.; 3];
            for i in stop - NS..stop {
                shift[r.geo().slot_comp[i % NS]] = out[i][0] - self.original[i][0];
            }
            if shift != [0.; 3] {
                for (i, b) in out[stop..].iter_mut().enumerate() {
                    b[0] += shift[r.geo().slot_comp[i % NS]];
                }
            }
        }
        Some(true)
    }
}

fn cutoff(order: &[usize], loss: &[[f64; 2]]) -> usize {
    let mut total = [0.; 2];
    let mut upto = 0;
    for &m in order {
        upto = upto.max(m + 1);
        for i in 0..2 {
            total[i] += loss[m][i];
        }
        if total.iter().any(|&v| v > 25.) {
            return upto;
        }
    }
    order.len()
}

fn choose(
    r: &Repairer,
    field: &Field,
    blocks: &[Block],
    fits: &[Fold; 2],
    pivot: usize,
    other: usize,
    raw: &[u8],
    at: usize,
    budget: &mut Budget,
    tries: &mut i64,
) -> Option<Flip> {
    let index = pivot / field.step;
    let iv = &r.d.iv[index];
    let lo = iv.m0 as usize;
    let count = (iv.m1 - iv.m0) as usize;
    let span = &blocks[lo * NS..(lo + count) * NS];
    let g = cr(pivot - lo);
    for fold in fits {
        let z = fold.power.measure(&span[g], false).1;
        if z < 36.
            || span
                .chunks_exact(NS)
                .enumerate()
                .any(|(j, b)| j + lo != pivot && fold.power.measure(&b[LAST], false).1 >= z * 0.5)
        {
            return None;
        }
    }
    let geo = r.geo();
    let (x, y) = (pivot % geo.mcux, pivot / geo.mcux);
    let (w, h) = (geo.x.div_ceil(2), geo.y.div_ceil(2));
    let adjacent = [
        x.checked_sub(1).map(|_| pivot - 1),
        (8 * (x + 1) + 2 <= w).then(|| pivot + 1),
        y.checked_sub(1).map(|_| pivot - geo.mcux),
        (8 * (y + 1) + 2 <= h).then(|| pivot + geo.mcux),
    ];
    if adjacent.iter().flatten().count() < 3
        || adjacent.iter().flatten().any(|&m| m / field.step == other)
    {
        return None;
    }

    let attempts = 8 * raw.len();
    if attempts > 8192 || tries.checked_add(attempts as i64)? > r.max_tries {
        return None;
    }
    budget.work = budget
        .work
        .checked_sub(attempts * 2 * (raw.len() + 64 * span.len()))?;
    let mut restart = Restart::new(r, index, raw, span);
    let mut data = vec![[0.; 64]; span.len()];
    let mut readings = Vec::new();
    let mut common: Option<Vec<Block>> = None;
    let mut order: Vec<_> = (0..count).collect();
    order.sort_by_cached_key(|&j| j + lo != pivot);
    let base: Vec<_> = (lo..lo + count)
        .map(|m| {
            let t = &field.tiles[m];
            fits.each_ref().map(|f| f.color.loss(t, &t.data, 25.))
        })
        .collect();
    let limit = cutoff(&order, &base);
    for i in 0..raw.len() {
        let u = usize::try_from(r.d.u_of(at + i) - iv.ub).ok();
        for bit in 0..8u8 {
            *tries += 1;
            if !restart.trial(r, i, bit, u, limit, &mut data)? {
                continue;
            }
            let mut energy = [0.; 2];
            for &j in &order {
                let tile = &field.tiles[lo + j];
                let old = &span[j * NS..(j + 1) * NS];
                let b = &data[j * NS..(j + 1) * NS];
                let loss = if b == old {
                    base[j]
                } else {
                    budget.projects = budget.projects.checked_sub(1)?;
                    let changed = field.reproject(lo + j, old, b, &r.qt);
                    fits.each_ref()
                        .map(|fit| fit.color.loss(tile, &changed, 25.))
                };
                for side in 0..2 {
                    energy[side] += loss[side];
                }
                if energy.iter().any(|v| *v > 25.) {
                    break;
                }
            }
            if energy.iter().any(|v| !v.is_finite() || *v > 25.) {
                continue;
            }
            if readings.len() >= 64 {
                return None;
            }
            let near = adjacent.map(|m| {
                m.map(|m| {
                    if (lo..lo + count).contains(&m) {
                        idct_block(&data[cr(m - lo)], &r.qt[2])
                    } else {
                        r.pix[cr(m)]
                    }
                })
            });
            let spatial = Spatial::measure(&idct_block(&data[g], &r.qt[2]), &near);
            let plausible = fits
                .iter()
                .all(|f| f.power.measure(&data[g], false).1 <= 16.);
            if plausible {
                if let Some(b) = &common {
                    if b[..g] != data[..g] || b[g + 1..] != data[g + 1..] || b[g][0] != data[g][0] {
                        return None;
                    }
                } else {
                    common = Some(data.clone());
                }
            }
            readings.push(Reading {
                flip: (at + i, bit),
                spatial,
                plausible: plausible && trajectory(span, &data, g),
            });
        }
    }
    let flip = select(&readings)?;
    let winner = readings.iter().find(|x| x.flip == flip)?;
    let original = Spatial::measure(
        &r.pix[cr(pivot)],
        &adjacent.map(|m| m.map(|j| r.pix[cr(j)])),
    );
    if !r.impossible_blocks(&[cr(pivot)], &r.pix[cr(pivot)..=cr(pivot)])
        && (winner.spatial.peak >= original.peak
            || winner.spatial.extrapolated >= original.extrapolated)
    {
        return None;
    }
    Some(flip)
}

pub(in crate::jpeg) fn pair(r: &mut Repairer, tries: &mut i64) -> Option<Verified> {
    if unsupported(r, *tries)
        || r.ns != NS
        || r.d.n > 96
        || r.d.buf.len() > 8192
        || r.data.len() > 512 << 10
    {
        return None;
    }
    let points = locate(r)?;
    let step = r.d.hdr().ri;
    let sites = points.map(|m| m / step);
    let blocks = r.d.coef_array();
    let field = Field::new(r, &blocks);
    let fits = [
        learn(&field, &blocks, sites, 0)?,
        learn(&field, &blocks, sites, 1)?,
    ];
    if [3, 4]
        .into_iter()
        .any(|j| (fits[0].color.beta[j] - fits[1].color.beta[j]).abs() > 0.09)
        || motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    let runs = motifs::restart_runs(r)?;
    let mut budget = Budget {
        work: 48 << 20,
        projects: 16384,
    };
    let mut flips = Vec::new();
    let mut bytes = r.data.as_ref().clone();
    for j in 0..2 {
        let at = r.d.start + runs[..sites[j]].iter().map(|s| s.len() + 2).sum::<usize>();
        let p = choose(
            r,
            &field,
            &blocks,
            &fits,
            points[j],
            sites[1 - j],
            runs[sites[j]],
            at,
            &mut budget,
            tries,
        )?;
        if p.1 >= 8
            || !(r.d.start..r.d.eoi?).contains(&p.0)
            || bytes[p.0] == 255
            || bytes[p.0] ^ (128 >> p.1) == 255
            || containing_block(r, p.0, p.1) != Some(cr(points[j]))
            || bit_consensus::amplitudes(r, p.0)? & (128 >> p.1) != 0
        {
            return None;
        }
        bytes[p.0] ^= 128 >> p.1;
        flips.push(p);
    }
    if *tries >= r.max_tries {
        return None;
    }
    *tries += 1;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.iv.len() != r.d.iv.len()
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    let restored = fixed.d.coef_array();
    if motifs::encode(&fixed, &restored)? != bytes {
        return None;
    }
    for (m, b) in restored.chunks_exact(NS).enumerate() {
        if !sites.contains(&(m / step)) && b != &blocks[m * NS..(m + 1) * NS] {
            return None;
        }
    }
    for (j, &(offset, bit)) in flips.iter().enumerate() {
        let g = cr(points[j]);
        let pos = r.d.u_of(offset) * 8 + i64::from(bit);
        if containing_block(&fixed, offset, bit) != Some(g)
            || pos < (r.dc_amplitude(g).0 as i64)
            || pos >= r.ac_block_stop(g)
            || bit_consensus::amplitudes(&fixed, offset)? & (128 >> bit) != 0
            || fixed.d.blk_pos[g + 1] == r.d.blk_pos[g + 1]
        {
            return None;
        }
        let iv = &r.d.iv[sites[j]];
        let (a, z) = (iv.m0 as usize, iv.m1 as usize);
        let idx = a * NS..z * NS;
        if !trajectory(&blocks[idx.clone()], &restored[idx.clone()], g - idx.start) {
            return None;
        }
        let before = byte_evidence::score_range(r, a, z);
        let joint = byte_evidence::score_range(&fixed, a, z)?;
        let solo = byte_evidence::score_patch(r, a, &fixed.d.dc[idx.clone()], &fixed.pix[idx])?;
        if let Some(old) = before {
            if joint >= old || solo >= old {
                return None;
            }
        } else if !r.impossible_blocks(&[g], &r.pix[g..=g]) {
            return None;
        }
        for f in &fits {
            let loss = (a..z)
                .map(|m| {
                    let t = &field.tiles[m];
                    let b = field.maps[t.map].project(&restored[m * NS..(m + 1) * NS], &r.qt);
                    f.color.loss(t, &b, 25.)
                })
                .sum::<f64>();
            if !loss.is_finite() || loss > 25. {
                return None;
            }
        }
    }
    Some(Verified{bytes,flips,why:"independent chroma spectra, predictor shifts and visible boundaries agree in two restart groups"})
}
