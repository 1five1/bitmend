use super::{
    byte_evidence, byte_repair, byte_restarts,
    channel_outlier::Model,
    color,
    driver::Verified,
    edge_extension::{containing_block, Side},
    edit_vote, feasible, motifs,
    scan::{decode_span, idct_block, Block, Kind, Rec, FAR, ZIGZAG},
    Repairer,
};

type Flip = (usize, u8);

fn complete_tile(r: &Repairer, m: usize) -> bool {
    let g = r.geo();
    m % g.mcux < g.x / 8 && m / g.mcux < g.y / 8
}

struct Fit {
    model: Model,
    scale: [f64; 64],
    bound: f64,
}

impl Fit {
    fn train(r: &Repairer, b: &[Block], omit: &[usize], parity: usize) -> Option<Self> {
        let step = r.d.hdr().ri;
        let usable = (0..r.d.n).filter(|&m| complete_tile(r, m) && !omit.contains(&(m / step)));
        let model = Model::fit(b, &r.qt, usable.clone().filter(|&m| m / step % 2 == parity))?;
        let scale = model
            .weights
            .map(|w| 1. / (1. + w.iter().map(|v| v * v).sum::<f64>() / 12.));
        let bound = usable
            .map(|m| model.peak(&b[3 * m..3 * m + 3]).0)
            .fold(1., f64::max);
        (bound <= 3.5).then_some(Self {
            model,
            scale,
            bound,
        })
    }

    fn peak(&self, b: &[Block]) -> f64 {
        b.chunks_exact(3)
            .map(|m| self.model.peak(m).0)
            .fold(0., f64::max)
    }

    fn cost(&self, b: &[Block]) -> f64 {
        b.chunks_exact(3)
            .map(|m| {
                (1..64)
                    .map(|k| {
                        let w = self.model.weights[k];
                        let e = (0..3).map(|c| w[c] * f64::from(m[c][k])).sum::<f64>()
                            - self.model.bias[k];
                        self.scale[k] * e * e
                    })
                    .sum::<f64>()
            })
            .sum()
    }
}

#[derive(Default)]
struct Ranking {
    best: Option<(Flip, f64)>,
    next: Option<f64>,
}
impl Ranking {
    fn add(&mut self, flip: Flip, cost: f64) {
        if self.best.is_none_or(|(_, a)| cost < a) {
            self.next = self.best.replace((flip, cost)).map(|(_, v)| v);
        } else if self.next.is_none_or(|a| cost < a) {
            self.next = Some(cost);
        }
    }

    fn pick(&self, incumbent: f64) -> Option<Flip> {
        let (flip, cost) = self.best?;
        (cost.is_finite() && incumbent - cost >= 16. && self.next.is_none_or(|v| v - cost >= 2.))
            .then_some(flip)
    }
}

pub(super) fn candidates(
    r: &Repairer,
    count: usize,
    start: usize,
    raw: &[u8],
    tries: &mut i64,
    expect_valid: bool,
    mut visit: impl FnMut(Flip, &[Block]) -> Option<()>,
) -> Option<()> {
    let bits = raw.len() * 8;
    if !(1..=12).contains(&count)
        || bits > 8192
        || tries.checked_add(bits as i64)? > r.max_tries
        || bits * (raw.len() + 3 * count * 64) > 24 << 20
    {
        return None;
    }
    let mut reader = byte_restarts::Interval::default();
    if (reader.boundary(raw, &r.sh, count) == Some(raw.len())) != expect_valid {
        return None;
    }
    let mut buf = raw.to_vec();
    let mut rec = Rec::default();
    let mut b = vec![[0.; 64]; 3 * count];
    let mut quota = if expect_valid {
        bits
    } else {
        (256 * 12 * 3usize / b.len()).min(512)
    };
    for i in 0..raw.len() {
        for bit in 0..8u8 {
            *tries += 1;
            buf[i] ^= 128 >> bit;
            let valid = reader.boundary(&buf, &r.sh, count) == Some(buf.len());
            buf[i] ^= 128 >> bit;
            if !valid {
                continue;
            }
            quota = quota.checked_sub(1)?;
            rec.rd.clear();
            rec.ra.clear();
            rec.rp.clear();
            let end = decode_span(
                &reader,
                0,
                0,
                0,
                &mut [0; 3],
                count as i64,
                count as i64,
                bits as i64,
                &r.sh.ctx,
                &mut rec,
                0,
                None,
                FAR,
                None,
            );
            if end.kind != Kind::End || rec.rd.len() != b.len() {
                return None;
            }
            b.fill([0.; 64]);
            for (block, &dc) in b.iter_mut().zip(&rec.rd) {
                block[0] = dc as f32;
            }
            for &v in &rec.ra {
                b[(v >> 17) as usize][ZIGZAG[((v >> 11) & 63) as usize]] =
                    ((v & 2047) - 1024) as f32;
            }
            visit((start + i, bit), &b)?;
        }
    }
    Some(())
}

fn choose(
    r: &Repairer,
    fits: &[Fit; 2],
    current: &[Block],
    start: usize,
    raw: &[u8],
    tries: &mut i64,
) -> Option<Flip> {
    let mut rankings = [Ranking::default(), Ranking::default()];
    candidates(r, current.len() / 3, start, raw, tries, false, |flip, b| {
        for (fit, rank) in fits.iter().zip(&mut rankings) {
            rank.add(flip, fit.cost(b));
        }
        Some(())
    })?;
    let first = rankings[0].pick(fits[0].cost(current))?;
    (rankings[1].pick(fits[1].cost(current))? == first).then_some(first)
}

struct Edge {
    sides: [Side; 3],
    block: usize,
    rows: usize,
}

impl Edge {
    fn new(r: &Repairer, b: &[Block], index: usize, previous: Flip) -> Option<Self> {
        let geo = r.geo();
        let rows = geo.y % 8;
        let iv = &r.d.iv[index];
        let first = (geo.mcuy - 1) * geo.mcux;
        let block = containing_block(r, previous.0, previous.1)?;
        if geo.x % 8 != 0 || !(2..=6).contains(&rows) || (iv.m0 as usize) < first || block % 3 == 0
        {
            return None;
        }
        let side = |c: usize| Side::new(geo.y, 1, true, &r.qt[c]);
        let sides = [side(0)?, side(1)?, side(2)?];
        if sides[block % 3].excess(&b[block]) < 3. {
            return None;
        }
        let mut peers = 0;
        for g in first * 3..b.len() {
            if g == block {
                continue;
            }
            if sides[g % 3].excess(&b[g]) > 1e-5 {
                return None;
            }
            if g % 3 == block % 3
                && g / 3 / r.d.hdr().ri != index
                && b[g][8..].iter().filter(|&&v| v != 0.).take(6).count() == 6
            {
                peers += 1;
            }
        }
        (peers >= 4).then_some(Self { sides, block, rows })
    }

    fn choose(
        &self,
        r: &Repairer,
        current: &[Block],
        start: usize,
        raw: &[u8],
        tries: &mut i64,
    ) -> Option<Flip> {
        let iv = &r.d.iv[self.block / 3 / r.d.hdr().ri];
        let pivot = self.block - 3 * iv.m0 as usize;
        let m = pivot / 3 * 3;
        let cost = |blocks: &[Block]| {
            let mut pixels: [Block; 3] =
                std::array::from_fn(|i| idct_block(&blocks[m + i], &r.qt[i]));
            for b in &mut pixels {
                b[self.rows * 8..].fill(0.);
            }
            f64::from(color::rgb_overflow(&pixels, 1, 1))
        };
        let mut rank = Ranking::default();
        let mut checks = 32usize;
        candidates(r, current.len() / 3, start, raw, tries, false, |flip, b| {
            if b.iter()
                .enumerate()
                .all(|(i, v)| self.sides[i % 3].excess(v) <= 1e-5)
            {
                checks = checks.checked_sub(1)?;
                rank.add(flip, cost(b));
            }
            Some(())
        })?;
        rank.edge_pick(cost(current))
    }
}

impl Ranking {
    fn edge_pick(&self, before: f64) -> Option<Flip> {
        let (flip, score) = self.best?;
        let wins = |v: f64| v.is_finite() && v >= 2. * score && v - score >= 8.;
        (score.is_finite() && wins(before) && self.next.is_none_or(wins)).then_some(flip)
    }
}

pub(super) fn alternative(
    r: &Repairer,
    original: &[u8],
    edits: &[Flip],
    tries: &mut i64,
) -> Option<Verified> {
    let hdr = r.d.hdr();
    if !(1..=2).contains(&edits.len())
        || !byte_repair::complete(r)
        || r.data.len() != original.len()
        || r.data.len() > 512 << 10
        || r.ns != 3
        || r.geo().hv != [(1, 1); 3]
        || !hdr.allow_ycbcr
        || !(48..=256).contains(&r.d.n)
        || !(2..=12).contains(&hdr.ri)
        || r.d.iv.len() < 8
        || r.d.buf.len() > 24576
        || r.d.ac.len() < 24 * r.d.n
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        || original.get(2..4) != Some(&[255, 224])
        || original.get(6..11) != Some(b"JFIF\0")
        || *tries >= r.max_tries
        || edit_vote::consistency(r) != Some(true)
    {
        return None;
    }
    let mut replay = original.to_vec();
    let mut omit = Vec::new();
    for &(at, bit) in edits {
        let index = containing_block(r, at, bit)? / 3 / hdr.ri;
        if omit.contains(&index) || original[at] == 255 || r.data[at] == 255 {
            return None;
        }
        omit.push(index);
        replay[at] ^= 128 >> bit;
    }
    if replay != *r.data {
        return None;
    }
    let b = r.d.coef_array();
    let fits = [Fit::train(r, &b, &omit, 0)?, Fit::train(r, &b, &omit, 1)?];
    let mut target = None;
    for (j, &i) in omit.iter().enumerate() {
        let iv = &r.d.iv[i];
        let range = iv.m0 as usize..iv.m1 as usize;
        if !range.clone().all(|m| complete_tile(r, m)) {
            if edits.len() == 1 {
                if let Some(edge) = Edge::new(r, &b, i, edits[j]) {
                    target = Some((j, i, range, Some(edge)));
                }
            }
            continue;
        }
        let group = &b[3 * range.start..3 * range.end];
        if fits.iter().all(|f| f.peak(group) >= 12.)
            && target.replace((j, i, range, None)).is_some()
        {
            return None;
        }
    }
    let (j, index, range, edge) = target?;
    if motifs::encode(r, &b)?.as_slice() != r.data.as_slice() {
        return None;
    }
    let received = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    if received.d.valid
        || !received.d.bogus.is_empty()
        || omit
            .iter()
            .any(|&i| received.d.iv.get(i).is_none_or(|iv| iv.valid))
        || byte_restarts::valid_with_fill(original, &r.sh)
    {
        return None;
    }
    let runs = motifs::restart_runs(&received)?;
    let run = *runs.get(index)?;
    let start = r.d.start + runs[..index].iter().map(|v| v.len() + 2).sum::<usize>();
    let old = &b[3 * range.start..3 * range.end];
    let pick = match &edge {
        Some(e) => e.choose(r, old, start, run, tries)?,
        None => choose(r, &fits, old, start, run, tries)?,
    };
    let (at, bit) = edits[j];
    if pick == (at, bit) || !(start..start + run.len()).contains(&at) {
        return None;
    }
    replay[at] ^= 128 >> bit;
    replay[pick.0] ^= 128 >> pick.1;
    let fixed = byte_repair::decode(&replay).ok()??;
    if !byte_repair::complete(&fixed)
        || edit_vote::consistency(&fixed) != Some(true)
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || range.clone().any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    let blocks = fixed.d.coef_array();
    let new = &blocks[3 * range.start..3 * range.end];
    if fits.iter().any(|f| f.peak(new) > f.bound) || motifs::encode(&fixed, &blocks)? != replay {
        return None;
    }
    if let Some(e) = &edge {
        if fixed.d.blk_pos != r.d.blk_pos
            || fixed.d.dc != r.d.dc
            || containing_block(&fixed, pick.0, pick.1) != Some(e.block)
            || blocks
                .iter()
                .zip(&b)
                .enumerate()
                .any(|(g, (a, b))| g != e.block && a != b)
            || fits.iter().any(|f| f.cost(old) - f.cost(new) < 4.)
            || e.sides[e.block % 3].excess(&blocks[e.block]) > 1e-5
        {
            return None;
        }
    }
    byte_evidence::score_range(&fixed, range.start, range.end)?;
    let mut flips = edits.to_vec();
    flips[j] = pick;
    Some(Verified {
        bytes: replay,
        flips,
        why: if edge.is_some() {
            "the bottom edge, color range and independent color fits identify a restart correction"
        } else {
            "two independent color fits resolve a misplaced restart correction"
        },
    })
}
