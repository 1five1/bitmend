use crate::jpeg::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair,
    driver::Verified,
    edge_extension::containing_block,
    edit_vote, motifs,
    scan::{idct_block, Block},
    surface, Repairer,
};

pub(in crate::jpeg) mod interior;
pub(in crate::jpeg) mod visible;

type Flip = (usize, u8);

fn eligible(r: &Repairer, tries: i64) -> bool {
    let hdr = r.d.hdr();
    byte_repair::complete(r)
        && tries < r.max_tries
        && r.data.len() <= 512 << 10
        && r.d.buf.len() <= 16384
        && (24..=160).contains(&r.d.n)
        && r.d.iv.len() >= 6
        && (2..=16).contains(&hdr.ri)
        && r.d.ac.len() >= 12 * r.d.n
        && matches!(r.geo().hv.as_slice(), [(2, 1) | (2, 2), (1, 1), (1, 1)])
        && hdr.allow_ycbcr
        && hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        && hdr.comps.iter().map(|s| s.id).eq([1, 2, 3])
        && r.data.get(6..11) == Some(b"JFIF\0")
        && r.data.get(2..4) == Some(&[255, 224])
}

fn full(r: &Repairer, m: usize) -> bool {
    let geo = r.geo();
    m % geo.mcux < geo.x / (8 * geo.hmax) && m / geo.mcux < geo.y / (8 * geo.vmax)
}

fn sites<'a>(
    r: &'a Repairer,
    omit: &'a [usize],
    fold: Option<usize>,
) -> impl Iterator<Item = usize> + 'a {
    let ri = r.d.hdr().ri;
    (0..r.d.n).filter(move |&m| {
        full(r, m) && !omit.contains(&(m / ri)) && fold.is_none_or(|s| (m / ri) % 2 == s)
    })
}

#[derive(Clone, Copy)]
struct Palette {
    low: f64,
    high: f64,
}
impl Palette {
    fn fit(r: &Repairer, sites: impl Iterator<Item = usize>) -> Option<Self> {
        let mut bins = [0usize; 256];
        let mut count = 0;
        for m in sites {
            for &v in &r.pix[(m + 1) * r.ns - 1] {
                bins[(v + 128.).round().clamp(0., 255.) as usize] += 1;
                count += 1;
            }
        }
        if count < 8 * 64 {
            return None;
        }
        let mut out = Self {
            low: -64.,
            high: 64.,
        };
        for _ in 0..8 {
            let split = (0.5 * (out.low + out.high) + 128.).round() as usize;
            let mut sums = [0.; 2];
            let mut n = [0; 2];
            for (i, &v) in bins.iter().enumerate() {
                let k = usize::from(i > split);
                sums[k] += (i as f64 - 128.) * v as f64;
                n[k] += v;
            }
            if n[0].min(n[1]) * 8 < count {
                return None;
            }
            let next = Self {
                low: sums[0] / n[0] as f64,
                high: sums[1] / n[1] as f64,
            };
            if next.high - next.low < 72. {
                return None;
            }
            let stable = out.low == next.low && out.high == next.high;
            out = next;
            if stable {
                break;
            }
        }
        let loss = bins
            .iter()
            .enumerate()
            .map(|(i, &n)| n as f64 * out.loss(i as f64 - 128.))
            .sum::<f64>();
        (loss < 0.05 * (count as f64) * out.gap2()).then_some(out)
    }
    fn gap2(self) -> f64 {
        (self.high - self.low).powi(2)
    }
    fn loss(self, v: f64) -> f64 {
        (v - self.low).abs().min((v - self.high).abs()).powi(2)
    }
}

#[derive(Default, Clone, Copy)]
struct Score {
    error: f64,
    oscillations: usize,
    jump: f64,
    turn: f64,
}

fn score(r: &Repairer, m: usize, p: &Block, palette: Palette, held: Option<usize>) -> Score {
    let mut result = Score::default();
    result.error = p.iter().map(|&v| palette.loss(f64::from(v))).sum::<f64>() / 64.;
    let w = r.geo().mcux;
    let center = (palette.low + palette.high) * 0.5;
    for (stride, off, position) in [(1, 1, m % w), (8, w, m / w)] {
        let peer = |j: usize| {
            (j < r.d.n && full(r, j) && Some(j / r.d.hdr().ri) != held)
                .then(|| &r.pix[(j + 1) * r.ns - 1])
        };
        let before = if position > 0 { peer(m - off) } else { None };
        let after = if stride == 1 && position + 1 == w {
            None
        } else {
            peer(m + off)
        };
        for j in 0..8 {
            let start = j * (8 / stride);
            let mut row = [0.; 10];
            if let Some(b) = before {
                row[0] = f64::from(b[start + 7 * stride]);
            }
            for k in 0..8 {
                row[k + 1] = f64::from(p[start + k * stride]);
            }
            if let Some(b) = after {
                row[9] = f64::from(b[start]);
            }
            let values = &row[usize::from(before.is_none())..9 + usize::from(after.is_some())];
            for v in values.windows(2) {
                result.jump += (v[1] - v[0]).powi(2);
            }
            for v in values.windows(3) {
                result.turn += (v[0] - 2. * v[1] + v[2]).powi(2);
                result.oscillations += usize::from(
                    (v[0] > center) == (v[2] > center) && (v[0] > center) != (v[1] > center),
                );
            }
        }
    }
    result
}

fn verified(q: &Repairer) -> bool {
    byte_repair::complete(q)
        && q.first_conflict().is_none()
        && edit_vote::consistency(q) != Some(false)
        && !edit_vote::contradiction(q)
        && motifs::encode(q, &q.d.coef_array()).as_deref() == Some(q.data.as_slice())
        && byte_evidence::score(q).is_some()
}

fn models(r: &Repairer, omit: &[usize]) -> Option<[Palette; 2]> {
    let a = Palette::fit(r, sites(r, omit, Some(0)))?;
    let b = Palette::fit(r, sites(r, omit, Some(1)))?;
    ((a.low - b.low).abs() <= 16. && (a.high - b.high).abs() <= 16.).then_some([a, b])
}

fn leads(a: Score, b: Score) -> bool {
    b.error > 1.25 * a.error
        || (b.error > 1.04 * a.error && b.turn > 1.06 * a.turn && b.jump > 1.04 * a.jump)
}

pub(in crate::jpeg) fn repair(
    r: &mut Repairer,
    prior: Option<Flip>,
    tries: &mut i64,
) -> Option<Correction> {
    if !eligible(r, *tries) {
        return None;
    }
    let ri = r.d.hdr().ri;
    let held = match prior {
        Some((at, bit)) => Some(containing_block(r, at, bit)? / r.ns / ri),
        None => None,
    };
    let pilot = Palette::fit(r, sites(r, held.as_slice(), None))?;
    let mut suspect = None;
    for m in sites(r, held.as_slice(), None) {
        let p = &r.pix[(m + 1) * r.ns - 1];
        let e = p.iter().map(|&v| pilot.loss(f64::from(v))).sum::<f64>() / 64.;
        if e < 0.055 * pilot.gap2() {
            continue;
        }
        if score(r, m, p, pilot, held).oscillations >= 4 && suspect.replace(m).is_some() {
            return None;
        }
    }
    let m = suspect?;
    let mut omit = vec![m / ri];
    omit.extend(held);
    let fits = models(r, &omit)?;
    let g = (m + 1) * r.ns - 1;
    let before = fits.map(|fit| score(r, m, &r.pix[g], fit, held));
    if before.iter().any(|p| p.oscillations < 3) {
        return None;
    }
    let count = r.ac_block_stop(g) - r.d.blk_pos[g];
    if !(1..=768).contains(&count) || *tries + count > r.max_tries {
        return None;
    }
    r.blkpos_init();
    let (bits, blocks, cost) = r.aligned_ac_options(g, r.raw_index());
    *tries += cost;
    let mut options = Vec::new();
    for (flip, b) in bits.into_iter().zip(blocks) {
        let p = idct_block(&b, &r.qt[2]);
        options.push((flip, b, fits.map(|fit| score(r, m, &p, fit, held))));
    }
    let &(flip, b, best) = options
        .iter()
        .min_by(|a, b| a.2[0].error.total_cmp(&b.2[0].error))?;
    for i in 0..2 {
        let (old, new) = (before[i], best[i]);
        if new.oscillations != 0
            || new.error > 0.04 * fits[i].gap2()
            || new.error * 2. >= old.error
            || new.jump * 1.1 >= old.jump
            || new.turn * 1.1 >= old.turn
            || options.iter().any(|t| t.0 != flip && !leads(new, t.2[i]))
        {
            return None;
        }
    }
    let (at, bit) = flip;
    let mask = 128 >> bit;
    if r.data[at] == 255
        || r.data[at] ^ mask == 255
        || bit_consensus::amplitudes(r, at)? & mask != 0
    {
        return None;
    }
    let mut all = r.d.coef_array();
    if (1..64).filter(|&k| b[k] != all[g][k]).count() < 5
        || b[0] != all[g][0]
        || motifs::encode(r, &all)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    all[g] = b;
    let mut bytes = r.data.as_ref().clone();
    bytes[at] ^= mask;
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !verified(&fixed) || fixed.d.blk_pos != r.d.blk_pos || fixed.d.coef_array() != all {
        return None;
    }
    Some(Correction {
        bytes,
        offset: at,
        bit,
    })
}

pub(in crate::jpeg) fn combine(
    r: &Repairer,
    shift: &Verified,
    edge: &Correction,
    tries: &mut i64,
) -> Option<Verified> {
    if !eligible(r, *tries) {
        return None;
    }
    let &[a] = shift.flips.as_slice() else {
        return None;
    };
    let b = (edge.offset, edge.bit);
    let region = |(p, k)| Some(containing_block(r, p, k)? / r.ns / r.d.hdr().ri);
    if region(a)? == region(b)? || a.0 == b.0 || tries.checked_add(2)? > r.max_tries {
        return None;
    }
    *tries += 2;
    let mut shifted = Repairer::from_shared(shift.bytes.clone(), r.sh.clone(), false);
    let mut outlined = Repairer::from_shared(edge.bytes.clone(), r.sh.clone(), false);
    shifted.max_tries = r.max_tries;
    outlined.max_tries = r.max_tries;
    let after_shift = repair(&mut shifted, Some(a), tries)?;
    let after_edge = super::resampled::assess(&mut outlined, Some(b), false, tries)?;
    if (after_shift.offset, after_shift.bit) != b
        || after_edge.flips != [a]
        || after_edge.bytes != after_shift.bytes
    {
        return None;
    }
    Some(Verified {
        bytes: after_edge.bytes,
        flips: vec![a, b],
        why: "independent restart intervals confirm both color corrections in either order",
    })
}

type Trend = [f64; 6];
fn values(r: &Repairer, m: usize) -> Trend {
    let a = m * r.ns;
    let end = a + r.ns;
    let n = r.ns - 2;
    let y = r.d.dc[a..a + n].iter().sum::<i64>() as f64 * f64::from(r.qdc[0]) / n as f64;
    [
        (m % r.geo().mcux) as f64,
        (m / r.geo().mcux) as f64,
        1.,
        r.d.dc[end - 2] as f64 * f64::from(r.qdc[1]),
        r.d.dc[end - 1] as f64 * f64::from(r.qdc[2]),
        y,
    ]
}
fn dot(a: Trend, b: Trend) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn train(rows: impl Iterator<Item = Trend>) -> Option<Trend> {
    let mut gram = [[0.; 6]; 6];
    let mut rhs = [0.; 6];
    let mut count = 0;
    for v in rows {
        count += 1;
        for i in 0..5 {
            rhs[i] += v[i] * v[5];
            for j in 0..5 {
                gram[i][j] += v[i] * v[j];
            }
        }
    }
    if count < 10 {
        return None;
    }
    gram[5][5] = 1.;
    let mut fit = surface::inverse(gram)?.map(|row| dot(row, rhs));
    fit[5] = -1.;
    (fit.iter().all(|x| x.is_finite()) && fit[3..5].iter().all(|x| (0.01..=2.).contains(&x.abs())))
        .then_some(fit)
}

pub(in crate::jpeg) fn revisit(
    r: &Repairer,
    original: &[u8],
    edits: &[Flip],
    tries: &mut i64,
) -> Option<Verified> {
    let &[first, second] = edits else {
        return None;
    };
    if !eligible(r, *tries) || original.len() != r.data.len() {
        return None;
    }
    let ri = r.d.hdr().ri;
    let region = |(at, bit)| Some(containing_block(r, at, bit)? / r.ns / ri);
    let omit = [region(first)?, region(second)?];
    if omit[0] == omit[1] {
        return None;
    }
    let mut data = original.to_vec();
    for &(at, bit) in edits {
        if data[at] == 255 || r.data[at] == 255 {
            return None;
        }
        data[at] ^= 128 >> bit;
    }
    if data != *r.data {
        return None;
    }
    let input = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    if input.d.intervals.len() != r.d.iv.len()
        || input.d.iv.iter().filter(|t| !t.valid).count() != 1
    {
        return None;
    }
    let keep = omit.iter().position(|&i| !input.d.iv[i].valid)?;
    let bad = 1 - keep;
    let iv = &r.d.iv[omit[bad]];
    let range = iv.m0 as usize..iv.m1 as usize;
    let learning = |p| train(sites(r, &omit, Some(p)).map(|m| values(r, m)));
    let fits = [learning(0)?, learning(1)?];
    let fine = |m: usize, shift: f64| {
        fits.iter()
            .all(|&f| (dot(f, values(r, m)) - shift).abs() < 1.5)
    };
    if sites(r, &omit, None).any(|m| !fine(m, 0.)) {
        return None;
    }
    let m = range.clone().find(|&m| full(r, m) && !fine(m, 0.))?;
    if m == range.start
        || !full(r, m - 1)
        || range.end - m < 3
        || !(m..range.end).all(|i| full(r, i))
    {
        return None;
    }
    let shift = dot(fits[0], values(r, m));
    if shift.abs() < 4. || !(m..range.end).all(|i| fine(i, shift)) {
        return None;
    }
    let g = m * r.ns;
    if containing_block(r, edits[bad].0, edits[bad].1)? != g {
        return None;
    }
    let palette = models(r, &omit)?;
    let mut base = original.to_vec();
    base[edits[keep].0] ^= 128 >> edits[keep].1;
    let mut raw = Repairer::from_shared(base, r.sh.clone(), false);
    if !byte_repair::complete(&raw)
        || !raw.impossible_blocks(&[g], &raw.pix[g..=g])
        || raw.d.blk_pos != r.d.blk_pos
        || raw.d.dc != r.d.dc
    {
        return None;
    }
    let blocks = raw.d.coef_array();
    if (0..blocks.len()).any(|i| i != g && blocks[i] != r.d.coef_block(i))
        || motifs::encode(&raw, &blocks)?.as_slice() != raw.data.as_slice()
    {
        return None;
    }
    let first_bit = raw.dc_amplitude(g - 1).0;
    let end = usize::try_from(raw.ac_block_stop(g)).ok()?;
    let bits = end.checked_sub(first_bit)?;
    if bits > 1536 || tries.checked_add(bits as i64)? > r.max_tries {
        return None;
    }
    raw.blkpos_init();
    let mut trial = None;
    let mut replays = 16usize;
    let mut options = Vec::new();
    for p in first_bit..end {
        let at = raw.d.start + *raw.raw_index().get(p / 8)?;
        let bit = (p % 8) as u8;
        if raw.data[at] == 255 || raw.data[at] ^ (128 >> bit) == 255 {
            continue;
        }
        *tries += 1;
        let c = raw.trial_flip(&mut trial, at, bit, (iv.m0, iv.m1));
        if c.status == crate::jpeg::repair::Status::Pending {
            return None;
        }
        if c.status != crate::jpeg::repair::Status::Valid
            || c.shift != 0
            || c.g_sync != Some((g + 1) as i64)
        {
            continue;
        }
        let Some(ds) = &c.delta else {
            continue;
        };
        let correction = ds[0] as f64 * f64::from(r.qdc[0]);
        if ds[1..] != [0, 0] || !(m..range.end).all(|i| fine(i, correction)) {
            continue;
        }
        replays = replays.checked_sub(1)?;
        let mut bytes = raw.data.as_ref().clone();
        bytes[at] ^= 128 >> bit;
        let q = Repairer::from_shared(bytes, r.sh.clone(), false);
        if !verified(&q) {
            continue;
        }
        if c.g0 != Some((g - 1) as i64) || c.nrec() != 2 || c.rec.rp[1] == raw.d.blk_pos[g] {
            return None;
        }
        let costs = palette.map(|f| score(&q, m - 1, &q.pix[g - 1], f, Some(omit[keep])));
        options.push(((at, bit), costs));
    }
    let &(pick, best) = options
        .iter()
        .min_by(|a, b| a.1[0].error.total_cmp(&b.1[0].error))?;
    for i in 0..2 {
        let current = score(r, m - 1, &r.pix[g - 1], palette[i], Some(omit[keep]));
        if best[i].oscillations > 1
            || (options.len() == 1 && !leads(best[i], current))
            || best[i].error > current.error + 0.01 * palette[i].gap2()
            || best[i].error > 0.06 * palette[i].gap2()
            || options.iter().any(|(flip, s)| {
                *flip != pick
                    && (s[i].error < best[i].error * 1.12
                        || s[i].jump <= best[i].jump
                        || s[i].turn <= best[i].turn)
            })
        {
            return None;
        }
    }
    let mut bytes = raw.data.as_ref().clone();
    bytes[pick.0] ^= 128 >> pick.1;
    let q = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !verified(&q) {
        return None;
    }
    let previous = q.d.coef_block(g - 1);
    if q.d.blk_pos[g + 1..] != raw.d.blk_pos[g + 1..]
        || (m..range.end).any(|i| fits.iter().any(|&f| dot(f, values(&q, i)).abs() > 1.5))
        || (1..64).filter(|&k| previous[k] != blocks[g - 1][k]).count() < 4
    {
        return None;
    }
    Some(Verified {
        bytes,
        flips: vec![edits[keep], pick],
        why: "independent color trends and a chroma boundary verify the predictor alignment",
    })
}
