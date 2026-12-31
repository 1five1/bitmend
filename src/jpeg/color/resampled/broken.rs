use super::*;
use crate::jpeg::{
    bit_consensus, byte_restarts,
    edge_extension::{containing_block, Side},
    scan::{decode_span, Kind, Rec, FAR},
};

type Flip = (usize, u8);

#[derive(Default)]
pub(super) struct Power {
    pub(super) n: usize,
    bins: Vec<f64>,
}

impl Power {
    pub(super) fn add(&mut self, b: &Block) {
        self.n += 1;
        if self.bins.is_empty() {
            self.bins.resize(64, 0.);
        }
        for k in 1..64 {
            self.bins[k] += f64::from(b[k]).powi(2);
        }
    }
    pub(super) fn measure(&self, b: &Block, remove: bool) -> (f64, f64) {
        let n = (self.n - usize::from(remove)) as f64;
        let (mut sum, mut peak) = (0., 0f64);
        for k in 1..64 {
            let own = f64::from(b[k]).powi(2);
            let variance = (self.bins[k] - if remove { own } else { 0. }) / n;
            let v = own / variance.max(0.25);
            sum += v;
            peak = peak.max(v);
        }
        (sum, peak)
    }
}

struct Bridge {
    flip: Flip,
    chroma: [(f64, f64); 2],
    cost: f64,
}

fn supported(options: &[Bridge], before: f64) -> Option<Flip> {
    let best = options.iter().min_by(|a, b| a.cost.total_cmp(&b.cost))?;
    if before - best.cost < 6. || !best.cost.is_finite() {
        return None;
    }
    for other in options {
        if other.flip == best.flip {
            continue;
        }
        if other.cost - best.cost < 1.
            || (0..2).any(|i| {
                let (energy, peak) = best.chroma[i];
                other.chroma[i].0 - energy < 1. || other.chroma[i].1 < 1.5 * peak
            })
        {
            return None;
        }
    }
    Some(best.flip)
}

fn bridge(r: &mut Repairer, bad: usize, tries: &mut i64) -> Option<Option<Flip>> {
    let step = r.d.hdr().ri;
    let geo = r.geo();
    let b = r.d.coef_array();
    let usable = |g: usize| g / r.ns / step != bad && geo.blk_comp[g] == 0;
    let mut y = Power::default();
    for (g, block) in b.iter().enumerate() {
        if usable(g) {
            y.add(block);
        }
    }
    if y.n < 40 {
        return Some(None);
    }
    let mut peak = None;
    let mut other = 0f64;
    for (g, block) in b.iter().enumerate() {
        if !usable(g) {
            continue;
        }
        let (total, high) = y.measure(block, true);
        if total >= 48. && high >= 30. {
            if peak.replace((g, total)).is_some() {
                return Some(None);
            }
        } else {
            other = other.max(total);
        }
    }
    let Some((g, total)) = peak else {
        return Some(None);
    };
    y.n -= 1;
    for k in 1..64 {
        y.bins[k] -= f64::from(b[g][k]).powi(2);
    }
    let m = g / r.ns;
    let w = geo.mcux;
    if g % r.ns != 0
        || m % step == 0
        || m % w == 0
        || m % step + 2 >= step
        || total < 1.75 * other
        || (m % w + 1) * 16 > geo.x
        || (m / w + 1) * 16 > geo.y
    {
        return Some(None);
    }
    for i in m - 1..=m {
        for j in [
            i.checked_sub(w),
            i.checked_add(w),
            i.checked_sub(1),
            i.checked_add(1),
        ]
        .into_iter()
        .flatten()
        {
            if j < r.d.n && j / step == bad {
                return Some(None);
            }
        }
    }
    let mut folds = [Power::default(), Power::default()];
    let mut count = 0;
    for i in 0..r.d.n {
        if i / step != bad && i != m - 1 {
            folds[count % 2].add(&b[(i + 1) * r.ns - 1]);
            count += 1;
        }
    }
    if count < 12 {
        return Some(None);
    }
    let Some(before) = byte_evidence::score_range(r, m - 1, m + 1) else {
        return Some(None);
    };
    let start = r.dc_amplitude(g - 1).0;
    let stop = usize::try_from(r.ac_block_stop(g - 1)).ok()?;
    let size = stop.checked_sub(start)?;
    if size > 768 || tries.checked_add(size as i64)? > r.max_tries {
        return None;
    }
    r.blkpos_init();
    let mut trial = None;
    let mut options = Vec::new();
    let mut checks = 24usize.min((16 << 20) / (r.data.len() + 256 * r.pix.len()));
    for p in start..stop {
        let at = r.d.start + *r.raw_index().get(p / 8)?;
        let bit = (p % 8) as u8;
        let mask = 128 >> bit;
        if r.data[at] == 255
            || r.data[at] ^ mask == 255
            || bit_consensus::amplitudes(r, at)? & mask != 0
        {
            continue;
        }
        *tries += 1;
        let c = r.trial_flip(&mut trial, at, bit, (0, r.d.n as i64));
        if c.status == Status::Pending {
            return None;
        }
        if c.status != Status::Valid
            || c.shift != 0
            || c.g0 != Some(g as i64 - 1)
            || c.nrec() != 2
            || c.g_sync != Some(g as i64 + 1)
            || !c
                .delta
                .as_ref()
                .is_some_and(|v| v[0] != 0 && v[1..].iter().all(|&d| d == 0))
        {
            continue;
        }
        checks = checks.checked_sub(1)?;
        let mut bytes = r.data.as_ref().clone();
        bytes[at] ^= mask;
        let t = Repairer::from_shared(bytes, r.sh.clone(), false);
        if !byte_repair::complete(&t) {
            continue;
        }
        let first = t.d.coef_block(g);
        let (power, spike) = y.measure(&first, false);
        if power > total * 0.25 || spike > 12. {
            continue;
        }
        let last = t.d.coef_block(g - 1);
        let Some(cost) = byte_evidence::score_range(&t, m - 1, m + 1) else {
            continue;
        };
        options.push(Bridge {
            flip: (at, bit),
            cost,
            chroma: folds.each_ref().map(|f| f.measure(&last, false)),
        });
    }
    let Some(pick) = supported(&options, before) else {
        return Some(None);
    };
    let mut bytes = r.data.as_ref().clone();
    bytes[pick.0] ^= 128 >> pick.1;
    let fixed = Repairer::from_shared(bytes, r.sh.clone(), false);
    let new = fixed.d.coef_array();
    if (1..64).filter(|&k| new[g][k] != b[g][k]).count() < 5
        || (1..64).filter(|&k| new[g - 1][k] != b[g - 1][k]).count() < 2
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..r.d.n).any(|i| feasible::conflicts(&fixed, i))
        || motifs::encode(&fixed, &new)?.as_slice() != fixed.data.as_slice()
        || byte_evidence::score(&fixed)? >= byte_evidence::score(r)?
    {
        return Some(None);
    }
    Some(Some(pick))
}

fn edge(r: &Repairer, bad: usize) -> Option<Side> {
    let side = Side::new(r.geo().x, 1, false, &r.qt[0])?;
    let mut support = 0;
    for (g, &c) in r.geo().blk_comp.iter().enumerate() {
        if c != 0
            || g / r.ns / r.d.hdr().ri == bad
            || !side.covers(r, g)
            || (r.geo().blk_by[g] + 1) * 8 > r.geo().y
        {
            continue;
        }
        let b = r.d.coef_block(g);
        if side.excess(&b) > 1e-5 {
            return None;
        }
        support += usize::from(b[1..].iter().any(|&x| x != 0.));
    }
    (support >= 3).then_some(side)
}

fn evaluate(
    r: &Repairer,
    field: &Field,
    fit: &[Model; 2],
    start: usize,
    b: &[Block],
    flip: Flip,
) -> Option<Choice> {
    let mut residual = [0.; 2];
    let mut square = [0.; 2];
    for (i, group) in b.chunks_exact(r.ns).enumerate() {
        let t = &field.tiles[start + i];
        let data = field.maps[t.map].project(group, &r.qt);
        for k in 0..64 {
            let x = t.observation(&data, k);
            for j in 0..2 {
                let e = dot(x, fit[j].beta).abs() * fit[j].precision[t.map][k];
                residual[j] += (e - 1.7).max(0.).powi(2);
                square[j] += e * e;
            }
            if residual[0] > 40. && residual[1] > 40. {
                return None;
            }
        }
    }
    Some(Choice {
        flip,
        residual,
        square,
    })
}

#[derive(Default)]
pub(super) struct Boundary {
    pub(super) peak: f64,
    pub(super) total: f64,
    pub(super) slope: f64,
}
impl Boundary {
    pub(super) fn measure(block: &Block, neighbors: &[Block; 4]) -> Self {
        let mut cost = Self::default();
        for (adj, (start, across, step)) in
            neighbors
                .iter()
                .zip([(0, 8, 1isize), (7, 8, -1), (0, 1, 8), (56, 1, -8)])
        {
            let mut sum = 0.;
            for p in 0..8 {
                let i = (start + p * across) as isize;
                let j = i + 7 * step;
                let jump = f64::from(block[i as usize] - adj[j as usize]);
                let delta = f64::from(
                    block[(i + step) as usize] - block[i as usize] + adj[j as usize]
                        - adj[(j - step) as usize],
                );
                sum += jump * jump;
                cost.slope += (jump - 0.5 * delta).powi(2);
            }
            cost.total += sum;
            cost.peak = cost.peak.max(sum);
        }
        cost
    }
    fn ahead(&self, other: &Self) -> bool {
        self.total * 1.2 < other.total && self.peak * 1.5 < other.peak && self.slope < other.slope
    }
}

fn local_winner(
    r: &Repairer,
    lo: usize,
    choices: &[Choice],
    readings: &[Vec<Block>],
) -> Option<Flip> {
    use crate::jpeg::scan::idct_block;
    if choices.len() < 2 || choices.len() != readings.len() {
        return None;
    }
    let reference = &readings[0];
    let mut changed =
        (0..reference.len()).filter(|&j| readings[1..].iter().any(|b| b[j] != reference[j]));
    let j = changed.next()?;
    let start = lo * r.ns;
    let g = start + j;
    let geo = r.geo();
    if changed.next().is_some()
        || geo.blk_comp[g] != 0
        || readings.iter().any(|b| b[j][0] != reference[j][0])
    {
        return None;
    }
    let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
    if x == 0 || y == 0 || x + 2 > geo.x / 8 || y + 2 > geo.y / 8 {
        return None;
    }
    let mut neighbors = [[0.; 64]; 4];
    for (out, (a, b)) in neighbors
        .iter_mut()
        .zip([(x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)])
    {
        let index = (start..start + reference.len())
            .find(|&v| geo.blk_comp[v] == 0 && geo.blk_bx[v] == a && geo.blk_by[v] == b)?;
        *out = idct_block(&reference[index - start], &r.qt[0]);
    }
    let costs: Vec<_> = readings
        .iter()
        .map(|b| Boundary::measure(&idct_block(&b[j], &r.qt[0]), &neighbors))
        .collect();
    let i = (0..choices.len()).min_by(|&a, &b| costs[a].total.total_cmp(&costs[b].total))?;
    let win = &choices[i];
    if win.residual.iter().any(|v| !v.is_finite() || *v > 25.) {
        return None;
    }
    for (k, other) in choices.iter().enumerate() {
        if i != k
            && (!costs[i].ahead(&costs[k])
                || (0..2).any(|t| {
                    win.square[t] >= other.square[t] || win.residual[t] > other.residual[t] + 1.
                }))
        {
            return None;
        }
    }
    Some(win.flip)
}

fn prefix_bytes(
    input: &Repairer,
    lo: usize,
    hi: usize,
    offset: usize,
    len: usize,
    losses: impl Iterator<Item = [f64; 2]>,
) -> Option<usize> {
    let mut sum = [0.; 2];
    for (m, values) in (lo..hi).zip(losses) {
        for i in 0..2 {
            sum[i] += values[i];
        }
        if m + 1 == hi || sum.iter().any(|&loss| loss <= 41.) {
            continue;
        }
        let end = usize::try_from(input.d.blk_pos[(m + 1) * input.ns]).ok()?;
        let last = input.d.start + *input.raw_index().get(end.checked_sub(1)? / 8)?;
        let count = last.checked_sub(offset)? + 1 + usize::from(input.data[last] == 255);
        return (count <= len).then_some(count);
    }
    Some(len)
}

fn choose(
    r: &Repairer,
    input: &Repairer,
    field: &Field,
    fit: &[Model; 2],
    bad: usize,
    tries: &mut i64,
) -> Option<Flip> {
    let iv = &r.d.iv[bad];
    let lo = iv.m0 as usize;
    let hi = iv.m1 as usize;
    let runs = motifs::restart_runs(input)?;
    let raw = *runs.get(bad)?;
    let offset = input.d.start + runs[..bad].iter().map(|v| v.len() + 2).sum::<usize>();
    let count = hi - lo;
    let limit = if input.d.valid {
        let received = Field::new(input, &input.d.coef_array());
        if fit.iter().any(|f| received.losses(f)[bad] < 256.) {
            return None;
        }
        let loss = received.tiles[lo..hi]
            .iter()
            .map(|t| fit.each_ref().map(|f| f.loss(t, &t.data, f64::INFINITY)));
        prefix_bytes(input, lo, hi, offset, raw.len(), loss)?
    } else {
        raw.len()
    };
    let bits = 8 * raw.len();
    if bits > 8192
        || bits * (raw.len() + count * r.ns * 64) > 24 << 20
        || tries.checked_add(bits as i64)? > r.max_tries
    {
        return None;
    }
    let side = edge(r, bad)?;
    let border: Vec<_> = (lo * r.ns..hi * r.ns)
        .filter(|&g| {
            r.geo().blk_comp[g] == 0
                && side.covers(r, g)
                && (r.geo().blk_by[g] + 1) * 8 <= r.geo().y
        })
        .collect();
    if border.is_empty() {
        return None;
    }
    let mut reader = byte_restarts::Interval::default();
    let mut rec = Rec::default();
    let mut blocks = vec![[0.; 64]; count * r.ns];
    let mut buf = raw.to_vec();
    let mut options = Vec::new();
    let mut readings = Vec::new();
    let mut quota = if input.d.valid { 4096usize } else { 256 };
    for i in 0..limit {
        let p = offset + i;
        for bit in 0..8u8 {
            let mask = 128 >> bit;
            *tries += 1;
            buf[i] ^= mask;
            let passes = reader.boundary(&buf, &r.sh, count) == Some(buf.len());
            buf[i] ^= mask;
            if !passes {
                continue;
            }
            quota = quota.checked_sub(1)?;
            rec.ra.clear();
            rec.rp.clear();
            rec.rd.clear();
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
            if end.kind != Kind::End || rec.rd.len() != blocks.len() {
                return None;
            }
            for (b, &dc) in blocks.iter_mut().zip(&rec.rd) {
                *b = [0.; 64];
                b[0] = dc as f32;
            }
            for &a in &rec.ra {
                blocks[(a >> 17) as usize][ZIGZAG[((a >> 11) & 63) as usize]] =
                    ((a & 2047) - 1024) as f32;
            }
            if border
                .iter()
                .any(|&g| side.excess(&blocks[g - lo * r.ns]) > 1e-5)
            {
                continue;
            }
            if let Some(choice) = evaluate(r, field, fit, lo, &blocks, (p, bit)) {
                if options.len() >= 32 {
                    return None;
                }
                if input.d.valid {
                    if readings.len() >= 8 {
                        return None;
                    }
                    readings.push(blocks.clone());
                }
                options.push(choice);
            }
        }
    }
    if input.d.valid {
        local_winner(r, lo, &options, &readings)
    } else {
        best(options)
    }
}

pub(in crate::jpeg) fn revisit(
    r: &Repairer,
    original: &[u8],
    edits: &[Flip],
    tries: &mut i64,
) -> Option<Verified> {
    if edits.len() != 2
        || unsupported(r, *tries)
        || r.ns != 6
        || r.data.len() != original.len()
        || r.d.n > 96
        || r.d.buf.len() > 8192
    {
        return None;
    }
    let mut replay = original.to_vec();
    let mut bad = None;
    for &(p, bit) in edits {
        let interval = containing_block(r, p, bit)? / r.ns / r.d.hdr().ri;
        if bad.replace(interval).is_some_and(|i| i != interval)
            || original[p] == 255
            || r.data[p] == 255
        {
            return None;
        }
        replay[p] ^= 128 >> bit;
    }
    let bad = bad?;
    if replay != *r.data || edits[0].0 == edits[1].0 {
        return None;
    }
    let current = r.d.coef_array();
    if motifs::encode(r, &current)?.as_slice() != r.data.as_slice() {
        return None;
    }
    let input = Repairer::from_shared(original.to_vec(), r.sh.clone(), false);
    if input.d.iv.len() != r.d.iv.len()
        || !input.d.bogus.is_empty()
        || input
            .d
            .iv
            .iter()
            .enumerate()
            .any(|(i, v)| i != bad && !v.valid)
        || (input.d.valid != input.d.iv[bad].valid)
        || (!input.d.valid && byte_restarts::valid_with_fill(original, &r.sh))
        || (input.d.valid && !byte_repair::complete(&input))
    {
        return None;
    }
    let field = Field::new(r, &current);
    let fit = field.learn(&[bad], None)?;
    for f in &fit {
        let losses = field.losses(f);
        if losses[bad] < 256. {
            return None;
        }
    }
    let (offset, bit) = choose(r, &input, &field, &fit, bad, tries)?;
    let mut bytes = original.to_vec();
    bytes[offset] ^= 128 >> bit;
    let mut fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    fixed.max_tries = r.max_tries;
    if !byte_repair::complete(&fixed)
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) == Some(false)
        || edit_vote::contradiction(&fixed)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
        || motifs::encode(&fixed, &fixed.d.coef_array())? != bytes
    {
        return None;
    }
    let iv = &r.d.iv[bad];
    let (lo, hi) = (iv.m0 as usize, iv.m1 as usize);
    let cost = byte_evidence::score_range(&fixed, lo, hi)?;
    let old = byte_evidence::score_range(r, lo, hi);
    if old.is_some_and(|v| v <= cost) {
        return None;
    }
    if input.d.valid {
        if byte_evidence::score_range(&input, lo, hi).is_some_and(|v| v <= cost)
            || byte_evidence::score(&fixed).is_none()
        {
            return None;
        }
        return Some(Verified{bytes, flips:vec![(offset,bit)],why:"a single code change restores the color relationship and the surrounding luma boundaries"});
    }
    let mut flips = vec![(offset, bit)];
    let extra = bridge(&mut fixed, bad, tries)?;
    if let Some(second) = super::assess(&mut fixed, Some((offset, bit)), false, tries) {
        if second.flips.len() != 1
            || extra.is_some_and(|p| p != second.flips[0])
            || containing_block(&fixed, second.flips[0].0, second.flips[0].1)? / r.ns / field.step
                == bad
        {
            return None;
        }
        flips.extend(second.flips);
        bytes = second.bytes;
    } else if let Some((at, k)) = extra {
        bytes[at] ^= 128 >> k;
        flips.push((at, k));
    }
    if *tries >= r.max_tries {
        return None;
    }
    if let Some(before) = byte_evidence::score(r) {
        if bytes != *fixed.data {
            fixed.load(bytes.clone());
        }
        if byte_evidence::score(&fixed)? >= before {
            return None;
        }
    }
    Some(Verified {
        bytes,
        flips,
        why: "two independent color fits identify a misplaced restart repair",
    })
}
