use super::{dot, unsupported, Block, Components, Field, Model, Repairer};
use crate::jpeg::{
    bit_consensus, byte_evidence, byte_repair, byte_restarts,
    detect::bit_length,
    driver::Verified,
    edge_extension::containing_block,
    edit_vote, feasible, motifs,
    scan::{decode_span, ext, Kind, Rec, Words, FAR, ZIGZAG},
};

const NS: usize = 6;
const FOLDS: usize = 4;
type Flip = (usize, u8);
type Fits = [Model; FOLDS];

#[derive(Default, Clone, Copy)]
struct Sample {
    dc: f64,
    precision: f64,
    square: f64,
    outliers: f64,
}

fn penalty(x: f64) -> f64 {
    (x.abs() - 1.7).max(0.).powi(2)
}

type Row = [Sample; FOLDS];

fn measure(field: &Field, fits: &Fits, m: usize, projected: &Components) -> Row {
    let tile = &field.tiles[m];
    fits.each_ref().map(|f| {
        let precision = &f.precision[tile.map];
        let mut s = Sample {
            dc: dot(tile.observation(projected, 0), f.beta),
            precision: precision[0],
            ..Sample::default()
        };
        for (k, &p) in precision.iter().enumerate().skip(1) {
            let e = dot(tile.observation(projected, k), f.beta) * p;
            s.square += e * e;
            s.outliers += penalty(e);
        }
        s
    })
}

fn possible(rows: &[Row], onset: usize) -> bool {
    (0..FOLDS).any(|i| {
        let mut lower = 0.;
        for (j, row) in rows.iter().enumerate() {
            if j != onset {
                lower += row[i].outliers;
            }
            if j < onset {
                lower += penalty(row[i].dc * row[i].precision);
            }
        }
        lower <= 40.
    })
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Pair {
    code: Flip,
    amplitude: Flip,
    g: usize,
    delta: i64,
}

#[derive(Clone, Copy, Default)]
struct Score {
    absolute: f64,
    contrast: f64,
    gain: f64,
    power: f64,
}

struct Reading {
    pair: Pair,
    scores: [Score; FOLDS],
}

fn select(rows: &[Reading]) -> Option<Pair> {
    let first = rows
        .iter()
        .min_by(|x, y| x.scores[0].contrast.total_cmp(&y.scores[0].contrast))?;
    if first.scores.iter().any(|s| {
        !s.absolute.is_finite()
            || s.absolute > 8.
            || !s.contrast.is_finite()
            || !s.gain.is_finite()
            || s.gain < 4.
            || !s.power.is_finite()
            || s.power < 3.
    }) {
        return None;
    }
    for rival in rows {
        if std::ptr::eq(first, rival) {
            continue;
        }
        if rival.pair.code != first.pair.code {
            return None;
        }
        for i in [0, 2] {
            let a = rival.scores[i].contrast - first.scores[i].contrast;
            let b = rival.scores[i + 1].contrast - first.scores[i + 1].contrast;
            if !a.is_finite() || !b.is_finite() || a < 3. || b < 3. || a + b < 8. {
                return None;
            }
        }
    }
    Some(first.pair)
}

struct Region<'a> {
    r: &'a Repairer,
    field: &'a Field,
    fits: Fits,
    lo: usize,
    span: &'a [Block],
    at: usize,
}

impl Region<'_> {
    fn reading(&self, rows: &[Row], blocks: &[Block], pair: Pair) -> Reading {
        let j = pair.g / NS;
        let slot = pair.g % NS;
        let m = self.lo + j;
        let tile = &self.field.tiles[m];
        let s = slot.saturating_sub(3);
        let mut b = [[0.; 64]; NS];
        b.copy_from_slice(&blocks[j * NS..(j + 1) * NS]);
        for block in &mut b[slot..if s == 0 { 4 } else { slot + 1 }] {
            block[0] += pair.delta as f32;
        }
        let projected = self.field.maps[tile.map].project(&b, &self.r.qt);
        let onset = measure(self.field, &self.fits, m, &projected);
        let scores = std::array::from_fn(|i| {
            let f = &self.fits[i];
            let suffix = pair.delta as f64
                * f64::from(self.r.qt[s][0])
                * if s == 0 { 1. } else { f.beta[s + 2] };
            let mut avg = 0.;
            let mut weight = 0.;
            let mut score = Score {
                gain: rows[j][i].square - onset[i].square,
                ..Score::default()
            };
            for (k, row) in rows.iter().enumerate() {
                let t = if k == j { onset[i] } else { row[i] };
                let raw = t.dc + if k > j { suffix } else { 0. };
                let w = t.precision.powi(2);
                let d = raw - avg;
                weight += w;
                avg += w * d / weight;
                score.contrast += t.square + w * d * (raw - avg);
                score.absolute += t.outliers + penalty(raw * t.precision);
            }
            if s == 0 {
                let map = &self.field.maps[tile.map];
                for k in 1..64 {
                    let unit = map.kernels[slot..]
                        .iter()
                        .map(|(a, b)| f64::from(a[k / 8 * 8]) * f64::from(b[k % 8 * 8]))
                        .sum::<f64>();
                    score.power += (suffix * unit * f.precision[tile.map][k]).powi(2);
                }
            }
            score
        });
        Reading { pair, scores }
    }

    fn search(&self, raw: &[u8], tries: &mut i64) -> Option<Pair> {
        let count = self.span.len() / NS;
        let r = self.r;
        let attempts = raw.len() * 8;
        if attempts > 4096
            || tries.checked_add(attempts as i64)? > r.max_tries
            || attempts * 2 * (raw.len() + 64 * self.span.len()) > 48 << 20
        {
            return None;
        }
        let base = (0..count)
            .map(|j| {
                let m = self.lo + j;
                measure(self.field, &self.fits, m, &self.field.tiles[m].data)
            })
            .collect::<Vec<_>>();
        let mut order: Vec<_> = (0..count).collect();
        let worst = |j: usize| {
            base[j]
                .iter()
                .map(|s| s.outliers)
                .fold(f64::INFINITY, f64::min)
        };
        order.sort_by(|&a, &b| worst(b).total_cmp(&worst(a)));
        if worst(*order.get(2)?) < 256. {
            return None;
        }
        let last = (0..count).filter(|&j| worst(j) > 40.).nth(1)?;
        let limit = if last + 1 == count {
            raw.len()
        } else {
            let next = usize::try_from(r.d.blk_pos[(self.lo + last + 1) * NS]).ok()?;
            let final_byte = r.d.start + *r.raw_index().get(next.checked_sub(1)? / 8)?;
            let bound =
                final_byte.checked_sub(self.at)? + 1 + usize::from(r.data[final_byte] == 255);
            if bound > raw.len() {
                return None;
            }
            bound
        };
        let mut projects = 16384usize;
        let mut reader = byte_restarts::Interval::default();
        let mut buf = raw.to_vec();
        let mut rec = Rec::default();
        let mut blocks = vec![[0.; 64]; self.span.len()];
        let mut rows = base.clone();
        let mut candidates = Vec::new();
        let mut offsets = Vec::with_capacity(raw.len());
        for index in 0..attempts {
            *tries = tries.checked_add(1).filter(|&n| n <= r.max_tries)?;
            let p = index / 8;
            if p >= limit {
                continue;
            }
            let bit = (index % 8) as u8;
            let code = (self.at + p, bit);
            buf[p] ^= 128 >> bit;
            let valid = reader.boundary(&buf, &r.sh, count) == Some(raw.len());
            buf[p] ^= 128 >> bit;
            if !valid {
                continue;
            }
            rec.rp.clear();
            rec.rd.clear();
            rec.ra.clear();
            let stop = decode_span(
                &reader,
                0,
                0,
                0,
                &mut [0; 3],
                count as i64,
                count as i64,
                attempts as i64,
                &r.sh.ctx,
                &mut rec,
                0,
                None,
                FAR,
                None,
            );
            if stop.kind != Kind::End
                || rec.rd.len() != blocks.len()
                || rec.rp.len() != blocks.len()
            {
                return None;
            }
            blocks.fill([0.; 64]);
            for (block, &dc) in blocks.iter_mut().zip(&rec.rd) {
                block[0] = dc as f32;
            }
            for &v in &rec.ra {
                blocks.get_mut((v >> 17) as usize)?[ZIGZAG[(v as usize >> 11) & 63]] =
                    ((v & 2047) - 1024) as f32;
            }
            let mut large = 0;
            for &j in &order {
                let b = &blocks[j * NS..(j + 1) * NS];
                rows[j] = if b == &self.span[j * NS..(j + 1) * NS] {
                    base[j]
                } else {
                    projects = projects.checked_sub(1)?;
                    let m = self.lo + j;
                    let tile = &self.field.tiles[m];
                    let obs = self.field.maps[tile.map].project(b, &r.qt);
                    measure(self.field, &self.fits, m, &obs)
                };
                if rows[j].iter().all(|s| s.outliers > 40.) {
                    large += 1;
                    if large >= 2 {
                        break;
                    }
                }
            }
            if large >= 2 {
                continue;
            }
            if possible(&rows, count) {
                return None;
            }
            offsets.clear();
            let mut k = 0;
            while k < raw.len() {
                offsets.push(k);
                let value = raw[k] ^ if k == p { 128 >> bit } else { 0 };
                k += if value == 255 { 2 } else { 1 };
            }
            for j in 0..count {
                if !possible(&rows, j) {
                    continue;
                }
                for g in j * NS..(j + 1) * NS {
                    let pos = usize::try_from(rec.rp[g]).ok()?;
                    let peek = (reader.word(pos / 8) >> (16 - pos % 8)) & 65535;
                    let e = r.sh.ctx.dcl[g % NS][peek as usize];
                    let n = if e.t == 0 {
                        bit_length(i64::from(e.val)) as usize
                    } else {
                        usize::from(e.t)
                    };
                    let end = pos + usize::from(e.n) + usize::from(e.t);
                    if !e.some() || n > 11 || end > 8 * offsets.len() {
                        return None;
                    }
                    if n == 0 {
                        continue;
                    }
                    let start = end.checked_sub(n)?;
                    let word =
                        i64::from(reader.word(start / 8) >> (32 - start % 8 - n)) & ((1 << n) - 1);
                    for q in start..end {
                        let off = *offsets.get(q / 8)?;
                        let b = (q % 8) as u8;
                        let value = raw[off] ^ if off == p { 128 >> bit } else { 0 };
                        if value == 255 || value ^ (128 >> b) == 255 {
                            continue;
                        }
                        *tries = tries.checked_add(1).filter(|&n| n <= r.max_tries)?;
                        projects = projects.checked_sub(1)?;
                        let delta =
                            ext(word ^ (1 << (end - q - 1)), n as u32) - ext(word, n as u32);
                        let pair = Pair {
                            code,
                            amplitude: (self.at + off, b),
                            g,
                            delta,
                        };
                        let reading = self.reading(&rows, &blocks, pair);
                        if reading
                            .scores
                            .iter()
                            .any(|s| !s.absolute.is_finite() || !s.contrast.is_finite())
                        {
                            return None;
                        }
                        if reading.scores.iter().any(|s| s.absolute <= 40.) {
                            if candidates.len() >= 64 {
                                return None;
                            }
                            candidates.push(reading);
                        }
                    }
                }
            }
        }
        select(&candidates)
    }
}

fn amplitude_at(r: &Repairer, g: usize, flip: Flip) -> Option<()> {
    let (end, width) = r.dc_amplitude(g);
    let p = usize::try_from(r.d.u_of(flip.0)).ok()? * 8 + usize::from(flip.1);
    (end.checked_sub(width)?..end).contains(&p).then_some(())
}

fn trajectory(solo: &[Block], fixed: &[Block], start: usize, delta: i64) -> bool {
    solo.len() == fixed.len()
        && start < solo.len()
        && solo.iter().zip(fixed).enumerate().all(|(g, (a, b))| {
            let change = if g >= start && g % NS < 4 {
                delta as f32
            } else {
                0.
            };
            a[0] + change == b[0] && a[1..] == b[1..]
        })
}

#[derive(Clone, Copy, Default)]
struct Bias {
    before: f64,
    after: f64,
    count: usize,
    improved: usize,
}

impl Bias {
    fn add(&mut self, before: f64, after: f64, delta: i64) {
        self.before += before;
        self.after += after;
        self.count += 1;
        self.improved += usize::from(before * (delta as f64) < 0. && before.abs() > after.abs());
    }
    fn supports(&self, delta: i64) -> bool {
        self.before.is_finite()
            && self.after.is_finite()
            && self.improved >= 2
            && self.before * (delta as f64) < 0.
            && self.before.abs() >= 3. * self.count as f64
            && self.after.abs() <= 2. * self.count as f64
            && self.before.abs() > 2. * self.after.abs()
    }
}

pub(in crate::jpeg) fn pair(r: &mut Repairer, tries: &mut i64) -> Option<Verified> {
    if unsupported(r, *tries)
        || r.ns != NS
        || r.d.n > 96
        || r.d.buf.len() > 8192
        || r.data.len() > 512 << 10
        || r.d.hdr().ri < 6
    {
        return None;
    }
    let conflict = r.first_conflict()?;
    let site = conflict / NS / r.d.hdr().ri;
    let iv = r.d.iv.get(site)?;
    let (lo, hi) = (iv.m0 as usize, iv.m1 as usize);
    let span = lo * NS..hi * NS;
    if hi.checked_sub(lo)? < 6 || !span.contains(&conflict) {
        return None;
    }
    let blocks = r.d.coef_array();
    let field = Field::new(r, &blocks);
    if field.locate(false, None)? != [site] {
        return None;
    }
    let mut counts = [[0; 2]; 2];
    for m in (0..r.d.n).filter(|&m| !(lo..hi).contains(&m)) {
        counts[super::fold_index(m, None)][super::fold_index(m, Some(r.geo().mcux))] += 1;
    }
    if counts.into_iter().flatten().any(|n| n < 2) {
        return None;
    }
    let [a, b] = field.learn(&[site], None)?;
    let [c, d] = field.learn_grid(&[site], None, Some(r.geo().mcux))?;
    let runs = motifs::restart_runs(r)?;
    let at = r.d.start + runs[..site].iter().map(|b| b.len() + 2).sum::<usize>();
    let region = Region {
        r,
        field: &field,
        fits: [a, b, c, d],
        lo,
        span: &blocks[span.clone()],
        at,
    };
    if motifs::encode(r, &blocks)?.as_slice() != r.data.as_slice() {
        return None;
    }
    let Pair {
        code,
        amplitude,
        g,
        delta,
    } = region.search(runs[site], tries)?;
    let start = span.start + g;
    let h = containing_block(r, code.0, code.1)?;
    if !span.contains(&h)
        || !span.contains(&start)
        || !(1..4).contains(&(g % NS))
        || delta.abs() < 2
        || start / NS + 3 > h / NS
        || h / NS + 3 > hi
        || r.geo().blk_bx[start] * 8 >= r.geo().x
        || r.geo().blk_by[start] * 8 >= r.geo().y
        || code.0 <= amplitude.0
        || r.data[code.0] == 255
        || r.data[code.0] ^ (128 >> code.1) == 255
        || bit_consensus::amplitudes(r, code.0)? & (128 >> code.1) != 0
        || tries.checked_add(2)? > r.max_tries
    {
        return None;
    }
    amplitude_at(r, start, amplitude)?;
    *tries += 2;
    let mut bytes = r.data.as_ref().clone();
    bytes[code.0] ^= 128 >> code.1;
    let solo = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&solo)
        || solo.d.iv.len() != r.d.iv.len()
        || containing_block(&solo, code.0, code.1) != Some(h)
        || solo.d.blk_pos[h + 1] == r.d.blk_pos[h + 1]
        || bit_consensus::amplitudes(&solo, code.0)? & (128 >> code.1) != 0
        || solo.first_conflict().is_some()
    {
        return None;
    }
    let corrected = solo.d.coef_array();
    if corrected[conflict] == blocks[conflict]
        || corrected[..h] != blocks[..h]
        || corrected[span.end..] != blocks[span.end..]
        || motifs::encode(&solo, &corrected)? != bytes
    {
        return None;
    }
    bytes[amplitude.0] ^= 128 >> amplitude.1;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != solo.d.blk_pos
        || fixed.d.ac != solo.d.ac
        || fixed.d.iv.len() != r.d.iv.len()
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || (0..r.d.n).any(|m| feasible::conflicts(&fixed, m))
    {
        return None;
    }
    amplitude_at(&fixed, start, amplitude)?;
    let after = fixed.d.coef_array();
    if after[..span.start] != blocks[..span.start]
        || after[span.end..] != blocks[span.end..]
        || !trajectory(&corrected[span.clone()], &after[span.clone()], g, delta)
        || motifs::encode(&fixed, &after)? != bytes
    {
        return None;
    }
    let joint = byte_evidence::score_range(&fixed, lo, hi)?;
    let intermediate = byte_evidence::score_range(&solo, lo, hi)?;
    if !joint.is_finite()
        || !intermediate.is_finite()
        || byte_evidence::score_range(r, lo, hi)
            .is_some_and(|before| !before.is_finite() || joint >= before || intermediate >= before)
    {
        return None;
    }
    let mut bias = [[Bias::default(); FOLDS]; 2];
    let mut before = [0.; FOLDS];
    let mut result = [0.; FOLDS];
    for m in lo..hi {
        let tile = &field.tiles[m];
        let project = |b: &[Block]| field.maps[tile.map].project(&b[m * NS..(m + 1) * NS], &r.qt);
        let middle = project(&corrected);
        let restored = project(&after);
        for (i, f) in region.fits.iter().enumerate() {
            if m > start / NS && m != h / NS {
                let entry = &mut bias[usize::from(m > h / NS)][i];
                let scale = f.precision[tile.map][0];
                entry.add(
                    dot(tile.observation(&middle, 0), f.beta) * scale,
                    dot(tile.observation(&restored, 0), f.beta) * scale,
                    delta,
                );
            }
            before[i] += f.loss(tile, &middle, f64::INFINITY);
            result[i] += f.loss(tile, &restored, f64::INFINITY);
        }
    }
    if bias.iter().flatten().any(|v| !v.supports(delta)) {
        return None;
    }
    if before.iter().any(|s| !s.is_finite() || *s < 128.)
        || result.iter().any(|s| !s.is_finite() || *s > 8.)
    {
        return None;
    }
    Some(Verified {
        bytes,
        flips: vec![amplitude, code],
        why: "held-out color fits identify a displaced code and an earlier luma predictor shift",
    })
}
