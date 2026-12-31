use crate::jpeg::{
    ac_repeat::Correction, byte_evidence, byte_repair, edit_vote, feasible, scan::ext, Repairer,
};
use crate::numpy::median64;

fn prior(r: &Repairer, original: &[u8], at: usize, bit: u8) -> Option<usize> {
    if bit > 7 || original.len() != r.data.len() || !(r.d.start..r.d.eoi?).contains(&at) {
        return None;
    }
    let mut replay = original.to_vec();
    replay[at] ^= 128 >> bit;
    if replay != *r.data {
        return None;
    }
    let before = byte_repair::decode(original).ok()??;
    if !byte_repair::complete(&before) || before.d.dc != r.d.dc || before.d.blk_pos != r.d.blk_pos {
        return None;
    }
    let mut changed = (0..r.pix.len()).filter(|&g| before.pix[g] != r.pix[g]);
    let g = changed.next()?;
    let p = usize::try_from(r.d.u_of(at)).ok()? * 8 + usize::from(bit);
    if changed.next().is_some() || p < r.dc_amplitude(g).0 {
        return None;
    }
    let (_, seam, joint) = r.local_costs(g, &[before.pix[g]]);
    (seam[1] > seam[0] + 1. && joint[1] > joint[0]).then_some(g / r.ns)
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn project(x: &mut [f64], basis: &[Vec<f64>]) {
    for column in basis {
        let scale = dot(x, column);
        for (v, &z) in x.iter_mut().zip(column) {
            *v -= scale * z;
        }
    }
}

fn fit(r: &Repairer, ids: &[usize], s: usize) -> (Vec<Vec<f64>>, Vec<f64>) {
    let width = r.geo().mcux;
    let channel = |i: usize| {
        ids.iter()
            .map(|&m| r.d.dc[m * r.ns + i] as f64)
            .collect::<Vec<_>>()
    };
    let mut basis = Vec::new();
    for mut x in [
        vec![1.; ids.len()],
        ids.iter().map(|&m| (m % width) as f64).collect(),
        ids.iter().map(|&m| (m / width) as f64).collect(),
        channel((s + 1) % 3),
        channel((s + 2) % 3),
    ] {
        project(&mut x, &basis);
        let norm = dot(&x, &x).sqrt();
        if norm > 1e-6 {
            for v in &mut x {
                *v /= norm;
            }
            basis.push(x);
        }
    }
    let mut residual = channel(s);
    project(&mut residual, &basis);
    (basis, residual)
}

fn excludes_ramp(r: &Repairer, ids: &[usize], component: usize) -> bool {
    let (basis, residual) = fit(r, ids, component);
    let radius = 0.5 + 0.25 / f64::from(r.qt[component][0]);
    let mut error = residual.clone();
    let mut witness = vec![0.; ids.len()];
    for _ in 0..48 {
        for (e, w) in error.iter_mut().zip(&mut witness) {
            let clipped = e.clamp(-radius, radius);
            *w = *e - clipped;
            *e = clipped;
        }
        project(&mut witness, &basis);
        let norm: f64 = witness.iter().map(|v| v.abs()).sum();
        if norm < 1e-8 {
            return false;
        }
        if dot(&witness, &residual) > (radius + 1e-5) * norm {
            return true;
        }
        for (e, &w) in error.iter_mut().zip(&witness) {
            *e += w;
        }
    }
    false
}

struct Choice {
    component: usize,
    first: usize,
    end: usize,
    delta: i64,
    offset: usize,
    bit: u8,
    gain: f64,
    supported: bool,
}

fn search(r: &Repairer, ids: &[usize]) -> Option<Choice> {
    let raw = r.raw_index();
    let mut winner: Option<Choice> = None;
    let mut rival = 0f64;
    let mut budget = r.max_tries;
    for component in 0..3 {
        let (basis, error) = fit(r, ids, component);
        let loss = dot(&error, &error);
        let degrees = (ids.len() - basis.len()) as f64;
        for &(lo, hi) in &r.d.iv_mcus {
            let end = hi as usize;
            let start = ids.partition_point(|&m| m < lo as usize);
            let stop = ids.partition_point(|&m| m < end);
            let mut overlap = [0.; 5];
            let mut total = 0.;
            for i in (start..stop).rev() {
                let first = ids[i];
                total += error[i];
                for (a, col) in overlap.iter_mut().zip(&basis) {
                    *a += col[i];
                }
                let count = stop - i;
                let power = count as f64 - dot(&overlap, &overlap);
                if power < 1e-6 {
                    continue;
                }
                let (p, n) = r.dc_amplitude(first * r.ns + component);
                if n == 0 || n > 11 {
                    continue;
                }
                let value = (p - n..p).fold(0i64, |v, k| {
                    (v << 1) | i64::from((r.d.buf[k / 8] >> (7 - k % 8)) & 1)
                });
                for k in p - n..p {
                    if budget <= 0 {
                        return None;
                    }
                    budget -= 1;
                    let offset = r.d.start + *raw.get(k / 8)?;
                    let bit = (k % 8) as u8;
                    if r.data[offset] == 255 || r.data[offset] ^ (128 >> bit) == 255 {
                        continue;
                    }
                    let delta = ext(value ^ (1 << (p - k - 1)), n as u32) - ext(value, n as u32);
                    let d = delta as f64;
                    let saved = -d * (2. * total + d * power);
                    let variance = ((loss - saved) / degrees).max(1. / 12.);
                    let gain = saved / variance;
                    if gain <= rival {
                        continue;
                    }
                    if winner.as_ref().is_some_and(|w| w.gain >= gain) {
                        rival = gain;
                        continue;
                    }
                    rival = winner.as_ref().map_or(0., |w| w.gain);
                    winner = Some(Choice {
                        component,
                        first,
                        end,
                        delta,
                        offset,
                        bit,
                        gain,
                        supported: delta.abs() == 1
                            && count >= 8
                            && ids.len() - count >= 12
                            && first % r.geo().mcux != 0
                            && variance < 0.4
                            && (-total / power - d).abs() < 0.4,
                    });
                }
            }
        }
    }
    let pick = winner?;
    (pick.supported && pick.gain >= 20. && pick.gain - rival > 4.).then_some(pick)
}

fn seams(r: &Repairer, pick: &Choice, exclude: usize) -> bool {
    let geo = r.geo();
    let (w, h) = (geo.x / 8, geo.y / 8);
    let region = pick.first..pick.end;
    let unit = f64::from(r.qdc[pick.component]);
    for (stride, step) in [(1, 1), (8, geo.mcux)] {
        let mut reference = [vec![], vec![]];
        let mut affected = Vec::new();
        for y in 0..h {
            for x in 0..w {
                if (stride == 1 && x == 0) || (stride == 8 && y == 0) {
                    continue;
                }
                let b = y * geo.mcux + x;
                let a = b - step;
                if a == exclude || b == exclude {
                    continue;
                }
                let moved = |m| i64::from(region.contains(&m)) * pick.delta;
                let change = moved(b) - moved(a);
                let left = &r.pix[a * r.ns + pick.component];
                let right = &r.pix[b * r.ns + pick.component];
                let mut values = [0.; 2];
                for k in 0..8 {
                    let i = k * (8 / stride);
                    let j = i + 7 * stride;
                    let jump = right[i] - left[j];
                    let slope = (left[j] - left[j - stride] + right[i + stride] - right[i]) / 2.;
                    values[0] += f64::from(jump) / (8. * unit);
                    values[1] += f64::from(jump - slope) / (8. * unit);
                }
                if change == 0 {
                    for (column, v) in reference.iter_mut().zip(values) {
                        column.push(v);
                    }
                } else {
                    affected.push((change as f64, values));
                }
            }
        }
        let required = if stride == 1 { 1 } else { 4 };
        if reference[0].len() < 12 || affected.len() < required {
            return false;
        }
        for (k, column) in reference.iter().enumerate() {
            let center = median64(column);
            let gain: f64 = affected
                .iter()
                .map(|(change, values)| {
                    let jump = values[k] - center;
                    jump.abs() - (jump + *change).abs()
                })
                .sum();
            if gain <= 0.1 * affected.len() as f64 {
                return false;
            }
        }
    }
    true
}

pub(in crate::jpeg) fn second(
    r: &Repairer,
    original: &[u8],
    at: usize,
    bit: u8,
) -> Option<Correction> {
    let scan = r.color_scan()?;
    if !byte_repair::complete(r)
        || scan.h * scan.v != 1
        || r.d.n > 512
        || r.data.len() > 2 << 20
        || r.max_tries <= 0
        || r.qt.iter().flatten().any(|&v| !(1.0..=255.).contains(&v))
    {
        return None;
    }
    let geo = r.geo();
    let (w, h) = (geo.x / 8, geo.y / 8);
    if w.min(h) < 5 || w * h < 48 {
        return None;
    }
    let ids: Vec<_> = (0..h)
        .flat_map(|y| (0..w).map(move |x| y * geo.mcux + x))
        .collect();
    let pick = search(r, &ids)?;
    if pick.offset == at || !excludes_ramp(r, &ids, pick.component) {
        return None;
    }
    let exclude = prior(r, original, at, bit)?;
    let region = pick.first..pick.end;
    if region.contains(&exclude) || !seams(r, &pick, exclude) {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[pick.offset] ^= 128 >> pick.bit;
    let check = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&check)
        || check.d.blk_pos != r.d.blk_pos
        || check.d.ac != r.d.ac
        || check.first_conflict().is_some()
        || edit_vote::consistency(&check) == Some(false)
        || (0..check.d.n).any(|m| feasible::conflicts(&check, m))
    {
        return None;
    }
    for (g, (&a, &b)) in r.d.dc.iter().zip(&check.d.dc).enumerate() {
        let shifted = region.contains(&(g / r.ns)) && geo.blk_comp[g] == pick.component;
        if b - a != if shifted { pick.delta } else { 0 } {
            return None;
        }
    }
    byte_evidence::score(&check)?;
    Some(Correction {
        bytes,
        offset: pick.offset,
        bit: pick.bit,
    })
}
