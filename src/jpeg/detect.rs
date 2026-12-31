use super::repair::*;
use super::scan::*;
use crate::numpy::*;

pub(crate) fn log32(x: f32) -> f32 {
    (x as f64).ln() as f32
}

fn vote(x: f32, y: f32) -> f32 {
    log32(x / y).clamp(-1.0, 1.0)
}

pub(crate) fn robust_sd(x: &[f64]) -> f64 {
    let v: Vec<f64> = x.iter().copied().filter(|t| t.is_finite()).collect();
    if v.is_empty() {
        return 1.0;
    }
    let med = median64(&v);
    let dev: Vec<f64> = v.iter().map(|t| (t - med).abs()).collect();
    1.4826 * median64(&dev) + 1e-6
}

pub(crate) fn local_max(z: &[f64], lo: i64, hi: i64, zmin: f64, radius: usize) -> Vec<(i64, f64)> {
    if hi <= lo {
        return Vec::new();
    }
    let seg: Vec<f64> = z[lo as usize..hi as usize]
        .iter()
        .map(|&t| {
            if t.is_nan() {
                0.0
            } else if t == f64::INFINITY {
                f64::MAX
            } else if t == f64::NEG_INFINITY {
                f64::MIN
            } else {
                t
            }
        })
        .collect();
    let n = seg.len();
    let mut out = Vec::new();
    let mut last: i64 = -1_000_000_000;
    for j in 0..n {
        let a = j.saturating_sub(radius);
        let b = (j + radius + 1).min(n);
        let mx = seg[a..b].iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if seg[j] >= zmin && seg[j] >= mx && j as i64 - last > radius as i64 {
            out.push((lo + j as i64, seg[j]));
            last = j as i64;
        }
    }
    out
}

impl Repairer {
    pub(crate) fn signed_features(&self) -> Vec<(Vec<f64>, Vec<f64>)> {
        let geo = self.geo();
        let g = geo.nmcu * self.ns;
        let (planes, _) = planes_from_blocks(geo, &self.pix, 0, g);
        let mut signed = Vec::new();
        for (si, p) in planes.iter().enumerate() {
            let (bh, bw) = (p.h / 8, p.w / 8);
            let (h, v) = geo.hv[si];
            let sgn = |a: f32, b: f32, c: f32, d: f32| (c - b) - 0.5f32 * ((b - a) + (d - c));
            let mut st = vec![0.0f64; bh * bw];
            for r in 0..bh.saturating_sub(1) {
                let y = 8 * r;
                for bx in 0..bw {
                    let vals: [f32; 8] = std::array::from_fn(|t| {
                        let x = bx * 8 + t;
                        sgn(p.at(y + 6, x), p.at(y + 7, x), p.at(y + 8, x), p.at(y + 9, x))
                    });
                    st[(r + 1) * bw + bx] = sum32(&vals) as f64;
                }
            }
            let mut sl = vec![0.0f64; bh * bw];
            for by in 0..bh {
                for j in 0..bw.saturating_sub(1) {
                    let x = 8 * j;
                    let mut acc = 0.0f32;
                    for t in 0..8 {
                        let y = by * 8 + t;
                        let e = sgn(p.at(y, x + 6), p.at(y, x + 7), p.at(y, x + 8), p.at(y, x + 9));
                        acc = if t == 0 { e } else { acc + e };
                    }
                    sl[by * bw + j + 1] = acc as f64;
                }
            }
            let (mcux, mcuy) = (geo.mcux, geo.mcuy);
            let mut tm = vec![0.0f64; mcux * mcuy];
            let mut lm = vec![0.0f64; mcux * mcuy];
            for my in 0..mcuy {
                for mx in 0..mcux {
                    let mut t = -0.0f64;
                    for j in 0..h {
                        t += st[(my * v) * bw + mx * h + j];
                    }
                    tm[my * mcux + mx] = 0.0 + t;
                    let mut l = 0.0f64;
                    for j in 0..v {
                        let e = sl[(my * v + j) * bw + mx * h];
                        l = if j == 0 { e } else { l + e };
                    }
                    lm[my * mcux + mx] = l;
                }
            }
            signed.push((tm, lm));
        }
        signed
    }

    fn fit_onset(&self, hint: &Hint, signed: &[(Vec<f64>, Vec<f64>)]) -> i64 {
        let (m, si, d) = (hint.m, hint.comp, hint.level);
        let width = self.geo().mcux as i64;
        let (lo, hi) = self.d.iv_mcus[self.d.interval_of_mcu(m)];
        let radius = (width / 2).min(40);
        let starts: Vec<i64> = ((lo.max(m - radius))..(hi.min(m + radius + 1))).collect();
        let (h, v) = self.geo().hv[si];
        let (top, left) = (&signed[si].0, &signed[si].1);
        let gain = |e: f64| e.abs() - (e - d).abs();
        let horizontal = |a: &[i64], b: &[i64], sign: f64| -> Vec<f64> {
            let first = a[0];
            let last = *b.last().unwrap();
            let f = sign / (8 * h) as f64;
            let mut sums = vec![0.0f64];
            let mut acc = 0.0f64;
            for i in first..last.max(first) {
                acc += gain(top[i as usize] * f);
                sums.push(acc);
            }
            a.iter()
                .zip(b)
                .map(|(&x, &y)| sums[(y - first) as usize] - sums[(x - first) as usize])
                .collect()
        };
        let mut scores: Vec<f64> = starts
            .iter()
            .map(|&s| gain(left[s as usize] / (8 * v) as f64))
            .collect();
        let ends: Vec<i64> = starts.iter().map(|&s| (s + width).min(hi)).collect();
        for (s, add) in scores.iter_mut().zip(horizontal(&starts, &ends, 1.0)) {
            *s += add;
        }
        let n = self.d.n as i64;
        if hi < n {
            let stop = (hi + width).min(n);
            let lower: Vec<i64> = starts.iter().map(|&s| (s + width).max(hi).min(stop)).collect();
            let full = vec![stop; starts.len()];
            for (s, add) in scores.iter_mut().zip(horizontal(&lower, &full, -1.0)) {
                *s += add;
            }
        }
        starts[argmax64(&scores)]
    }

    fn earlier_offset(&self, hints: &mut [Hint]) {
        if hints.is_empty() {
            return;
        }
        let geo = self.geo();
        let mut bad = self.d.dc.iter().enumerate().filter_map(|(g, &dc)| {
            let q = self.qdc[geo.blk_comp[g]] as f64;
            ((dc as f64 * q + 0.5).abs() > 127.5 + q / 2.).then_some(g)
        });
        let Some(first) = bad.next() else { return };
        if bad.nth(6).is_none() {
            return;
        }
        let onset = (first / self.ns) as i64;
        let Some(hint) = hints
            .iter_mut()
            .filter(|h| h.comp == geo.blk_comp[first])
            .min_by_key(|h| h.m.abs_diff(onset))
        else {
            return;
        };
        let m = hint.m;
        let radius = (geo.mcux as i64 / 2).min(40);
        let (lo, hi) = self.d.iv_mcus[self.d.interval_of_mcu(m)];
        if !(lo..hi).contains(&onset) || (m - onset).abs() > radius {
            return;
        }
        let mut start = lo.max(m - radius);
        let end = m - hint.back;
        if start < end {
            let threshold = self.d.blk_pos[end as usize * self.ns] - 4096;
            while start < end && self.d.blk_pos[start as usize * self.ns] < threshold {
                start += 1
            }
            hint.back = m - start;
        }
    }

    pub(crate) fn damage_hints(&mut self) -> (Vec<Hint>, (i64, i64)) {
        let n = self.geo().nmcu as i64;
        let signed = self.signed_features();
        let bad = self.d.iv.iter().position(|iv| !iv.valid);
        let (mut lo, mut hi) = (0i64, n);
        let mut strukt: Option<Hint> = None;
        let mcux = self.geo().mcux as i64;
        let ri = self.sh.hdr.ri as i64;
        if let Some(bi) = bad {
            let iv = &self.d.iv[bi];
            let mut em = iv.err_mcu.unwrap_or(iv.m1 - 1);
            em = em.min(iv.m1 - 1);
            lo = iv.m0;
            hi = em + 1;
            let why = iv.why;
            let mid = matches!(why, Some(Why::Code | Why::Overflow | Why::Bogus))
                || (why == Some(Why::Eod) && em < iv.m1 - 2);
            let short = ri > 0 && ri < mcux;
            let mut back = if short { 32.min(em - lo) } else { 10 };
            if mid && !iv.starts.is_empty() && em >= lo {
                let j = ((em - lo) as usize).min(iv.starts.len() - 1);
                let count = j.min(64);
                let limit = if short { 512 } else { 128 };
                if iv.starts[j] - iv.starts[j - count] <= 8 * limit {
                    back = back.max(count as i64);
                }
            }
            strukt = Some(Hint {
                m: em,
                back,
                fwd: 1,
                kind: if mid { HintKind::StructMid } else { HintKind::StructEnd },
                z: f64::INFINITY,
                energy: f64::NAN,
                cons: f64::NAN,
                comp: 0,
                level: 0.0,
                pending: 12,
                small_shift: false,
                physical: false,
            });
        }
        let nn = n as usize;
        let w_ = mcux;
        let b: Vec<i64> = (0..n)
            .map(|m| if ri > 0 { (((m / ri) + 1) * ri).min(n) } else { n })
            .collect();
        let t_hi: Vec<i64> = (0..nn).map(|m| (m as i64 + w_).min(b[m])).collect();
        let bot_lo: Vec<i64> = (0..nn).map(|m| ((m as i64).max(b[m] - w_) + w_).min(n)).collect();
        let bot_hi: Vec<i64> = (0..nn).map(|m| (b[m] + w_).min(n)).collect();
        let nterm: Vec<i64> = (0..nn)
            .map(|m| (t_hi[m] - m as i64) + (bot_hi[m] - bot_lo[m]).max(0) + 2)
            .collect();
        let mut zdc_parts: Vec<Vec<f64>> = Vec::new();
        let mut zen_parts: Vec<Vec<f64>> = Vec::new();
        let mut tms: Vec<Vec<f64>> = Vec::new();
        for (si, (tm, lm)) in signed.iter().enumerate() {
            let mut ctm = vec![0.0f64; nn + 1];
            for i in 0..nn {
                ctm[i + 1] = ctm[i] + tm[i];
            }
            let mut lx = lm.clone();
            lx.push(0.0);
            let h = self.geo().hv[si].0;
            let scale = robust_sd(tm).max(4.0 * h as f64);
            let limit = 4.0 * scale;
            let mut bounded = vec![0.0f64; nn + 1];
            for i in 0..nn {
                bounded[i + 1] = bounded[i] + limit * asinh64(tm[i] / limit);
            }
            let side: Vec<f64> = lx.iter().map(|&x| limit * asinh64(x / limit)).collect();
            let mut zd = Vec::with_capacity(nn);
            let mut ze = Vec::with_capacity(nn);
            for m in 0..nn {
                let (th, bl, bhh, bm) = (t_hi[m] as usize, bot_lo[m] as usize, bot_hi[m] as usize, b[m] as usize);
                let bot = if bhh > bl { ctm[bhh] - ctm[bl] } else { 0.0 };
                let z = (((ctm[th] - ctm[m]) - bot) + lm[m]) - lx[bm];
                let robust = (((bounded[th] - bounded[m]) + side[m]) - side[bm]) - (bounded[bhh] - bounded[bl]);
                zd.push(robust.abs() / (scale * (nterm[m] as f64).sqrt()));
                ze.push(z.abs());
            }
            zdc_parts.push(zd);
            zen_parts.push(ze);
            tms.push(tm.clone());
        }
        let ncs = zdc_parts.len();
        let zarg: Vec<usize> = (0..nn)
            .map(|m| {
                let mut best = 0;
                for si in 1..ncs {
                    let x = zdc_parts[si][m];
                    let y = zdc_parts[best][m];
                    if !y.is_nan() && (x.is_nan() || x > y) {
                        best = si
                    }
                }
                best
            })
            .collect();
        let zdc: Vec<f64> = (0..nn).map(|m| zdc_parts[zarg[m]][m]).collect();
        let zen: Vec<f64> = (0..nn).map(|m| zen_parts[zarg[m]][m]).collect();
        self.dc_strength = zdc_parts;
        self.tops = Some(tms);
        let tms = self.tops.as_ref().unwrap();
        let valid = self.d.valid;
        let mut hints = Vec::new();
        let minimum = if valid { 0.75 * self.z_dc_min } else { self.z_dc_min };
        for (m, z) in local_max(&zdc, lo, hi, minimum, 8) {
            let mu = m as usize;
            let comp = zarg[mu];
            let run = &tms[comp][mu..t_hi[mu] as usize];
            let medr = median64(run);
            let dev: Vec<f64> = run.iter().map(|x| (x - medr).abs()).collect();
            let hh = self.geo().hv[comp].0 as f64;
            let cons = medr.abs() / (1.4826 * median64(&dev) + 4.0 * hh);
            if z < self.z_dc_min && cons < 1.0 {
                continue;
            }
            let radius = if valid { 9 } else { 6 };
            hints.push(Hint {
                m,
                back: radius,
                fwd: radius,
                kind: HintKind::Dc,
                z,
                energy: zen[mu],
                cons,
                comp,
                level: medr / (8.0 * hh),
                pending: 12,
                small_shift: false,
                physical: false,
            });
        }
        let Some(strukt) = strukt else {
            let mut hints: Vec<Hint> = hints.into_iter().filter(|h| h.cons >= self.cons_min).collect();
            hints.sort_by(|a, b| {
                (-b.z)
                    .partial_cmp(&-a.z)
                    .map(|o| o.reverse())
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            hints.truncate(4);
            for hint in hints.iter_mut() {
                let onset = self.fit_onset(hint, &signed);
                if (onset - hint.m).abs() > hint.back {
                    hint.m = onset;
                    hint.energy = self.zen_at(&signed, hint.comp, onset, &zen_parts);
                }
            }
            self.earlier_offset(&mut hints);
            return (hints, (lo, hi));
        };
        let mut hints: Vec<Hint> = hints.into_iter().filter(|h| h.cons >= self.cons_min).collect();
        hints.sort_by(|a, b| (-a.z).partial_cmp(&-b.z).unwrap_or(std::cmp::Ordering::Equal));
        let mut out: Vec<Hint> = Vec::new();
        let top4: Vec<Hint> = hints.iter().take(4).cloned().collect();
        if strukt.kind == HintKind::StructMid {
            out.push(strukt.clone());
            out.extend(top4);
        } else {
            out.extend(top4);
            out.push(strukt.clone());
        }
        let iv = &self.d.iv[bad.unwrap()];
        if !iv.starts.is_empty() {
            for &pos in &self.d.bogus {
                let u = self.d.u_of(pos);
                if iv.ub <= u && u < iv.ue {
                    let i = (iv.starts.partition_point(|&s| s <= u * 8) as i64 - 1).max(0);
                    let m = (iv.m1 - 1).min(iv.m0 + i);
                    out.insert(
                        0,
                        Hint {
                            m,
                            back: 1,
                            fwd: 1,
                            kind: HintKind::Marker,
                            z: f64::INFINITY,
                            energy: f64::NAN,
                            cons: f64::NAN,
                            comp: 0,
                            level: 0.0,
                            pending: 12,
                            small_shift: false,
                            physical: false,
                        },
                    );
                    break;
                }
            }
        }
        let starts = &iv.starts;
        let width = mcux;
        let shift = starts.len() as i64 - 1 - (iv.m1 - lo);
        if !starts.is_empty()
            && 0 < shift.abs()
            && shift.abs() < width.div_euclid(2)
            && hi - lo >= 3 * width
            && padding_ok(&self.d.buf, *starts.last().unwrap(), iv.bit_end)
        {
            if shift < 0 {
                for hint in out.iter_mut() {
                    if hint.kind == HintKind::Dc {
                        hint.back += 4.min(-shift);
                    }
                }
            }
            let span = width + shift;
            let rows: Vec<i64> = ((lo + width.max(span))..hi).collect();
            let normal = self.alignment(&rows, width);
            let displaced = self.alignment(&rows, span);
            let shift_hint = |m, back, z| Hint {
                m,
                back,
                fwd: 20,
                kind: HintKind::Shift,
                z,
                energy: f64::NAN,
                cons: f64::NAN,
                comp: 0,
                level: 0.,
                pending: 12,
                small_shift: false,
                physical: false,
            };
            let mut sparse = Vec::with_capacity(2);
            for (nv, dv) in [(&normal.0, &displaced.0), (&normal.1, &displaced.1)] {
                let peak = |limit: f32| {
                    let mut sums = Vec::with_capacity(nv.len() + 1);
                    let mut acc = 0.0f64;
                    sums.push(acc);
                    for (&x, &y) in nv.iter().zip(dv) {
                        acc += log32(x / y).clamp(-limit, limit) as f64;
                        sums.push(acc);
                    }
                    let sp = span as usize;
                    let avg: Vec<_> = (0..sums.len() - sp)
                        .map(|i| (sums[i + sp] - sums[i]) / span as f64)
                        .collect();
                    let j = argmax64(&avg);
                    (rows[j], avg[j])
                };
                let (m, z) = peak(1.);
                if z > 0.08 {
                    out.insert(0, shift_hint(m, (3 * shift.abs()).clamp(20, 64), z));
                    break;
                }
                if strukt.kind == HintKind::StructEnd && out.iter().all(|h| h.m >= hi - width) {
                    let (m, z) = peak(3.);
                    if z > 0.08 {
                        sparse.push((m, z))
                    }
                }
            }
            if let &[(m, z), (other, alt)] = sparse.as_slice() {
                if (m - other).abs() <= 1 {
                    out.insert(0, shift_hint(m, 20, z.min(alt)));
                }
            }
            if strukt.kind == HintKind::StructEnd {
                let out = out
                    .into_iter()
                    .filter(|h| !(h.kind == HintKind::StructEnd && h.m == strukt.m && h.z == f64::INFINITY))
                    .collect();
                return (out, (lo, hi));
            }
        }
        let em = strukt.m;
        for (b0, b1) in [(11, 24), (25, 48), (49, 96)] {
            if em - b0 >= lo {
                out.push(Hint {
                    m: em - b0,
                    back: b1 - b0,
                    fwd: 0,
                    kind: HintKind::FurtherBack,
                    z: 0.0,
                    energy: f64::NAN,
                    cons: f64::NAN,
                    comp: 0,
                    level: 0.0,
                    pending: 12,
                    small_shift: false,
                    physical: false,
                });
            }
        }
        (out, (lo, hi))
    }

    fn zen_at(&self, _signed: &[(Vec<f64>, Vec<f64>)], comp: usize, m: i64, zen_parts: &[Vec<f64>]) -> f64 {
        zen_parts[comp][m as usize]
    }

    pub(crate) fn alignment(&self, rows: &[i64], lag: i64) -> (Vec<f32>, Vec<f32>) {
        let (h, v) = self.geo().hv[0];
        let ns = self.ns;
        let periodic = self.periodic();
        let mut centred = Vec::with_capacity(rows.len());
        let mut raw = Vec::with_capacity(rows.len());
        let mut diff: Vec<f32> = Vec::with_capacity(h * 8);
        for &r in rows {
            let r = r as usize;
            let a = (r as i64 - lag) as usize;
            diff.clear();
            for hh in 0..h {
                let top = &self.pix[r * ns + hh];
                let above_blk = &self.pix[a * ns + (v - 1) * h + hh];
                let above: [f32; 8] = if periodic {
                    continuation(&transpose(above_blk), Order::ColMajor)
                } else {
                    std::array::from_fn(|x| above_blk[56 + x])
                };
                for x in 0..8 {
                    diff.push(top[x] - above[x]);
                }
            }
            let n = diff.len() as f32;
            let r_raw = 1.0f32 + sum_by(diff.len(), |i| diff[i].abs()) / n;
            let mean = sum32(&diff) / n;
            let c = 1.0f32 + sum_by(diff.len(), |i| (diff[i] - mean).abs()) / n;
            centred.push(c);
            raw.push(r_raw);
        }
        (centred, raw)
    }

    pub(crate) fn ac_energy(&self) -> Vec<f64> {
        self.pix
            .iter()
            .map(|b| {
                let mut acc = [0.0f64; 2];
                for c in (0..64).step_by(8) {
                    for q in (0..4).rev() {
                        for (l, a) in acc.iter_mut().enumerate() {
                            let x = b[c + q * 2 + l] as f64;
                            *a = x * x + *a;
                        }
                    }
                }
                let e = 0.0 + (acc[0] + acc[1]);
                let m = sum_by(64, |i| b[i] as f64) / 64.0;
                e - 64.0 * (m * m)
            })
            .collect()
    }

    pub(crate) fn qt_norm(&self) -> Vec<f32> {
        self.qt.iter().map(|q| sum32(&q.map(|x| x * x)).sqrt()).collect()
    }

    pub(crate) fn impossible_scan(&self) -> bool {
        let geo = self.geo();
        for g in 0..self.pix.len() {
            let scale = self.qdc[geo.blk_comp[g]];
            let mean = self.d.dc[g] as f64 * scale as f64;
            if mean < (-128.0f32 - scale / 2.0) as f64 || mean > (127.0f32 + scale / 2.0) as f64 {
                return true;
            }
        }
        let norms = self.qt_norm();
        let limit: Vec<f32> = norms.iter().map(|n| 1040.0f32 + 0.5 * n).collect();
        let energy = self.ac_energy();
        energy.iter().enumerate().any(|(g, &e)| {
            let l = limit[geo.blk_comp[g]];
            e > (l * l) as f64
        })
    }

    pub(crate) fn unexpected_markers(&self) -> Option<Vec<usize>> {
        let d = &self.d;
        if d.valid {
            return Some(Vec::new());
        }
        let data = &self.data;
        let mut offsets = Vec::new();
        let nint = d.intervals.len();
        let prefix_ok = d.iv[..nint.saturating_sub(1).min(d.iv.len())].iter().all(|iv| iv.valid);
        if let Some(eoi) = d.eoi {
            if nint <= d.iv_mcus.len() && prefix_ok && find(data, &[0xFF, 0xD9], eoi + 2).is_some() {
                offsets.push(eoi);
            }
        }
        for &pos in &d.bogus {
            if data.get(pos..pos + 3) == Some(&[0xFF, 0xFF, 0xD9][..]) {
                let mut unfilled = data[..pos].to_vec();
                unfilled.extend_from_slice(&data[pos + 1..]);
                if Decoded::new(std::rc::Rc::new(unfilled), self.sh.clone()).valid {
                    return None;
                }
                offsets.push(pos);
                break;
            }
        }
        if nint != d.iv_mcus.len() + 1 {
            return Some(offsets);
        }
        let end = d.eoi.unwrap_or(data.len());
        let scan = &data[d.start..end];
        let rst: Vec<usize> = (0..scan.len().saturating_sub(1))
            .filter(|&i| scan[i] == 255 && (208..=215).contains(&scan[i + 1]))
            .collect();
        if rst.len() != d.iv_mcus.len() {
            return Some(offsets);
        }
        let numbers: Vec<i64> = rst.iter().map(|&i| scan[i + 1] as i64 - 208).collect();
        let expected: Vec<i64> = (0..rst.len() as i64).map(|i| i % 8).collect();
        let k = numbers
            .iter()
            .zip(&expected)
            .position(|(a, b)| a != b)
            .unwrap_or(rst.len() - 1) as i64;
        for i in [k - 1, k] {
            if i >= 0 {
                let mut del = numbers.clone();
                del.remove(i as usize);
                if del[..] == expected[..expected.len() - 1] {
                    offsets.push(d.start + rst[i as usize]);
                }
            }
        }
        Some(offsets)
    }

    pub(crate) fn marker_edit(&mut self, offsets: &[usize]) -> Vec<Step> {
        let original = self.data.as_ref().clone();
        let mut best: Option<(f64, usize, u8)> = None;
        for &rb in offsets {
            for bit in 0..8u8 {
                let mut cand = original.clone();
                cand[rb] ^= 128 >> bit;
                self.load(cand);
                if !self.d.valid {
                    continue;
                }
                let (planes, _) = planes_from_blocks(self.geo(), &self.pix, 0, self.pix.len());
                let mut score = edge_cost(&planes, true, None, true);
                let v = variation_split(&self.pix);
                score += 0.25 * (0.0 + v.0 + v.1);
                let item = (score, rb, bit);
                if best.is_none_or(|b| lt_tuple(&item, &b)) {
                    best = Some(item);
                }
            }
        }
        let Some((score, rb, bit)) = best else {
            self.load(original);
            return Vec::new();
        };
        let mut repaired = original;
        repaired[rb] ^= 128 >> bit;
        self.load(repaired);
        vec![Step {
            round: 0,
            rb: Some(rb),
            bit: Some(bit),
            mode: "valid".into(),
            score,
            accepted: true,
            why: "restores the expected marker sequence".into(),
            tries: 8 * offsets.len() as i64,
            status: "valid".into(),
            ..Default::default()
        }]
    }

    #[allow(clippy::type_complexity)]
    fn paired_locations(&mut self, retry: bool) -> Option<((i64, i64), (i64, i64))> {
        let d = &self.d;
        if d.iv.len() != 1 || d.intervals.len() != 1 || !d.bogus.is_empty() || d.eoi.is_none() {
            return None;
        }
        let iv = &d.iv[0];
        let starts = &iv.starts;
        let n = d.n as i64;
        let net = starts.len() as i64 - 1 - n;
        let width = self.geo().mcux as i64;
        let valid = d.valid;
        if starts.is_empty()
            || net.abs() > 4
            || (net == 0) != valid
            || width < 10
            || n < 3 * width + 8
            || !padding_ok(&d.buf, *starts.last().unwrap(), iv.bit_end)
        {
            return None;
        }
        if valid && !self.impossible_scan() {
            return None;
        }
        let rows: Vec<i64> = ((width + 4)..n).collect();
        let normal = self.alignment(&rows, width);
        let mut peaks: Vec<(i64, i64, f64)> = Vec::new();
        let mut single = 0.0f64;
        let shifts: &[i64] = if valid { &[-1, 1] } else { &[-4, -3, -2, -1, 1, 2, 3, 4] };
        for &shift in shifts {
            let span = width + shift;
            let disp = self.alignment(&rows, span);
            let votes: Vec<f32> = (0..rows.len())
                .map(|i| (0.0f32 + vote(normal.0[i], disp.0[i])) + vote(normal.1[i], disp.1[i]))
                .collect();
            let mut sums = vec![0.0f64];
            let mut acc = 0.0f64;
            for &x in &votes {
                acc += x as f64;
                sums.push(acc);
            }
            let sp = span as usize;
            let mut avg: Vec<f64> = (0..sums.len() - sp)
                .map(|i| (sums[i + sp] - sums[i]) / (2 * span) as f64)
                .collect();
            for _ in 0..2 {
                let p = argmax64(&avg);
                if shift == net {
                    single = single.max(avg[p]);
                }
                if avg[p]
                    < if valid {
                        0.02
                    } else if retry {
                        0.04
                    } else {
                        0.06
                    }
                {
                    break;
                }
                peaks.push((rows[p], shift, avg[p]));
                let a = (p as i64 - width).max(0) as usize;
                let b = ((p as i64 + width + 1) as usize).min(avg.len());
                for x in &mut avg[a..b] {
                    *x = -1.0;
                }
            }
        }
        let mut best: Option<(f64, (i64, i64, f64), (i64, i64, f64))> = None;
        for x in &peaks {
            for y in &peaks {
                if x.0 + width < y.0 && x.1 + y.1 == net {
                    let item = (x.2.min(y.2), *x, *y);
                    if best
                        .as_ref()
                        .is_none_or(|b| cmp_pair(&item, b) == std::cmp::Ordering::Greater)
                    {
                        best = Some(item);
                    }
                }
            }
        }
        if let Some((confidence, first, second)) = best {
            if valid && confidence < 0.04 && first.2.max(second.2) < 0.12 {
                return None;
            }
            if confidence > 1.3 * single {
                return Some(((first.0, first.1), (second.0 - first.1, second.1)));
            }
        }
        if !valid && net.abs() >= 2 && !peaks.is_empty() {
            let mut bi = 0;
            for (i, p) in peaks.iter().enumerate() {
                if p.2 > peaks[bi].2 {
                    bi = i;
                }
            }
            let (m, dd, gain) = peaks[bi];
            let ratio = dd as f64 / net as f64;
            if 0.0 < ratio && ratio < 1.0 && gain > 0.12f64.max(1.5 * single) {
                let (hints, _) = self.damage_hints();
                for hint in hints {
                    if hint.kind == HintKind::Dc && hint.z >= self.z_strong && hint.m + width < m {
                        let missing = net - dd;
                        return Some(((hint.m, missing), (m - missing, dd)));
                    }
                }
            }
        }
        None
    }

    pub(crate) fn paired_steps(&mut self) -> (Vec<Step>, i64) {
        self.paired_steps_retry(false)
    }

    pub(crate) fn paired_steps_retry(&mut self, retry: bool) -> (Vec<Step>, i64) {
        let Some((p1, p2)) = self.paired_locations(retry) else {
            return (Vec::new(), 0);
        };
        let width = self.geo().mcux as i64;
        let cancelling = self.d.valid;
        let radius = if cancelling || retry {
            96.min(26.max(width / 2))
        } else {
            48.min(26.max(width / 4))
        };
        let mut steps = Vec::new();
        let mut tried = 0i64;
        let original = self.data.as_ref().clone();
        for (j, (m, dshift)) in [p1, p2].into_iter().enumerate() {
            self.blkpos_init();
            let (lo, hi) = ((m - radius).max(0), (self.d.n as i64).min(m + radius + 1));
            let Some(raw) = self.raw_range(lo, hi) else {
                break;
            };
            let win = self.make_window(None, lo, hi);
            let mut best: Option<Cand> = None;
            let mut runner: Option<Cand> = None;
            let tries = 8 * (raw.1 - raw.0) as i64;
            if retry && tried + tries > self.max_tries {
                break;
            }
            tried += tries;
            let want = if j > 0 { Status::Valid } else { Status::Invalid };
            for rb in raw.0..raw.1 {
                for bit in 0..8 {
                    let mut c = self.eval_flip(rb, bit, win.strip);
                    if c.kind != Some(KindTag::Sync) || c.shift != -dshift || c.status != want {
                        continue;
                    }
                    self.score(&mut c, &win, true);
                    if best.as_ref().is_none_or(|b| c.rk() < b.rk()) {
                        runner = best.replace(c);
                    } else if runner.as_ref().is_none_or(|b| c.rk() < b.rk()) {
                        runner = Some(c);
                    }
                }
            }
            if let (Some(first), Some(next)) = (&best, &runner) {
                if !cancelling && self.prefer_sync_peer(first, next, &win) {
                    best = runner;
                }
            }
            let thr = if cancelling { 0.01 } else { 0.08 };
            let Some(best) = best else { break };
            if -best.sc() < thr * win.base.max(1.0) {
                break;
            }
            let mut data = self.data.as_ref().clone();
            data[best.rb] ^= 0x80 >> best.bit;
            self.load(data);
            steps.push(Step {
                round: j,
                rb: Some(best.rb),
                bit: Some(best.bit),
                mode: if j > 0 { "valid" } else { "partial" }.into(),
                score: best.sc(),
                accepted: true,
                why: "two distinct MCU alignment changes".into(),
                tries,
                status: best.status.name().into(),
                ..Default::default()
            });
            if self.d.valid {
                if j > 0 && (!cancelling || !self.impossible_scan()) {
                    return (steps, tried);
                }
                break;
            }
        }
        if !steps.is_empty() {
            self.load(original);
        }
        (Vec::new(), tried)
    }

    pub(crate) fn dc_inert(&self, lo: i64, hi: i64) -> FxMap<i64, ()> {
        let d = &self.d;
        let w = &d.w;
        let ns = self.ns as i64;
        let end = d.iv_mcus[d.interval_of_mcu(lo)].1 * ns;
        let mut inert: FxMap<i64, ()> = FxMap::default();
        let peek = |pos: i64| ((w[(pos >> 3) as usize] >> (16 - (pos & 7))) & 65535) as usize;
        for g in (lo * ns)..(hi * ns).min(end - 1) {
            let slot = (g % ns) as usize;
            let (mut pos, stop) = (d.blk_pos[g as usize], d.blk_pos[g as usize + 1]);
            let e = self.sh.ctx.dcl[slot][peek(pos)];
            pos += e.n as i64 + e.t as i64;
            let lut = &self.sh.ctx.acl[slot];
            while pos < stop {
                let pk = peek(pos);
                let e = lut[pk];
                let (n, t) = (e.n as i64, e.t as i64);
                let last = pos + n + t;
                let mag = if t != 0 { t } else { bit_length(e.val as i64) };
                for x in (last - mag)..last {
                    inert.insert(x, ());
                }
                for i in 0..(n + t - mag) {
                    let alt = lut[pk ^ (32768 >> i)];
                    if !alt.some() || (alt.run == e.run && alt.n as i64 + alt.t as i64 == n + t) {
                        inert.insert(pos + i, ());
                    }
                }
                pos = last;
            }
        }
        inert
    }

    pub(crate) fn blkpos_init(&mut self) {
        let d = &self.d;
        let ns = self.ns;
        let mut positions: Vec<i64> = d.blk_pos[..d.blk_pos.len() - 1].to_vec();
        for iv in &d.iv {
            let first = iv.m0 as usize * ns;
            if !d.known[first] && !iv.starts.is_empty() && iv.ub < iv.ue {
                positions[first] = iv.ub * 8;
            }
        }
        self.blkidx = (0..positions.len()).filter(|&i| positions[i] >= 0).collect();
        self.blkpos = self.blkidx.iter().map(|&i| positions[i]).collect();
        self.bogus_u = d.bogus.iter().map(|&b| d.u_of(b)).collect();
    }

    pub(crate) fn raw_range(&self, m_lo: i64, m_hi: i64) -> Option<(usize, usize)> {
        let d = &self.d;
        let k = d.interval_of_mcu(m_lo);
        let iv = &d.iv[k];
        let st = &iv.starts;
        if st.is_empty() {
            return None;
        }
        let m0 = iv.m0;
        let n = st.len() as i64;
        let j_lo = (m_lo - m0).max(0).min(n - 1);
        let u_lo = st[j_lo as usize] >> 3;
        let j_hi = m_hi - m0;
        let mut u_hi = if j_hi < n { (st[j_hi as usize] >> 3) + 1 } else { iv.ue };
        if j_hi >= n - 1 {
            u_hi = iv.ue;
            if iv.kind == Kind::Err(Why::Code) || matches!(iv.kind, Kind::Err(_)) {
                let max_bits = 27 + 63 * 26;
                u_hi = u_hi.min((iv.end_pos + max_bits + 7) >> 3);
            }
        }
        u_hi = u_hi.max(u_lo + 1).min(iv.ue);
        let first = d.r2u.iter().position(|&u| u >= u_lo && u < u_hi)?;
        let last = d.r2u.iter().rposition(|&u| u >= u_lo && u < u_hi)?;
        let start = d.start + first;
        let mut stop = d.start + last + 1;
        if d.data.get(stop - 1..stop + 1) == Some(&[255, 0][..]) {
            stop += 1;
        }
        Some((start, stop))
    }
}

pub(crate) fn bit_length(v: i64) -> i64 {
    64 - v.unsigned_abs().leading_zeros() as i64
}

fn find(hay: &[u8], needle: &[u8], from: usize) -> Option<usize> {
    if from >= hay.len() {
        return None;
    }
    hay[from..]
        .windows(needle.len())
        .position(|w| w == needle)
        .map(|p| p + from)
}

fn lt_tuple(a: &(f64, usize, u8), b: &(f64, usize, u8)) -> bool {
    (a.0, a.1, a.2).partial_cmp(&(b.0, b.1, b.2)) == Some(std::cmp::Ordering::Less)
}

type Peak = (i64, i64, f64);

fn cmp_peak(a: &Peak, b: &Peak) -> std::cmp::Ordering {
    a.0.cmp(&b.0)
        .then(a.1.cmp(&b.1))
        .then(a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal))
}

fn cmp_pair(a: &(f64, Peak, Peak), b: &(f64, Peak, Peak)) -> std::cmp::Ordering {
    a.0.partial_cmp(&b.0)
        .unwrap_or(std::cmp::Ordering::Equal)
        .then(cmp_peak(&a.1, &b.1))
        .then(cmp_peak(&a.2, &b.2))
}

pub(crate) fn variation_split(blocks: &[Block]) -> (f64, f64) {
    let n = blocks.len();
    let a = sum_by_cast64(n * 56, |i| {
        let (b, r) = (i / 56, i % 56);
        let (y, x) = (r / 8, r % 8);
        (blocks[b][(y + 1) * 8 + x] - blocks[b][y * 8 + x]).abs()
    });
    let c = sum_by_cast64(n * 56, |i| {
        let (b, r) = (i / 56, i % 56);
        let (y, x) = (r / 7, r % 7);
        (blocks[b][y * 8 + x + 1] - blocks[b][y * 8 + x]).abs()
    });
    (a, c)
}
