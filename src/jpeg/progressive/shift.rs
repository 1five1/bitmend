use super::decode::{Coefs, Plan};
use super::fit::{basis, pixels, seam};
use super::layout::{Frame, Scan};

pub struct Shifted {
    pub b: usize,
    pub j: usize,
    pub q: usize,
    pub pred: [i32; 4],
    pub local: Vec<[i16; 64]>,
}

struct Seam {
    a: usize,
    b: usize,
    across: bool,
}

impl Seam {
    fn lo(&self) -> usize {
        self.a.min(self.b)
    }
    fn hi(&self) -> usize {
        self.a.max(self.b)
    }
}

pub struct Input<'a> {
    pub frame: &'a Frame,
    pub scan: &'a Scan,
    pub plan: &'a Plan,
    pub before: &'a Coefs,
    pub extra: &'a Coefs,
    pub vals: &'a [[i16; 64]],
    pub preds: &'a [[i32; 4]],
}

struct Px<'a> {
    x: &'a Input<'a>,
    m: [[f32; 8]; 8],
    o: Vec<Option<[f32; 64]>>,
    u: Vec<Option<[f32; 64]>>,
    delta: isize,
}

impl<'a> Px<'a> {
    fn make(&self, i: usize, band: &[i16; 64]) -> [f32; 64] {
        let x = self.x;
        let c = x.plan.comp[i] as usize;
        let at = x.plan.at[i] as usize * 64;
        let mut blk = [0i16; 64];
        blk.copy_from_slice(&x.before[c][at..at + 64]);
        blk[x.scan.ss..=x.scan.se].copy_from_slice(&band[x.scan.ss..=x.scan.se]);
        for (q, v) in blk.iter_mut().enumerate() {
            *v = v.wrapping_add(x.extra[c][at + q]);
        }
        let qt = x.frame.qt.get(c).copied().unwrap_or([1; 64]);
        pixels(&blk, &qt, &self.m)
    }

    fn orig(&mut self, i: usize) -> Option<[f32; 64]> {
        if self.o[i].is_none() {
            let v = *self.x.vals.get(i)?;
            self.o[i] = Some(self.make(i, &v));
        }
        self.o[i]
    }

    fn shifted(&mut self, i: usize) -> Option<[f32; 64]> {
        if self.u[i].is_none() {
            let src = i as isize - self.delta;
            if src < 0 {
                return None;
            }
            let v = *self.x.vals.get(src as usize)?;
            self.u[i] = Some(self.make(i, &v));
        }
        self.u[i]
    }
}

pub fn costs(x: &Input, delta: isize, cands: &[Shifted]) -> Option<Vec<f64>> {
    let (frame, plan) = (x.frame, x.plan);
    let n = plan.len();
    let mut inv: Vec<Vec<u32>> = frame.comps.iter().map(|c| vec![u32::MAX; c.stride * c.rows]).collect();
    for i in 0..n {
        inv[plan.comp[i] as usize][plan.at[i] as usize] = i as u32;
    }
    let mut seams = Vec::new();
    for i in 0..n {
        let c = plan.comp[i] as usize;
        let comp = &frame.comps[c];
        let at = plan.at[i] as usize;
        let (by, bx) = (at / comp.stride, at % comp.stride);
        if by >= comp.bh || bx >= comp.bw {
            continue;
        }
        if bx + 1 < comp.bw && inv[c][at + 1] != u32::MAX {
            seams.push(Seam { a: i, b: inv[c][at + 1] as usize, across: true });
        }
        if by + 1 < comp.bh && inv[c][at + comp.stride] != u32::MAX {
            seams.push(Seam { a: i, b: inv[c][at + comp.stride] as usize, across: false });
        }
    }
    let span = seams.iter().map(|s| s.hi() - s.lo()).max().unwrap_or(0);
    let dc = x.scan.ss == 0 && x.scan.ah == 0;
    let mut px = Px { x, m: basis(), o: vec![None; n], u: vec![None; n], delta };
    let max_b = cands.iter().map(|c| c.b).max()?;
    let min_j = cands.iter().map(|c| c.j).min()?;
    let mut by_hi: Vec<usize> = (0..seams.len()).filter(|&s| seams[s].hi() < max_b).collect();
    by_hi.sort_by_key(|&s| seams[s].hi());
    let mut pre = vec![0.0];
    for &s in &by_hi {
        let (a, b) = (px.orig(seams[s].a)?, px.orig(seams[s].b)?);
        let last = *pre.last()?;
        pre.push(last + seam(&a, &b, seams[s].across));
    }
    let mut by_lo: Vec<usize> = (0..seams.len()).filter(|&s| seams[s].lo() >= min_j).collect();
    by_lo.sort_by_key(|&s| std::cmp::Reverse(seams[s].lo()));
    let mut suf = vec![0.0];
    for &s in &by_lo {
        let (a, b) = (px.shifted(seams[s].a)?, px.shifted(seams[s].b)?);
        let last = *suf.last()?;
        suf.push(last + seam(&a, &b, seams[s].across));
    }
    let mut lo_sorted: Vec<usize> = (0..seams.len()).collect();
    lo_sorted.sort_by_key(|&s| seams[s].lo());
    let al = x.scan.al as u32;
    let mut out = Vec::with_capacity(cands.len());
    for cand in cands {
        if (cand.j < n && cand.j as isize - cand.q as isize != delta) || cand.local.len() != cand.j - cand.b {
            return None;
        }
        let full_o = by_hi.partition_point(|&s| seams[s].hi() < cand.b);
        let full_u = by_lo.partition_point(|&s| seams[s].lo() >= cand.j);
        let mut total = pre[full_o] + suf[full_u];
        let from = lo_sorted.partition_point(|&s| seams[s].lo() < cand.b.saturating_sub(span));
        let mut local: Vec<Option<[f32; 64]>> = vec![None; cand.local.len()];
        let qpred = x.preds.get(cand.q).copied().unwrap_or([0; 4]);
        for &s in &lo_sorted[from..] {
            let sm = &seams[s];
            if sm.lo() >= cand.j {
                break;
            }
            if sm.hi() < cand.b {
                continue;
            }
            let mut get = |i: usize| -> Option<[f32; 64]> {
                if i < cand.b {
                    px.orig(i)
                } else if i < cand.j {
                    if local[i - cand.b].is_none() {
                        local[i - cand.b] = Some(px.make(i, &cand.local[i - cand.b]));
                    }
                    local[i - cand.b]
                } else {
                    let mut p = px.shifted(i)?;
                    if dc {
                        let slot = plan.slot[i] as usize;
                        let c = plan.comp[i] as usize;
                        let q0 = frame.qt.get(c).map_or(1, |t| t[0].max(1)) as f32;
                        let off = ((cand.pred[slot] - qpred[slot]) << al) as f32 * q0 / 8.0;
                        for v in &mut p {
                            *v += off;
                        }
                    }
                    Some(p)
                }
            };
            let (a, b) = (get(sm.a)?, get(sm.b)?);
            total += seam(&a, &b, sm.across);
        }
        out.push(total);
    }
    Some(out)
}
