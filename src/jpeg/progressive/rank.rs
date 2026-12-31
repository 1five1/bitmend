use super::decode::{Coefs, Decoder, Plan, Src, State, Stream};
use super::fit::{basis, pixels, seam};
use super::layout::{Frame, Layout};
use std::collections::{HashMap, HashSet};

pub fn independent(layout: &Layout, k: usize, i: usize) -> bool {
    let (s, t) = (&layout.scans[k], &layout.scans[i]);
    if t.ss == 0 || t.ah == 0 || s.ss == 0 {
        return true;
    }
    !(t.comps == s.comps && t.ss <= s.se && s.ss <= t.se)
}

pub fn later(data: &[u8], layout: &Layout, k: usize, coefs: &Coefs) -> Coefs {
    let mut f = coefs.clone();
    let mut budget = u64::MAX;
    for i in k + 1..layout.scans.len() {
        if !independent(layout, k, i) {
            continue;
        }
        let scan = &layout.scans[i];
        let saved: Vec<(usize, Vec<i16>)> = scan.comps.iter().map(|&c| (c, f[c].clone())).collect();
        let stream = Stream::new(data, scan);
        let plan = Plan::new(&layout.frame, scan);
        let st = State { pos: stream.segs[0].0, ..Default::default() };
        let dec = Decoder { scan, plan: &plan, stream: &stream };
        if dec.run(&Src::Work, &mut f, 0, st, None, None, &mut budget).is_err() {
            for (c, v) in saved {
                f[c] = v;
            }
        }
    }
    for (fc, oc) in f.iter_mut().zip(coefs) {
        for (a, &b) in fc.iter_mut().zip(oc) {
            *a = a.wrapping_sub(b);
        }
    }
    f
}

#[derive(Clone, Copy, PartialEq)]
enum From {
    Base,
    Orig,
    Cand,
}

pub struct Ranker<'a> {
    pub frame: &'a Frame,
    pub plan: &'a Plan,
    pub orig: &'a Coefs,
    pub base: &'a Coefs,
    pub extra: &'a Coefs,
    pub dc: bool,
    inv: Vec<Vec<u32>>,
    m: [[f32; 8]; 8],
    base_px: HashMap<(usize, usize), [f32; 64]>,
    orig_px: HashMap<(usize, usize), [f32; 64]>,
    rest_px: HashMap<(usize, usize), [f32; 64]>,
}

impl<'a> Ranker<'a> {
    pub fn new(frame: &'a Frame, plan: &'a Plan, orig: &'a Coefs, base: &'a Coefs, extra: &'a Coefs, dc: bool) -> Self {
        let mut inv: Vec<Vec<u32>> = frame.comps.iter().map(|c| vec![u32::MAX; c.stride * c.rows]).collect();
        for j in 0..plan.len() {
            inv[plan.comp[j] as usize][plan.at[j] as usize] = j as u32;
        }
        Ranker {
            frame,
            plan,
            orig,
            base,
            extra,
            dc,
            inv,
            m: basis(),
            base_px: HashMap::new(),
            orig_px: HashMap::new(),
            rest_px: HashMap::new(),
        }
    }

    fn block(&self, src: &Coefs, c: usize, at: usize) -> [i16; 64] {
        let mut b = [0i16; 64];
        for (q, v) in b.iter_mut().enumerate() {
            *v = src[c][at * 64 + q].wrapping_add(self.extra[c][at * 64 + q]);
        }
        b
    }

    fn px(&mut self, from: From, cand: &Coefs, c: usize, at: usize) -> [f32; 64] {
        let qt = self.frame.qt.get(c).copied().unwrap_or([1; 64]);
        let src = match from {
            From::Base => self.base,
            From::Orig => self.orig,
            From::Cand => cand,
        };
        if self.dc {
            let rest = match self.rest_px.get(&(c, at)) {
                Some(p) => *p,
                None => {
                    let mut b = self.block(self.base, c, at);
                    b[0] = 0;
                    let p = pixels(&b, &qt, &self.m);
                    self.rest_px.insert((c, at), p);
                    p
                }
            };
            let d = (src[c][at * 64].wrapping_add(self.extra[c][at * 64])) as f32 * qt[0].max(1) as f32 / 8.0;
            let mut p = rest;
            for v in &mut p {
                *v += d;
            }
            return p;
        }
        let from = if from == From::Cand && cand[c][at * 64..at * 64 + 64] == self.base[c][at * 64..at * 64 + 64] {
            From::Base
        } else {
            from
        };
        let key = (c, at);
        match from {
            From::Base => {
                if let Some(p) = self.base_px.get(&key) {
                    return *p;
                }
                let p = pixels(&self.block(self.base, c, at), &qt, &self.m);
                self.base_px.insert(key, p);
                p
            }
            From::Orig => {
                if let Some(p) = self.orig_px.get(&key) {
                    return *p;
                }
                let p = pixels(&self.block(self.orig, c, at), &qt, &self.m);
                self.orig_px.insert(key, p);
                p
            }
            From::Cand => pixels(&self.block(cand, c, at), &qt, &self.m),
        }
    }

    fn source(&self, cand: bool, c: usize, at: usize, from: usize, upto: usize) -> From {
        let j = self.inv[c][at];
        if !cand || j == u32::MAX || j as usize >= upto {
            From::Base
        } else if j as usize >= from {
            From::Cand
        } else {
            From::Orig
        }
    }

    fn differs(&self, cand: &Coefs, c: usize, at: usize, from: usize, upto: usize) -> bool {
        let src = match self.source(true, c, at, from, upto) {
            From::Base => return false,
            From::Orig => self.orig,
            From::Cand => cand,
        };
        let r = if self.dc { at * 64..at * 64 + 1 } else { at * 64..at * 64 + 64 };
        src[c][r.clone()] != self.base[c][r]
    }

    pub fn delta(&mut self, cand: &Coefs, from: usize, upto: usize, lo: usize) -> f64 {
        let end = upto.min(self.plan.len());
        let mut list: Vec<(usize, usize)> = Vec::new();
        let mut set: HashSet<(usize, usize)> = HashSet::new();
        for j in lo..end {
            let c = self.plan.comp[j] as usize;
            let comp = &self.frame.comps[c];
            let at = self.plan.at[j] as usize;
            if at / comp.stride >= comp.bh || at % comp.stride >= comp.bw {
                continue;
            }
            if self.differs(cand, c, at, from, upto) {
                list.push((c, at));
                set.insert((c, at));
            }
        }
        let mut local: HashMap<(usize, usize), [f32; 64]> = HashMap::new();
        let mut total = 0.0;
        for &(c, at) in &list {
            let comp = &self.frame.comps[c];
            let (stride, bw, bh) = (comp.stride, comp.bw, comp.bh);
            let (by, bx) = (at / stride, at % stride);
            let mut sides: Vec<(usize, bool, bool)> = Vec::with_capacity(4);
            if bx > 0 {
                sides.push((at - 1, true, true));
            }
            if bx + 1 < bw {
                sides.push((at + 1, true, false));
            }
            if by > 0 {
                sides.push((at - stride, false, true));
            }
            if by + 1 < bh {
                sides.push((at + stride, false, false));
            }
            for (n, across, before) in sides {
                let other = set.contains(&(c, n));
                if other && n < at {
                    continue;
                }
                let j = self.inv[c][n];
                let w = if other || (j != u32::MAX && (j as usize) >= lo && (j as usize) < end) { 2.0 } else { 1.0 };
                let mut get = |me: &mut Self, a: usize| -> [f32; 64] {
                    let f = me.source(true, c, a, from, upto);
                    if f == From::Cand {
                        *local.entry((c, a)).or_insert_with(|| me.px(f, cand, c, a))
                    } else {
                        me.px(f, cand, c, a)
                    }
                };
                let (mt, nt) = (get(self, at), get(self, n));
                let (mb, nb) = (self.px(From::Base, cand, c, at), self.px(From::Base, cand, c, n));
                let d = if before { seam(&nt, &mt, across) - seam(&nb, &mb, across) } else { seam(&mt, &nt, across) - seam(&mb, &nb, across) };
                total += w * d;
            }
        }
        total
    }
}
