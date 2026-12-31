use super::decode::{Chain, Coefs, Plan};
use super::fit::{basis, pixels, seam};
use super::layout::{Frame, Scan};

#[derive(Clone, Copy, Debug)]
pub struct Cut {
    pub head: usize,
    pub tail: usize,
    pub at: usize,
}

struct Ctx<'a> {
    frame: &'a Frame,
    scan: &'a Scan,
    plan: &'a Plan,
    chain: &'a Chain,
    rest: Vec<Vec<Option<[f32; 64]>>>,
    index: Vec<Vec<u32>>,
    band: Vec<[f32; 64]>,
    m: [[f32; 8]; 8],
    width: usize,
}

impl Ctx<'_> {
    fn rest(&mut self, coefs: &Coefs, c: usize, at: usize) -> [f32; 64] {
        if let Some(p) = self.rest[c][at] {
            return p;
        }
        let mut blk = [0i16; 64];
        blk.copy_from_slice(&coefs[c][at * 64..at * 64 + 64]);
        for v in &mut blk[self.scan.ss..=self.scan.se] {
            *v = 0;
        }
        let qt = self.frame.qt[c];
        let p = pixels(&blk, &qt, &self.m);
        self.rest[c][at] = Some(p);
        p
    }

    fn shape(&self, i: usize) -> [f32; 64] {
        let mut blk = [0i16; 64];
        let w = self.width;
        blk[self.scan.ss..=self.scan.se].copy_from_slice(&self.chain.vals[i * w..i * w + w]);
        let c = self.scan.comps[self.plan.slot[self.chain.phase[i] as usize] as usize];
        pixels(&blk, &self.frame.qt[c], &self.m)
    }
}

fn add(a: &[f32; 64], b: &[f32; 64]) -> [f32; 64] {
    let mut o = [0f32; 64];
    for k in 0..64 {
        o[k] = a[k] + b[k];
    }
    o
}

fn dc_shift(me: &[f32; 64], left: Option<&[f32; 64]>, up: Option<&[f32; 64]>) -> f32 {
    let mut want = Vec::with_capacity(16);
    if let Some(a) = left {
        for i in 0..8 {
            want.push(-(a[i * 8 + 6] - 3.0 * a[i * 8 + 7] + 3.0 * me[i * 8] - me[i * 8 + 1]) / 2.0);
        }
    }
    if let Some(a) = up {
        for i in 0..8 {
            want.push(-(a[48 + i] - 3.0 * a[56 + i] + 3.0 * me[i] - me[8 + i]) / 2.0);
        }
    }
    if want.is_empty() {
        return 0.0;
    }
    want.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    want[want.len() / 2]
}

fn cost(me: &[f32; 64], left: Option<&[f32; 64]>, up: Option<&[f32; 64]>) -> f64 {
    let mut s = 0.0;
    if let Some(a) = left {
        s += seam(a, me, true);
    }
    if let Some(a) = up {
        s += seam(a, me, false);
    }
    s
}

pub fn place(frame: &Frame, scan: &Scan, plan: &Plan, chain: &Chain, coefs: &Coefs) -> Option<Cut> {
    let n = plan.len();
    let total = chain.pos.len();
    if total == 0 || n == 0 {
        return None;
    }
    let shift = n as isize - total as isize;
    let bpm = plan.bpm.max(1);
    let e1 = chain.first_err.min(total);
    let first = (-shift).max(0) as usize;
    let r = chain.restart.min(total);
    let tail_phase_ok = (r.max(first)..total).all(|i| {
        let j = i as isize + shift;
        j >= 0 && (j as usize) < n && plan.slot[j as usize] == plan.slot[chain.phase[i] as usize]
    });
    if !tail_phase_ok {
        return None;
    }
    let width = scan.se - scan.ss + 1;
    let mut index: Vec<Vec<u32>> = frame.comps.iter().map(|c| vec![u32::MAX; c.stride * c.rows]).collect();
    for j in 0..n {
        index[plan.comp[j] as usize][plan.at[j] as usize] = j as u32;
    }
    let mut cx = Ctx {
        frame,
        scan,
        plan,
        chain,
        rest: frame.comps.iter().map(|c| vec![None; c.stride * c.rows]).collect(),
        index,
        band: Vec::new(),
        m: basis(),
        width,
    };
    cx.band = (0..total).map(|i| cx.shape(i)).collect();
    let dc = scan.ss == 0;
    let mut h = vec![0f64; total];
    let mut gh = vec![0f64; total];
    let mut t = vec![0f64; total];
    let mut gt = vec![0f64; total];
    for (tail, (hc, gc, lo, hi)) in [(false, (&mut h, &mut gh, 0usize, e1)), (true, (&mut t, &mut gt, r, total))] {
        for i in lo..hi {
            let j = if tail { (i as isize + shift) as usize } else { i };
            if j >= n {
                hc[i] = 1e18;
                gc[i] = 0.0;
                continue;
            }
            let c = plan.comp[j] as usize;
            let at = plan.at[j] as usize;
            let comp = &frame.comps[c];
            let me_rest = cx.rest(coefs, c, at);
            let me = add(&me_rest, &cx.band[i]);
            let nb = |pos: Option<usize>, cx: &mut Ctx| -> Option<[f32; 64]> {
                let pos = pos?;
                let jj = cx.index[c][pos];
                if jj == u32::MAX {
                    return None;
                }
                let ci = if tail { jj as isize - shift } else { jj as isize };
                if ci < lo as isize || ci >= hi as isize {
                    return None;
                }
                let base = cx.rest(coefs, c, pos);
                Some(add(&base, &cx.band[ci as usize]))
            };
            let bx = at % comp.stride;
            let left = nb((bx > 0).then(|| at - 1), &mut cx);
            let up = nb((at >= comp.stride).then(|| at - comp.stride), &mut cx);
            hc[i] = cost(&me, left.as_ref(), up.as_ref());
            gc[i] = if dc {
                let d = dc_shift(&me_rest, left.as_ref(), up.as_ref());
                let mut g = me_rest;
                for v in &mut g {
                    *v += d;
                }
                cost(&g, left.as_ref(), up.as_ref()) + 4.0 * frame.qt[c][0] as f64
            } else {
                cost(&me_rest, left.as_ref(), up.as_ref())
            };
        }
    }
    let typical = |a: &[f64], b: &[f64], lo: usize, hi: usize| -> f64 {
        if hi <= lo + 64 {
            return 0.0;
        }
        let mut d: Vec<f64> = (lo..hi).map(|i| a[i] - b[i]).filter(|v| v.abs() < 1e17).collect();
        if d.len() < 64 {
            return 0.0;
        }
        d.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
        d[d.len() * 3 / 4]
    };
    let argmin_pre = |cost: &[f64], gap: &[f64], mu: f64, lo: usize, hi: usize| -> usize {
        let (mut acc, mut best, mut at) = (0f64, 0f64, lo);
        for i in lo..hi {
            acc += cost[i] - gap[i] - mu;
            if acc <= best {
                best = acc;
                at = i + 1;
            }
        }
        at
    };
    let argmin_suf = |cost: &[f64], gap: &[f64], mu: f64, lo: usize, hi: usize| -> usize {
        let (mut acc, mut best, mut at) = (0f64, 0f64, hi);
        for i in (lo..hi).rev() {
            acc += cost[i] - gap[i] - mu;
            if acc < best {
                best = acc;
                at = i;
            }
        }
        at
    };
    let (mut head, mut tail);
    if r >= e1 {
        let mh = typical(&h, &gh, 0, e1.saturating_sub(512));
        let mt = typical(&t, &gt, (r + 512).min(total), total);
        head = argmin_pre(&h, &gh, mh, 0, e1);
        tail = argmin_suf(&t, &gt, mt, r, total);
    } else if shift != 0 {
        let mut ph = vec![0f64; total + 1];
        for i in 0..total {
            ph[i + 1] = ph[i] + h[i];
        }
        let mut st = vec![0f64; total + 1];
        for i in (0..total).rev() {
            st[i] = st[i + 1] + t[i];
        }
        let mut x = total;
        let mut best = ph[total];
        for k in first..total.min(n + 1) {
            let v = ph[k] + st[k];
            if v < best {
                best = v;
                x = k;
            }
        }
        if x >= total || best > 0.97 * ph[total] {
            return None;
        }
        let w = 64.max(4 * bpm);
        let mh = typical(&h, &gh, 0, total);
        let mt = typical(&t, &gt, 0, total);
        let lo = x.saturating_sub(w);
        let j = argmin_pre(&h, &gh, mh, lo, x);
        head = if j == lo && lo > 0 { lo } else { j };
        let hi = (x + w).min(total);
        tail = argmin_suf(&t, &gt, mt, x, hi);
        if tail == hi && hi < total {
            tail = hi;
        }
        head = head.max(lo).min(x);
        tail = tail.max(x);
    } else {
        let mh = typical(&h, &gh, 0, total);
        head = argmin_pre(&h, &gh, mh, 0, total);
        tail = argmin_suf(&t, &gt, mh, head, total);
    }
    while tail < total && chain.eob[tail] != 0 {
        tail += 1;
    }
    if total - tail < 8 {
        return None;
    }
    let mut at = (tail as isize + shift) as usize;
    if head > at {
        head = at;
    }
    if dc && at - head < bpm {
        head = at.saturating_sub(bpm);
    }
    while head > 0 && chain.eob.get(head).is_none_or(|&e| e != 0) {
        head -= 1;
    }
    if head > e1 {
        head = e1;
    }
    at = (tail as isize + shift) as usize;
    Some(Cut { head, tail, at })
}
