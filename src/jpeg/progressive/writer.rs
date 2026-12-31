use super::decode::{Coefs, Plan, State};
use super::huffman::Table;
use super::layout::Scan;

pub struct Bits {
    out: Vec<u8>,
    acc: u64,
    n: u32,
}

impl Bits {
    pub fn new() -> Bits {
        Bits { out: Vec::new(), acc: 0, n: 0 }
    }

    pub fn put(&mut self, v: u32, len: u32) {
        if len == 0 {
            return;
        }
        self.acc = (self.acc << len) | (v as u64 & ((1u64 << len) - 1));
        self.n += len;
        while self.n >= 8 {
            self.out.push((self.acc >> (self.n - 8)) as u8);
            self.n -= 8;
        }
        self.acc &= (1u64 << self.n) - 1;
    }

    pub fn copy(&mut self, buf: &[u8], from: u32, to: u32) {
        let mut p = from;
        if self.n == 0 && p % 8 == 0 {
            let whole = (to / 8) as usize;
            if whole > (p / 8) as usize {
                self.out.extend_from_slice(&buf[(p / 8) as usize..whole]);
                p = whole as u32 * 8;
            }
        }
        while p < to {
            let bit = (buf[(p >> 3) as usize] >> (7 - (p & 7))) & 1;
            self.put(bit as u32, 1);
            p += 1;
        }
    }

    pub fn finish(mut self) -> Vec<u8> {
        if self.n > 0 {
            let fill = 8 - self.n;
            self.put((1 << fill) - 1, fill);
        }
        let mut out = Vec::with_capacity(self.out.len() + self.out.len() / 64 + 4);
        for &b in &self.out {
            out.push(b);
            if b == 255 {
                out.push(0);
            }
        }
        out
    }
}

fn runs(t: &Table, mut len: usize) -> Option<Vec<(u32, u32, u32, u32, usize)>> {
    let mut out = Vec::new();
    while len > 0 {
        let mut pick = None;
        for r in (0..=14u32).rev() {
            if (1usize << r) <= len {
                if let Some((code, cl)) = t.code((r << 4) as u8) {
                    pick = Some((r, code, cl));
                    break;
                }
            }
        }
        let (r, code, cl) = pick?;
        let m = len.min((1usize << (r + 1)) - 1);
        out.push((code, cl, (m - (1 << r)) as u32, r, m));
        len -= m;
    }
    Some(out)
}

pub fn can_end(scan: &Scan, blocks: usize) -> bool {
    if scan.ss == 0 {
        return true;
    }
    match scan.ac[0].as_deref() {
        Some(t) => blocks == 0 || runs(t, blocks).is_some(),
        None => false,
    }
}

fn nearest(t: &Table, want: i32) -> Option<(i32, u32)> {
    let mut best: Option<(i32, u32)> = None;
    for s in 0..=11u32 {
        if t.code(s as u8).is_none() {
            continue;
        }
        let v = if s == 0 {
            0
        } else {
            let (lo, hi) = (1i32 << (s - 1), (1i32 << s) - 1);
            if want >= 0 {
                want.clamp(lo, hi)
            } else {
                -(-want).clamp(lo, hi)
            }
        };
        if best.map_or(true, |(b, _)| (v - want).abs() < (b - want).abs()) {
            best = Some((v, s));
        }
    }
    best
}

#[allow(clippy::too_many_arguments)]
pub fn ending(scan: &Scan, plan: &Plan, coefs: &Coefs, fill: &[Vec<i32>], lo: usize, hi: usize, st: State, w: &mut Bits) -> bool {
    if lo >= hi {
        return true;
    }
    let al = scan.al as u32;
    if scan.ss == 0 {
        if scan.ah > 0 {
            for _ in lo..hi {
                w.put(0, 1);
            }
            return true;
        }
        let mut pred = st.pred;
        for j in lo..hi {
            let slot = plan.slot[j] as usize;
            let c = plan.comp[j] as usize;
            let at = plan.at[j] as usize;
            let Some(t) = scan.dc[slot].as_deref() else {
                return false;
            };
            let full = fill.get(c).and_then(|f| f.get(at)).copied().unwrap_or(0);
            let want = (full as f64 / (1u32 << al) as f64).round() as i32;
            let Some((d, s)) = nearest(t, want - pred[slot]) else {
                return false;
            };
            let Some((code, cl)) = t.code(s as u8) else {
                return false;
            };
            w.put(code, cl);
            if s > 0 {
                let bits = if d >= 0 { d } else { d + (1 << s) - 1 };
                w.put(bits as u32, s);
            }
            pred[slot] += d;
        }
        return true;
    }
    let Some(t) = scan.ac[0].as_deref() else {
        return false;
    };
    if st.eob != 0 {
        return false;
    }
    if scan.ah == 0 {
        let mut run = 0usize;
        for j in lo..hi {
            let c = plan.comp[j] as usize;
            let at = plan.at[j] as usize * 64;
            let vals = &coefs[c][at..at + 64];
            if (scan.ss..=scan.se).all(|k| vals[k] == 0) {
                run += 1;
                continue;
            }
            if run > 0 {
                let Some(list) = runs(t, run) else {
                    return false;
                };
                for (code, cl, extra, r, _) in list {
                    w.put(code, cl);
                    w.put(extra, r);
                }
                run = 0;
            }
            if !block(t, &vals[scan.ss..=scan.se], al, w) {
                return false;
            }
            if vals[scan.se] == 0 {
                run = 1;
            }
        }
        if run > 0 {
            let Some(list) = runs(t, run) else {
                return false;
            };
            for (code, cl, extra, r, _) in list {
                w.put(code, cl);
                w.put(extra, r);
            }
        }
        return true;
    }
    let Some(list) = runs(t, hi - lo) else {
        return false;
    };
    let mut j = lo;
    for (code, cl, extra, r, m) in list {
        w.put(code, cl);
        w.put(extra, r);
        for b in j..j + m {
            let c = plan.comp[b] as usize;
            let at = plan.at[b] as usize * 64;
            for k in scan.ss..=scan.se {
                if coefs[c][at + k] != 0 {
                    w.put(0, 1);
                }
            }
        }
        j += m;
    }
    true
}

fn size(v: i32) -> u32 {
    32 - v.unsigned_abs().leading_zeros()
}

pub fn block(t: &Table, band: &[i16], al: u32, w: &mut Bits) -> bool {
    let mut r = 0u32;
    for &x in band {
        let v = (x as i32) >> al;
        if v == 0 {
            r += 1;
            continue;
        }
        while r >= 16 {
            let Some((code, cl)) = t.code(0xf0) else {
                return false;
            };
            w.put(code, cl);
            r -= 16;
        }
        let s = size(v);
        if s > 10 {
            return false;
        }
        let Some((code, cl)) = t.code(((r << 4) | s) as u8) else {
            return false;
        };
        w.put(code, cl);
        w.put(if v >= 0 { v as u32 } else { (v + (1 << s) - 1) as u32 }, s);
        r = 0;
    }
    true
}

pub fn encodable(t: &Table, band: &[i16], al: u32) -> bool {
    let mut w = Bits::new();
    block(t, band, al, &mut w)
}
