use super::decode::Coefs;
use super::fit::{basis, pixels};
use super::layout::Frame;

fn median(v: &mut [f32]) -> f32 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

pub fn fill(frame: &Frame, coefs: &Coefs, unknown: &[Vec<bool>]) -> Vec<Vec<i32>> {
    let m = basis();
    let mut out = Vec::with_capacity(frame.comps.len());
    for (c, comp) in frame.comps.iter().enumerate() {
        let n = comp.stride * comp.rows;
        let mut dc: Vec<i32> = (0..n).map(|b| coefs[c][b * 64] as i32).collect();
        let marks = &unknown[c];
        if !marks.iter().any(|&u| u) {
            out.push(dc);
            continue;
        }
        let qt = frame.qt.get(c).copied().unwrap_or([1; 64]);
        let q0 = qt[0].max(1) as f32;
        let mut done = vec![false; n];
        let px = |dc: &[i32], b: usize, with: bool| {
            let mut blk = [0i16; 64];
            blk.copy_from_slice(&coefs[c][b * 64..b * 64 + 64]);
            blk[0] = if with { dc[b].clamp(-32768, 32767) as i16 } else { 0 };
            pixels(&blk, &qt, &m)
        };
        let lim = (1024.0 / q0).ceil() as i32 + 1;
        for by in 0..comp.rows {
            for bx in 0..comp.stride {
                let b = by * comp.stride + bx;
                if !marks[b] {
                    continue;
                }
                let me = px(&dc, b, false);
                let mut want: Vec<f32> = Vec::with_capacity(32);
                let usable = |nb: usize, done: &[bool]| !marks[nb] || done[nb];
                if bx > 0 && usable(b - 1, &done) {
                    let a = px(&dc, b - 1, true);
                    for i in 0..8 {
                        let r = a[i * 8 + 6] - 3.0 * a[i * 8 + 7] + 3.0 * me[i * 8] - me[i * 8 + 1];
                        want.push(-r / 2.0);
                    }
                }
                if by > 0 && usable(b - comp.stride, &done) {
                    let a = px(&dc, b - comp.stride, true);
                    for i in 0..8 {
                        let r = a[48 + i] - 3.0 * a[56 + i] + 3.0 * me[i] - me[8 + i];
                        want.push(-r / 2.0);
                    }
                }
                if bx + 1 < comp.stride && !marks[b + 1] {
                    let a = px(&dc, b + 1, true);
                    for i in 0..8 {
                        let r = me[i * 8 + 6] - 3.0 * me[i * 8 + 7] + 3.0 * a[i * 8] - a[i * 8 + 1];
                        want.push(r / 2.0);
                    }
                }
                if by + 1 < comp.rows && !marks[b + comp.stride] {
                    let a = px(&dc, b + comp.stride, true);
                    for i in 0..8 {
                        let r = me[48 + i] - 3.0 * me[56 + i] + 3.0 * a[i] - a[8 + i];
                        want.push(r / 2.0);
                    }
                }
                let v = if want.is_empty() { 0.0 } else { median(&mut want) };
                dc[b] = ((8.0 * v / q0).round() as i32).clamp(-lim, lim);
                done[b] = true;
            }
        }
        out.push(dc);
    }
    out
}
