use super::fit::{basis, NATURAL};
use super::layout::Frame;

pub fn low(frame: &Frame, c: usize, dc: &[i32], at: usize) -> [f32; 6] {
    let comp = &frame.comps[c];
    let q0 = frame.qt.get(c).map_or(1, |q| q[0].max(1)) as f32;
    let (bx, by) = ((at % comp.stride) as isize, (at / comp.stride) as isize);
    let mean = |dx: isize, dy: isize| -> Option<f32> {
        let (x, y) = (bx + dx, by + dy);
        if x < 0 || y < 0 || x >= comp.bw as isize || y >= comp.bh as isize {
            return None;
        }
        Some(dc[y as usize * comp.stride + x as usize] as f32 * q0 / 8.0)
    };
    let m0 = mean(0, 0).unwrap_or(0.0);
    let get = |dx, dy| mean(dx, dy).unwrap_or(m0);
    let (l, r, u, d) = (get(-1, 0), get(1, 0), get(0, -1), get(0, 1));
    let sx = (r - l) / 2.0;
    let cx = (r + l - 2.0 * m0) / 2.0;
    let sy = (d - u) / 2.0;
    let cy = (d + u - 2.0 * m0) / 2.0;
    let g = (get(1, 1) - get(-1, 1) - get(1, -1) + get(-1, -1)) / 4.0;
    let m = basis();
    let mut out = [0f32; 6];
    for (k, o) in out.iter_mut().enumerate().skip(1) {
        let nat = NATURAL[k];
        let (fv, fu) = (nat / 8, nat % 8);
        let mut s = 0f32;
        for y in 0..8 {
            let v = (y as f32 + 0.5) / 8.0 - 0.5;
            for x in 0..8 {
                let u = (x as f32 + 0.5) / 8.0 - 0.5;
                let f = sx * u + sy * v + cx * u * u + cy * v * v + g * u * v;
                s += f * m[y][fv] * m[x][fu];
            }
        }
        *o = s;
    }
    out
}
