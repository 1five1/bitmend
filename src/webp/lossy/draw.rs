use super::frame::{Frame, Mode};

#[derive(Clone)]
pub struct Canvas {
    pub y: Vec<u8>,
    pub c: [Vec<u8>; 2],
    pub wide: usize,
    pub spill: i32,
}

const BPS: usize = 32;
const SPARE: i32 = 12;

fn twist(a: i32, k: i32) -> i32 {
    (a * k) >> 16
}

fn bend(v: &[i16]) -> [i32; 16] {
    let (one, two) = (20091 + 65536, 35468);
    let mut t = [0i32; 16];
    let half = |p: i32, q: i32, r: i32, s: i32| {
        let (a, b) = (p + r, p - r);
        let (c, d) = (twist(q, two) - twist(s, one), twist(q, one) + twist(s, two));
        [a + d, b + c, b - c, a - d]
    };
    for i in 0..4 {
        let g = half(v[i] as i32, v[4 + i] as i32, v[8 + i] as i32, v[12 + i] as i32);
        t[4 * i..4 * i + 4].copy_from_slice(&g);
    }
    let mut out = [0; 16];
    for i in 0..4 {
        let g = half(t[i] + 4, t[4 + i], t[8 + i], t[12 + i]);
        for k in 0..4 {
            out[4 * i + k] = g[k] >> 3;
        }
    }
    out
}

fn spread(v: &mut [i16; 400]) {
    let mut t = [0i32; 16];
    let s: [i32; 16] = std::array::from_fn(|k| v[384 + k] as i32);
    for i in 0..4 {
        let (a, b, c, d) = (s[i] + s[12 + i], s[4 + i] + s[8 + i], s[4 + i] - s[8 + i], s[i] - s[12 + i]);
        (t[i], t[8 + i], t[4 + i], t[12 + i]) = (a + b, a - b, d + c, d - c);
    }
    for i in 0..4 {
        let r = &t[4 * i..4 * i + 4];
        let (a, b, c, d) = (r[0] + 3 + r[3], r[1] + r[2], r[1] - r[2], r[0] + 3 - r[3]);
        for (k, x) in [a + b, d + c, a - b, d - c].into_iter().enumerate() {
            v[16 * (4 * i + k)] = (x >> 3) as i16;
        }
    }
}

struct Work {
    p: [u8; BPS * 24],
    spill: i32,
}

impl Work {
    fn at(&self, x: isize, y: isize) -> i32 {
        self.p[((y + 1) * BPS as isize + x + 1) as usize] as i32
    }
    fn set(&mut self, x: usize, y: usize, v: u8) {
        self.p[(y + 1) * BPS + x + 1] = v;
    }

    fn plain(&mut self, n: usize, mode: u8, up: bool, side: bool) {
        let m = n as isize;
        match mode {
            0 => {
                let (mut sum, mut count) = (0, 0);
                if up {
                    sum += (0..m).map(|x| self.at(x, -1)).sum::<i32>();
                    count += n as i32;
                }
                if side {
                    sum += (0..m).map(|y| self.at(-1, y)).sum::<i32>();
                    count += n as i32;
                }
                let v = if count == 0 { 128 } else { (sum + count / 2) / count } as u8;
                for y in 0..n {
                    self.p[(y + 1) * BPS + 1..][..n].fill(v);
                }
            }
            1 => {
                let corner = self.at(-1, -1);
                for y in 0..n {
                    let l = self.at(-1, y as isize) - corner;
                    for x in 0..n {
                        let v = (l + self.at(x as isize, -1)).clamp(0, 255) as u8;
                        self.set(x, y, v);
                    }
                }
            }
            2 => {
                for y in 0..n {
                    self.p.copy_within(1..1 + n, (y + 1) * BPS + 1);
                }
            }
            _ => {
                for y in 0..n {
                    let v = self.at(-1, y as isize) as u8;
                    self.p[(y + 1) * BPS + 1..][..n].fill(v);
                }
            }
        }
    }

    fn small(&mut self, bx: usize, by: usize, mode: u8, right: [u8; 4]) {
        let (x0, y0) = (4 * bx as isize, 4 * by as isize);
        let t: [i32; 8] = std::array::from_fn(|k| if k < 4 || bx < 3 && by == 0 || bx < 3 { self.at(x0 + k as isize, y0 - 1) } else { right[k - 4] as i32 });
        let l: [i32; 4] = std::array::from_fn(|k| self.at(x0 - 1, y0 + k as isize));
        let c = self.at(x0 - 1, y0 - 1);
        let two = |a: i32, b: i32| ((a + b + 1) >> 1) as u8;
        let three = |a: i32, b: i32, c: i32| ((a + 2 * b + c + 2) >> 2) as u8;
        let mut o = [[0u8; 4]; 4];
        match mode {
            0 => o = [[((t[..4].iter().sum::<i32>() + l.iter().sum::<i32>() + 4) >> 3) as u8; 4]; 4],
            1 => (0..4).for_each(|y| (0..4).for_each(|x| o[y][x] = (l[y] + t[x] - c).clamp(0, 255) as u8)),
            2 => {
                let r = [three(c, t[0], t[1]), three(t[0], t[1], t[2]), three(t[1], t[2], t[3]), three(t[2], t[3], t[4])];
                o = [r; 4];
            }
            3 => o = [[three(c, l[0], l[1]); 4], [three(l[0], l[1], l[2]); 4], [three(l[1], l[2], l[3]); 4], [three(l[2], l[3], l[3]); 4]],
            4 => (0..4).for_each(|y| (0..4).for_each(|x| { let k = x + y; o[y][x] = three(t[k], t[k + 1], t[(k + 2).min(7)]) })),
            5 => {
                let e = [l[3], l[2], l[1], l[0], c, t[0], t[1], t[2], t[3]];
                (0..4).for_each(|y| (0..4).for_each(|x| { let k = 3 + x - y; o[y][x] = three(e[k], e[k + 1], e[k + 2]) }));
            }
            6 => {
                let e = [l[2], l[1], l[0], c, t[0], t[1], t[2], t[3]];
                for x in 0..4 {
                    o[0][x] = two(e[3 + x], e[4 + x]);
                    o[1][x] = three(e[2 + x], e[3 + x], e[4 + x]);
                }
                (o[2][0], o[3][0]) = (three(e[1], e[2], e[3]), three(e[0], e[1], e[2]));
                for x in 1..4 {
                    (o[2][x], o[3][x]) = (o[0][x - 1], o[1][x - 1]);
                }
            }
            7 => {
                for x in 0..4 {
                    o[0][x] = two(t[x], t[x + 1]);
                    o[1][x] = three(t[x], t[x + 1], t[x + 2]);
                }
                for x in 0..3 {
                    (o[2][x], o[3][x]) = (o[0][x + 1], o[1][x + 1]);
                }
                (o[2][3], o[3][3]) = (three(t[4], t[5], t[6]), three(t[5], t[6], t[7]));
            }
            8 => {
                let e = [l[3], l[2], l[1], l[0], c, t[0], t[1], t[2]];
                for y in 0..4 {
                    o[y][0] = two(e[3 - y], e[4 - y]);
                    o[y][1] = three(e[3 - y], e[4 - y], e[5 - y]);
                }
                (o[0][2], o[0][3]) = (three(e[4], e[5], e[6]), three(e[5], e[6], e[7]));
                for y in 1..4 {
                    (o[y][2], o[y][3]) = (o[y - 1][0], o[y - 1][1]);
                }
            }
            _ => {
                let e = [l[0], l[1], l[2], l[3], l[3], l[3], l[3], l[3]];
                for y in 0..4 {
                    for x in 0..4 {
                        let k = 2 * y + x;
                        o[y][x] = if k > 5 { l[3] as u8 } else if k % 2 == 0 { two(e[k / 2], e[k / 2 + 1]) } else { three(e[k / 2], e[k / 2 + 1], e[k / 2 + 2]) };
                    }
                }
            }
        }
        for (y, r) in o.iter().enumerate() {
            let at = (by * 4 + y + 1) * BPS + bx * 4 + 1;
            self.p[at..at + 4].copy_from_slice(r);
        }
    }

    fn add(&mut self, x0: usize, y0: usize, v: &[i16]) {
        if v.iter().all(|&c| c == 0) {
            return;
        }
        let d = bend(v);
        for y in 0..4 {
            for x in 0..4 {
                let p = &mut self.p[(y0 + y + 1) * BPS + x0 + x + 1];
                let v = *p as i32 + d[4 * y + x];
                self.spill += (v - 255 - SPARE).max(-v - SPARE).max(0);
                *p = v.clamp(0, 255) as u8;
            }
        }
    }

    fn frame(&mut self, from: &[u8], wide: usize, n: usize, x: usize, y: usize) {
        if y == 0 {
            self.p[..n + 6].fill(127);
        } else {
            let row = (y * n - 1) * wide + x * n;
            self.p[1..1 + n].copy_from_slice(&from[row..row + n]);
            self.p[0] = if x == 0 { 129 } else { from[row - 1] };
        }
        for k in 0..n {
            self.p[(k + 1) * BPS] = if x == 0 { 129 } else { from[(y * n + k) * wide + x * n - 1] };
        }
    }
}

impl Canvas {
    pub fn new(f: &Frame) -> Canvas {
        let wide = f.cols * 16;
        Canvas { y: vec![0; wide * f.rows * 16], c: [vec![0; wide * f.rows * 4], vec![0; wide * f.rows * 4]], wide, spill: 0 }
    }

    pub fn block(&mut self, m: &Mode, x: usize, y: usize, v: &mut [i16; 400]) {
        if !m.split && v[384..].iter().any(|&c| c != 0) {
            spread(v);
        }
        let mut w = Work { p: [0; BPS * 24], spill: 0 };
        w.frame(&self.y, self.wide, 16, x, y);
        if m.split {
            let right = if y == 0 {
                [127; 4]
            } else if (x + 1) * 16 < self.wide {
                let at = (y * 16 - 1) * self.wide + x * 16 + 16;
                std::array::from_fn(|k| self.y[at + k])
            } else {
                [self.y[(y * 16 - 1) * self.wide + x * 16 + 15]; 4]
            };
            for k in 0..16 {
                w.small(k % 4, k / 4, m.small[k], right);
                w.add(k % 4 * 4, k / 4 * 4, &v[16 * k..16 * k + 16]);
            }
        } else {
            w.plain(16, m.luma, y > 0, x > 0);
            for k in 0..16 {
                w.add(k % 4 * 4, k / 4 * 4, &v[16 * k..16 * k + 16]);
            }
        }
        for k in 0..16 {
            let at = (y * 16 + k) * self.wide + x * 16;
            self.y[at..at + 16].copy_from_slice(&w.p[(k + 1) * BPS + 1..][..16]);
        }
        let half = self.wide / 2;
        for (c, plane) in self.c.iter_mut().enumerate() {
            w.frame(plane, half, 8, x, y);
            w.plain(8, m.chroma, y > 0, x > 0);
            for k in 0..4 {
                w.add(k % 2 * 4, k / 2 * 4, &v[256 + 64 * c + 16 * k..][..16]);
            }
            for k in 0..8 {
                let at = (y * 8 + k) * half + x * 8;
                plane[at..at + 8].copy_from_slice(&w.p[(k + 1) * BPS + 1..][..8]);
            }
        }
        self.spill = w.spill;
    }

    pub fn copy(&mut self, from: Option<&Canvas>, first: usize, count: usize) {
        let Some(o) = from else { return };
        let cols = self.wide / 16;
        for k in first..first + count {
            let (x, y) = (k % cols, k / cols);
            for (p, q, n) in [(&mut self.y, &o.y, 16)].into_iter().chain(self.c.iter_mut().zip(&o.c).map(|(p, q)| (p, q, 8))) {
                let wide = cols * n;
                for r in 0..n {
                    let at = (y * n + r) * wide + x * n;
                    if at + n <= p.len() {
                        p[at..at + n].copy_from_slice(&q[at..at + n]);
                    }
                }
            }
        }
    }

    pub fn tear(&self, x: usize, y: usize) -> f32 {
        let mut sum = 0i32;
        let mut edge = |p: &[u8], wide: usize, n: usize| {
            let (x0, y0) = (x * n, y * n);
            let a = |x: usize, y: usize| p[y * wide + x] as i32;
            if x > 0 {
                sum += (0..n).map(|k| ((a(x0, y0 + k) - a(x0 - 1, y0 + k)).abs() - (a(x0 - 1, y0 + k) - a(x0 - 2, y0 + k)).abs().min((a(x0 + 1, y0 + k) - a(x0, y0 + k)).abs())).max(0)).sum::<i32>();
            }
            if y > 0 {
                sum += (0..n).map(|k| ((a(x0 + k, y0) - a(x0 + k, y0 - 1)).abs() - (a(x0 + k, y0 - 1) - a(x0 + k, y0 - 2)).abs().min((a(x0 + k, y0 + 1) - a(x0 + k, y0)).abs())).max(0)).sum::<i32>();
            }
        };
        edge(&self.y, self.wide, 16);
        edge(&self.c[0], self.wide / 2, 8);
        edge(&self.c[1], self.wide / 2, 8);
        let p = &self.y;
        let mut busy = 0i32;
        for r in 0..15 {
            let at = (y * 16 + r) * self.wide + x * 16;
            busy += (0..15).map(|c| (p[at + c] as i32 - p[at + c + 1] as i32).abs() + (p[at + c] as i32 - p[at + c + self.wide] as i32).abs()).sum::<i32>();
        }
        sum as f32 * 8. / (8. + busy as f32 / 56.) + self.spill as f32 / 4.
    }
}
