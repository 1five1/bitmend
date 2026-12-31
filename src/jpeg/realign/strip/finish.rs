use super::{blur, differ, mix, share, Band, Colour, Picture};

type Step = Option<(Colour, f32)>;

fn steps(picture: &Picture, band: &Band, top: bool) -> Vec<Step> {
    let n = band.wide();
    let row = |x: usize, first: isize| -> Option<Colour> {
        let mut sum = [0f32; 3];
        for y in first..first + 3 {
            if y < 0 || y >= picture.high as isize {
                return None;
            }
            let here = picture.pixels[y as usize * picture.wide + band.from + x];
            sum.iter_mut().zip(here).for_each(|(s, p)| *s += p / 3.);
        }
        Some(sum)
    };
    let edge = |x: usize| if top { band.top[x] as isize } else { band.end[x] as isize };
    let real: Vec<Option<Colour>> = (0..n).map(|x| row(x, if top { edge(x) - 3 } else { edge(x) })).collect();
    let made: Vec<Option<Colour>> = (0..n).map(|x| row(x, if top { edge(x) } else { edge(x) - 3 })).collect();
    let one = |x: usize| -> Step {
        let (real_here, made_here) = (real[x]?, made[x]?);
        let mut sum = [0f32; 3];
        let mut total = 0.;
        for u in x.saturating_sub(9)..(x + 10).min(n) {
            let (Some(r), Some(m)) = (real[u], made[u]) else { continue };
            if edge(u) != edge(x) {
                continue;
            }
            let alike = (-(differ(r, real_here) + differ(m, made_here)) / 26.).exp();
            let weight = alike * (-((u as f32 - x as f32) / 6.).powi(2)).exp();
            total += weight;
            (0..3).for_each(|c| sum[c] += weight * (r[c] - m[c]));
        }
        let step = sum.map(|s| s / total);
        let size = step[0].abs() + 0.6 * (step[1].abs() + step[2].abs());
        Some((step, (-(size / 42.).powi(2)).exp()))
    };
    (0..n).map(one).collect()
}

pub(super) fn blend(picture: &mut Picture, band: &Band) {
    let n = band.wide();
    let (first, last) = band.rows();
    let tall = last - first;
    let (above, below) = (steps(picture, band, true), steps(picture, band, false));
    let hole: Vec<bool> = (0..n * tall).map(|i| (band.top[i % n]..band.end[i % n]).contains(&(first + i / n))).collect();
    let look: Vec<Colour> = (0..n * tall).map(|i| picture.pixels[(first + i / n) * picture.wide + band.from + i % n]).collect();
    let link = |i: usize, j: usize| {
        if hole[i] && hole[j] {
            0.015 + (-differ(look[i], look[j]) / 13.).exp()
        } else {
            0.
        }
    };
    let right: Vec<f32> = (0..n * tall).map(|i| if i % n + 1 < n { link(i, i + 1) } else { 0. }).collect();
    let down: Vec<f32> = (0..n * tall).map(|i| if i + n < n * tall { link(i, i + n) } else { 0. }).collect();
    let mut change = vec![[0f32; 3]; n * tall];
    for (x, y) in band.spots() {
        let t = ((y - band.top[x]) as f32 + 0.5) / (band.end[x] - band.top[x]) as f32;
        let (up, a) = above[x].unwrap_or(([0.; 3], 0.));
        let (low, b) = below[x].unwrap_or(([0.; 3], 0.));
        change[(y - first) * n + x] = std::array::from_fn(|c| up[c] * a * (1. - t).powi(2) + low[c] * b * t * t);
    }
    let each = n.div_ceil(8).max(32);
    let columns = |k: usize| (k * each, ((k + 1) * each).min(n));
    for round in 0..(tall / 2).clamp(24, 56) {
        for part in 0..2 {
            let done = share((0..n.div_ceil(each)).filter(|k| k % 2 == part).collect(), |k: usize| {
                let (from, to) = columns(k);
                let wide = to - from;
                let mut out: Vec<Colour> = (0..tall).flat_map(|y| &change[y * n + from..y * n + to]).copied().collect();
                for u in 0..wide * tall {
                    let u = if round % 2 == 0 { u } else { wide * tall - 1 - u };
                    let (at, y) = (u % wide, u / wide);
                    let x = from + at;
                    let i = y * n + x;
                    if !hole[i] {
                        continue;
                    }
                    let mut sum = [0f32; 3];
                    let mut total = 0.004;
                    let mut add = |weight: f32, v: Colour| {
                        total += weight;
                        sum.iter_mut().zip(v).for_each(|(s, v)| *s += weight * v);
                    };
                    if x > 0 && right[i - 1] > 0. {
                        add(right[i - 1], if at > 0 { out[u - 1] } else { change[i - 1] });
                    }
                    if right[i] > 0. {
                        add(right[i], if at + 1 < wide { out[u + 1] } else { change[i + 1] });
                    }
                    if y > 0 && down[i - n] > 0. {
                        add(down[i - n], out[u - wide]);
                    }
                    if down[i] > 0. {
                        add(down[i], out[u + wide]);
                    }
                    if let Some((step, weight)) = above[x].filter(|_| first + y == band.top[x]) {
                        add(weight, step);
                    }
                    if let Some((step, weight)) = below[x].filter(|_| first + y + 1 == band.end[x]) {
                        add(weight, step);
                    }
                    (0..3).for_each(|c| out[u][c] += 1.7 * (sum[c] / total - out[u][c]));
                }
                (k, out)
            });
            for (k, out) in done {
                let (from, to) = columns(k);
                for (y, row) in out.chunks(to - from).enumerate() {
                    change[y * n + from..y * n + to].copy_from_slice(row);
                }
            }
        }
    }
    for (x, y) in band.spots() {
        let change = change[(y - first) * n + x];
        let pixel = &mut picture.pixels[y * picture.wide + band.from + x];
        pixel.iter_mut().zip(change).for_each(|(p, c)| *p += c.clamp(-70., 70.));
    }
}

fn calm(detail: &[f32], known: &[bool], wide: usize) -> Vec<f32> {
    const SIZE: usize = 96;
    let high = detail.len() / wide;
    let blocks: Vec<f32> = (0..wide.div_ceil(SIZE))
        .map(|k| {
            let columns = k * SIZE..((k + 1) * SIZE).min(wide);
            let spots = (0..high).step_by(2).flat_map(|y| columns.clone().step_by(2).map(move |x| y * wide + x));
            let mut v: Vec<f32> = spots.filter(|&i| known[i]).map(|i| detail[i].abs()).collect();
            if v.is_empty() {
                return 0.;
            }
            let part = v.len() * 2 / 5;
            *v.select_nth_unstable_by(part, f32::total_cmp).1
        })
        .collect();
    let between = |x: usize| {
        let f = (x as f32 / SIZE as f32 - 0.5).clamp(0., (blocks.len() - 1) as f32);
        let (i, j) = (f as usize, (f as usize + 1).min(blocks.len() - 1));
        blocks[i] + (blocks[j] - blocks[i]) * (f - i as f32)
    };
    (0..wide).map(between).collect()
}

fn detail(picture: &Picture, from: usize, to: usize) -> [Vec<f32>; 3] {
    let (wide, high) = (picture.wide, to - from);
    let mut planes = share((0..3).collect(), |c: usize| -> Vec<f32> {
        let plane: Vec<f32> = picture.pixels[from * wide..to * wide].iter().map(|p| p[c]).collect();
        plane.iter().zip(blur(&plane, wide, high, 2)).map(|(x, y)| x - y).collect()
    });
    let known: Vec<bool> = picture.hole[from * wide..to * wide].iter().map(|h| !h).collect();
    let calm = calm(&planes[0], &known, wide);
    let size: Vec<f32> = planes[0].iter().zip(&known).map(|(d, &k)| if k { d.abs().sqrt().sqrt() } else { 0. }).collect();
    let count: Vec<f32> = known.iter().map(|&k| if k { 1. } else { 0. }).collect();
    let mean = share(vec![size, count], |v: Vec<f32>| blur(&v, wide, high, 9));
    for (c, plane) in planes.iter_mut().enumerate() {
        for (i, d) in plane.iter_mut().enumerate() {
            let most = (3.2 * (mean[0][i] / mean[1][i].max(1e-3)).powi(4)).min(4.5 * calm[i % wide]) + 0.3;
            let most = if c > 0 { most * 0.6 } else { most };
            *d = d.clamp(-most, most);
        }
    }
    std::array::from_fn(|c| std::mem::take(&mut planes[c]))
}

pub(super) fn grain(picture: &mut Picture, band: &Band, strength: f32) {
    let wide = picture.wide;
    let (first, last) = band.rows();
    let reach = last - first + 16;
    let (from, to) = (first.saturating_sub(reach), (last + reach).min(picture.high));
    let high = to - from;
    let detail = detail(picture, from, to);
    let energy = share(vec![false, true], |inside: bool| -> Vec<f32> {
        let part = |i: usize| picture.hole[from * wide + i] == inside;
        let sum: Vec<f32> = detail[0].iter().enumerate().map(|(i, d)| if part(i) { d * d } else { 0. }).collect();
        let count: Vec<f32> = (0..wide * high).map(|i| if part(i) { 1. } else { 0. }).collect();
        let (sum, count) = (blur(&sum, wide, high, 7), blur(&count, wide, high, 7));
        sum.iter().zip(&count).map(|(s, n)| if *n > 1e-3 { s / n } else { 0. }).collect()
    });
    for (x, y) in band.spots() {
        let (top, end) = (band.top[x], band.end[x]);
        let column = band.from + x;
        let look = |up: bool| -> Option<(f32, Colour)> {
            let (away, room) = if up { (y - top, top - from) } else { (end - 1 - y, to - end) };
            if room < 8 {
                return None;
            }
            let period = room.min(end - top + 12);
            let back = period - 1 - away % period;
            let turn = (away / period) as f32;
            let (row, shift) = if up { (top - 1 - back, 43. + 29. * turn) } else { (end + back, -37. - 31. * turn) };
            let right = (wide - 1) as f32;
            let there = (column as f32 + shift).abs();
            let there = if there > right { 2. * right - there } else { there }.clamp(0., right) as usize;
            let i = (row - from) * wide + there;
            let edge = if up { top - 1 } else { end };
            let want = energy[0][(edge.clamp(from, to - 1) - from) * wide + column];
            Some((want, [detail[0][i], detail[1][i], detail[2][i]]))
        };
        let (want, texture) = match (look(true), look(false)) {
            (Some(a), Some(b)) => {
                let t = ((y - top) as f32 + 0.5) / (end - top) as f32;
                let part = ((t - 0.5) * 4. + 0.5).clamp(0., 1.);
                let norm = ((1. - part) * (1. - part) + part * part).sqrt();
                (a.0 + (b.0 - a.0) * t, mix(a.1, b.1, part).map(|v| v / norm))
            }
            (Some(one), None) | (None, Some(one)) => one,
            _ => continue,
        };
        let have = energy[1][(y - from) * wide + column];
        let lack = ((want - have).max(0.) / want.max(0.5)).sqrt().min(1.) * strength;
        picture.pixels[y * wide + column].iter_mut().zip(texture).for_each(|(p, t)| *p += t * lack);
    }
}
