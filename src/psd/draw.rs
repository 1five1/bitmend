use super::rows::{pack, unpack};
use super::{Layer, Psd};
use crate::sums::opened;

pub fn plane(d: &[u8], h: usize, w: usize, p: &Psd) -> Option<Vec<u8>> {
    if p.depth != 8 || h.checked_mul(w).is_none_or(|n| n > 1 << 27) {
        return None;
    }
    let body = d.get(2..)?;
    match u16::from_be_bytes([d[0], d[1]]) {
        0 => body.get(..h * w).map(<[u8]>::to_vec),
        1 => {
            let wide = if p.big { 4 } else { 2 };
            let mut at = h * wide;
            let mut out = Vec::with_capacity(h * w);
            for k in 0..h {
                let n = body.get(k * wide..(k + 1) * wide)?.iter().fold(0, |v, &b| v << 8 | b as usize);
                unpack(body.get(at..at + n)?, w, Some(&mut out))?;
                at += n;
            }
            Some(out)
        }
        s @ (2 | 3) => {
            let mut out = opened(body, h * w).0;
            out.resize(h * w, 0);
            if s == 3 {
                for line in out.chunks_exact_mut(w.max(1)) {
                    for x in 1..w {
                        line[x] = line[x].wrapping_add(line[x - 1]);
                    }
                }
            }
            Some(out)
        }
        _ => None,
    }
}

fn paint(l: &Layer, planes: &[Option<Vec<u8>>], p: &Psd, colours: usize, all: &mut [Vec<u8>], seen: &mut [u8]) {
    let find = |id: i16| l.chans.iter().position(|c| c.id == id).and_then(|k| planes[k].as_ref());
    let (h, w) = l.size(0);
    let alpha = find(-1);
    let mask = find(-2).map(|m| (m, l.size(-2)));
    for y in 0..h {
        let ty = l.rect[0] as i64 + y as i64;
        if ty < 0 || ty >= p.h as i64 {
            continue;
        }
        for x in 0..w {
            let tx = l.rect[1] as i64 + x as i64;
            if tx < 0 || tx >= p.w as i64 {
                continue;
            }
            let mut a = alpha.map_or(255, |a| a[y * w + x] as u32) * l.opacity as u32 / 255;
            if let Some((m, (mh, mw))) = mask {
                let (my, mx) = (ty - l.mask[0] as i64, tx - l.mask[1] as i64);
                let inside = my >= 0 && mx >= 0 && my < mh as i64 && mx < mw as i64;
                a = if inside { a * m[my as usize * mw + mx as usize] as u32 / 255 } else { 0 };
            }
            if a == 0 {
                continue;
            }
            let at = ty as usize * p.w + tx as usize;
            for (c, out) in all.iter_mut().enumerate().take(colours) {
                let v = find(c as i16).map_or(0, |v| v[y * w + x]) as u32;
                out[at] = ((v * a + out[at] as u32 * (255 - a) + 127) / 255) as u8;
            }
            seen[at] = (a + seen[at] as u32 * (255 - a) / 255) as u8;
        }
    }
}

pub fn flat(p: &Psd, layers: &[Vec<Option<Vec<u8>>>]) -> Vec<Vec<u8>> {
    let colours = match p.mode { 3 | 7 | 9 => 3, 4 => 4, _ => 1 }.min(p.ch);
    let mut all = vec![vec![255u8; p.h * p.w]; colours];
    let mut seen = vec![0u8; p.h * p.w];
    for (l, planes) in p.layers.iter().zip(layers).filter(|l| !l.0.hidden) {
        paint(l, planes, p, colours, &mut all, &mut seen);
    }
    all.resize(p.ch, seen);
    all.iter().flat_map(|c| c.chunks_exact(p.w).map(pack)).collect()
}
