mod lzw;

use crate::mend::{Mended, Verdict};
use std::ops::Range;

const SIGNATURES: [&[u8; 6]; 2] = [b"GIF87a", b"GIF89a"];
const PIXELS: usize = 32 << 20;

fn answer(verdict: Verdict, output: Option<Vec<u8>>, note: &str) -> Mended {
    Mended { detail: Default::default(),
        kind: "gif",
        verdict,
        output,
        note: note.into(),
    }
}

fn distance(data: &[u8], sig: &[u8; 6]) -> usize {
    data.iter().zip(sig).filter(|(a, b)| a != b).count()
}

pub(crate) fn recognizes(d: &[u8]) -> bool {
    d.len() >= 6 && SIGNATURES.iter().any(|s| distance(d, s) <= 1)
}

fn word(d: &[u8], i: usize) -> usize {
    u16::from_le_bytes([d[i], d[i + 1]]) as usize
}

fn palette(flags: u8) -> usize {
    if flags & 128 == 0 {
        0
    } else {
        6 << (flags & 7)
    }
}

struct Frame {
    at: usize,
    colors: Range<usize>,
    start: usize,
    stop: usize,
    width: usize,
    height: usize,
    done: bool,
    exact: bool,
    fine: bool,
}

impl Frame {
    fn size(&self) -> usize {
        self.width * self.height
    }
    fn bytes(&self, d: &[u8]) -> Vec<u8> {
        let mut bytes = vec![];
        let mut p = self.start;
        while p < self.stop.min(d.len()) {
            let n = d[p] as usize;
            p += 1;
            let end = (p + n).min(self.stop).min(d.len());
            bytes.extend_from_slice(&d[p..end]);
            p = end;
        }
        bytes
    }
    fn raw(&self, d: &[u8], mut byte: usize) -> Option<usize> {
        let mut p = self.start;
        while p < self.stop {
            let n = d[p] as usize;
            if byte < n {
                return Some(p + 1 + byte);
            }
            byte -= n;
            p += 1 + n;
        }
        None
    }
}

#[derive(Default)]
struct Walk {
    frames: Vec<Frame>,
    markers: Vec<usize>,
    sizes: Vec<usize>,
    trailer: Option<usize>,
    boundary: bool,
    cut: bool,
    limited: bool,
}

impl Walk {
    fn exact(&self) -> bool {
        self.trailer.is_some() && !self.frames.is_empty() && self.frames.iter().all(|f| f.exact)
    }
    fn fine(&self) -> bool {
        self.boundary && !self.frames.is_empty() && self.frames.iter().all(|f| f.fine)
    }
}

fn walk(d: &[u8]) -> Walk {
    let mut w = Walk::default();
    if d.len() < 13 {
        return w;
    }
    let global = 13..13 + palette(d[10]);
    let mut p = global.end;
    loop {
        if p >= d.len() {
            w.boundary = p == d.len();
            w.cut = true;
            return w;
        }
        if w.sizes.len() + w.markers.len() > 1_000_000 || w.frames.len() >= 100_000 {
            w.limited = true;
            return w;
        }
        let at = p;
        w.markers.push(p);
        let mut image = None;
        match d[p] {
            0x3b => {
                w.trailer = Some(p);
                w.boundary = true;
                return w;
            }
            0x21 => {
                p += 2;
                if p > d.len() {
                    w.cut = true;
                    return w;
                }
            }
            0x2c => {
                if d.len() - p < 11 {
                    w.cut = true;
                    return w;
                }
                let width = word(d, p + 5);
                let height = word(d, p + 7);
                if width == 0 || height == 0 {
                    return w;
                }
                let local = palette(d[p + 9]);
                p += 10;
                let colors = if local == 0 {
                    global.clone()
                } else {
                    p..p + local
                };
                p += local;
                if p >= d.len() {
                    w.cut = true;
                    return w;
                }
                if !(1..=8).contains(&d[p]) {
                    return w;
                }
                p += 1;
                image = Some(Frame {
                    at,
                    colors,
                    start: p,
                    stop: p,
                    width,
                    height,
                    done: false,
                    exact: false,
                    fine: false,
                });
            }
            0 => {
                p += 1;
                continue;
            }
            _ => return w,
        }
        let done = loop {
            let Some(&n) = d.get(p) else { break false };
            if w.sizes.len() >= 1_000_000 {
                w.limited = true;
                return w;
            }
            w.sizes.push(p);
            p += 1;
            if n == 0 {
                break true;
            }
            if n as usize > d.len() - p {
                p = d.len();
                break false;
            }
            p += n as usize;
        };
        if let Some(mut f) = image {
            f.stop = p;
            f.done = done;
            let result = lzw::decode(&f.bytes(d), d[f.start - 1].max(2), f.size(), false);
            f.exact = done && result.end && result.count == f.size();
            f.fine = done
                && (f.exact
                    || ((result.exhausted || result.end || result.count == f.size())
                        && result.count > 0
                        && result.count <= f.size()
                        && f.size() - result.count <= 4));
            w.frames.push(f);
        }
        if !done {
            w.cut = true;
            return w;
        }
    }
}

fn structural(d: &[u8], w: &Walk) -> Result<Option<Vec<u8>>, ()> {
    if d.is_empty() || d.len() > 64 << 20 {
        return Err(());
    }
    let last = d.len() - 1;
    if d[last] != 0x3b && w.markers.last() != Some(&last) {
        return Ok(None);
    }
    let mut scratch = d.to_vec();
    let mut found = None;
    let mut budget = 256_000_000usize;
    let mut check = |p: usize, value: u8, insert: bool| -> Result<(), ()> {
        if !insert && d[p] == value {
            return Ok(());
        }
        budget = budget.checked_sub(d.len()).ok_or(())?;
        if insert {
            scratch.insert(p, value)
        } else {
            scratch[p] = value
        }
        let trial = walk(&scratch);
        if trial.exact() && trial.trailer == Some(scratch.len() - 1) {
            if found.as_ref().is_some_and(|old| old != &scratch) {
                return Err(());
            }
            found = Some(scratch.clone());
        }
        if insert {
            scratch.remove(p);
        } else {
            scratch[p] = d[p]
        }
        Ok(())
    };
    if w.markers.last() == Some(&last) && !matches!(d[last], 0x21 | 0x2c) {
        check(last, 0x3b, false)?
    }
    if d[last] != 0x3b {
        return Ok(found);
    }
    let mut lands = vec![false; d.len() + 1];
    for p in (0..last).rev() {
        let n = d[p] as usize;
        lands[p] = if n == 0 {
            matches!(d[p + 1], 0x21 | 0x2c | 0x3b)
        } else {
            lands.get(p + 1 + n).copied().unwrap_or(false)
        };
    }
    for &p in w.markers.iter().rev() {
        for v in [0x21, 0x2c] {
            if v == 0x21 && !matches!(d.get(p + 1), Some(0xf9 | 0xff | 1 | 0xfe)) {
                continue;
            }
            check(p, v, false)?;
        }
    }
    for &p in w.sizes.iter().rev() {
        if matches!(d[p], 0x21 | 0x2c | 0x3b) {
            check(p, 0, true)?
        }
        if matches!(d.get(p + 1), Some(0x21 | 0x2c | 0x3b)) {
            check(p, 0, false)?
        }
        for n in 1..=255.min(last - p) {
            if n != d[p] as usize && lands[p + 1 + n] {
                check(p, n as u8, false)?
            }
        }
    }
    Ok(found)
}

fn visual(d: &[u8], f: &Frame, bytes: &[u8]) -> Option<Vec<[u8; 3]>> {
    if f.size() > PIXELS / 4 {
        return None;
    }
    let r = lzw::decode(bytes, d[f.start - 1].max(2), f.size(), true);
    if r.pixels.len() != f.size() {
        return None;
    }
    let table = &d[f.colors.clone()];
    let mut out = vec![[0; 3]; f.size()];
    let mut src = r.pixels.into_iter();
    for y in rows(d, f) {
        for px in &mut out[y * f.width..(y + 1) * f.width] {
            let k = src.next()? as usize * 3;
            px.copy_from_slice(table.get(k..k + 3)?);
        }
    }
    Some(out)
}

fn rows(d: &[u8], f: &Frame) -> Vec<usize> {
    let passes: &[(usize, usize)] = if d[f.at + 9] & 64 != 0 {
        &[(0, 8), (4, 8), (2, 4), (1, 2)]
    } else {
        &[(0, 1)]
    };
    passes
        .iter()
        .flat_map(|&(start, step)| (start..f.height).step_by(step))
        .collect()
}

type Color = [u8; 3];

fn difference(a: Color, b: Color) -> u64 {
    a.iter()
        .zip(b)
        .map(|(&x, y)| u64::from(x.abs_diff(y)))
        .sum()
}

fn normal(mut reference: Vec<u64>, suffix: &[u64]) -> bool {
    if reference.len() < 4 || suffix.is_empty() {
        return false;
    }
    reference.sort_unstable();
    let q = |n| reference[reference.len() * n / 4];
    let upper = q(3) + 2 * (q(3) - q(1)) + 3;
    let peak = reference[reference.len() - 1].max(upper);
    suffix.iter().all(|&x| x <= peak + 3)
        && suffix.iter().sum::<u64>() <= upper * suffix.len() as u64
}

fn fits_frame(
    f: &Frame,
    order: &[usize],
    px: &[Color],
    prior: &[Vec<Color>],
    region: (usize, usize),
) -> bool {
    let (start, end) = region;
    if start >= px.len() {
        return false;
    }
    let w = f.width;
    let first = start / w;
    let mut position = vec![0; f.height];
    for (i, &y) in order.iter().enumerate() {
        position[y] = i
    }
    for old in std::iter::once(None).chain(prior.iter().map(Some)) {
        let mut reference = vec![];
        let mut suffix = vec![];
        for (i, &y) in order.iter().enumerate() {
            if old.is_none() && y == 0 {
                continue;
            }
            let left = if i == first { start % w } else { 0 };
            let mut total = 0;
            for x in left..w {
                let p = y * w + x;
                let near = match old {
                    Some(b) => b[p],
                    None => px[p - w],
                };
                total += difference(px[p], near);
            }
            let average = total / (w - left) as u64;
            if i >= first {
                suffix.push(average)
            } else if old.is_some() || position[y - 1] < first {
                reference.push(average)
            }
        }
        if !normal(reference, &suffix) {
            return false;
        }
    }
    let mut disagreement = 0;
    let stop = end.max(start + 1).min(px.len());
    for i in start..stop {
        let (x, y) = (i % w, order[i / w]);
        let p = y * w + x;
        let supported = (x > 0 && px[p - 1] == px[p])
            || (x + 1 < w && px[p + 1] == px[p])
            || (y > 0 && px[p - w] == px[p])
            || (y + 1 < f.height && px[p + w] == px[p])
            || prior.iter().any(|old| old[p] == px[p]);
        if !supported {
            disagreement += 1
        }
    }
    disagreement == 0
}

fn choose(d: &[u8], f: &Frame, earlier: &[Frame]) -> Option<usize> {
    let mut bytes = f.bytes(d);
    let min = d[f.start - 1].max(2);
    let hits = lzw::flips(&bytes, min, f.size())?;
    let count = hits.len();
    if count == 0 || count > PIXELS / f.size() {
        return None;
    }
    let prior: Vec<_> = earlier
        .iter()
        .rev()
        .filter(|b| d[b.at + 1..b.at + 9] == d[f.at + 1..f.at + 9])
        .take(2)
        .filter_map(|b| visual(d, b, &b.bytes(d)))
        .collect();
    let order = rows(d, f);
    let mut ranked = vec![];
    for bit in hits {
        bytes[bit / 8] ^= 1 << (bit % 8);
        let pixels = visual(d, f, &bytes)?;
        let safe = lzw::region(&bytes, min, bit)
            .is_some_and(|r| fits_frame(f, &order, &pixels, &prior, r));
        bytes[bit / 8] ^= 1 << (bit % 8);
        let mut score = 0;
        for (i, &px) in pixels.iter().enumerate() {
            if i >= f.width {
                score += 2 * difference(px, pixels[i - f.width])
            }
            if i % f.width != 0 {
                score += difference(px, pixels[i - 1])
            }
            for old in &prior {
                score += difference(px, old[i])
            }
        }
        ranked.push((score, bit, safe));
    }
    ranked.sort_unstable();
    let (best, bit, safe) = ranked[0];
    if !safe {
        return None;
    }
    let scale = 1 + count.ilog2() as u64;
    if count > 1 && ranked[1].0 <= best + scale * (best / 10 + 384) {
        return None;
    }
    Some(bit)
}

fn erased(d: &[u8], w: &Walk) -> Option<usize> {
    let mut start = 0;
    while start < d.len() {
        let b = d[start];
        if !matches!(b, 0 | 255) {
            start += 1;
            continue;
        }
        let mut end = start + 1;
        while end < d.len() && d[end] == b {
            end += 1
        }
        if end - start >= 32 {
            let k = w.markers.partition_point(|&p| p < start);
            let i = w.frames.partition_point(|f| f.stop <= start);
            if w.markers.get(k).is_some_and(|&p| p < end)
                || w.frames.get(i).is_some_and(|f| !f.exact && end > f.start)
            {
                return Some(start);
            }
        }
        start = end;
    }
    None
}

fn salvage(d: &[u8], w: &Walk, damage: Option<usize>) -> Option<Vec<u8>> {
    let mut end = None;
    for f in &w.frames {
        if damage.is_some_and(|at| at <= f.start) {
            break;
        }
        if f.exact && damage.is_none_or(|at| at >= f.stop) {
            end = Some(f.stop);
            continue;
        }
        if (!f.done || damage.is_some()) && f.size() <= PIXELS {
            let min = d[f.start - 1].max(2);
            let prefix = f.bytes(&d[..damage.unwrap_or(d.len())]);
            let mut pixels = lzw::decode(&prefix, min, f.size(), true).pixels;
            if pixels.len() >= f.width {
                pixels.truncate(pixels.len() / f.width * f.width);
                pixels.resize(f.size(), 0);
                let mut out = d[..f.start].to_vec();
                out[f.start - 1] = min;
                lzw::write(&mut out, min, &pixels);
                if f.done
                    && w.trailer.is_some()
                    && w.frames
                        .iter()
                        .filter(|later| later.at > f.at)
                        .all(|later| later.exact)
                {
                    out.extend_from_slice(&d[f.stop..]);
                } else {
                    out.push(0x3b);
                }
                return Some(out);
            }
        }
        break;
    }
    let mut out = d[..end?].to_vec();
    out.push(0x3b);
    Some(out)
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    let w = walk(d);
    let broken = || answer(Verdict::Broken, None, "no unique GIF correction was found");
    if w.limited {
        return answer(Verdict::CannotRead, None, "too many GIF blocks to check");
    }
    let signature = SIGNATURES.iter().any(|s| d.starts_with(*s));
    if signature && w.fine() {
        return answer(Verdict::Healthy, None, "every picture in it can be read");
    }
    let damage = erased(d, &w).or_else(|| {
        w.frames.iter().find(|f| !f.fine).and_then(|f| {
            let byte = lzw::repeated_errors(&f.bytes(d), d[f.start - 1].max(2))?;
            f.raw(d, byte)
        })
    });
    if let Some(at) = damage {
        if signature {
            if let Some(out) = salvage(d, &w, Some(at)).filter(|out| walk(out).exact()) {
                return answer(
                    Verdict::Rebuilt,
                    Some(out),
                    "kept complete GIF frames and rows before the damaged stretch",
                );
            }
        }
        return broken();
    }
    if !signature {
        let mut matches = SIGNATURES.iter().filter(|s| distance(d, s) == 1);
        if let Some(sig) = matches.next() {
            if matches.next().is_none() && w.exact() {
                let mut out = d.to_vec();
                out[..6].copy_from_slice(*sig);
                return answer(
                    Verdict::Likely,
                    Some(out),
                    "its first letters were repaired",
                );
            }
        }
        return broken();
    }
    if !w.boundary || w.frames.iter().any(|f| !f.done) || w.frames.is_empty() {
        match structural(d, &w) {
            Ok(Some(out)) => {
                return answer(
                    Verdict::Likely,
                    Some(out),
                    "one block correction makes every GIF frame decode",
                )
            }
            Err(()) => return broken(),
            _ => {}
        }
    }
    if w.trailer.is_some() {
        let mut bad = w.frames.iter().enumerate().filter(|(_, f)| !f.exact);
        if let Some((i, f)) = bad.next() {
            if bad.next().is_none() {
                if let Some(bit) = choose(d, f, &w.frames[..i]) {
                    if let Some(p) = f.raw(d, bit / 8) {
                        let mut out = d.to_vec();
                        out[p] ^= 1 << (bit % 8);
                        if walk(&out).exact() {
                            return answer(
                                Verdict::Likely,
                                Some(out),
                                "one wrong bit was repaired",
                            );
                        }
                    }
                }
            }
        }
    }
    if w.cut {
        if let Some(out) = salvage(d, &w, None).filter(|out| walk(out).exact()) {
            return answer(
                Verdict::Rebuilt,
                Some(out),
                "kept complete GIF frames and readable rows, filling any lost rows",
            );
        }
    }
    broken()
}
