mod lossless;
mod lossy;

use crate::detail::{percent, Detail};
use crate::mend::{Mended, Verdict};

const LIMIT: usize = 16 << 20;
type Pixel = [u8; 4];
fn answer(verdict: Verdict, output: Option<Vec<u8>>, note: &str) -> Mended {
    Mended { detail: Default::default(),
        kind: "webp",
        verdict,
        output,
        note: note.into(),
    }
}

fn le(d: &[u8], p: usize, n: usize) -> Option<usize> {
    Some(
        d.get(p..p.checked_add(n)?)?
            .iter()
            .rev()
            .fold(0, |x, &b| (x << 8) + b as usize),
    )
}

fn hole(d: &[u8]) -> Option<usize> {
    let (mut at, mut found) = (0, None);
    for run in d.split(|&b| b != 0) {
        if run.len() >= 64 && found.replace(at).is_some() {
            return None;
        }
        at += run.len() + 1;
    }
    found
}

fn close(a: &[u8], b: &[u8]) -> bool {
    a.len() == b.len() && a.iter().zip(b).filter(|(x, y)| x != y).count() == 1
}

pub(crate) fn recognizes(d: &[u8]) -> bool {
    d.len() >= 12
        && (d.starts_with(b"RIFF") && (&d[8..12] == b"WEBP" || close(&d[8..12], b"WEBP"))
            || close(&d[..4], b"RIFF") && &d[8..12] == b"WEBP")
}

fn alpha(d: &[u8], w: usize, h: usize) -> Option<Vec<u8>> {
    let flags = *d.first()?;
    let mut a = match flags & 3 {
        0 => d.get(1..1 + w * h)?.to_vec(),
        1 => {
            let im = lossless::decode(&d[1..], w, h)?;
            if !im.complete {
                return None;
            }
            im.pixels.iter().map(|p| p[1]).collect()
        }
        _ => return None,
    };
    let filter = flags >> 2 & 3;
    if filter != 0 {
        for i in 1..a.len() {
            let pred = if i < w {
                a[i - 1]
            } else if i % w == 0 {
                a[i - w]
            } else {
                match filter {
                    1 => a[i - 1],
                    2 => a[i - w],
                    _ => (a[i - 1] as i32 + a[i - w] as i32 - a[i - w - 1] as i32).clamp(0, 255)
                        as u8,
                }
            };
            a[i] = a[i].wrapping_add(pred)
        }
    }
    Some(a)
}

#[derive(Default)]
struct Check {
    edits: Vec<(usize, Vec<u8>)>,
    frames: usize,
    extended: Option<usize>,
    features: u8,
    animated: bool,
    last_frame: usize,
    lossy: bool,
    unsupported: bool,
    pixels: usize,
    broken: Option<(usize, usize, usize, usize, usize)>,
    partial: Option<(usize, usize, Vec<Pixel>)>,
    torn: Option<(usize, usize, bool, bool)>,
    loose: Option<(usize, usize, usize, usize)>,
}
impl Check {
    fn suggest(&mut self, d: &[u8], p: usize, value: &[u8]) {
        if self.edits.len() < 64
            && d.get(p..p + value.len())
                .is_some_and(|old| close(old, value))
        {
            self.edits.push((p, value.to_vec()))
        }
    }

    fn chunks(&mut self, d: &[u8], mut p: usize, end: usize, frame: Option<usize>) -> Option<()> {
        let mut canvas = frame;
        let mut alpha_data = None;
        let mut found = false;
        while p < end {
            if end - p < 8 {
                return None;
            }
            let name = d.get(p..p + 4)?;
            let size = le(d, p + 4, 4)?;
            let start = p + 8;
            let stop = start.checked_add(size)?;
            let next = stop.checked_add(size & 1)?;
            let truncated = stop > end;
            let payload = d.get(start..stop.min(end))?;
            if next != end
                && (next > end
                    || end - next < 8
                    || !d[next..next + 4].iter().all(u8::is_ascii_graphic))
            {
                let n = end - start;
                for k in [n, n.saturating_sub(1)] {
                    if k.next_multiple_of(2) == n {
                        self.suggest(d, p + 4, &(k as u32).to_le_bytes());
                    }
                }
                for q in (start..end.saturating_sub(7)).step_by(2) {
                    if matches!(
                        &d[q..q + 4],
                        b"VP8L"
                            | b"VP8 "
                            | b"ALPH"
                            | b"ANMF"
                            | b"ANIM"
                            | b"EXIF"
                            | b"XMP "
                            | b"ICCP"
                    ) {
                        for length in [q - start, (q - start).saturating_sub(1)] {
                            self.suggest(d, p + 4, &(length as u32).to_le_bytes());
                        }
                    }
                }
            }
            match name {
                b"VP8X" if frame.is_none() => {
                    self.extended = Some(start);
                    if size != 10 {
                        self.suggest(d, p + 4, &10u32.to_le_bytes());
                        return None;
                    }
                    canvas = Some(start + 4);
                }
                b"ANIM" if frame.is_none() => {
                    self.animated = true;
                    if size != 6 {
                        self.suggest(d, p + 4, &6u32.to_le_bytes());
                        return None;
                    }
                }
                b"ANMF" if frame.is_none() => {
                    self.features |= 2;
                    let c = self.extended?;
                    if !self.animated
                        || payload.len() < 16
                        || 2 * le(payload, 0, 3)? + le(payload, 6, 3)? > le(d, c + 4, 3)?
                        || 2 * le(payload, 3, 3)? + le(payload, 9, 3)? > le(d, c + 7, 3)?
                    {
                        return None;
                    }
                    let count = self.frames;
                    self.chunks(d, start + 16, stop.min(end), Some(start + 6))?;
                    if self.frames != count + 1 {
                        return None;
                    }
                    if next <= end {
                        self.last_frame = next;
                    }
                }
                b"ICCP" => self.features |= 32,
                b"EXIF" => self.features |= 8,
                b"XMP " => self.features |= 4,
                b"ALPH" => {
                    self.features |= 16;
                    alpha_data = Some(payload)
                }
                b"VP8L" | b"VP8 " => {
                    if found {
                        return None;
                    }
                    found = true;
                    let lossless = name == b"VP8L";
                    let (w, h) = if lossless {
                        if payload.first() != Some(&47) {
                            self.suggest(d, start, &[47]);
                            return None;
                        }
                        let bits = le(payload, 1, 4)?;
                        if bits & (1 << 28) != 0 {
                            self.features |= 16
                        }
                        if bits >> 29 != 0 {
                            return None;
                        }
                        (1 + (bits & 16383), 1 + ((bits >> 14) & 16383))
                    } else {
                        if payload.get(3..6) != Some(&[157, 1, 42]) {
                            self.suggest(d, start + 3, &[157, 1, 42]);
                            return None;
                        }
                        (le(payload, 6, 2)? & 16383, le(payload, 8, 2)? & 16383)
                    };
                    if let Some(c) = canvas {
                        let cw = 1 + le(d, c, 3)?;
                        let ch = 1 + le(d, c + 3, 3)?;
                        if cw != w || ch != h {
                            if w > 0 && h > 0 {
                                self.suggest(d, c, &((w - 1) as u32).to_le_bytes()[..3]);
                                self.suggest(d, c + 3, &((h - 1) as u32).to_le_bytes()[..3]);
                            }
                            if lossless && cw <= 16384 && ch <= 16384 {
                                let bits = ((cw - 1)
                                    | ((ch - 1) << 14)
                                    | (le(payload, 1, 4)? & 0xf0000000))
                                    as u32;
                                self.suggest(d, start + 1, &bits.to_le_bytes());
                            }
                            return None;
                        }
                    }
                    if w == 0 || h == 0 {
                        return None;
                    }
                    self.pixels = self.pixels.checked_add(w * h)?;
                    if self.pixels > LIMIT {
                        self.unsupported = true;
                        return None;
                    }
                    if let Some(a) = alpha_data.take() {
                        alpha(a, w, h)?;
                    }
                    if lossless {
                        let bytes = &payload[5..];
                        let image = lossless::decode(bytes, w, h);
                        if !image.as_ref().is_some_and(|im| im.complete) {
                            if let Some(mut im) = image {
                                if let Some(offset) = hole(bytes) {
                                    im = lossless::decode(&bytes[..offset], w, h)?;
                                } else if !truncated {
                                    self.broken = Some((start + 5, stop, w, h, im.end))
                                }
                                self.partial = Some((w, h, im.pixels))
                            } else if !truncated {
                                self.broken = Some((start + 5, stop, w, h, 0));
                            }
                            return None;
                        }
                        if image.is_some_and(|im| !lossless::blank(bytes, im.end + 16)) {
                            self.loose = Some((start + 5, stop, w, h));
                        }
                    } else {
                        self.lossy = true;
                        if truncated || !lossy::sound(payload) {
                            self.torn = Some((start, stop.min(end), truncated, frame.is_some()));
                            return None;
                        }
                    }
                    self.frames += 1;
                }
                _ => {
                    for tag in [b"VP8L", b"VP8 ", b"VP8X", b"ALPH", b"ANIM", b"ANMF"] {
                        self.suggest(d, p, tag)
                    }
                }
            }
            if truncated || next > end {
                return None;
            }
            p = next
        }
        Some(())
    }

    fn inspect(&mut self, d: &[u8]) -> bool {
        self.suggest(d, 0, b"RIFF");
        self.suggest(d, 8, b"WEBP");
        if &d[..4] != b"RIFF" || &d[8..12] != b"WEBP" {
            return false;
        }
        let size = le(d, 4, 4).unwrap_or(0);
        let end = size.saturating_add(8);
        if end != d.len() {
            self.suggest(d, 4, &((d.len() - 8) as u32).to_le_bytes())
        }
        if self.chunks(d, 12, end.min(d.len()), None).is_none() || end > d.len() || self.frames == 0
        {
            return false;
        }
        if let Some(i) = self.extended {
            if (d[i] ^ self.features) & 0xc3 != 0 {
                self.suggest(d, i, &[self.features]);
                return false;
            }
        }
        true
    }
}

fn smooth(px: &[Pixel], w: usize, from: usize) -> bool {
    let start = from / w;
    if start < 5 || start >= px.len() / w {
        return false;
    }
    let rows = px.chunks_exact(w).collect::<Vec<_>>();
    let costs = rows
        .windows(2)
        .map(|pair| {
            pair[0]
                .iter()
                .zip(pair[1])
                .map(|(a, b)| {
                    a.iter()
                        .zip(b)
                        .map(|(&a, &b)| u64::from(a.abs_diff(b)))
                        .sum::<u64>()
                })
                .sum::<u64>()
                / w as u64
        })
        .collect::<Vec<_>>();
    let (prefix, suffix) = costs.split_at(start - 1);
    let mut normal = prefix.to_vec();
    normal.sort_unstable();
    let q = |k| normal[k * normal.len() / 4];
    let upper = q(3) + 2 * (q(3) - q(1)) + 3;
    suffix
        .iter()
        .all(|&x| x <= upper.max(*normal.last().unwrap()) + 3)
        && suffix.iter().sum::<u64>() <= upper * suffix.len() as u64
}

fn single(bytes: &[u8], w: usize, h: usize, stop: usize, prior: &[Pixel]) -> Option<usize> {
    let n = bytes.len().checked_mul(8)?;
    let stop = stop.min(n);
    if prior.len() < 5 * w || stop.checked_mul(w * h + bytes.len())? > 60_000_000 {
        return None;
    }
    let mut trial = bytes.to_vec();
    let mut hit = None;
    for bit in (0..stop).rev() {
        trial[bit / 8] ^= 1 << (bit % 8);
        if let Some(im) = lossless::decode(&trial, w, h) {
            if im.complete
                && im.end.div_ceil(8) == bytes.len()
                && (im.end..n).all(|i| trial[i / 8] & (1 << (i % 8)) == 0)
            {
                if hit.is_some() {
                    return None;
                }
                hit = Some((bit, im.pixels))
            }
        }
        trial[bit / 8] ^= 1 << (bit % 8);
    }
    let (bit, pixels) = hit?;
    let first = prior
        .iter()
        .zip(&pixels)
        .position(|(a, b)| a != b)
        .unwrap_or(prior.len());
    smooth(&pixels, w, first).then_some(bit)
}

fn inside(d: &[u8], from: usize, to: usize, cut: bool, moving: bool) -> Option<Mended> {
    match lossy::mend(&d[from..to], cut) {
        lossy::Found::Fixed(flips) => {
            let mut out = d.to_vec();
            for (at, mask) in flips {
                out[from + at] ^= mask;
            }
            Check::default().inspect(&out).then(|| answer(Verdict::Likely, Some(out), "one flipped bit was put back, and the whole picture can be read again"))
        }
        lossy::Found::Open(share) if !moving => Some(Mended {
            detail: Detail { why: format!("only the first {} of the picture is sure, and a repair would not make the rest look better, so it was left alone", percent(share)), ..Detail::default() },
            ..answer(Verdict::Broken, None, "it still opens, but part of it is damaged")
        }),
        lossy::Found::Part { data, share, made } if !moving => {
            let mut out = d[..from - 4].to_vec();
            out.extend_from_slice(&(data.len() as u32).to_le_bytes());
            out.extend_from_slice(&data);
            if data.len() % 2 == 1 {
                out.push(0);
            }
            if !cut {
                out.extend_from_slice(d.get(to + (to - from) % 2..).unwrap_or(&[]));
            }
            let size = out.len() as u32 - 8;
            out[4..8].copy_from_slice(&size.to_le_bytes());
            let mut check = Check::default();
            if !check.inspect(&out) {
                let at = check.extended?;
                out[at] = out[at] & 0x3c & check.features | check.features & 0x3e;
                if !Check::default().inspect(&out) {
                    return None;
                }
            }
            let why = if cut { "the file stops before the picture is finished" } else if d[from..to].windows(24).any(|w| w.iter().all(|&b| b == 0)) { "those bytes are blank in the file, and in this kind of picture everything after them needs them" } else { "that part is too damaged to read" };
            Some(Mended {
                detail: Detail { percent: Some(share), fixed: vec![format!("the first {} of the picture", percent(share))], lost: vec![(format!("{} of the picture", percent(1. - share)), why.into())], sort: "partly", made, ..Detail::default() },
                ..answer(Verdict::Rebuilt, Some(out), "the good part of the picture was kept, and it opens again")
            })
        }
        _ => None,
    }
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    let mut check = Check::default();
    if check.inspect(d) {
        if let Some((p, q, w, h)) = check.loose {
            let now = lossless::decode(&d[p..q], w, h).map_or(0, |im| lossless::rough(&im.pixels, w));
            let hit = match lossless::hunt(&d[p..q], w, h) {
                Some(lossless::Hit::Sure(bit)) => Some((bit, Verdict::Likely)),
                Some(lossless::Hit::Maybe(bit)) => Some((bit, Verdict::Unsure)),
                None => None,
            };
            if let Some((bit, verdict)) = hit {
                let mut out = d.to_vec();
                out[p + bit / 8] ^= 1 << (bit % 8);
                let then = lossless::decode(&out[p..q], w, h).map_or(u64::MAX, |im| lossless::rough(&im.pixels, w));
                if then + then / 50 + 200 < now {
                    return answer(verdict, Some(out), "one flipped bit was put back, and the whole picture can be read again");
                }
            }
            return answer(Verdict::Healthy, None, "the whole picture can be read, but some data is left over after it, so look at it yourself");
        }
        return answer(
            Verdict::Healthy,
            None,
            "the whole picture was read without a mistake; it has no checksum, so a slightly wrong colour cannot be seen",
        );
    }
    if check.unsupported {
        return answer(Verdict::CannotRead, None, "this WebP is too large to check");
    }
    let mut fixed = None;
    let mut budget = 128usize << 20;
    let hole = hole(d).is_some();
    if !hole {
        for (p, value) in check.edits {
            if d.len() > budget {
                return answer(Verdict::Broken, None, "no safe repair was found");
            }
            budget -= d.len();
            let mut trial = d.to_vec();
            trial[p..p + value.len()].copy_from_slice(&value);
            if Check::default().inspect(&trial) {
                if fixed.as_ref().is_some_and(|b| b != &trial) {
                    return answer(Verdict::Broken, None, "ambiguous WebP structure");
                }
                fixed = Some(trial)
            }
        }
        if fixed.is_some() {
            return answer(
                Verdict::Likely,
                fixed,
                "one correction reconciles the WebP fields",
            );
        }
        if let Some((p, q, w, h, stop)) = check.broken {
            let prior = check.partial.as_ref().map_or(&[][..], |x| &x.2);
            let hit = match single(&d[p..q], w, h, stop, prior) {
                Some(bit) => Some((bit, Verdict::Likely)),
                None => lossless::hunt(&d[p..q], w, h).map(|h| match h {
                    lossless::Hit::Sure(bit) if !d.windows(64).any(|w| w == [0; 64]) => (bit, Verdict::Likely),
                    lossless::Hit::Sure(bit) => (bit, Verdict::Unsure),
                    lossless::Hit::Maybe(bit) => (bit, Verdict::Unsure),
                }),
            };
            if let Some((bit, verdict)) = hit {
                let mut trial = d.to_vec();
                trial[p + bit / 8] ^= 1 << (bit % 8);
                if Check::default().inspect(&trial) {
                    return answer(verdict, Some(trial), "one flipped bit was put back, and the whole picture can be read again");
                }
            }
        }
    }
    if let Some((from, to, cut, moving)) = check.torn {
        if let Some(m) = inside(d, from, to, cut, moving) {
            return m;
        }
    }
    if check.last_frame > 0 && check.last_frame < d.len() {
        let mut out = d[..check.last_frame].to_vec();
        out[4..8].copy_from_slice(&((check.last_frame - 8) as u32).to_le_bytes());
        if Check::default().inspect(&out) {
            return answer(
                Verdict::Rebuilt,
                Some(out),
                &format!("kept the first {} complete WebP frames", check.frames),
            );
        }
    }
    if let Some((w, h, mut px)) = check.partial {
        let rows = px.len() / w;
        px.resize(w * h, [0; 4]);
        for y in rows..h {
            px.copy_within((rows - 1) * w..rows * w, y * w)
        }
        let short = le(d, 4, 4).unwrap_or(0) + 8 > d.len();
        let share = rows as f64 / h as f64;
        let why = if short { "the file stops too early" } else if hole { "those bytes are blank in the file, and in this kind of picture everything after them needs them" } else { "" };
        let detail = if why.is_empty() {
            Detail { fixed: vec!["the picture opens again, but from the damaged spot on its colours are scrambled".into()], sort: "partly", ..Detail::default() }
        } else {
            Detail { percent: Some(share), fixed: vec![format!("the first {} of the picture", percent(share))], lost: vec![(format!("the last {} of the picture", percent(1. - share)), why.into())], sort: "partly", ..Detail::default() }
        };
        return Mended { detail, ..answer(Verdict::Rebuilt, Some(lossless::encode(&px, w, h)), "the good part of the picture was kept, and it opens again") };
    }
    answer(Verdict::Broken, None, "no safe WebP repair was found")
}
