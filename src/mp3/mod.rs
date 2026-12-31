mod frame;
use crate::mend::{Mended, Verdict};
use frame::{Header, Stream};

fn result(verdict: Verdict, output: Option<Vec<u8>>, message: &str) -> Mended {
    Mended { detail: Default::default(),
        kind: "mp3",
        verdict,
        output,
        note: format!("{message}; a wrong bit inside the sound itself cannot be seen"),
    }
}

fn protected(d: &[u8], p: usize, s: &Stream) -> Option<Vec<u8>> {
    let block = d.get(p..)?;
    if *block.get(1)? & 1 != 0 {
        return None;
    }
    let mut test = block[..block.len().min(38)].to_vec();
    let mut hit = None;
    for i in 0..test.len() {
        if (4..6).contains(&i) {
            continue;
        }
        for bit in 0..8 {
            test[i] ^= 1 << bit;
            if let Some(h) = Header::read(&test, 0)
                .filter(|h| h.protected() && s.header.same(*h) && s.header.free() == h.free())
            {
                if let Some(n) = h.size(s.free) {
                    if i < 6 + h.side()
                        && n <= block.len()
                        && (p + n == d.len() || s.anchor(d, p + n))
                        && h.valid(&test)
                    {
                        if hit.is_some() {
                            return None;
                        }
                        hit = Some((i, bit, n))
                    }
                }
            }
            test[i] ^= 1 << bit;
        }
    }
    let (i, bit, n) = hit?;
    if let Some(h) = Header::read(block, 0).filter(|h| h.protected() && h.size(s.free) == Some(n)) {
        let stored = u16::from_be_bytes([block[4], block[5]]);
        let delta = stored ^ h.crc(block);
        if delta & 255 == 0 || delta >> 8 == 0 {
            return None;
        }
        for j in 2..6 + h.side() {
            if j == i || j == 4 || j == 5 {
                continue;
            }
            for b in 0..=255 {
                if b == block[j] {
                    continue;
                }
                test[j] = b;
                if let Some(alt) = Header::read(&test, 0) {
                    if alt.same(s.header) && alt.size(s.free) == Some(n) && alt.crc(&test) == stored
                    {
                        return None;
                    }
                }
            }
            test[j] = block[j];
        }
    }
    let mut out = block[..n].to_vec();
    out[i] ^= 1 << bit;
    Some(out)
}

fn header_fix(d: &[u8], p: usize, s: &Stream, prev: Header) -> Option<Vec<u8>> {
    let old = d.get(p..p + 4)?;
    if old == [0; 4] {
        return None;
    }
    let boundary = (p + 4..d.len().min(p + 8193)).find(|&q| d[q] == 255 && s.anchor(d, q))?;
    let next = Header::read(d, boundary)?;
    if !prev.layout(next) || prev.0[1] != next.0[1] {
        return None;
    }
    let mut hit = None;
    for rate in 0..15 {
        if (rate == 0) != s.header.free() {
            continue;
        }
        for pad in [0, 2] {
            let mut b = prev.0;
            b[2] = (rate << 4) | (b[2] & 12) | pad | (old[2] & 1);
            b[3] = (b[3] & 0xc0) | (old[3] & 0x3f);
            let h = Header(b);
            let Some(n) = h.size(s.free) else { continue };
            if p + n != boundary {
                continue;
            }
            if old == b {
                return None;
            }
            if old.iter().zip(b).filter(|(x, y)| **x != *y).count() != 1 {
                continue;
            }
            if (old[2] ^ b[2]).count_ones() > 1 || (old[3] ^ b[3]).count_ones() > 1 {
                continue;
            }
            if old[2] != b[2] && ((prev.0[2] ^ old[2]) | (next.0[2] ^ old[2])) & 1 != 0 {
                continue;
            }
            if !h.valid(&d[p..p + n]) {
                continue;
            }
            if hit.is_some() {
                return None;
            }
            let mut v = d[p..p + n].to_vec();
            v[..4].copy_from_slice(&b);
            hit = Some(v)
        }
    }
    hit
}

fn set_count(audio: &mut [u8], frames: usize) {
    let Some(h) = Header::read(audio, 0) else {
        return;
    };
    let length = audio.len();
    let put = |b: &mut [u8], i: usize, value: usize| {
        if let Some(dest) = b.get_mut(i..i + 4) {
            dest.copy_from_slice(&(value as u32).to_be_bytes())
        }
    };
    for at in [4 + h.side(), h.start() + h.side()] {
        if matches!(audio.get(at..at + 4), Some(b"Xing" | b"Info")) && audio.len() >= at + 8 {
            let flags = audio[at + 7];
            let mut p = at + 8;
            if flags & 1 != 0 {
                put(audio, p, frames.saturating_sub(1));
                p += 4
            }
            if flags & 2 != 0 {
                put(audio, p, length)
            }
            return;
        }
    }
    if audio.get(36..40) == Some(b"VBRI") {
        put(audio, 46, length);
        put(audio, 50, frames);
    }
}

fn advertised(audio: &[u8]) -> Option<usize> {
    let h = Header::read(audio, 0)?;
    let number = |at| Some(u32::from_be_bytes(audio.get(at..at + 4)?.try_into().ok()?) as usize);
    for at in [4 + h.side(), h.start() + h.side()] {
        if matches!(audio.get(at..at + 4), Some(b"Xing" | b"Info")) && number(at + 4)? & 1 != 0 {
            return number(at + 8)?.checked_add(1);
        }
    }
    if audio.get(36..40) == Some(b"VBRI") {
        return number(50);
    }
    None
}

fn silent(h: Header, size: usize, original: Option<&[u8]>) -> Vec<u8> {
    let mut frame = vec![0; size];
    frame[..4].copy_from_slice(&h.0);
    if let Some(source) = original {
        let main = h.start() + h.side();
        frame[main..].copy_from_slice(&source[main..]);
    }
    if h.protected() {
        let crc = h.crc(&frame);
        frame[4..6].copy_from_slice(&crc.to_be_bytes());
    }
    frame
}

struct Gap {
    at: usize,
    header: Header,
    size: usize,
    known: Option<usize>,
}

struct Saved {
    out: Vec<u8>,
    count: usize,
    gaps: Vec<Gap>,
    available: Option<usize>,
    replaced: usize,
}

impl Saved {
    fn gap(&mut self, d: &[u8], s: &Stream, p: usize, q: usize, prev: Option<Header>) {
        self.available = Some(0);
        let current = Header::read(d, p).filter(|&h| {
            h.same(s.header) && h.free() == s.header.free() && h.size(s.free).is_some()
        });
        let next = Header::read(d, q);
        let header = current.or(prev).or(next).unwrap_or(s.header);
        let Some(size) = header.size(s.free) else {
            return;
        };
        let span = q - p;
        let base = size - header.pad();
        let consistent = prev
            .into_iter()
            .chain(next)
            .all(|h| h.0[2] >> 4 == header.0[2] >> 4);
        let known = if current.is_some() && (span == size || (q == d.len() && span < size)) {
            Some(1)
        } else if consistent && span / base == span.div_ceil(base + 1) {
            Some(span / base)
        } else {
            None
        };
        self.gaps.push(Gap {
            at: self.out.len(),
            header,
            size,
            known,
        });
    }

    fn append(&mut self, h: Header, frame: &[u8]) {
        if let Some(bytes) = self.available {
            if h.borrow(frame) > bytes {
                self.available = Some(bytes + frame.len() - h.start() - h.side());
                self.out
                    .extend_from_slice(&silent(h, frame.len(), Some(frame)));
                self.count += 1;
                self.replaced += 1;
                return;
            }
            self.available = None;
        }
        self.out.extend_from_slice(frame);
        self.count += 1;
    }

    fn fill(&mut self, total: Option<usize>) {
        let known = self.gaps.iter().filter_map(|g| g.known).sum::<usize>();
        let unknown = self.gaps.iter().filter(|g| g.known.is_none()).count();
        let remaining = total.and_then(|n| n.checked_sub(self.count + known));
        let mut rebuilt = Vec::new();
        let mut start = 0;
        let mut budget = 64usize << 20;
        for gap in &self.gaps {
            let number = if self.gaps.len() == 1 {
                total
                    .and_then(|n| n.checked_sub(self.count))
                    .filter(|&n| n > 0)
                    .or(gap.known)
            } else {
                gap.known.or_else(|| remaining.filter(|_| unknown == 1))
            };
            let Some(n) = number.filter(|&n| n > 0 && n <= budget / gap.size) else {
                continue;
            };
            rebuilt.extend_from_slice(&self.out[start..gap.at]);
            start = gap.at;
            let frame = silent(gap.header, gap.size, None);
            for _ in 0..n {
                rebuilt.extend_from_slice(&frame)
            }
            budget -= n * gap.size;
            self.replaced += n;
            self.count += n;
        }
        if start != 0 || !rebuilt.is_empty() {
            rebuilt.extend_from_slice(&self.out[start..]);
            self.out = rebuilt;
        }
    }
}

fn blank(d: &[u8], p: usize, end: usize) -> bool {
    let left = d[p..end]
        .iter()
        .rev()
        .take(512)
        .take_while(|&&b| b == 0)
        .count();
    d.get(end) == Some(&0)
        && left > 0
        && d[end..]
            .iter()
            .take(512 - left)
            .take_while(|&&b| b == 0)
            .count()
            + left
            >= 512
}

pub(crate) fn mend(data: &[u8]) -> Option<Mended> {
    let (from, end) = frame::bounds(data);
    let d = &data[..end];
    let s = Stream::find(d, from)?;
    if s.clean(d) {
        return Some(result(
            Verdict::Healthy,
            None,
            "every piece of the song is in place",
        ));
    }
    let mut saved = Saved {
        out: d[..s.first].to_vec(),
        count: 0,
        gaps: vec![],
        available: None,
        replaced: 0,
    };
    let mut p = s.first;
    let mut prev = None;
    let mut edits = 0;
    while p < d.len() {
        let current = s.frame(d, p);
        if let Some((h, q)) = current {
            if (q == d.len() || s.frame(d, q).is_some()) && h.valid(&d[p..q]) {
                saved.append(h, &d[p..q]);
                prev = Some(h);
                p = q;
                continue;
            }
        }
        let hole = current.is_some_and(|(_, q)| blank(d, p, q));
        let correction = if hole {
            None
        } else {
            protected(d, p, &s).or_else(|| {
                if let Some((h, q)) = current {
                    if d[q..].starts_with(&[0; 4]) || h.protected() && h.valid(&d[p..q]) {
                        return None;
                    }
                    if header_fix(d, q, &s, h).is_some() {
                        return None;
                    }
                }
                prev.and_then(|h| header_fix(d, p, &s, h))
            })
        };
        if let Some(v) = correction {
            let h = Header::read(&v, 0)?;
            saved.append(h, &v);
            edits += 1;
            prev = Some(h);
            p += v.len();
            continue;
        }
        if let Some((h, q)) = current {
            if h.valid(&d[p..q]) && !hole && !(p + 4..q).any(|k| d[k] == 255 && s.anchor(d, k)) {
                saved.append(h, &d[p..q]);
                prev = Some(h);
                p = q;
                continue;
            }
        }
        let next = (p + 1..d.len())
            .find(|&k| d[k] == 255 && s.anchor(d, k))
            .unwrap_or(d.len());
        saved.gap(d, &s, p, next, prev);
        prev = None;
        p = next;
    }
    let broken = || result(Verdict::Broken, None, "part of the song is damaged, and no safe repair was found");
    if !saved.gaps.is_empty() && saved.count > 0 {
        saved.fill(advertised(&d[s.first..]));
    }
    let metadata_only = Header::read(&saved.out, s.first).is_some_and(|h| {
        let offset = s.first + h.start() + h.side();
        matches!(saved.out.get(offset..offset + 4), Some(b"Xing" | b"Info"))
    });
    if saved.count < 2 + usize::from(metadata_only) {
        return Some(broken());
    }
    let audio = &mut saved.out[s.first..];
    if !saved.gaps.is_empty() {
        set_count(audio, saved.count)
    }
    if !s.clean(&saved.out) {
        return Some(broken());
    }
    saved.out.extend_from_slice(&data[end..]);
    Some(if !saved.gaps.is_empty() {
        result(
            Verdict::Rebuilt,
            Some(saved.out),
            &format!(
                "the good parts of the song were kept, and {} damaged {} replaced with silence",
                saved.replaced,
                if saved.replaced == 1 {
                    "piece was"
                } else {
                    "pieces were"
                }
            ),
        )
    } else if edits > 0 && !d[s.first..].split(|&b| b != 0).any(|run| run.len() >= 64) {
        result(
            Verdict::Likely,
            Some(saved.out),
            "one damaged frame header was repaired",
        )
    } else {
        broken()
    })
}
