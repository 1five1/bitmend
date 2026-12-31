use super::{broken, flipped, healthy, near, only, part, saved};
use crate::detail::Detail;
use crate::mend::Mended;

const LOOK: usize = 65536;
const OPEN: u32 = u32::MAX;

#[derive(Clone, Copy, PartialEq)]
enum Sort {
    Wave,
    Long,
    Aiff,
}
use Sort::*;

impl Sort {
    fn kind(self) -> &'static str {
        if self == Aiff { "aiff" } else { "wav" }
    }
    fn head(self) -> &'static [u8; 4] {
        match self {
            Wave => b"RIFF",
            Long => b"RF64",
            Aiff => b"FORM",
        }
    }
    fn sound(self) -> &'static [u8; 4] {
        if self == Aiff { b"SSND" } else { b"data" }
    }
    fn about(self) -> &'static [u8; 4] {
        if self == Aiff { b"COMM" } else { b"fmt " }
    }
    fn number(self, d: &[u8], at: usize) -> u32 {
        let b: [u8; 4] = d.get(at..at + 4).and_then(|b| b.try_into().ok()).unwrap_or_default();
        if self == Aiff { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) }
    }
    fn half(self, d: &[u8], at: usize) -> usize {
        let b: [u8; 2] = d.get(at..at + 2).and_then(|b| b.try_into().ok()).unwrap_or_default();
        (if self == Aiff { u16::from_be_bytes(b) } else { u16::from_le_bytes(b) }) as usize
    }
    fn write(self, d: &mut [u8], at: usize, v: usize) {
        let v = v.min(OPEN as usize) as u32;
        d[at..at + 4].copy_from_slice(&if self == Aiff { v.to_be_bytes() } else { v.to_le_bytes() });
    }
}

fn sort(d: &[u8]) -> Option<Sort> {
    [Wave, Long, Aiff].into_iter().find(|s| {
        let second: &[&[u8]] = if *s == Aiff { &[b"AIFF", b"AIFC"] } else { &[b"WAVE"] };
        second.iter().any(|w| near(d, 0, s.head()) && near(d, 8, w))
    })
}

pub(crate) fn looks(d: &[u8]) -> bool {
    d.len() >= 44 && sort(d).is_some()
}

struct Sound {
    size: usize,
    start: usize,
    frame: usize,
    count: usize,
    exact: bool,
    tiled: bool,
    heads: Vec<(usize, usize)>,
}

fn name(id: &[u8]) -> bool {
    id.iter().all(|b| (32..127).contains(b))
}

fn format(s: Sort, d: &[u8], at: usize, size: usize) -> Option<(usize, usize)> {
    let get = |k| s.half(d, at + k);
    if s == Aiff {
        let (channels, count, bits) = (get(0), s.number(d, at + 2) as usize, get(6));
        let plain = d.get(8..12) == Some(b"AIFF");
        let power = get(8) & 0x7fff;
        let fine = (18..512).contains(&size) && (1..=64).contains(&channels) && (1..=32).contains(&bits) && (16383 + 9..=16383 + 20).contains(&power) && d.get(at + 10)? & 128 != 0;
        return fine.then_some((if plain { channels * bits.div_ceil(8) } else { 0 }, count));
    }
    let (tag, channels, rate, speed, align, bits) = (get(0), get(2), s.number(d, at + 4) as usize, s.number(d, at + 8) as usize, get(12), get(14));
    if !(14..4096).contains(&size) || !(1..=64).contains(&channels) || !(1000..=1_600_000).contains(&rate) || align == 0 {
        return None;
    }
    if !matches!(tag, 1 | 3 | 0xfffe) {
        return matches!(tag, 2 | 6 | 7 | 0x11 | 0x31 | 0x50 | 0x55 | 0xff | 0x161 | 0x162 | 0x2000 | 0x2001).then_some((0, 0));
    }
    let fine = size >= 16 && (1..=64).contains(&bits) && align == channels * bits.div_ceil(8) && speed == rate * align
        && match tag {
            1 => matches!(size, 16 | 18 | 20 | 40) && bits <= 32,
            3 => matches!(size, 16 | 18 | 20 | 40) && matches!(bits, 32 | 64),
            _ => size == 40 && get(16) == 22 && (1..=bits).contains(&get(18)),
        };
    fine.then_some((align, 0))
}

fn read(d: &[u8], s: Sort) -> Option<Sound> {
    if d.get(..4)? != s.head() || !(if s == Aiff { matches!(d.get(8..12)?, b"AIFF" | b"AIFC") } else { d.get(8..12)? == b"WAVE" }) {
        return None;
    }
    let (mut at, mut about, mut sound, mut heads, mut long) = (12, None, None, Vec::new(), None);
    while at + 8 <= d.len() {
        let (id, mut size) = (&d[at..at + 4], s.number(d, at + 4) as usize);
        if !name(id) {
            break;
        }
        if id == b"ds64" && s == Long && size >= 16 {
            long = Some(u64::from_le_bytes(d.get(at + 16..at + 24)?.try_into().ok()?) as usize);
        }
        if id == s.sound() && s == Long && size == OPEN as usize {
            size = long?;
        }
        if id == s.about() && about.is_none() {
            about = Some(format(s, d, at + 8, size)?);
        }
        heads.push((at, size));
        if id == s.sound() && sound.is_none() {
            sound = Some((at, size));
        }
        at = at.checked_add(8 + size + size % 2)?;
    }
    let ((frame, count), (_, size)) = (about?, sound?);
    let whole = s.number(d, 4) as usize + 8;
    let tiled = at == d.len() || at == d.len() + 1;
    let body = if s == Aiff { size.saturating_sub(8) } else { size };
    let full = frame == 0 || body % frame == 0 && (s != Aiff || count * frame == body);
    Some(Sound { size, start: sound?.0 + 8, frame, count, exact: tiled && full && (s == Long || whole.abs_diff(d.len()) <= 1), tiled, heads })
}

fn places(d: &[u8], s: Sort) -> Vec<usize> {
    let end = d.len().min(LOOK);
    let data = d[..end].windows(4).position(|w| w == s.sound()).map_or(end.min(4096), |p| p + 8);
    let mut list: Vec<usize> = (0..data).collect();
    if let Some(r) = read(d, s) {
        list.extend(r.heads.iter().filter(|h| h.0 >= data).take(64).flat_map(|h| h.0..h.0 + 8));
    }
    list
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    let Some(s) = sort(d) else { return broken("wav", "nothing in it looks like sound any more") };
    let kind = s.kind();
    let sound = read(d, s);
    let left = |r: &Sound| d.len() - r.start.min(d.len());
    if let Some(r) = &sound {
        let whole = s.number(d, 4);
        let one = ((whole as usize + 8) as u32 ^ d.len() as u32).count_ones() == 1 && r.tiled;
        let open = s.number(d, r.start - 4) == OPEN && whole == OPEN;
        let quiet = r.size > 0 && whole != 0 && r.size <= left(r) && !one && (s != Aiff || r.frame == 0 || r.count * r.frame + 8 == r.size);
        if r.exact || open || quiet && (r.tiled || r.frame == 0 || r.size % r.frame == 0) && r.start + r.size + 8 > d.len().min(whole as usize) {
            return healthy(kind);
        }
    }
    if let Some(out) = only(d, places(d, s).into_iter(), |t| read(t, s).is_some_and(|r| r.exact)) {
        return flipped(kind, out);
    }
    let Some(r) = sound else {
        return broken(kind, "the part that says how the sound is stored is damaged");
    };
    let skip = if s == Aiff { 8 } else { 0 };
    let unsaid = r.size <= skip || s.number(d, 4) == 0;
    let room = left(&r);
    if !(unsaid || r.size > room) || room <= skip {
        return broken(kind, "its parts no longer fit together");
    }
    let body = (room - skip) / r.frame.max(1) * r.frame.max(1);
    let mut out = d[..r.start + skip + body].to_vec();
    if body % 2 == 1 {
        out.push(0);
    }
    let end = out.len() - 8;
    if s != Long {
        s.write(&mut out, 4, end);
        s.write(&mut out, r.start - 4, body + skip);
    } else if let Some(h) = r.heads.iter().find(|h| &d[h.0..h.0 + 4] == b"ds64") {
        out[h.0 + 8..h.0 + 16].copy_from_slice(&(end as u64).to_le_bytes());
        out[h.0 + 16..h.0 + 24].copy_from_slice(&(body as u64).to_le_bytes());
    }
    if s == Aiff && r.frame > 0 {
        if let Some(h) = r.heads.iter().find(|h| &d[h.0..h.0 + 4] == b"COMM") {
            s.write(&mut out, h.0 + 10, body / r.frame);
        }
    }
    if unsaid {
        let detail = Detail { fixed: vec!["the whole recording".into()], why: "the recorder stopped before it wrote down how long the sound is, so that was worked out again".into(), sort: "full", ..Detail::default() };
        return saved(kind, out, "the recording was never finished properly, and now it plays to its end", detail);
    }
    saved(kind, out, "the sound that is left plays again", part(body, r.size - skip, "sound"))
}
