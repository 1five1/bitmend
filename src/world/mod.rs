mod nbt;
mod stream;
use crate::{
    mend::{Mended, Verdict::*},
    sums::Budget,
};

pub(crate) fn standalone(src: &[u8]) -> Mended {
    let plain = |v, n| Mended::plain("nbt", v, n);
    if src.len() > 32 << 20 {
        return plain(CannotRead, "NBT size limit reached");
    }
    let mut work = Budget::world();
    let kind = if src.starts_with(b"\x1f\x8b") { 1 } else { 3 };
    if stream::unpack(src, kind, &mut work).is_some() {
        return plain(
            Healthy,
            if kind == 1 {
                "gzip checksum and NBT structure pass"
            } else {
                "NBT structure passes, raw data has no checksum"
            },
        );
    }
    if work.limited || src.len() < 4 || kind == 3 && (src[0] ^ 10).count_ones() > 1 {
        return plain(CannotRead, "cannot identify a supported NBT document");
    }
    let mut d = src.to_vec();
    let ok = if kind == 1 {
        stream::repair(&mut d, 1, None, &mut work)
    } else {
        nbt::raw(&mut d, &mut work)
    };
    if ok.is_some() && d != src {
        return Mended { detail: Default::default(),
            kind: "nbt",
            verdict: if kind == 1 { Proven } else { Unsure },
            output: Some(d),
            note: if kind == 1 {
                "gzip checksum and NBT structure pass again, some gzip header values cannot be checked"
            } else {
                "one structural bit correction parses to the end, raw NBT has no checksum"
            }
            .into(),
        };
    }
    plain(
        CannotRead,
        "no unique NBT correction, or unsupported encoding",
    )
}

const SECTOR: usize = 4096;
#[derive(Clone, Copy)]
struct Chunk {
    start: usize,
    end: usize,
    kind: u8,
}
impl Chunk {
    fn read(d: &[u8], at: usize) -> Option<Self> {
        if at < 8192 {
            return None;
        }
        let header = d.get(at..at.checked_add(5)?)?;
        let n = u32::from_be_bytes(header[..4].try_into().ok()?) as usize;
        if !(1..=255 * SECTOR - 4).contains(&n) || at + 4 + n > d.len() {
            return None;
        }
        Some(Self {
            start: at + 5,
            end: at + 4 + n,
            kind: header[4],
        })
    }
    fn location(self) -> u32 {
        let at = self.start - 5;
        ((at / SECTOR) as u32) << 8 | (self.end - at).div_ceil(SECTOR) as u32
    }
    fn payload(self, d: &[u8]) -> &[u8] {
        &d[self.start..self.end]
    }
}

fn offset(loc: u32) -> Option<usize> {
    ((loc >> 8) as usize).checked_mul(SECTOR)
}
fn loc(d: &[u8], i: usize) -> u32 {
    let p = i * 4;
    u32::from_be_bytes([d[p], d[p + 1], d[p + 2], d[p + 3]])
}
pub(crate) fn resembles(d: &[u8]) -> bool {
    if d.len() < 8192 {
        return false;
    }
    let mut active = 0;
    for i in 0..1024 {
        let l = loc(d, i);
        if l == 0 {
            continue;
        }
        if !offset(l)
            .and_then(|a| Chunk::read(d, a))
            .is_some_and(|c| matches!(c.kind,1..=4|129..=132))
        {
            return false;
        }
        active += 1;
    }
    active > 0
}

pub(crate) fn region(src: &[u8]) -> Mended {
    let plain = |v, n| Mended::plain("region", v, n);
    if src.len() < 8192 || src.len() > 512 << 20 {
        return plain(CannotRead, "incomplete or unsupported region header");
    }
    let mut work = Budget::world();

    let mut missing = Vec::new();
    let mut used = vec![false; src.len().div_ceil(SECTOR) + 255];
    let mut damaged = Vec::new();
    let mut unsupported = false;
    let mut raw = false;
    for slot in 0..1024 {
        let l = loc(src, slot);
        if l == 0 {
            continue;
        }
        let Some(c) = offset(l).and_then(|a| Chunk::read(src, a)) else {
            missing.push(slot);
            continue;
        };
        if !matches!(c.kind, 1..=3) {
            unsupported = true;
            continue;
        }
        let first = (l >> 8) as usize;
        let needed = (c.location() & 255) as usize;
        let allocated = (l & 255) as usize;
        if allocated < needed
            || first + allocated > src.len().div_ceil(SECTOR)
            || (allocated > needed
                && (0..1024).any(|i| {
                    let at = (loc(src, i) >> 8) as usize;
                    at >= first + needed && at < first + allocated
                }))
        {
            missing.push(slot);
            continue;
        }
        raw |= c.kind == 3;
        let info = stream::unpack(c.payload(src), c.kind, &mut work);
        match info.map(|x| x.slot()) {
            Some(Some(s)) if s != slot => {
                missing.push(slot);
                continue;
            }
            Some(None) => {
                unsupported = true;
                continue;
            }
            None => damaged.push((slot, c)),
            _ => (),
        }
        let range = &mut used[first..first + (l & 255) as usize];
        if range.contains(&true) {
            unsupported = true
        }
        range.fill(true);
    }
    if unsupported || work.limited {
        return plain(
            CannotRead,
            "external, unsupported or overlapping chunks, or missing chunk coordinates",
        );
    }
    if damaged.is_empty() && missing.is_empty() {
        return plain(
            Healthy,
            "active chunks match their slots, raw chunks and timestamps have no checksum",
        );
    }
    let mut d = src.to_vec();
    let mut lost = Vec::new();
    let mut fixed = 0;
    for (slot, c) in damaged {
        let mut trial = c.payload(src).to_vec();
        if stream::repair(&mut trial, c.kind, Some(slot), &mut work).is_some() {
            d[c.start..c.end].copy_from_slice(&trial);
            fixed += 1
        } else {
            lost.push(slot)
        }
    }
    let mut restored = 0;
    if !missing.is_empty() {
        let mut candidates = [0u32; 1024];
        for at in (8192..src.len()).step_by(SECTOR) {
            if used[at / SECTOR] {
                continue;
            }
            let Some(c) = Chunk::read(src, at) else {
                continue;
            };
            if !matches!(c.kind, 1 | 2) || used[at / SECTOR..c.end.div_ceil(SECTOR)].contains(&true)
            {
                continue;
            }
            if let Some(slot) =
                stream::unpack(c.payload(src), c.kind, &mut work).and_then(|x| x.slot())
            {
                let v = &mut candidates[slot];
                *v = if *v == 0 { c.location() } else { u32::MAX }
            }
            if work.limited {
                break;
            }
        }
        for slot in missing {
            let l = candidates[slot];
            if work.limited || l == 0 || l == u32::MAX {
                lost.push(slot);
                continue;
            }
            let first = (l >> 8) as usize;
            let range = &mut used[first..first + (l & 255) as usize];
            if range.contains(&true) {
                lost.push(slot);
                continue;
            }
            range.fill(true);
            d[slot * 4..slot * 4 + 4].copy_from_slice(&l.to_be_bytes());
            restored += 1;
        }
    }
    let list = lost
        .iter()
        .map(|i| format!("{} ({},{})", i, i % 32, i / 32))
        .collect::<Vec<_>>()
        .join(", ");
    let mut note = if lost.is_empty() {
        format!(
            "{fixed} checksummed chunks repaired, {restored} locations recovered from coordinates"
        )
    } else {
        format!("{fixed} checksummed chunks repaired, {restored} locations recovered, unreadable chunk slots left in place: {list}")
    };
    let verdict = if !lost.is_empty() {
        if restored > 0 {
            Rebuilt
        } else if fixed > 0 {
            Likely
        } else {
            Broken
        }
    } else if fixed == 1 && restored == 0 && !raw {
        Proven
    } else {
        Likely
    };
    if verdict != Broken {
        note.push_str(", timestamps, unused sectors and raw values cannot be checked");
    }
    Mended { detail: Default::default(),
        kind: "region",
        verdict,
        output: (verdict != Broken && d != src).then_some(d),
        note,
    }
}
