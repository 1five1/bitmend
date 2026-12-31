mod bits;
mod blake;
mod changes;
mod feed;
mod five;
mod ppmd;
mod three;
mod two;
mod window;

use super::{crc, le16, le32, Budget, Parts, LIMIT};
use crate::png::{crc32, crc_update};
use std::io::{self, Read, Write};
use std::ops::Range;

enum Mistake {
    Data,
}

impl From<Mistake> for io::Error {
    fn from(_: Mistake) -> Self {
        io::ErrorKind::InvalidData.into()
    }
}

#[derive(Clone, Copy, PartialEq)]
enum How {
    Stored,
    Two,
    Three,
    Five(u64, u8),
    Unknown,
}

enum Unpacker {
    Two(Box<two::Two>),
    Three(Box<three::Three>),
    Five(Box<five::Five>),
}

impl Unpacker {
    fn new(how: How) -> Option<Self> {
        Some(match how {
            How::Two => Self::Two(Box::new(two::Two::new())),
            How::Three => Self::Three(Box::new(three::Three::new())),
            How::Five(..) => Self::Five(Box::new(five::Five::new())),
            _ => return None,
        })
    }

    fn unpack(&mut self, how: How, raw: &[u8], cut: bool, size: u64, out: &mut dyn Write) -> io::Result<()> {
        let len = raw.len() as u64;
        let mut packed = Supply { raw, cut };
        match (self, how) {
            (Self::Two(u), How::Two) => u.unpack(&mut packed, len, size, out),
            (Self::Three(u), How::Three) => u.unpack(&mut packed, len, size, out),
            (Self::Five(u), How::Five(far, version)) => u.unpack(&mut packed, far, version, size, out),
            _ => Err(Mistake::Data.into()),
        }
    }

    fn rest(&mut self, out: &mut dyn Write) -> io::Result<()> {
        match self {
            Self::Two(u) => u.rest(out),
            Self::Three(u) => u.rest(out),
            Self::Five(u) => u.rest(out),
        }
    }
}

#[derive(Clone, Copy)]
enum Check {
    Crc(u32),
    Blake([u8; 32]),
    None,
}

struct Sum(u32, u64, Option<Box<blake::Blake>>);

impl Sum {
    fn new(check: Check) -> Self {
        Sum(!0, 0, matches!(check, Check::Blake(_)).then(|| Box::new(blake::Blake::new())))
    }

    fn fits(self, check: Check) -> bool {
        match (check, self.2) {
            (Check::Crc(crc), _) => !self.0 == crc,
            (Check::Blake(want), Some(b)) => b.finish() == want,
            _ => false,
        }
    }
}

impl Write for Sum {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match &mut self.2 {
            Some(b) => b.update(bytes),
            None => self.0 = crc_update(self.0, bytes),
        }
        self.1 += bytes.len() as u64;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

struct Supply<'a> {
    raw: &'a [u8],
    cut: bool,
}

impl Read for Supply<'_> {
    fn read(&mut self, to: &mut [u8]) -> io::Result<usize> {
        if self.cut && self.raw.is_empty() {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        self.raw.read(to)
    }
}

struct Packed {
    name: String,
    data: Range<usize>,
    packed: usize,
    size: u64,
    check: Check,
    how: How,
    solid: bool,
}

pub(super) const MAGIC: &[u8] = b"Rar!\x1a\x07";

fn number(d: &[u8], p: &mut usize) -> Option<usize> {
    let mut n = 0u64;
    for i in 0..9 {
        let b = *d.get(*p)?;
        *p += 1;
        n |= ((b & 127) as u64) << (7 * i);
        if b < 128 {
            return (n <= LIMIT as u64).then_some(n as usize);
        }
    }
    None
}
fn size(d: &[u8], five: bool) -> Option<usize> {
    if five {
        let mut p = 4;
        let n = number(d, &mut p)?;
        (n <= 2 << 20 && p <= 7).then_some(n + p)
    } else {
        le16(d.get(..7)?, 5).checked_sub(7).map(|n| n + 7)
    }
}
fn valid(h: &[u8], five: bool) -> bool {
    if five {
        h.len() >= 7 && crc32(&h[4..]) == le32(h, 0)
    } else {
        h.len() >= 7 && crc32(&h[2..]) as u16 as usize == le16(h, 0)
    }
}

enum Item {
    Main,
    File(Packed),
    Beside(usize),
    End,
}
fn parse4(h: &[u8]) -> Option<Item> {
    let flags = le16(h, 3);
    match h[2] {
        0x73 if flags & 0x81 == 0 && h.len() >= 13 => Some(Item::Main),
        0x74 if h.len() >= 32 && flags & 7 == 0 && flags & 0x8000 != 0 => {
            let packed = le32(h, 7) as usize;
            let unpacked = le32(h, 11) as usize;
            let p = if flags & 256 != 0 {
                if h.len() < 40 || le32(h, 32) != 0 || le32(h, 36) != 0 {
                    return None;
                }
                40
            } else {
                32
            };
            let name = h.get(p..p + le16(h, 26))?;
            if name.is_empty()
                || name[0] == 0
                || (flags & 0x200 == 0 && name.contains(&0))
                || (h[25] == 0x30 && packed != unpacked)
                || packed > LIMIT
                || !(0x30..=0x35).contains(&h[25])
            {
                return None;
            }
            if flags & 0xe0 == 0xe0 && packed == 0 {
                return Some(Item::Beside(0));
            }
            let how = match (h[25], h[24]) {
                (0x30, _) => How::Stored,
                (_, 20 | 26) => How::Two,
                (_, 29) => How::Three,
                _ => How::Unknown,
            };
            let plain = name.split(|&b| b == 0).next().unwrap_or(name);
            Some(Item::File(Packed {
                name: String::from_utf8_lossy(&plain[..plain.len().min(512)]).replace('\\', "/"),
                data: 0..0,
                packed,
                size: unpacked as u64,
                check: Check::Crc(le32(h, 16)),
                how,
                solid: flags & 16 != 0,
            }))
        }
        0x7b if flags & 1 == 0 => Some(Item::End),
        0x75..=0x7a if h.len() >= 11 || flags & 0x8000 == 0 => Some(Item::Beside(if flags & 0x8000 != 0 { le32(h, 7) as usize } else { 0 })),
        _ => None,
    }
}
fn parse5(h: &[u8]) -> Option<Item> {
    let mut p = 4;
    number(h, &mut p)?;
    let kind = number(h, &mut p)?;
    let flags = number(h, &mut p)?;
    if flags & 24 != 0 {
        return None;
    }
    let extra = if flags & 1 != 0 {
        number(h, &mut p)?
    } else {
        0
    };
    let packed = if flags & 2 != 0 {
        number(h, &mut p)?
    } else {
        0
    };
    let data = h.get(..h.len().checked_sub(extra)?)?;
    match kind {
        1 if packed == 0 && number(data, &mut p)? & 1 == 0 => Some(Item::Main),
        2 => {
            let file = number(data, &mut p)?;
            let unpacked = number(data, &mut p)?;
            number(data, &mut p)?;
            if file & 2 != 0 {
                p += 4
            }
            let mut check = if file & 4 != 0 {
                let c = le32(data.get(p..p + 4)?, 0);
                p += 4;
                Check::Crc(c)
            } else {
                Check::None
            };
            let method = number(data, &mut p)?;
            number(data, &mut p)?;
            let len = number(data, &mut p)?;
            if len == 0 || p + len != data.len() || data[p..].contains(&0) {
                return None;
            }
            let name = std::str::from_utf8(&data[p..])
                .ok()?
                .chars()
                .take(512)
                .collect();
            let mut link = false;
            p = data.len();
            while p < h.len() {
                let len = number(h, &mut p)?;
                let end = p + len;
                match number(h.get(..end)?, &mut p)? {
                    1 => return None,
                    2 if h.get(p) == Some(&0) => check = Check::Blake(h.get(p + 1..p + 33)?.try_into().ok()?),
                    5 => link = true,
                    _ => {}
                }
                p = end
            }
            if (file & 1 != 0 || link) && packed == 0 {
                return Some(Item::Beside(0));
            }
            let (version, step) = (method & 63, (method >> 10) as u32);
            let how = match (method & 0x380, version) {
                (0, _) => How::Stored,
                (_, 0) => How::Five(0x2_0000 << (step & 15), 0),
                (_, 1) => How::Five((0x2_0000u64 << (step & 31).min(23)) / 32 * (32 + (step as u64 >> 5 & 31)), 1),
                _ => How::Unknown,
            };
            Some(Item::File(Packed {
                name,
                data: 0..0,
                packed,
                size: if file & 8 != 0 { u64::MAX } else { unpacked as u64 },
                check,
                how,
                solid: method & 64 != 0,
            }))
        }
        3 => Some(Item::Beside(packed)),
        5 if packed == 0 && number(data, &mut p)? & 1 == 0 => Some(Item::End),
        _ => None,
    }
}
fn parse(h: &[u8], five: bool) -> Option<Item> {
    if five {
        parse5(h)
    } else {
        parse4(h)
    }
}

fn old_edits(d: &[u8], single: bool, budget: &mut Budget) -> Option<Vec<crc::Edit>> {
    if !single && d.len() > 4096 {
        return None;
    }
    budget.spend(d.len() * if single { 8 } else { 256 })?;
    let delta = crc32(&d[2..]) as u16 ^ le16(d, 0) as u16;
    let mut edits = Vec::new();
    let mut effect = 0xedb88320u32;
    let mut heads = if single {
        Vec::new()
    } else {
        vec![usize::MAX; 65536]
    };
    let mut links: Vec<(usize, u8, usize)> = Vec::new();
    for i in (0..d.len()).rev() {
        let mut table = [0u16; 256];
        for bit in (0..8).rev() {
            let mask = 1u8 << bit;
            let value = if i < 2 {
                (mask as u16) << (8 * i)
            } else {
                let v = effect as u16;
                effect = (effect >> 1) ^ if effect & 1 != 0 { 0xedb88320 } else { 0 };
                v
            };
            if matches!(i, 5 | 6) {
                continue;
            }
            if single {
                if value == delta {
                    edits.push(vec![(i, mask)])
                }
            } else {
                let mut k = heads[(delta ^ value) as usize];
                while k != usize::MAX {
                    let (j, m, next) = links[k];
                    if i != j {
                        edits.push(vec![(i, mask), (j, m)])
                    }
                    if edits.len() > 128 {
                        return None;
                    }
                    k = next;
                }
                links.push((i, mask, heads[value as usize]));
                heads[value as usize] = links.len() - 1;
                let width = 1 << (7 - bit);
                for j in 0..width {
                    table[width + j] = table[j] ^ value
                }
            }
        }
        if !single && !matches!(i, 5 | 6) {
            for (v, &c) in table.iter().enumerate().skip(1) {
                if c == delta {
                    edits.push(vec![(i, (v as u8).reverse_bits())])
                }
            }
        }
        if edits.len() > 128 {
            return None;
        }
    }
    Some(edits)
}

fn old_header(d: &mut [u8], budget: &mut Budget) -> Option<(usize, Item, bool)> {
    let original = le16(d.get(..7)?, 5);
    let mut answer = None;
    for n in 7..=d.len().min(65535) {
        let diff = original ^ n;
        if diff.count_ones() > 2 && diff > 255 && diff & 255 != 0 {
            continue;
        }
        let h = &mut d[..n];
        h[5..7].copy_from_slice(&(n as u16).to_le_bytes());
        budget.spend(n)?;
        let edits = if valid(h, false) {
            vec![Vec::new()]
        } else if diff == 0 || diff.is_power_of_two() {
            old_edits(h, diff != 0, budget)?
        } else {
            continue;
        };
        for edit in edits {
            crc::flip(h, &edit);
            let ok = valid(h, false) && parse4(h).is_some();
            crc::flip(h, &edit);
            if ok && answer.replace((n, edit)).is_some() {
                return None;
            }
        }
    }
    let (n, edit) = answer?;
    d[5..7].copy_from_slice(&(n as u16).to_le_bytes());
    crc::flip(d, &edit);
    Some((n, parse4(&d[..n])?, true))
}

fn header(d: &mut [u8], five: bool, budget: &mut Budget) -> Option<(usize, Item, bool)> {
    let original = size(d, five);
    if let Some(h) = original.and_then(|n| d.get(..n)).filter(|h| valid(h, five)) {
        return Some((h.len(), parse(h, five)?, false));
    }
    if !five {
        return old_header(d, budget);
    }
    let mut answer = None;
    if let Some(n) = original.filter(|&n| n <= d.len()) {
        let h = &mut d[..n];
        let edits = crc::Crc::Zip.solve(4..n, Some(0), crc32(&h[4..]) ^ le32(h, 0), budget)?;
        for edit in edits {
            crc::flip(h, &edit);
            let ok = size(h, five) == Some(n) && valid(h, five) && parse(h, five).is_some();
            crc::flip(h, &edit);
            if ok && answer.replace(edit).is_some() {
                return None;
            }
        }
    }
    for i in 4..7 {
        let old = *d.get(i)?;
        for v in 0..=255 {
            if v == old {
                continue;
            }
            d[i] = v;
            let n = size(d, five);
            if n != original {
                if let Some(h) = n.and_then(|n| d.get(..n)) {
                    budget.spend(h.len())?;
                    if valid(h, five)
                        && parse(h, five).is_some()
                        && answer.replace(vec![(i, v ^ old)]).is_some()
                    {
                        return None;
                    }
                }
            }
        }
        d[i] = old;
    }
    crc::flip(d, &answer?);
    let n = size(d, five)?;
    Some((n, parse(&d[..n], five)?, true))
}

enum Outcome {
    Good,
    Bad,
    Unknown,
}

#[derive(Default)]
struct Chain(Option<Unpacker>, bool, bool);

impl Chain {
    fn run(&mut self, d: &[u8], f: &Packed, out: &mut dyn Write) -> Outcome {
        let mut raw = &d[f.data.clone()];
        let mut whole = raw.len() == f.packed;
        let solid = super::zip::blank(raw);
        if f.how != How::Stored && solid < raw.len() && self.2 {
            (raw, whole) = (&raw[..solid], false);
        }
        let mut sum = Sum::new(f.check);
        let mut both = |b: &[u8]| -> io::Result<()> {
            sum.write_all(b)?;
            out.write_all(b)
        };
        struct Tee<'a>(&'a mut dyn FnMut(&[u8]) -> io::Result<()>);
        impl Write for Tee<'_> {
            fn write(&mut self, b: &[u8]) -> io::Result<usize> {
                (self.0)(b).map(|()| b.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let done = if f.how == How::Stored {
            both(raw).is_ok()
        } else {
            if !f.solid {
                (self.0, self.1) = (None, false);
            }
            let Some(mut unpacker) = self.0.take().or_else(|| Unpacker::new(f.how)) else { return Outcome::Unknown };
            if self.1 {
                return Outcome::Bad;
            }
            self.1 = true;
            match unpacker.unpack(f.how, raw, !whole, f.size, &mut Tee(&mut both)) {
                Ok(()) => {
                    self.0 = Some(unpacker);
                    self.1 = false;
                    true
                }
                Err(e) if e.kind() == io::ErrorKind::Unsupported => return Outcome::Unknown,
                Err(_) => {
                    let _ = unpacker.rest(&mut Tee(&mut both));
                    false
                }
            }
        };
        if !done || !whole {
            return Outcome::Bad;
        }
        if matches!(f.check, Check::None) {
            return Outcome::Unknown;
        }
        if (f.size == u64::MAX || sum.1 == f.size) && sum.fits(f.check) {
            return Outcome::Good;
        }
        if f.how != How::Stored {
            (self.0, self.1) = (None, true);
        }
        Outcome::Bad
    }
}

fn mended(d: &mut [u8], f: &Packed, budget: &mut Budget) -> Option<()> {
    if super::erased(&d[f.data.clone()]) || f.data.len() != f.packed {
        return None;
    }
    if let (How::Stored, Check::Crc(crc)) = (f.how, f.check) {
        let edits = crc::Crc::Zip.solve(f.data.clone(), None, crc32(&d[f.data.clone()]) ^ crc, budget)?;
        if let [edit] = &edits[..] {
            crc::flip(d, edit);
            return Some(());
        }
        return None;
    }
    if f.solid || f.how == How::Unknown || matches!(f.check, Check::None) || f.packed > 64 << 10 || f.size > 1 << 20 {
        return None;
    }
    if !super::patient() {
        super::cut_short();
        return None;
    }
    let base = d[f.data.clone()].to_vec();
    let bits = base.len() * 8;
    let cores = crate::disk::thread::available_parallelism().map_or(1, |n| n.get()).min(8);
    let tag = crc32(&base);
    let hit = super::hunt(tag, 0..bits, (0, bits), 256, cores, false, budget, || base.clone(), |raw, bit, budget| {
        budget.spend(f.size as usize + 4096)?;
        raw[bit / 8] ^= 1 << (bit % 8);
        let mut sum = Sum::new(f.check);
        let run = if f.how == How::Stored { sum.write_all(raw).is_ok() } else { Unpacker::new(f.how).is_some_and(|mut u| u.unpack(f.how, raw, false, f.size, &mut sum).is_ok()) };
        let good = run && sum.1 == f.size && sum.fits(f.check);
        raw[bit / 8] ^= 1 << (bit % 8);
        Some(good.then_some((bit / 8, 1u8 << (bit % 8))))
    })?;
    let (at, mask) = hit?;
    d[f.data.start + at] ^= mask;
    Some(())
}

fn onward(d: &[u8], from: usize, five: bool) -> Option<usize> {
    (from..d.len().saturating_sub(7)).find(|&p| {
        let kind = if five { d[p + 4] < 128 && d[p + 4] > 4 && matches!(d[p + 5], 2 | 3 | 5) } else { matches!(d[p + 2], 0x74 | 0x7b) };
        kind && size(&d[p..], five).and_then(|n| d.get(p..p + n)).is_some_and(|h| valid(h, five) && parse(h, five).is_some())
            || five && d[p + 5] == 1 && size(&d[p..], five).filter(|&n| n < 4096).and_then(|n| d.get(p..p + n)).is_some_and(|h| valid(h, five) && matches!(parse(h, five), Some(Item::File(_))))
    })
}

pub(super) fn repair(d: &mut Vec<u8>, budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    parts.foreign = true;
    let five = match d.get(6..8)? {
        [1, 0] => true,
        [0, _] => false,
        _ => return None,
    };
    let first = if five { 8 } else { 7 };
    let (mut p, mut changed, mut broken, mut ended) = (first, false, false, false);
    let mut files: Vec<Packed> = Vec::new();
    while p < d.len() && files.len() < 32768 {
        let start = p;
        let Some((len, item, fixed)) = header(d.get_mut(p..)?, five, budget) else {
            let sound = size(&d[p..], five).and_then(|n| d.get(p..p + n)).is_some_and(|h| valid(h, five));
            if sound {
                return None;
            }
            broken = true;
            match onward(d, p + 1, five) {
                Some(q) => p = q,
                None => break,
            }
            continue;
        };
        changed |= fixed;
        p += len;
        match item {
            Item::Main if start == first || broken => {}
            Item::Beside(n) if n <= d.len() - p => p += n,
            Item::Beside(_) => {
                broken = true;
                break;
            }
            Item::File(mut f) if start != first || broken => {
                let end = p.checked_add(f.packed)?;
                f.data = p..end.min(d.len());
                broken |= end > d.len();
                p = end.min(d.len());
                files.push(f);
            }
            Item::End => {
                if d[p..].iter().any(|&x| x != 0) {
                    return None;
                }
                ended = true;
                break;
            }
            _ => return None,
        }
    }
    broken |= !ended && (five || p < d.len());
    if files.is_empty() {
        return None;
    }
    let mut chain = Chain::default();
    let mut states = Vec::new();
    for f in &files {
        let chain_broken = f.solid && chain.1;
        let mut state = chain.run(d, f, &mut io::sink());
        if matches!(state, Outcome::Bad) && !chain_broken {
            let before = d.clone();
            if mended(d, f, budget).is_some() {
                if !f.solid {
                    chain = Chain::default();
                }
                state = chain.run(d, f, &mut io::sink());
                changed = true;
            }
            if !matches!(state, Outcome::Good) {
                *d = before;
            }
        }
        states.push(state);
    }
    let unknown = states.iter().filter(|s| matches!(s, Outcome::Unknown)).count();
    let bad = states.iter().any(|s| matches!(s, Outcome::Bad));
    if !bad && !broken {
        parts.intact = files.iter().zip(&states).filter(|(_, s)| matches!(s, Outcome::Good)).map(|(f, _)| f.name.clone()).collect();
        if unknown > 0 && (!changed || super::erased(d)) {
            return None;
        }
        parts.unconfirmed = unknown > 0;
        parts.foreign = false;
        return Some(());
    }
    parts.foreign = false;
    let mut chain = Chain(None, false, true);
    let mut out = super::zip::Pack::default();
    for (f, state) in files.iter().zip(&states) {
        let mut data = Vec::new();
        chain.run(d, f, &mut data);
        if !matches!(state, Outcome::Bad) {
            if out.put(&f.name, &data) {
                parts.intact.push(f.name.clone());
            }
            continue;
        }
        parts.damaged.push(f.name.clone());
        let raw = &d[f.data.clone()];
        let cut = raw.len() < f.packed || f.how != How::Stored && super::zip::blank(raw) < raw.len();
        let all = !cut;
        if data.len() < 64 || data.iter().all(|&b| b == 0) {
            continue;
        }
        let what = if all { "damaged".into() } else if f.size == u64::MAX { "first part".into() } else { format!("first {}", crate::detail::percent((data.len() as f64 / f.size as f64).min(0.999))) };
        if out.put(&super::zip::part_name(&f.name, &what), &data) {
            parts.pieces.push((f.name.clone(), what));
        }
    }
    *d = out.finish()?;
    parts.rebuilt = true;
    Some(())
}
