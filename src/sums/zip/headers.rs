use super::{le16, le32, Budget, CENTRAL, DESCRIPTOR, END, LOCAL, MAX_ENTRIES};
use std::ops::Range;

pub(super) const RESERVED_FLAGS: usize = 0xd780;
const WIDE: u32 = u32::MAX;

fn wide(d: &[u8], p: usize) -> Option<usize> {
    let v = u64::from_le_bytes(d.get(p..p + 8)?.try_into().ok()?);
    usize::try_from(v).ok()
}

#[derive(Clone, Copy)]
pub(super) struct Field {
    pub pos: usize,
    pub width: usize,
    pub value: usize,
}

impl Field {
    pub fn read(d: &[u8], pos: usize, width: usize) -> Option<Self> {
        let bytes = d.get(pos..pos + width)?;
        let value = match width {
            2 => le16(bytes, 0),
            4 => le32(bytes, 0) as usize,
            8 => wide(bytes, 0)?,
            _ => return None,
        };
        Some(Self { pos, width, value })
    }
}

#[derive(Clone, Copy)]
pub(super) struct Facts {
    pub crc: Field,
    pub packed: Field,
    pub size: Field,
}

impl Facts {
    pub fn read(d: &[u8], pos: usize, width: usize) -> Option<Self> {
        Some(Self {
            crc: Field::read(d, pos, 4)?,
            packed: Field::read(d, pos + 4, width)?,
            size: Field::read(d, pos + 4 + width, width)?,
        })
    }
    pub fn values(self) -> [usize; 3] {
        [self.crc.value, self.packed.value, self.size.value]
    }
    pub fn wide(self) -> bool {
        self.packed.width == 8 || self.size.width == 8
    }
    pub fn compatible(self, actual: Self) -> bool {
        self.values()
            .into_iter()
            .zip(actual.values())
            .all(|(v, a)| v == 0 || v == a)
    }
}

pub(super) struct Header {
    pub pos: usize,
    pub flags: usize,
    pub method: usize,
    pub name: Range<usize>,
    pub facts: Facts,
    pub offset: Option<Field>,
    pub end: usize,
}

impl Header {
    pub fn read(d: &[u8], p: usize, central: bool) -> Option<Self> {
        let h = p + if central { 46 } else { 30 };
        let base = p + if central { 6 } else { 4 };
        let sig = if central { CENTRAL } else { LOCAL };
        let fixed = d.get(p..h)?;
        if !super::super::close(fixed, sig) {
            return None;
        }
        let flags = le16(d, base + 2);
        let method = le16(d, base + 4);
        if flags & !(0x80e | RESERVED_FLAGS) != 0 || !matches!(method, 0 | 8) || le16(d, base) > 45
        {
            return None;
        }
        let name = h..h + le16(d, base + 22);
        let end = name.end + le16(d, base + 24);
        let mut q = name.end;
        d.get(q..end)?;
        if name.is_empty() || (flags & 0x800 != 0 && std::str::from_utf8(&d[name.clone()]).is_err())
        {
            return None;
        }
        let mut extra = None;
        while q < end {
            if q + 4 > end {
                return None;
            }
            let next = q + 4 + le16(d, q + 2);
            if next > end {
                return None;
            }
            if le16(d, q) == 1 && extra.replace(q + 4..next).is_some() {
                return None;
            }
            q = next;
        }
        let mut facts = Facts::read(d, base + 10, 4)?;
        let mut offset = if central {
            Some(Field::read(d, p + 42, 4)?)
        } else {
            None
        };
        let mut disk = if central { le16(d, p + 34) } else { 0 };
        if let Some(mut r) = extra {
            if le16(d, base) < 45 {
                return None;
            }
            for f in [&mut facts.size, &mut facts.packed]
                .into_iter()
                .chain(offset.iter_mut())
            {
                if f.value == WIDE as usize {
                    *f = Field::read(d, r.start, 8)?;
                    r.start += 8;
                }
            }
            if disk == 65535 {
                disk = Field::read(d, r.start, 4)?.value;
                r.start += 4;
            }
            if r.start > r.end {
                return None;
            }
        } else if facts.size.value == WIDE as usize
            || facts.packed.value == WIDE as usize
            || offset.is_some_and(|v| v.value == WIDE as usize)
        {
            return None;
        }
        if central
            && (le16(d, p + 36) & !7 != 0
                || (disk != 0 && (!disk.is_power_of_two() || le16(d, p + 34) == 65535)))
        {
            return None;
        }
        let end = end + if central { le16(d, p + 32) } else { 0 };
        (end <= d.len()).then_some(Self {
            pos: p,
            flags,
            method,
            name,
            facts,
            offset,
            end,
        })
    }

    pub fn descriptor(&self, d: &[u8], end: usize) -> Option<(Facts, usize)> {
        let width = if self.facts.wide() { 8 } else { 4 };
        let pos = end.checked_sub(4 + width * 2)?;
        let facts = Facts::read(d, pos, width)?;
        if !self.facts.compatible(facts) {
            return None;
        }
        let start = if pos >= 4
            && &d[pos - 4..pos] == DESCRIPTOR
            && facts.packed.value != pos.checked_sub(self.end)?
        {
            pos - 4
        } else {
            pos
        };
        Some((facts, start))
    }
}

pub(super) fn rows(d: &[u8]) -> Option<Vec<(usize, usize)>> {
    let Extent { end, count, size, .. } = Extent::read(d, locate(d)?)?;
    let mut p = end.checked_sub(size).filter(|_| count <= MAX_ENTRIES)?;
    let mut list = Vec::new();
    for _ in 0..count {
        let c = d.get(p..p + 46).filter(|c| c.starts_with(CENTRAL))?;
        let at = le32(c, 42) as usize;
        let l = d.get(at..at.checked_add(30)?).filter(|l| l.starts_with(LOCAL))?;
        if le16(l, 6) != le16(c, 8) || le16(l, 8) != le16(c, 10) {
            return None;
        }
        list.push((p, at));
        p += 46 + le16(c, 28) + le16(c, 30) + le16(c, 32);
    }
    (p == end).then_some(list)
}

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Foreign {
    No,
    Locked,
    Packed,
}

pub(super) fn foreign(d: &[u8]) -> Foreign {
    let mut found = Foreign::No;
    for (c, _) in rows(d).unwrap_or_default() {
        let (flags, method) = (le16(d, c + 8), le16(d, c + 10));
        if flags & 0x2040 != 0 || !matches!(method, 0 | 8 | 99) {
            return Foreign::Packed;
        }
        if flags & 1 != 0 {
            found = Foreign::Locked;
        }
    }
    found
}

pub(super) struct Directory {
    pub entries: Vec<Header>,
    pub start: usize,
    pub declared: usize,
    pub eocd: usize,
}

pub(super) fn locate(d: &[u8]) -> Option<usize> {
    let lo = d.len().saturating_sub(65557 + 10240);
    let mut result = None;
    let mut padding = 0;
    for &v in d.iter().rev().take(10240) {
        if v != 0 {
            break;
        }
        padding += 1
    }
    for (i, w) in d[lo..].windows(22).enumerate().rev() {
        let end = lo + i + 22 + le16(w, 20);
        if end <= d.len() && end >= d.len() - padding && super::super::close(w, END) {
            if w.starts_with(END) {
                return Some(lo + i);
            }
            result = Some(lo + i);
        }
    }
    result
}

struct Extent {
    end: usize,
    count: usize,
    size: usize,
    declared: usize,
}

impl Extent {
    fn read(d: &[u8], eocd: usize) -> Option<Self> {
        let e = d.get(eocd..eocd + 22)?;
        if e[4..8] != [0; 4] || le16(e, 8) != le16(e, 10) {
            return None;
        }
        let mut count = le16(e, 10);
        let mut size = le32(e, 12) as usize;
        let mut declared = le32(e, 16) as usize;
        let mut end = eocd;
        if eocd >= 20 && d[eocd - 20..].starts_with(b"PK\x06\x07") {
            let locator = eocd - 20;
            if le32(d, locator + 4) != 0 || le32(d, locator + 16) != 1 {
                return None;
            }
            end = locator.checked_sub(56)?;
            if !d[end..].starts_with(b"PK\x06\x06")
                || wide(d, end + 4)? != 44
                || le32(d, end + 16) != 0
                || le32(d, end + 20) != 0
                || wide(d, end + 24)? != wide(d, end + 32)?
            {
                return None;
            }
            for (v, limit, pos) in [
                (&mut count, 65535, 32),
                (&mut size, WIDE as usize, 40),
                (&mut declared, WIDE as usize, 48),
            ] {
                let full = wide(d, end + pos)?;
                if *v != limit && *v != full {
                    return None;
                }
                *v = full;
            }
            if wide(d, locator + 8)? != declared.checked_add(size)? {
                return None;
            }
        }
        Some(Self {
            end,
            count,
            size,
            declared,
        })
    }
}

impl Directory {
    pub fn shortened(d: &[u8], eocd: usize) -> Option<(usize, usize)> {
        let e = Extent::read(d, eocd)?;
        (e.declared <= e.end
            && e.size > e.end - e.declared
            && e.size <= super::super::LIMIT
            && e.count <= MAX_ENTRIES)
            .then_some((e.declared, e.count))
    }
    pub fn read(d: &[u8], eocd: usize, budget: &mut Budget) -> Option<Self> {
        let Extent {
            end,
            count,
            size,
            declared,
        } = Extent::read(d, eocd)?;
        if count > MAX_ENTRIES {
            return budget.stop();
        }
        let start = end.checked_sub(size)?;
        let mut p = start;
        let mut entries = Vec::new();
        let mut names = 0;
        for _ in 0..count {
            let h = Header::read(d, p, true)?;
            names += h.name.len();
            if names > 4 << 20 {
                return budget.stop();
            }
            p = h.end;
            entries.push(h);
        }
        if p != end || (entries.is_empty() && start != 0) {
            return None;
        }
        entries.sort_by_key(|h| h.offset.map(|v| v.value));
        Some(Self {
            entries,
            start,
            declared,
            eocd,
        })
    }
}
