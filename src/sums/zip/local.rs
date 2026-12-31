use super::{
    checksum, deflate,
    headers::{Directory, Facts, Header},
    le16, name, Budget, Parts, CENTRAL, DESCRIPTOR, END, LOCAL, MAX_ENTRIES,
};
use std::ops::Range;

fn descriptor(d: &[u8], h: &Header, end: usize, expected: Option<Facts>) -> Option<(Facts, usize)> {
    let width = if h.facts.wide() { 8 } else { 4 };
    let mut result = None;
    for pos in [end, end + 4] {
        if pos != end && !d.get(end..)?.starts_with(DESCRIPTOR) {
            continue;
        }
        let Some(f) = Facts::read(d, pos, width) else {
            continue;
        };
        if f.packed.value == end - h.end
            && h.facts.compatible(f)
            && expected.is_none_or(|v| f.values() == v.values())
        {
            if result.replace((f, pos + 4 + 2 * width)).is_some() {
                return None;
            }
        }
    }
    result
}

fn check(
    d: &[u8],
    h: &Header,
    central: Option<&Header>,
    budget: &mut Budget,
) -> Option<(Facts, usize)> {
    if !d[h.pos..].starts_with(LOCAL) {
        return None;
    }
    if let Some(c) = central {
        if h.flags != c.flags
            || h.method != c.method
            || d[h.name.clone()] != d[c.name.clone()]
            || d[h.pos + 4..h.pos + 6] != d[c.pos + 6..c.pos + 8]
            || d[h.pos + 10..h.pos + 14] != d[c.pos + 12..c.pos + 16]
        {
            return None;
        }
    }
    let stream = h.flags & 8 != 0;
    let len = if !stream {
        h.facts.packed.value
    } else if let Some(c) = central {
        c.facts.packed.value
    } else if h.method == 8 {
        deflate::probe(&d[h.end..], budget)?.used
    } else {
        let data = &d[h.end..];
        budget.spend(data.len())?;
        let mut ends = data
            .windows(4)
            .enumerate()
            .filter(|(i, w)| *w == DESCRIPTOR && descriptor(d, h, h.end + i, None).is_some());
        let len = ends.next()?.0;
        if ends.next().is_some() {
            return None;
        }
        len
    };
    if len > d.len() - h.end {
        return None;
    }
    let end = h.end + len;
    let (facts, stop) = if stream {
        descriptor(d, h, end, central.map(|c| c.facts))?
    } else {
        (h.facts, end)
    };
    if central.is_some_and(|c| c.facts.values() != facts.values()) {
        return None;
    }
    if checksum(h.method, &d[h.end..end], budget)? != (facts.size.value, facts.crc.value as u32) {
        return None;
    }
    Some((facts, stop))
}

#[derive(Default)]
struct Archive {
    records: Vec<Range<usize>>,
    central: Vec<u8>,
    length: usize,
}

impl Archive {
    fn append(
        &mut self,
        d: &[u8],
        range: Range<usize>,
        c: Option<&Header>,
        h: &Header,
        f: Facts,
        budget: &mut Budget,
    ) -> Option<()> {
        if self.records.last().is_some_and(|r| r.end > range.start) {
            return None;
        }
        if self.central.len() > 16 << 20 {
            return budget.stop();
        }
        if let Some(c) = c {
            let offset = c.offset?;
            let at = self.central.len() + (offset.pos - c.pos);
            self.central.extend_from_slice(&d[c.pos..c.end]);
            self.central[at..at + offset.width]
                .copy_from_slice(&(self.length as u64).to_le_bytes()[..offset.width]);
        } else {
            self.central.extend_from_slice(CENTRAL);
            self.central.extend_from_slice(&[20, 0]);
            self.central.extend_from_slice(&d[h.pos + 4..h.pos + 14]);
            for value in f.values() {
                self.central
                    .extend_from_slice(&(value as u32).to_le_bytes())
            }
            self.central
                .extend_from_slice(&(h.name.len() as u16).to_le_bytes());
            self.central.extend_from_slice(&[0; 12]);
            self.central
                .extend_from_slice(&(self.length as u32).to_le_bytes());
            self.central.extend_from_slice(&d[h.name.clone()]);
        }
        self.length += range.len();
        self.records.push(range);
        Some(())
    }

    fn finish(self, d: &mut Vec<u8>, budget: &mut Budget, parts: &mut Parts) -> Option<()> {
        if self.records.is_empty() || budget.limited {
            return None;
        }
        if self.length + self.central.len() + 22 > super::super::LIMIT {
            return budget.stop();
        }
        let count = self.records.len() as u16;
        parts.replaced = d.len() - self.length;
        let mut dest = 0;
        for r in self.records {
            let n = r.len();
            if r.start != dest {
                d.copy_within(r, dest)
            }
            dest += n;
        }
        d.truncate(dest);
        d.extend_from_slice(&self.central);
        let end = d.len();
        d.extend_from_slice(END);
        d.extend_from_slice(&[0; 4]);
        d.extend_from_slice(&count.to_le_bytes());
        d.extend_from_slice(&count.to_le_bytes());
        d.extend_from_slice(&(self.central.len() as u32).to_le_bytes());
        d.extend_from_slice(&(self.length as u32).to_le_bytes());
        d.extend_from_slice(&[0; 2]);
        let verified = Directory::read(d, end, budget)?;
        if !super::inspect(d, &verified, budget)?.empty() {
            return None;
        }
        parts.rebuilt = true;
        Some(())
    }
}

pub(super) fn recover(
    d: &mut Vec<u8>,
    dir: &Directory,
    budget: &mut Budget,
    parts: &mut Parts,
) -> Option<()> {
    let shift = dir.declared.checked_sub(dir.start)?;
    let end = super::payload_end(d, dir.start);
    let mut out = Archive::default();
    for (index, c) in dir.entries.iter().enumerate() {
        let pos = c.offset?.value;
        let label = name(&d[c.name.clone()]);
        let mut found = None;
        for p in [
            Some(pos),
            (shift > 0).then(|| pos.checked_sub(shift)).flatten(),
        ]
        .into_iter()
        .flatten()
        {
            if p >= end || !d[p..].starts_with(LOCAL) {
                continue;
            }
            let Some(h) = Header::read(&d[..end], p, false) else {
                continue;
            };
            if let Some((f, stop)) = check(d, &h, Some(c), budget) {
                if stop > end || found.replace((h, f, stop)).is_some() {
                    return None;
                }
            }
        }
        if let Some((h, f, stop)) = found {
            out.append(d, h.pos..stop, Some(c), &h, f, budget)?;
            parts.intact.push(label)
        } else {
            if shift == 0 && pos < end {
                let next = dir
                    .entries
                    .get(index + 1)
                    .and_then(|e| e.offset)
                    .map_or(end, |o| o.value.min(end));
                let span = d.get(pos.saturating_sub(511)..(next + 511).min(end))?;
                if super::super::erased(span) {
                    if d[pos..].starts_with(LOCAL) && Header::read(&d[..end], pos, false).is_none()
                    {
                        return None;
                    }
                }
            }
            if pos + 30 < end {
                let declared = pos + 30 + le16(d, pos + 26) + le16(d, pos + 28);
                let start = if d[pos..].starts_with(LOCAL) && declared < end { declared } else { pos + 30 + c.name.len() };
                let stop = start.saturating_add(c.facts.packed.value).min(end);
                if start < stop {
                    parts.torn.push(super::Torn { label: label.clone(), method: c.method, data: start..stop, size: c.facts.size.value, cut: stop - start < c.facts.packed.value });
                }
            }
            parts.damaged.push(label)
        }
    }
    if parts.damaged.is_empty() || parts.intact.is_empty() {
        return None;
    }
    out.finish(d, budget, parts)
}

fn torn(d: &[u8], h: &Header, label: String) -> super::Torn {
    let streamed = h.flags & 8 != 0;
    let stop = if streamed { d.len() } else { h.end.saturating_add(h.facts.packed.value).min(d.len()) };
    let cut = if streamed { !d[h.end..].windows(4).any(|w| w == CENTRAL) } else { stop - h.end < h.facts.packed.value };
    super::Torn { label, method: h.method, data: h.end..stop, size: if streamed { 0 } else { h.facts.size.value }, cut }
}

pub(super) fn scan(d: &mut Vec<u8>, budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    let mut out = Archive::default();
    let mut p = 0;
    while let Some(k) = d.get(p..)?.windows(4).position(|w| w == LOCAL) {
        let at = p + k;
        p = at + 4;
        let Some(h) = Header::read(d, at, false).filter(|h| h.flags & super::RESERVED_FLAGS == 0) else { continue };
        if parts.intact.len() + parts.damaged.len() >= MAX_ENTRIES {
            break;
        }
        let label = name(&d[h.name.clone()]);
        if let Some((f, end)) = check(d, &h, None, budget) {
            out.append(d, at..end, None, &h, f, budget)?;
            parts.intact.push(label);
            p = end;
        } else {
            let t = torn(d, &h, label.clone());
            if h.method == 0 && h.flags & 8 == 0 && t.data.len() == h.facts.packed.value {
                p = t.data.end;
            }
            parts.torn.push(t);
            parts.damaged.push(label);
        }
    }
    if parts.intact.is_empty() {
        return None;
    }
    out.finish(d, budget, parts)
}

pub(super) fn rebuild(
    d: &mut Vec<u8>,
    budget: &mut Budget,
    parts: &mut Parts,
    expected: Option<(usize, usize)>,
) -> Option<()> {
    let mut out = Archive::default();
    let mut p = 0;
    let mut names = 0;
    while d[p..].starts_with(LOCAL) {
        if parts.intact.len() + parts.damaged.len() >= MAX_ENTRIES || names > 4 << 20 {
            return budget.stop();
        }
        if p + 30 > d.len() {
            break;
        }
        let header_end = p + 30 + le16(d, p + 26);
        if header_end + le16(d, p + 28) > d.len() {
            if let Some(raw) = d.get(p + 30..header_end) {
                parts.damaged.push(name(raw))
            }
            break;
        }
        let h = Header::read(d, p, false)?;
        if h.flags & super::RESERVED_FLAGS != 0 {
            return None;
        }
        names += h.name.len();
        let label = name(&d[h.name.clone()]);
        let known = h.flags & 8 == 0 && h.facts.packed.value <= d.len() - h.end;
        let mut good = check(d, &h, None, budget);
        if good.is_none() && known {
            let range = h.end..h.end + h.facts.packed.value;
            let before = d[range.clone()].to_vec();
            if super::fix_data(h.method, &mut d[range.clone()], h.facts.size.value, h.facts.crc.value as u32, budget).is_some() {
                good = check(d, &h, None, budget);
            }
            if good.is_none() {
                d[range].copy_from_slice(&before);
            }
        }
        if let Some((f, end)) = good {
            out.append(d, p..end, None, &h, f, budget)?;
            parts.intact.push(label);
            p = end;
        } else {
            parts.torn.push(torn(d, &h, label.clone()));
            parts.damaged.push(label);
            if h.flags & 8 != 0 || h.facts.packed.value > d.len() - h.end {
                break;
            }
            p = h.end + h.facts.packed.value;
        }
    }
    if expected.is_none()
        && d[p..]
            .windows(22)
            .enumerate()
            .any(|(i, w)| w.starts_with(END) && p + i + 22 + le16(w, 20) <= d.len())
    {
        return None;
    }
    if let Some((start, count)) = expected {
        if p != start || parts.intact.len() != count || !parts.damaged.is_empty() {
            return None;
        }
    } else if !d[p..].starts_with(LOCAL)
        && !d[p..].starts_with(CENTRAL)
        && !CENTRAL.starts_with(&d[p..])
        && !d[p..].starts_with(&[0; 512])
    {
        return None;
    }
    if matches!(d.len() - p, 1 | 2) {
        return None;
    }
    out.finish(d, budget, parts)
}
