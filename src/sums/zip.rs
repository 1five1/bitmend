mod headers;
mod local;
pub(super) mod lock;
mod partial;
pub(crate) use partial::{blank, named as part_name, Pack, Torn};
use super::{
    crc::{flip, Crc},
    deflate, le16, le32, Budget, Parts,
};
use crate::png::crc32;
use headers::{Directory, Foreign, Field, Header, RESERVED_FLAGS};
use std::ops::Range;

const LOCAL: &[u8] = b"PK\x03\x04";
const CENTRAL: &[u8] = b"PK\x01\x02";
const END: &[u8] = b"PK\x05\x06";
const DESCRIPTOR: &[u8] = b"PK\x07\x08";
const MAX_ENTRIES: usize = 32768;

fn name(d: &[u8]) -> String {
    String::from_utf8_lossy(d).into_owned()
}

fn checksum(method: usize, data: &[u8], budget: &mut Budget) -> Option<(usize, u32)> {
    budget.spend(data.len())?;
    match method {
        0 => Some((data.len(), crc32(data))),
        8 => {
            let g = deflate::probe(data, budget)?;
            (g.used == data.len()).then_some((g.size, g.crc))
        }
        _ => None,
    }
}

pub(super) fn fix_data(
    method: usize,
    data: &mut [u8],
    size: usize,
    crc: u32,
    budget: &mut Budget,
) -> Option<()> {
    if super::erased(data) {
        return None;
    }
    match method {
        0 if data.len() == size => {
            let changes = Crc::Zip.solve(0..size, None, crc32(data) ^ crc, budget)?;
            if changes.len() != 1 {
                return None;
            }
            flip(data, &changes[0]);
            (crc32(data) == crc).then_some(())
        }
        8 => deflate::fix(data, size, crc, false, budget).map(|_| ()),
        _ => None,
    }
}

fn payload_end(d: &[u8], start: usize) -> usize {
    if start < 32 || &d[start - 16..start] != b"APK Sig Block 42" {
        return start;
    }
    let footer = &d[start - 24..start - 16];
    let size = le32(footer, 0) as usize;
    if le32(footer, 4) != 0 || size < 24 || size > start - 8 {
        return start;
    }
    let p = start - 8 - size;
    if &d[p..p + 8] == footer {
        p
    } else {
        start
    }
}

#[derive(Default)]
struct Plan {
    fields: Vec<(Field, usize)>,
    data: Vec<(Range<usize>, usize, usize, u32)>,
    framing: bool,
}

impl Plan {
    fn field(&mut self, f: Field, v: usize) {
        if f.value != v {
            self.fields.push((f, v))
        }
    }
    fn signature(&mut self, d: &[u8], pos: usize, sig: &[u8]) -> Option<()> {
        if !d[pos..].starts_with(sig) {
            self.field(Field::read(d, pos, 4)?, le32(sig, 0) as usize);
            self.framing = true;
        }
        Some(())
    }

    fn empty(&self) -> bool {
        self.fields.is_empty() && self.data.is_empty()
    }

    fn apply(&self, d: &mut [u8], budget: &mut Budget) -> Option<()> {
        let mut whole = true;
        for (range, method, size, crc) in &self.data {
            let before = d[range.clone()].to_vec();
            if fix_data(*method, &mut d[range.clone()], *size, *crc, budget).is_none() {
                d[range.clone()].copy_from_slice(&before);
                whole = false;
            }
        }
        if !whole {
            return None;
        }
        for &(f, value) in &self.fields {
            let bytes = (value as u64).to_le_bytes();
            d[f.pos..f.pos + f.width].copy_from_slice(&bytes[..f.width]);
        }
        Some(())
    }
}

fn entry(d: &[u8], h: &Header, bound: usize, budget: &mut Budget, plan: &mut Plan) -> Option<()> {
    let p = h.offset?.value;
    let c = h.pos;
    if p >= bound {
        return None;
    }
    let local = Header::read(&d[..bound], p, false)?;
    let reserved = (local.flags | h.flags) & RESERVED_FLAGS;
    if reserved != 0 {
        if !reserved.is_power_of_two() || local.flags ^ h.flags != reserved {
            return None;
        }
        let pos = if local.flags & reserved != 0 {
            p + 6
        } else {
            c + 8
        };
        plan.field(Field::read(d, pos, 2)?, local.flags & h.flags);
    }
    if le16(d, c + 34) != 0 && le16(d, c + 34) != 65535 {
        plan.field(Field::read(d, c + 34, 2)?, 0);
        plan.framing = true;
    }
    if local.flags & !RESERVED_FLAGS != h.flags & !RESERVED_FLAGS
        || d[p + 4..p + 6] != d[c + 6..c + 8]
        || d[p + 10..p + 14] != d[c + 12..c + 16]
        || d[local.name.clone()] != d[h.name.clone()]
    {
        return None;
    }
    let start = local.end;
    let (copy, end) = if h.flags & 8 != 0 {
        local.descriptor(d, bound)?
    } else {
        let a = local.facts.packed.value;
        let b = h.facts.packed.value;
        let len = if a == b {
            a
        } else if a == bound - start || b == bound - start {
            bound - start
        } else {
            return None;
        };
        if len > bound - start {
            return None;
        }
        (local.facts, start + len)
    };
    let packed = end.checked_sub(start)?;
    if packed != copy.packed.value && packed != h.facts.packed.value {
        return None;
    }
    let mut good = None;
    for method in [
        Some(h.method),
        (local.method != h.method).then_some(local.method),
    ]
    .into_iter()
    .flatten()
    {
        if let Some((size, crc)) = checksum(method, &d[start..end], budget) {
            if [copy.crc.value, h.facts.crc.value].contains(&(crc as usize))
                && [copy.size.value, h.facts.size.value].contains(&size)
            {
                if good.replace((method, size, crc)).is_some() {
                    return None;
                }
            }
        }
    }
    if let Some((method, size, crc)) = good {
        for facts in [copy, h.facts] {
            plan.field(facts.crc, crc as usize);
            plan.field(facts.packed, packed);
            plan.field(facts.size, size);
        }
        for pos in [p + 8, c + 10] {
            plan.field(Field::read(d, pos, 2)?, method)
        }
    } else {
        if copy.values() != h.facts.values()
            || local.method != h.method
            || packed != copy.packed.value
        {
            return None;
        }
        plan.data
            .push((start..end, h.method, copy.size.value, copy.crc.value as u32));
    }
    plan.signature(d, p, LOCAL)?;
    plan.signature(d, c, CENTRAL)?;
    Some(())
}

fn inspect(d: &[u8], dir: &Directory, budget: &mut Budget) -> Option<Plan> {
    if dir.start != dir.declared {
        return None;
    }
    let mut plan = Plan::default();
    let end = payload_end(d, dir.start);
    for (i, h) in dir.entries.iter().enumerate() {
        let bound = dir
            .entries
            .get(i + 1)
            .and_then(|x| x.offset)
            .map_or(end, |v| v.value);
        if bound > end {
            return None;
        }
        entry(d, h, bound, budget, &mut plan)?;
    }
    plan.signature(d, dir.eocd, END)?;
    Some(plan)
}

fn indexed(d: &mut [u8], dir: &Directory, budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    let plan = inspect(d, dir, budget)?;
    if !plan.empty() {
        plan.apply(d, budget)?;
        let checked = Directory::read(d, dir.eocd, budget)?;
        if !inspect(d, &checked, budget)?.empty() {
            return None;
        }
        parts.unconfirmed = plan.framing;
    }
    parts.intact = dir
        .entries
        .iter()
        .map(|h| name(&d[h.name.clone()]))
        .collect();
    Some(())
}

pub(super) fn repair(
    d: &mut Vec<u8>,
    src: &[u8],
    budget: &mut Budget,
    parts: &mut Parts,
) -> Option<()> {
    let mut done = listed(d, src, budget, parts);
    if parts.foreign || parts.locked {
        return done;
    }
    if done.is_none() && parts.torn.is_empty() {
        *d = src.to_vec();
        *parts = Parts::default();
        budget.limited = false;
        done = local::scan(d, budget, parts);
    }
    if parts.torn.is_empty() {
        return done;
    }
    partial::add(d, src, budget, parts).or(done)
}

fn listed(
    d: &mut Vec<u8>,
    src: &[u8],
    budget: &mut Budget,
    parts: &mut Parts,
) -> Option<()> {
    match headers::foreign(d) {
        Foreign::No => {}
        Foreign::Packed => {
            parts.foreign = true;
            return None;
        }
        Foreign::Locked => {
            parts.locked = true;
            return None;
        }
    }
    if let Some(end) = headers::locate(d) {
        let Some(dir) = Directory::read(d, end, budget) else {
            let expected = Directory::shortened(d, end)?;
            return local::rebuild(d, budget, parts, Some(expected));
        };
        if indexed(d, &dir, budget, parts).is_some() {
            return Some(());
        }
        if d.len() != src.len() || Directory::read(d, end, budget).is_none() {
            *d = src.to_vec();
        }
        local::recover(d, &dir, budget, parts)
    } else {
        local::rebuild(d, budget, parts, None)
    }
}
