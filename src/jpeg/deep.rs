use super::byte_markers::payload_len;
use super::byte_repair::{complete, decode};
use super::byte_restarts::{valid_with_fill, Interval};
use super::scan::{decode_span, padding_ok, Rec, Shared, FAR};
use super::Repairer;

const MAX_FILE: usize = 16 << 20;
const MAX_HEADER_PATHS: usize = 16;
const MAX_HEADER_CHANGES: usize = 32;
const MAX_BRANCHES: usize = 256;
const MAX_MARKER_CHANGES: usize = 65_536;

type Proposal = (Vec<u8>, &'static str);

fn collect(found: &mut Option<Proposal>, next: Proposal) -> Result<(), ()> {
    if let Some((bytes, _)) = found {
        if *bytes != next.0 {
            return Err(());
        }
    } else {
        *found = Some(next);
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct Segment {
    at: usize,
    used: usize,
    prefix: [u8; 4],
}
#[derive(Clone)]
struct Header {
    soi: usize,
    pos: usize,
    edits: Vec<Segment>,
}

impl Header {
    fn apply(&self, data: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(data.len() + 2 + 2 * self.edits.len());
        out.extend([255, 216]);
        let mut from = self.soi;
        for patch in &self.edits {
            out.extend_from_slice(&data[from..patch.at]);
            out.extend(patch.prefix);
            from = patch.at + patch.used;
        }
        out.extend_from_slice(&data[from..]);
        out
    }
}

fn segment(tag: u8) -> bool {
    matches!(
        tag,
        0xc0 | 0xc1 | 0xc4 | 0xda | 0xdb | 0xdd | 0xe0..=0xef | 0xfe
    )
}

fn parsed_len(field: &[u8]) -> Option<usize> {
    if field.len() < 4 || field[0] != 255 || !segment(field[1]) {
        return None;
    }
    let len = u16::from_be_bytes([field[2], field[3]]) as usize;
    let body = field.get(4..2 + len)?;
    let tag = field[1];
    if tag == 0xdd
        && body.len() == 2
        && body[0] == 0xff
        && segment(body[1])
        && field.get(2 + len) != Some(&0xff)
    {
        return None;
    }
    if matches!(tag, 0xe0..=0xef | 0xfe) {
        if field.get(2 + len) != Some(&255) && payload_len(tag, body) != Some(body.len()) {
            return None;
        }
    } else if payload_len(tag, body) != Some(body.len()) {
        return None;
    }
    Some(2 + len)
}

fn segment_fixes(data: &[u8], at: usize) -> Vec<(Segment, usize)> {
    let field = &data[at..];
    if field.len() < 4 {
        return Vec::new();
    }
    let intact = field[0] == 255 && segment(field[1]);
    if field[0] == 255 && matches!(field[1], 0xc2 | 0xc3 | 0xc5..=0xcf | 0xd8 | 0xd9) {
        return Vec::new();
    }
    let mut fixes = Vec::new();
    for tag in [0xc0, 0xc1, 0xc4, 0xda, 0xdb, 0xdd, 0xe0, 0xee] {
        if intact && tag != field[1] {
            continue;
        }
        if !intact && tag == 0xdd {
            continue;
        }
        for used in [4, 2] {
            let body = &field[used..];
            let Some(n) = payload_len(tag, body) else {
                continue;
            };
            let [hi, lo] = ((2 + n) as u16).to_be_bytes();
            if !intact && field[used - 2..used] != [hi, lo] {
                continue;
            }
            if tag != 0xda && !body[n..].starts_with(&[255]) {
                continue;
            }
            let prefix = [255, tag, hi, lo];
            if field[..used] == prefix {
                continue;
            }
            fixes.push((Segment { at, used, prefix }, at + used + n));
        }
    }
    fixes
}

fn headers(data: &[u8]) -> Result<Vec<Header>, ()> {
    let mut pending = Vec::new();
    if data.starts_with(&[255, 216]) {
        pending.push(Header {
            soi: 2,
            pos: 2,
            edits: vec![],
        });
    } else {
        for soi in 0..=2 {
            if data.get(soi) == Some(&255) && data.get(soi + 1).is_some_and(|&t| segment(t)) {
                pending.push(Header {
                    soi,
                    pos: soi,
                    edits: vec![],
                });
            }
        }
    }
    let mut budget = MAX_HEADER_PATHS;
    let mut finished = Vec::new();
    while let Some(mut state) = pending.pop() {
        loop {
            while data[state.pos..].starts_with(&[255, 255]) {
                state.pos += 1;
            }
            let field = &data[state.pos..];
            if let Some(n) = parsed_len(field) {
                state.pos += n;
                if field[1] == 0xda {
                    finished.push(state);
                    break;
                }
                continue;
            }
            let repairs = segment_fixes(data, state.pos);
            if repairs.is_empty() {
                break;
            }
            if state.edits.len() >= MAX_HEADER_CHANGES {
                return Err(());
            }
            budget = budget.checked_sub(repairs.len() - 1).ok_or(())?;
            for (patch, pos) in repairs {
                let mut next = state.clone();
                next.pos = pos;
                next.edits.push(patch);
                if patch.prefix[1] == 0xda {
                    finished.push(next);
                } else {
                    pending.push(next);
                }
            }
            break;
        }
    }
    Ok(finished)
}

fn rst(k: usize) -> u8 {
    0xd0 + (k % 8) as u8
}

fn infer_spacing(r: &Repairer) -> Option<Vec<u8>> {
    let d = &r.d;
    if d.intervals.len() < 3
        || !d.bogus.is_empty()
        || !d.intervals[1..]
            .iter()
            .enumerate()
            .all(|(k, &(_, _, id))| id == Some((k % 8) as u8))
    {
        return None;
    }
    let end = (d.intervals[0].1 * 8) as i64;
    let stop = decode_span(
        &d.w,
        0,
        0,
        0,
        &mut [0; 4],
        0,
        d.n as i64,
        end,
        &r.sh.ctx,
        &mut Rec::default(),
        0,
        None,
        FAR,
        None,
    );
    let n = stop.m as usize;
    if n == 0
        || n > 65535
        || n == r.sh.hdr.ri
        || stop.s != 0
        || !padding_ok(&d.buf, stop.pos, end)
        || d.n.div_ceil(n) != d.intervals.len()
    {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    let mut pos = 2;
    let mut dri = None;
    loop {
        while bytes.get(pos..pos + 2) == Some(&[255, 255]) {
            pos += 1;
        }
        let tag = *bytes.get(pos + 1)?;
        if tag == 0xda {
            break;
        }
        if tag == 0xdd && dri.replace(pos + 4).is_some() {
            return None;
        }
        pos += parsed_len(&bytes[pos..])?;
    }
    let [a, b] = (n as u16).to_be_bytes();
    if let Some(where_) = dri {
        bytes[where_..where_ + 2].copy_from_slice(&[a, b]);
    } else {
        bytes.splice(pos..pos, [255, 221, 0, 4, a, b]);
    }
    Some(bytes)
}

fn reordered(r: &Repairer) -> bool {
    let d = &r.d;
    if d.intervals.len() != d.iv_mcus.len() || d.intervals.len() < 3 {
        return false;
    }
    let mut balance = [0i32; 8];
    let mut different = false;
    for (k, &(_, _, num)) in d.intervals[1..].iter().enumerate() {
        let Some(num) = num else { return false };
        balance[k % 8] += 1;
        balance[num as usize] -= 1;
        different |= num as usize != k % 8;
    }
    different && balance == [0; 8]
}

fn boundary(reader: &mut Interval, data: &[u8], sh: &Shared, count: usize) -> Option<usize> {
    let limit = (count * sh.ctx.nslots * 432).min(data.len());
    reader.boundary(&data[..limit], sh, count)
}

#[derive(Clone, Copy)]
struct Path {
    pos: usize,
    link: Option<usize>,
}
struct Patch {
    from: usize,
    to: usize,
    code: u8,
    previous: Option<usize>,
}

fn assemble(data: &[u8], edits: &[Patch], state: Path) -> Result<Vec<u8>, ()> {
    let mut path = Vec::new();
    let mut link = state.link;
    while let Some(i) = link {
        path.push(&edits[i]);
        link = edits[i].previous;
    }
    let mut bytes = Vec::with_capacity(data.len() + path.len() * 2 + 2);
    let mut start = 0;
    for patch in path.into_iter().rev() {
        bytes.extend_from_slice(&data[start..patch.from]);
        bytes.extend([255, patch.code]);
        start = patch.to;
    }
    bytes.extend_from_slice(&data[start..state.pos]);
    bytes.extend([255, 217]);
    if bytes.len() > MAX_FILE {
        return Err(());
    }
    Ok(bytes)
}

fn restart_lengths(tail: &[u8], code: u8) -> Vec<usize> {
    let mut widths = vec![0];
    if tail.first() == Some(&255) || tail.first() == Some(&code) {
        widths.push(1);
    }
    if tail.len() >= 2 && (tail[0] == 255 || tail[1] == code || tail[..2] == [0, 0]) {
        widths.push(2);
    }
    if tail.len() >= 3 && tail[0] == 255 && tail[2] == code {
        widths.push(3);
    }
    widths
}

fn restore_intervals(r: &Repairer) -> Result<Option<Vec<u8>>, ()> {
    if reordered(r) {
        return Ok(None);
    }
    let data = &r.data[..];
    if r.sh.hdr.ri > 0 && r.d.intervals.len() == r.d.iv_mcus.len() && r.d.bogus.is_empty() {
        let mut wrong = None;
        let mut count = 0;
        for (p, bytes) in data[r.d.start..].windows(2).enumerate() {
            if bytes[0] == 255 && (208..=215).contains(&bytes[1]) {
                if bytes[1] != rst(count)
                    && wrong.replace((r.d.start + p + 1, rst(count))).is_some()
                {
                    wrong = None;
                    break;
                }
                count += 1;
            }
        }
        if let Some((p, tag)) = wrong.filter(|_| count + 1 == r.d.intervals.len()) {
            let mut proposed = data.to_vec();
            proposed[p] = tag;
            if decode(&proposed)?.as_ref().is_some_and(complete) {
                return Ok(Some(proposed));
            }
        }
    }
    let ri = if r.sh.hdr.ri == 0 { r.d.n } else { r.sh.hdr.ri };
    let mut paths = vec![Path {
        pos: r.d.start,
        link: None,
    }];
    let mut reader = Interval::default();
    let mut edits = Vec::new();
    let mut budget = MAX_BRANCHES;
    let mut remaining = r.d.n;
    let mut k = 0;
    let mut first = None;
    let mut work = 4 * r.pix.len() + 1024;
    while remaining > 0 && !paths.is_empty() {
        let count = remaining.min(ri);
        remaining -= count;
        let mut next = Vec::new();
        for state in paths {
            work = work.checked_sub(count * r.ns).ok_or(())?;
            let Some(n) = boundary(&mut reader, &data[state.pos..], &r.sh, count) else {
                continue;
            };
            let at = state.pos + n;
            let tail = &data[at..];
            if remaining == 0 {
                if tail.len() > 2 {
                    continue;
                }
                let bytes = assemble(data, &edits, Path { pos: at, ..state })?;
                if let Some(prior) = &first {
                    if prior != &bytes {
                        return Err(());
                    }
                } else {
                    first = Some(bytes);
                }
                continue;
            }
            let code = rst(k);
            if tail.starts_with(&[255, code]) {
                next.push(Path {
                    pos: at + 2,
                    ..state
                });
                if !tail.starts_with(&[255, code, 255, code]) {
                    continue;
                }
            }
            if tail.starts_with(&[255, 255, code]) {
                continue;
            }
            let widths = if tail.starts_with(&[255, code]) {
                vec![4]
            } else {
                restart_lengths(tail, code)
            };
            budget = budget.checked_sub(widths.len() - 1).ok_or(())?;
            for len in widths {
                if edits.len() >= MAX_MARKER_CHANGES {
                    return Err(());
                }
                let link = edits.len();
                edits.push(Patch {
                    from: at,
                    to: at + len,
                    code,
                    previous: state.link,
                });
                next.push(Path {
                    pos: at + len,
                    link: Some(link),
                });
            }
        }
        paths = next;
        k += 1;
    }
    Ok(first)
}

pub(super) fn scan_only(r: &Repairer) -> Option<Proposal> {
    let mut found = None;
    offer_scan(r, &r.data, &mut found).ok()?;
    found
}

fn offer_scan(r: &Repairer, data: &[u8], found: &mut Option<Proposal>) -> Result<(), ()> {
    if r.d.iv.len() == 1 && r.d.intervals.len() == 1 && r.data.ends_with(&[255, 217]) {
        return Ok(());
    }
    if let Some(output) = restore_intervals(r)? {
        if output != data && decode(&output)?.as_ref().is_some_and(complete) {
            collect(
                found,
                (output, "restored JPEG restart boundaries or end marker"),
            )?;
        }
    }
    if let Some(bytes) = infer_spacing(r) {
        if bytes.len() <= MAX_FILE && decode(&bytes)?.as_ref().is_some_and(complete) {
            collect(
                found,
                (
                    bytes,
                    "reconstructed JPEG restart spacing from intact intervals",
                ),
            )?;
        }
    }
    Ok(())
}

pub(crate) fn repair(data: &[u8]) -> Option<Proposal> {
    if data.len() > MAX_FILE || data.len() < 8 {
        return None;
    }
    let mut found = None;
    for header in headers(data).ok()? {
        let bytes = header.apply(data);
        if bytes.len() > MAX_FILE {
            return None;
        }
        let Some(r) = decode(&bytes).ok()? else {
            continue;
        };
        if r.d.valid || valid_with_fill(&bytes, &r.sh) {
            if bytes == data {
                return None;
            }
            if complete(&r) {
                collect(
                    &mut found,
                    (
                        bytes,
                        "restored JPEG signature or self-describing marker fields",
                    ),
                )
                .ok()?;
            }
            continue;
        }
        offer_scan(&r, data, &mut found).ok()?;
    }
    found
}
