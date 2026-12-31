use super::{
    be32, bursts, byte_repair, byte_scan, crc_ok, header_plausible, parse_ihdr, scattered,
    structure, Chunk, SIGNATURE,
};
use crate::deep::Candidate;
use std::collections::HashSet;
use std::ops::Range;

pub(super) const MAX_RECORDS: usize = 131072;
const MAX_GROUPS: usize = 16;
const MAX_COMBINATIONS: usize = 10000;
const VALIDATION_WORK: usize = 512 << 20;
const LIMIT: usize = 64 << 20;

struct Group {
    record: Range<usize>,
    nominal: usize,
}

fn boundary(d: &[u8], expected: usize, start: usize, budget: &mut usize) -> Option<usize> {
    if expected == d.len() || header_plausible(d, expected) {
        return Some(expected);
    }
    for i in expected.saturating_sub(4).max(start + 4)..=(expected + 65536).min(d.len()) {
        if !header_plausible(d, i) {
            continue;
        }
        let c = Chunk {
            offset: i,
            length: be32(d, i) as usize,
            ctype: d[i + 4..i + 8].try_into().ok()?,
        };
        *budget = budget.checked_sub(c.length + 12)?;
        if crc_ok(d, &c) {
            return Some(i);
        }
    }
    None
}

fn locate(d: &[u8]) -> Option<Vec<Group>> {
    if !d.starts_with(&SIGNATURE) {
        return None;
    }
    let mut groups = vec![];
    let mut off = 8;
    let mut budget = LIMIT * 2;
    for _ in 0..MAX_RECORDS {
        if off + 8 > d.len() {
            return None;
        }
        let length = be32(d, off) as usize;
        if length > LIMIT {
            return None;
        }
        let c = Chunk {
            offset: off,
            length,
            ctype: d[off + 4..off + 8].try_into().ok()?,
        };
        let end = c.end();
        if end <= d.len() && crc_ok(d, &c) {
            off = end;
        } else {
            if groups.len() == MAX_GROUPS {
                return None;
            }
            let after = boundary(d, end, off + 4, &mut budget)?;
            groups.push(Group {
                record: off + 4..after,
                nominal: length + 8,
            });
            off = after;
        }
        if off == d.len() {
            return (!groups.is_empty()).then_some(groups);
        }
    }
    None
}

#[derive(PartialEq, Eq, Hash, Clone)]
enum Patch {
    Span {
        at: usize,
        remove: usize,
        insert: Vec<u8>,
    },
    Bits(Vec<usize>),
}
impl Patch {
    fn append(&self, d: &[u8], out: &mut Vec<u8>) {
        match self {
            Self::Span { at, remove, insert } => {
                out.extend_from_slice(&d[..*at]);
                out.extend_from_slice(insert);
                out.extend_from_slice(&d[at + remove..]);
            }
            Self::Bits(bits) => {
                let pos = out.len();
                out.extend_from_slice(d);
                for &b in bits {
                    out[pos + b / 8] ^= 128 >> (b % 8);
                }
            }
        }
    }
}

#[derive(Clone, Copy)]
enum Scope {
    Byte,
    Burst,
    Scattered,
    Mixed,
    Paired,
    PairedWords,
    LargeTriple,
}

fn proposals(
    d: &[u8],
    start: usize,
    record: &[u8],
    n: usize,
    scope: Scope,
    max: usize,
) -> Option<Vec<Patch>> {
    let mut options = HashSet::new();
    let mut offer = |at: usize, remove: usize, bytes: &[u8]| {
        if bytes.len() > 64 {
            return false;
        }
        if n > 64 && remove.max(bytes.len()) >= 2 && !matches!(&record[..4], b"IDAT" | b"IHDR") {
            return true;
        }
        options.insert(Patch::Span {
            at,
            remove,
            insert: bytes.to_vec(),
        });
        options.len() <= max
    };
    let done = match scope {
        Scope::Paired => super::paired_bytes::scan(record, |bits| {
            options.insert(Patch::Bits(bits.to_vec()));
            options.len() <= max
        }),
        Scope::PairedWords => super::paired_bytes::scan_words(record, |bits| {
            options.insert(Patch::Bits(bits.to_vec()));
            options.len() <= max
        }),
        Scope::LargeTriple => scattered::large_triples(d, start, record, |bits| {
            options.insert(Patch::Bits(bits.to_vec()));
            options.len() <= max
        }),
        Scope::Byte => byte_scan::scan(record, n, &mut offer),
        Scope::Burst => bursts::scan(record, n, &mut offer),
        Scope::Scattered | Scope::Mixed => {
            let complete = match scope {
                Scope::Mixed => bursts::scan(record, n, &mut offer),
                _ => byte_scan::scan(record, n, &mut offer),
            };
            if !complete {
                return None;
            }
            if record.len() != n || !matches!(&record[..4], b"IDAT" | b"IHDR") {
                true
            } else {
                scattered::scan(record, |bits| {
                    options.insert(Patch::Bits(bits.to_vec()));
                    options.len() <= max
                })
            }
        }
    };
    done.then(|| options.into_iter().collect())
}

enum Search {
    Found(Vec<u8>),
    Miss,
    Ambiguous,
}

fn raw_work(candidate: &[u8]) -> usize {
    candidate
        .get(16..29)
        .and_then(parse_ihdr)
        .filter(|h| u64::from(h.width) * u64::from(h.height) <= 1 << 30)
        .map_or(0, |h| h.raw_size().min(128 << 20) as usize)
}

fn combine(d: &[u8], groups: &[Group], scope: Scope) -> Search {
    let mut remaining = VALIDATION_WORK;
    let fixed_raw = if matches!(
        scope,
        Scope::LargeTriple | Scope::Paired | Scope::PairedWords
    ) {
        raw_work(d)
    } else {
        0
    };
    let max = MAX_COMBINATIONS.min(remaining / (d.len() + fixed_raw).max(1));
    let mut choices = Vec::new();
    let mut total = 1usize;
    for g in groups {
        let record = &d[g.record.clone()];
        let opts = match proposals(d, g.record.start, record, g.nominal, scope, max / total) {
            None if matches!(scope, Scope::LargeTriple) => return Search::Ambiguous,
            Some(opts) if !opts.is_empty() => opts,
            _ => return Search::Miss,
        };
        total *= opts.len();
        choices.push(opts);
    }
    let mut candidate = Vec::with_capacity(d.len());
    let mut found = None;
    let mut validator = byte_repair::Validator::default();
    for mut j in 0..total {
        let mut offset = 0;
        candidate.clear();
        for (g, opts) in groups.iter().zip(&choices) {
            candidate.extend_from_slice(&d[offset..g.record.start]);
            opts[j % opts.len()].append(&d[g.record.clone()], &mut candidate);
            j /= opts.len();
            offset = g.record.end;
        }
        candidate.extend_from_slice(&d[offset..]);
        if found.as_ref() == Some(&candidate) {
            continue;
        }
        let raw = raw_work(&candidate);
        let Some(budget) = remaining.checked_sub(candidate.len() + raw) else {
            return Search::Ambiguous;
        };
        remaining = budget;
        if validator.valid(&candidate) {
            if found.is_some() {
                return Search::Ambiguous;
            }
            found = Some(candidate.clone());
        }
    }
    found.map_or(Search::Miss, Search::Found)
}

fn word_damage(d: &[u8], g: &Group) -> Search {
    let record = &d[g.record.clone()];
    let mut remaining = MAX_COMBINATIONS.min(VALIDATION_WORK / (d.len() + raw_work(d)));
    if record.len() > bursts::MAX_FOUR_GAP || record.len() > remaining + 17 {
        return match super::five_bytes::large_word(d, g.record.clone()) {
            Ok(Some(bytes)) => Search::Found(bytes),
            Ok(None) => Search::Miss,
            Err(()) => Search::Ambiguous,
        };
    }
    let mut filter = if record.len() > 256 {
        super::five_bytes::word_filter(d, &g.record)
    } else {
        None
    };
    let mut probe = d.to_vec();
    let mut validator = byte_repair::Validator::default();
    let mut winner = None;
    let done = bursts::word_damage(record, |index, bytes| {
        if remaining == 0 {
            return false;
        }
        remaining -= 1;
        if filter
            .as_mut()
            .is_some_and(|possible| !possible(index, bytes))
        {
            return true;
        }
        let at = g.record.start + index;
        probe[at..at + 4].copy_from_slice(bytes);
        if validator.valid(&probe) {
            if winner.is_some() {
                return false;
            }
            winner = Some(probe.clone());
        }
        probe[at..at + 4].copy_from_slice(&d[at..at + 4]);
        true
    });
    if !done {
        return Search::Ambiguous;
    }
    winner.map_or(Search::Miss, Search::Found)
}

fn stored_record(record: &[u8]) -> bool {
    if record.len() < 19 || record[6] & 7 != 1 {
        return false;
    }
    let len = u16::from_le_bytes([record[7], record[8]]);
    usize::from(len) + 19 == record.len()
        && u16::from_le_bytes([record[9], record[10]]) == !len
        && record[4] & 15 == 8
        && record[4] >> 4 <= 7
        && record[5] & 32 == 0
        && u16::from_be_bytes([record[4], record[5]]) % 31 == 0
}

fn envelope(d: &[u8]) -> Option<Vec<u8>> {
    if d.len() < 33
        || &d[12..16] != b"IHDR"
        || be32(d, 8) != 13
        || !crc_ok(
            d,
            &Chunk {
                offset: 8,
                length: 13,
                ctype: *b"IHDR",
            },
        )
    {
        return None;
    }
    let mut out = d.to_vec();
    out[..8].copy_from_slice(&SIGNATURE);
    let mut pos = 33;
    for _ in 0..MAX_RECORDS {
        if pos == out.len() {
            out.extend_from_slice(b"\0\0\0\0IEND\xaeB\x60\x82");
            break;
        }
        if !super::header_loose(&out, pos) || &out[pos + 4..pos + 8] == b"IEND" {
            break;
        }
        pos += 12 + be32(&out, pos) as usize;
    }
    (out != d && out.len() <= LIMIT).then_some(out)
}

pub(crate) fn repair(data: &[u8]) -> Result<Option<Candidate>, &'static str> {
    if data.len() > LIMIT {
        return Ok(None);
    }
    let simple = byte_repair::repair(data);
    if let Some(edit) = simple.edit {
        return Ok(Some((edit.apply(data), simple.reason)));
    }
    let framing = structure::repair(data);
    let prepared = envelope(data);
    let data = prepared.as_deref().unwrap_or(data);
    let Some(groups) = locate(data) else {
        if framing.is_some() {
            return Ok(framing);
        }
        return Ok(missing_payload(data)?.or_else(|| local_copy(data)));
    };
    let mut result = grouped(data, &groups, framing, prepared.is_some())?;
    if let [g] = groups.as_slice() {
        if contains_next_chunk(data, g) {
            if let Some(recovered) = missing_payload(data)? {
                agree(&mut result, recovered)?;
            }
        }
    }
    Ok(result)
}

fn contains_next_chunk(data: &[u8], g: &Group) -> bool {
    let offset = g.record.start + 8;
    if g.record.len() != g.nominal
        || !data[g.record.clone()].starts_with(b"IDAT")
        || !header_plausible(data, offset)
    {
        return false;
    }
    let next = Chunk {
        offset,
        length: be32(data, offset) as usize,
        ctype: data[offset + 4..offset + 8].try_into().unwrap(),
    };
    next.end() <= g.record.end && crc_ok(data, &next)
}

fn missing_payload(data: &[u8]) -> Result<Option<Candidate>, &'static str> {
    let mut result = super::lost_payload::matching_copy(data)?.map(|bytes| {
        (
            bytes,
            "PNG missing image payload matched surviving bytes and both checksums",
        )
    });
    if let Some(bytes) = super::literal_gap::resolve(data)? {
        agree(
            &mut result,
            (
                bytes,
                "PNG missing literals confirmed by intact rows and both checksums",
            ),
        )?;
    }
    Ok(result)
}

fn local_copy(data: &[u8]) -> Option<Candidate> {
    super::local_copy::repair(data).map(|bytes| {
        (
            bytes,
            "PNG repeated compressed data with matching flanks and intact checksums",
        )
    })
}

fn grouped(
    data: &[u8],
    groups: &[Group],
    framing: Option<Candidate>,
    prepared: bool,
) -> Result<Option<Candidate>, &'static str> {
    for (scope, label) in [
        (Scope::Byte, "PNG independent record repairs"),
        (Scope::Burst, "PNG burst, gap or run repair"),
        (Scope::Scattered, "PNG scattered bit repair"),
        (Scope::Mixed, "PNG combined record repairs"),
    ] {
        if groups.len() == 1 && matches!(scope, Scope::Byte | Scope::Mixed) {
            continue;
        }
        match combine(data, groups, scope) {
            Search::Found(candidate) => {
                if framing
                    .as_ref()
                    .is_some_and(|(proposed, _)| proposed != &candidate)
                {
                    return Err("conflicting PNG framing and payload repairs");
                }
                return Ok(Some((
                    candidate,
                    if prepared {
                        "PNG outer framing and record repairs"
                    } else {
                        label
                    },
                )));
            }
            Search::Ambiguous => return Err("multiple PNG record repairs validated"),
            Search::Miss => (),
        }
    }
    if let [g] = groups {
        let record = &data[g.record.clone()];
        if framing.is_none() && record.starts_with(b"IDAT") && g.nominal == record.len() {
            let uniform = record.windows(5).any(|w| w == [255; 5] || w == [0; 5]);
            if uniform {
                if let Some(found) = marked(data)? {
                    return Ok(Some(found));
                }
            }
            for (scope, method) in [
                (Scope::Paired, "PNG matching byte errors within one IDAT"),
                (
                    Scope::PairedWords,
                    "PNG matching word errors within one IDAT",
                ),
                (Scope::LargeTriple, "PNG three-bit image record correction"),
            ] {
                if uniform
                    && matches!(scope, Scope::LargeTriple)
                    && !stored_record(record)
                    && !(record.len() > scattered::MAX_LARGE_THREE
                        && record.get(6).is_some_and(|b| b & 7 == 5))
                {
                    continue;
                }
                match combine(data, groups, scope) {
                    Search::Found(candidate) => return Ok(Some((candidate, method))),
                    Search::Ambiguous => return Err("multiple PNG record repairs validated"),
                    Search::Miss => (),
                }
            }
            match word_damage(data, g) {
                Search::Found(candidate) => {
                    return Ok(Some((
                        candidate,
                        "PNG four-byte overwrite with intact checksums",
                    )))
                }
                Search::Ambiguous => return Err("multiple PNG record repairs validated"),
                Search::Miss => {
                    if uniform {
                        if let Some(repeated) = local_copy(data) {
                            return Ok(Some(repeated));
                        }
                    }
                    return Ok(super::five_bytes::repair(data, g.record.clone())
                        .map(|bytes| (bytes, "PNG five-byte overwrite with intact checksums")));
                }
            }
        }
    }
    if framing.is_some() {
        return Ok(framing);
    }
    if groups.len() == 1 && groups[0].record.len() != groups[0].nominal {
        return Ok(missing_payload(data)?.or_else(|| local_copy(data)));
    }
    Ok(super::erasures::resolve(data)?
        .map(|d| (d, "PNG erasure repair with independent stream validation")))
}

fn agree(found: &mut Option<Candidate>, candidate: Candidate) -> Result<(), &'static str> {
    match found {
        None => *found = Some(candidate),
        Some(old) if old.0 != candidate.0 => return Err("conflicting PNG erasure repairs"),
        _ => (),
    }
    Ok(())
}

fn marked(data: &[u8]) -> Result<Option<Candidate>, &'static str> {
    let mut found = super::row_evidence::resolve(data).map_err(|reason| match reason {
        super::row_evidence::Rejection::Ambiguous => "multiple stored PNG repairs validated",
        super::row_evidence::Rejection::Limit => "stored PNG search reached its limit",
    })?;
    type Check = fn(&[u8]) -> Result<Option<Vec<u8>>, &'static str>;
    let checks: [(Check, &'static str); 10] = [
        (
            super::table_fill::resolve,
            "PNG six-byte DEFLATE fill with intact checksums",
        ),
        (
            super::erasures::resolve,
            "PNG erasure repair with independent stream validation",
        ),
        (
            super::literal_repair::resolve,
            "PNG literal sequence restored across rows or color channels",
        ),
        (
            super::paired_literals::resolve,
            "PNG missing literals verified by repeated channels and original checksums",
        ),
        (
            super::packed_fill::resolve,
            "PNG packed row samples restored with filter and checksum evidence",
        ),
        (
            super::lengths::resolve,
            "PNG 16-bit samples restored using the original DEFLATE table and checksums",
        ),
        (
            super::copy_tail::resolve,
            "PNG erased prefix restored from earlier copies or channel evidence",
        ),
        (
            super::sample_plane::resolve,
            "PNG spatial color relationships and original checksums restore overwritten data",
        ),
        (
            super::sample_plane::palette,
            "PNG palette scanlines restored from copy codes and both checksums",
        ),
        (
            super::extra_recovery::resolve,
            "PNG partial compressed copies confirmed by both checksums",
        ),
    ];
    for (test, label) in checks {
        if let Some(bytes) = test(data)? {
            agree(&mut found, (bytes, label))?;
        }
    }
    Ok(found)
}
