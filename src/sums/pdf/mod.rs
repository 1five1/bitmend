mod consistent;
mod parts;
mod rebuild;
pub(super) use parts::Summary;
mod syntax;
mod text;
mod xref;

use super::{deflate, Budget, Parts};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;
use syntax::*;
use xref::{Link, Objects};

const MAX: usize = 64 << 20;
struct Edit {
    span: Range<usize>,
    bytes: Vec<u8>,
    proven: bool,
}

fn decimal(d: &[u8], span: Range<usize>, n: usize) -> Option<Edit> {
    if span.is_empty() || span.len() > 20 {
        return None;
    }
    let bytes = n.to_string().into_bytes();
    if bytes.len() != span.len() || d.get(span.clone())? == bytes {
        return None;
    }
    Some(Edit {
        span,
        bytes,
        proven: false,
    })
}

fn length<'a>(v: &'a Value, objects: &'a Objects) -> Option<&'a Value> {
    let field = v.get(b"Length")?;
    if let Some(id) = field.id() {
        let n = objects.get(&id)?;
        if n.packed {
            return None;
        }
        Some(&n.value)
    } else {
        Some(field)
    }
}

fn indirect_lengths(d: &[u8], objects: &mut Objects) {
    let mut ends = Vec::new();
    for (id, obj) in objects.iter() {
        let Some(r) = &obj.stream else { continue };
        if obj.value.get(b"Length").and_then(Value::id).is_none() {
            continue;
        }
        let Some(n) = length(&obj.value, objects).and_then(Value::num) else {
            continue;
        };
        let Some(end) = r.start.checked_add(n) else {
            continue;
        };
        if end == r.end || end.abs_diff(r.end) > 2 || end > obj.end {
            continue;
        }
        let mut cursor = Cursor {
            d: &d[..obj.end],
            p: end,
        };
        cursor.eat(b"\r");
        cursor.eat(b"\n");
        if cursor.eat(b"endstream") && cursor.token() == Some(b"endobj") && cursor.p == obj.end {
            ends.push((*id, r.start..end))
        }
    }
    for (id, r) in ends {
        if let Some(obj) = objects.get_mut(&id) {
            obj.stream = Some(r)
        }
    }
}

fn pages(objects: &Objects, id: Id, seen: &mut BTreeSet<Id>, depth: usize) -> Option<usize> {
    if depth > 64 || !seen.insert(id) {
        return None;
    }
    let v = &objects.get(&id)?.value;
    if v.is(b"Page") {
        return Some(1);
    }
    if !v.is(b"Pages") {
        return None;
    }
    let mut n = 0;
    for kid in v.get(b"Kids")?.array()? {
        n += pages(objects, kid.id()?, seen, depth + 1)?
    }
    (v.int(b"Count") == Some(n)).then_some(n)
}

fn inspect(d: &[u8], budget: &mut Budget, verify: bool) -> Option<Vec<Edit>> {
    let (at, _) = xref::start(d)?;
    let index = xref::checked(d, at, budget, verify)?;
    let mut objects = Objects::new();
    let mut history = Vec::new();
    let mut iter = index.direct.iter().peekable();
    while let Some((&pos, &id)) = iter.next() {
        let bound = iter.peek().map_or(d.len(), |(&p, _)| p);
        let obj = object(d.get(..bound)?, pos, budget)?;
        if obj.id != id {
            return None;
        }
        if matches!(index.entries.get(&id.0), Some(Link::Direct(at,g,_)) if *at==pos && *g==id.1) {
            objects.insert(id, obj);
        } else {
            history.push(obj);
        }
    }
    indirect_lengths(d, &mut objects);
    let mut edits = vec![];
    for o in objects.values().chain(&history) {
        let Some(range) = o.stream.clone() else {
            continue;
        };
        let v = &o.value;
        let Value::Num(n, span) = length(v, &objects)? else {
            return None;
        };
        if text::suspect(o, d) {
            return None;
        }
        let raw = &d[range.clone()];
        if v.flate() && deflate::zlib(raw, budget).is_none() {
            return None;
        }
        if *n != range.len() {
            if !v.flate() || v.get(b"Filter")?.array().is_some_and(|a| a.len() != 1) {
                return None;
            }
            edits.push(decimal(d, span.clone(), range.len())?);
        }
    }
    let packed = xref::expand(d, &mut objects, budget)?;
    for (&n, link) in &index.entries {
        if let Link::Packed(id, i) = link {
            if packed.get(&n) != Some(&(*id, *i)) {
                return None;
            }
        }
    }
    let catalog = &objects.get(&index.root)?.value;
    if !catalog.is(b"Catalog") {
        return None;
    }
    pages(
        &objects,
        catalog.get(b"Pages")?.id()?,
        &mut BTreeSet::new(),
        0,
    )?;
    if verify && objects.values().chain(&history).any(|o| !o.value.known()) {
        return None;
    }
    if verify && !consistent::check(d, &objects) {
        return None;
    }
    if verify || !edits.is_empty() {
        let mut refs = Vec::new();
        for o in objects.values() {
            o.value.refs(&mut refs)
        }
        if refs.iter().any(|id| !objects.contains_key(id)) {
            return None;
        }
    }
    Some(edits)
}

fn attempt(d: &mut [u8], edit: &Edit, budget: &mut Budget, parts: &mut Parts) -> bool {
    let orig = d[edit.span.clone()].to_vec();
    d[edit.span.clone()].copy_from_slice(&edit.bytes);
    if inspect(d, budget, true).is_some_and(|plan| plan.is_empty()) && !budget.limited {
        parts.unconfirmed = !edit.proven;
        true
    } else {
        d[edit.span.clone()].copy_from_slice(&orig);
        false
    }
}

fn structure(d: &mut Vec<u8>, budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    parts.foreign = true;
    if d.len() > MAX {
        return budget.stop();
    }
    if d.len() < 8 {
        return None;
    }
    let prefix = find(d, b"%PDF-")?;
    let eof = d.windows(5).rposition(|w| w == b"%%EOF");
    let trailing = eof.is_some_and(|p| d[p + 5..].iter().any(|&b| !space(b)));
    let origin = if prefix > 0
        && xref::start(d).is_some_and(|(p, _)| {
            d.get(p..).is_some_and(|s| s.starts_with(b"xref")) || header(d, p).is_some()
        }) {
        0
    } else {
        prefix
    };
    let restricted = [b"/Encrypt".as_slice(), b"/Linearized", b"/ByteRange"]
        .iter()
        .any(|s| find(d, s).is_some());
    if restricted {
        return None;
    }
    let updated = find(d, b"/Prev").is_some()
        || d.windows(9).filter(|s| *s == b"startxref").take(2).count() > 1;
    if eof.is_some() {
        if let Some(plan) = inspect(&d[origin..], budget, false) {
            if plan.is_empty() {
                parts.foreign = false;
                parts.unconfirmed = true;
                return Some(());
            }

            if plan.len() == 1 && attempt(&mut d[origin..], &plan[0], budget, parts) {
                parts.foreign = false;
                return Some(());
            }
            return None;
        }
    }
    if eof.is_some() && !budget.limited && text::repair(&mut d[origin..], budget).is_some() {
        parts.foreign = false;
        parts.unconfirmed = true;
        return Some(());
    }
    if updated || trailing || prefix > 0 || find(d, b"/XRefStm").is_some() || budget.limited {
        return None;
    }
    let result = rebuild::recover(d, budget, parts, eof.is_none());
    if result.is_some() {
        parts.foreign = false
    }
    result
}

fn check_jpegs(
    d: &mut [u8],
    ranges: Vec<Range<usize>>,
    budget: &mut Budget,
    summary: &mut Summary,
) {
    use crate::mend::{mend, Verdict};
    let mut left = 24 << 20;
    let mut list = Vec::new();
    for range in ranges {
        let raw = &d[range.clone()];
        if raw.len() > left || budget.spend(65536 + raw.len() * 4).is_none() {
            summary.reason("embedded JPEG work limit".into());
            break;
        }
        left -= raw.len();
        if raw.starts_with(&[255, 216]) && raw.ends_with(&[255, 217]) {
            list.push(range);
        }
    }
    let found = super::shared_over(&list, |range| {
        let raw = &d[range.clone()];
        let candidate = mend(raw);
        let sure = matches!(candidate.verdict, Verdict::Likely | Verdict::Proven) && candidate.kind == "jpeg";
        candidate.output.filter(|b| {
            sure && b.len() == raw.len() && b.iter().zip(raw).map(|(a, b)| (a ^ b).count_ones()).sum::<u32>() == 1 && consistent::quantization(b)
        })
    });
    for (range, bytes) in list.into_iter().zip(found) {
        if let Some(bytes) = bytes {
            d[range.clone()].copy_from_slice(&bytes);
            summary.reason(format!("at {}: embedded JPEG corrected, length unchanged", range.start));
        }
    }
}

pub(super) fn repair(d: &mut Vec<u8>, budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    let Some(prefix) = find(d, b"%PDF-") else {
        parts.foreign = true;
        let mut summary = Summary::default();
        summary.reason("missing PDF header".into());
        parts.pdf = Some(summary);
        return None;
    };
    let origin = if prefix > 0
        && xref::start(d).is_some_and(|(p, _)| {
            d.get(p..).is_some_and(|s| s.starts_with(b"xref")) || header(d, p).is_some()
        }) {
        0
    } else {
        prefix
    };
    let survey = parts::Survey::run(&mut d[origin..], budget.deep);
    let mut summary = survey.summary;
    let mut valid = summary.damaged == 0;
    let before = d.clone();
    if summary.repaired == 0 && valid && !survey.blocked && d.len() <= MAX {
        if survey.broken {
            let mut candidate = d.clone();
            let mut temporary = Parts::default();
            if structure(&mut candidate, budget, &mut temporary).is_some() && candidate != *d {
                *d = candidate;
                *parts = temporary;
                parts.unconfirmed = true;
                summary.reason("recovered PDF structure".into());
            } else {
                summary.reason(
                    if budget.limited {
                        "structural search limit"
                    } else {
                        "no safe structural correction"
                    }
                    .into(),
                )
            }
        } else if survey.bad_tree_syntax {
            if text::repair(&mut d[origin..], budget).is_some() {
                summary.reason("corrected unreadable page-tree syntax".into());
            } else {
                summary.reason("no unique page-tree syntax correction".into());
            }
        }
    } else if survey.broken || survey.bad_tree_syntax {
        summary
            .reason("structural recovery withheld for protected, large or damaged document".into())
    }
    if valid && !survey.locked && !survey.jpeg.is_empty() && *d == before {
        check_jpegs(&mut d[origin..], survey.jpeg, &mut Budget { left: 1 << 30, ..budget.fresh() }, &mut summary);
    }
    if budget.limited {
        summary.reason("structural or JPEG check reached the work limit".into());
    }
    if !parts.rebuilt && summary.confirmed == 0 && summary.damaged == 0 {
        summary.reason("no independently confirmed part".into());
        valid = false;
        parts.foreign = true
    }
    parts.unconfirmed = summary.repaired == 0;
    if summary.reasons.is_empty() && summary.repaired == 0 {
        summary.reason("no failed stream checksum or unreachable document root".into());
    }
    parts.pdf = Some(summary);
    valid.then_some(())
}
