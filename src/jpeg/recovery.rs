use super::{
    byte_evidence,
    byte_repair::{self, Interval},
    byte_restarts, byte_scan, deep, Repairer,
};
use crate::{byte_repair::Edit, deep::Candidate};
use std::collections::HashSet;

const MAX_INPUT: usize = 16 << 20;
const MAX_FAILURES: usize = 32;

fn suspect(r: &mut Repairer) -> Option<Candidate> {
    if !byte_repair::complete(r) {
        return None;
    }
    if let Some(bytes) = super::restart_burst::repair(r) {
        return Some((
            bytes,
            "JPEG repeated restart data corroborates an encoded burst",
        ));
    }
    let conflict = if r.geo().ncomp == 1 || r.d.iv.len() >= 2 || r.pix.len() <= 32768 {
        r.first_conflict()
    } else {
        None
    };
    if r.geo().ncomp == 1 && conflict.is_some() {
        if let Some(bytes) = super::motifs::repair(&r.data) {
            return Some((bytes, "JPEG repeated pattern with incompatible samples"));
        }
    }
    if conflict.is_some() {
        if let Some(fix) = super::plane::repair(r, 2, &mut 0) {
            return Some((
                fix.bytes,
                "JPEG grayscale gradient with incompatible decoded samples",
            ));
        }
    }
    if let Some(bytes) = super::silent::repair_decoded(r) {
        return Some((bytes, "JPEG sample bounds and independent detail checks"));
    }
    let coding = super::edit_vote::eligible(r);
    if conflict.is_some() || coding {
        if let Some(bytes) = super::duplicate::repair(r) {
            return Some((bytes, "JPEG duplicated scan bytes and incompatible samples"));
        }
    }
    if r.d.iv.len() >= 2 && conflict.is_some() {
        if let Some(bytes) = super::motifs::repeat_repair(r) {
            return Some((
                bytes,
                "JPEG impossible samples in a repeated restart pattern",
            ));
        }
        if let Some(bytes) = super::islands::repair_decoded(r) {
            return Some((bytes, "JPEG restart intervals agree on a common fault"));
        }
    }
    if let Some(first) = conflict {
        if let Some(bytes) = super::dc_recovery::repair(r, first) {
            return Some((
                bytes,
                "JPEG DC amplitude restored across independently inconsistent blocks",
            ));
        }
    }
    if coding && super::edit_vote::contradiction(r) {
        if let Some(fix) = super::edit_vote::recover_hidden(r, &mut 0) {
            return Some((
                fix.bytes,
                "JPEG sample bounds and reconstructed Huffman tables",
            ));
        }
    }
    let mut result = super::fill_evidence::resolve(r).ok()?.map(|bytes| {
        (
            bytes,
            "JPEG erased passage matched independent entropy copies",
        )
    });
    if let Some(bytes) = super::duplicate_evidence::resolve(r).ok()? {
        if result.as_ref().is_some_and(|(old, _)| *old != bytes) {
            return None;
        }
        result = Some((
            bytes,
            "JPEG duplicated bytes contradicted by the decoded block geometry",
        ));
    }
    if conflict.is_some() {
        for (candidate, why) in [
            (
                super::repeated_scan::resolve(r).ok()?,
                "JPEG restart copies and a sample contradiction identify the damaged interval",
            ),
            (
                super::silent::reversible::repair(r),
                "JPEG reversible scan edit supported by sample limits and visible edges",
            ),
        ] {
            if let Some(bytes) = candidate {
                if result.as_ref().is_some_and(|(old, _)| *old != bytes) {
                    return None;
                }
                result = Some((bytes, why));
            }
        }
    }
    result
}

pub(crate) enum Attempt {
    Valid(Option<Candidate>),
    Broken(Option<Candidate>, String),
}

pub(crate) fn attempt(data: &[u8]) -> Attempt {
    if data.len() <= MAX_INPUT {
        if let Ok(Some(mut r)) = byte_repair::decode(data) {
            if r.d.valid {
                return Attempt::Valid(suspect(&mut r));
            }
            if byte_restarts::valid_with_fill(data, &r.sh) {
                return Attempt::Valid(None);
            }
            let symptom = super::diagnose::describe_scan(&r);
            return Attempt::Broken(repair_scan(data, r), symptom);
        }
    }
    let pick = framing(data).or_else(|| {
        let fixed = byte_repair::repair(data);
        Some((fixed.edit?.apply(data), fixed.reason))
    });
    Attempt::Broken(pick, super::diagnose::diagnose(data))
}

pub(crate) fn complete(data: &[u8]) -> bool {
    data.len() <= MAX_INPUT
        && byte_repair::decode(data)
            .ok()
            .flatten()
            .is_some_and(|r| byte_repair::complete(&r))
}

fn damaged(r: &Repairer) -> Option<Vec<Interval>> {
    let d = &r.d;
    if d.iv.len() != d.intervals.len() || d.eoi != r.data.len().checked_sub(2) {
        return None;
    }
    let mut spans = Vec::new();
    let mut offset = d.start;
    let mut k = 0;
    let end = d.eoi?;
    let boundaries = r.data[d.start..end]
        .windows(2)
        .enumerate()
        .filter_map(|(i, t)| (t[0] == 255 && (208..=215).contains(&t[1])).then_some(i + d.start))
        .chain(std::iter::once(end));
    for right in boundaries {
        let iv = d.iv.get(k)?;
        if right < offset || (right != end && r.data[right + 1] != 208 + (k % 8) as u8) {
            return None;
        }
        if !iv.valid {
            if spans.len() >= MAX_FAILURES {
                return None;
            }
            spans.push(Interval {
                offset,
                end: right,
                mcu: iv.m0 as usize,
                count: (iv.m1 - iv.m0) as usize,
            });
        }
        offset = right + 2;
        k += 1;
    }
    (k == d.iv.len() && !spans.is_empty()).then_some(spans)
}

fn bit_edit(e: &Edit) -> Option<u8> {
    let ([a], [b]) = (&e.remove[..], &e.insert[..]) else {
        return None;
    };
    let m = a ^ b;
    m.is_power_of_two().then(|| m.leading_zeros() as u8)
}

fn residual(r: &Repairer, choices: &[Edit]) -> Option<Candidate> {
    if choices.is_empty() || choices.len() > 4 || r.pix.len() > 8192 || r.data.len() > 2 << 20 {
        return None;
    }
    let mut winner: Option<Candidate> = None;
    for e in choices {
        let bit = bit_edit(e)?;
        let input = byte_repair::decode(&e.apply(&r.data)).ok()??;
        if !byte_repair::complete(&input) {
            continue;
        }
        if input.first_conflict().is_none() {
            return None;
        }
        if let Some((fix, why)) = super::ac_repeat::additional(&input, e.offset, bit) {
            if winner.as_ref().is_some_and(|(d, _)| *d != fix.bytes) {
                return None;
            }
            winner = Some((fix.bytes, why));
        }
    }
    winner
}

fn solve(r: &Repairer, iv: &Interval, work: &mut usize, residuals: &mut Vec<Edit>) -> Option<Edit> {
    let raw = &r.data[iv.offset..iv.end];
    if raw.windows(4).any(|b| b == [0; 4] || b == [255; 4]) {
        return None;
    }
    let blocks = iv.count * r.ns;
    let cost = blocks * 64 + raw.len() + 1;
    let max = 4096.min(*work / cost);
    let mut edits = HashSet::new();
    let complete = byte_scan::deep_interval(raw, &r.sh, blocks, |i, n, b| {
        let edit = Edit {
            offset: iv.offset + i,
            remove: raw[i..i + n].to_vec(),
            insert: b.to_vec(),
        };
        edits.insert(edit);
        edits.len() <= max
    });
    if !complete {
        return None;
    }
    *work -= edits.len() * cost;
    let mut scored = Vec::new();
    let mut best = None;
    let mut veto = f64::INFINITY;
    let mut duplicate = None;
    let mut multiple_copies = false;
    let mut shortest_cut = usize::MAX;
    let (mut first, mut second) = (f64::INFINITY, f64::INFINITY);
    let mut edits: Vec<_> = edits.into_iter().collect();
    edits.sort_unstable_by(|a, b| {
        (a.offset, &a.remove, &a.insert).cmp(&(b.offset, &b.remove, &b.insert))
    });
    let mut evaluator = byte_repair::Evaluator::new(iv, r);
    for edit in edits {
        if bit_edit(&edit).is_some() && residuals.len() < 5 {
            residuals.push(edit.clone());
        }
        let Some(cost) = evaluator.cost(&edit) else {
            continue;
        };
        scored.push((edit.clone(), cost));
        let n = edit.remove.len();
        if edit.insert.is_empty() && n > 1 {
            let pos = edit.offset;
            let repeated = (pos >= iv.offset + n && r.data[pos - n..pos] == edit.remove)
                || (pos + 2 * n <= iv.end && r.data[pos + n..pos + 2 * n] == edit.remove);
            if !repeated {
                shortest_cut = shortest_cut.min(n);
                veto = veto.min(cost);
                continue;
            }
            if n >= 5 && edit.remove.windows(2).any(|v| v[0] != v[1]) {
                if duplicate.replace(edit.clone()).is_some() {
                    multiple_copies = true;
                }
            }
        }
        if cost < first {
            second = first;
            first = cost;
            best = Some(edit);
        } else {
            second = second.min(cost);
        }
    }
    if !multiple_copies && duplicate.is_some() {
        return duplicate;
    }
    if best.is_some() && second.min(veto) - first >= byte_evidence::MIN_MARGIN {
        return best;
    }
    if let Some(edit) = &best {
        if second.is_infinite()
            && first - veto <= byte_evidence::MIN_MARGIN
            && structural_alternative(edit, shortest_cut)
            && r.d.iv.iter().filter(|region| !region.valid).count() == 1
            && super::edit_vote::compatible(r, iv, edit)
        {
            return best;
        }
    }
    super::edit_vote::choose(r, iv, &scored)
        .or_else(|| super::bit_consensus::choose(r, &scored))
        .or_else(|| super::reversible::choose(r, iv, &scored))
        .or_else(|| super::segment_shift::choose(r, iv, &scored))
}

fn structural_alternative(edit: &Edit, shortest_cut: usize) -> bool {
    let n = edit.remove.len();
    if n < 2 || n != edit.insert.len() || shortest_cut < n.max(4) {
        return false;
    }
    let (a, b) = (&edit.remove, &edit.insert);
    a.iter().zip(b).all(|(x, y)| *x == !*y)
        || (n % 2 == 0 && a[..n / 2] == b[n / 2..] && a[n / 2..] == b[..n / 2])
}

pub(crate) fn framing(data: &[u8]) -> Option<Candidate> {
    deep::repair(data).or_else(|| super::tables::repair(data))
}

fn repair_scan(data: &[u8], mut r: Repairer) -> Option<Candidate> {
    if let Some(framing) = deep::scan_only(&r) {
        return Some(framing);
    }
    if r.geo().ncomp == 1 {
        if let Some(bytes) = super::motifs::repair(data) {
            return Some((bytes, "JPEG redundant field matches surviving scan bytes"));
        }
    }
    if let Some(fix) = super::plane::repair(&r, 2, &mut 0) {
        return Some((
            fix.bytes,
            "JPEG grayscale gradient with consistent coefficient bounds",
        ));
    }
    if let Some(bytes) = super::motifs::repeat_repair(&r) {
        return Some((bytes, "JPEG repeated restart pattern with intact witnesses"));
    }
    let mut proposal = super::fill_evidence::resolve(&r).ok()?;
    if let Some(bytes) = super::duplicate_evidence::resolve(&r).ok()? {
        if proposal.as_ref().is_some_and(|prior| *prior != bytes) {
            return None;
        }
        proposal = Some(bytes);
    }
    if r.d.hdr().ri > 0 && r.d.iv.len() >= 4 {
        for bytes in [
            super::run_witness::repair(&r),
            super::surplus::resolve(&r).ok()?,
            super::swap_evidence::resolve(&r).ok()?,
            super::row_group::resolve(&r).ok()?,
            super::repeated_scan::resolve(&r).ok()?,
            super::tile_repair::repair(&r),
            super::patch_copies::repair(&r),
            super::restart_burst::repair(&r),
        ]
        .into_iter()
        .flatten()
        {
            if proposal.as_ref().is_some_and(|prior| prior != &bytes) {
                return None;
            }
            proposal = Some(bytes);
        }
        if let Some(pair) = super::paired_rows::repair(&r) {
            if proposal
                .as_ref()
                .is_some_and(|p| p != &pair.first && p != &pair.bytes)
            {
                return None;
            }
            return Some((
                pair.bytes,
                "JPEG two independently repeated intervals and a verified amplitude change",
            ));
        }
    }
    if let Some(bytes) = proposal {
        return Some((bytes, "JPEG repeated content with intact local context"));
    }
    if let Some(spans) = damaged(&r) {
        let mut work = 256 << 20;
        let mut edits = Vec::new();
        for iv in &spans {
            let mut residuals = Vec::new();
            let Some(e) = solve(&r, iv, &mut work, &mut residuals) else {
                return restart_fallback(&r)
                    .or_else(|| {
                        super::motifs::flat_repair(&r)
                            .map(|bytes| (bytes, "JPEG flat region confirmed by surrounding rows"))
                    })
                    .or_else(|| {
                        if spans.len() == 1 {
                            residual(&r, &residuals).or_else(|| duplicate_fallback(&r))
                        } else {
                            None
                        }
                    });
            };
            edits.push(e);
        }
        let mut next = Vec::with_capacity(data.len());
        let mut pos = 0;
        for e in &edits {
            next.extend_from_slice(data.get(pos..e.offset)?);
            next.extend_from_slice(&e.insert);
            pos = e.offset + e.remove.len();
        }
        next.extend_from_slice(&data[pos..]);
        let original = r.data.clone();
        r.load(next);
        if !byte_repair::complete(&r) || byte_evidence::score(&r).is_none() {
            if r.d.iv.len() < 2 {
                return None;
            }
            r.load(original.as_ref().clone());
            return restart_fallback(&r);
        }
        if let [edit] = edits.as_slice() {
            if let ([from], [to]) = (&edit.remove[..], &edit.insert[..]) {
                let mask = from ^ to;
                if mask.is_power_of_two() {
                    if let Some((fix, why)) =
                        super::ac_repeat::additional(&r, edit.offset, mask.leading_zeros() as u8)
                    {
                        return Some((fix.bytes, why));
                    }
                }
                let anchor = r.d.interval_of_mcu(spans[0].mcu as i64);
                if let Some(at) = super::islands::companion(&r, anchor, mask) {
                    let mut both = r.data.as_ref().clone();
                    both[at] ^= mask;
                    r.load(both);
                    if !byte_repair::complete(&r)
                        || super::edit_vote::consistency(&r) == Some(false)
                    {
                        return None;
                    }
                    byte_evidence::score(&r)?;
                    return Some((
                        r.data.as_ref().clone(),
                        "JPEG matching errors in repeated restart regions",
                    ));
                }
            }
        }
        return Some((
            r.data.as_ref().clone(),
            if edits.len() > 1 {
                "JPEG independent restart repairs"
            } else {
                "JPEG entropy repair with sample and edge checks"
            },
        ));
    }
    if let Some(fixed) = duplicate_fallback(&r) {
        return Some(fixed);
    }
    drop(r);
    let fixed = byte_repair::repair(data);
    Some((fixed.edit?.apply(data), fixed.reason))
}

fn duplicate_fallback(r: &Repairer) -> Option<Candidate> {
    super::duplicate::repair(r).map(|bytes| (bytes, "JPEG duplicated scan bytes"))
}

fn restart_fallback(r: &Repairer) -> Option<Candidate> {
    super::islands::repair_decoded(r)
        .map(|bytes| (bytes, "JPEG restart intervals agree on a common fault"))
        .or_else(|| {
            super::joint_fault::repair(r)
                .map(|bytes| (bytes, "JPEG independent restart code checks"))
        })
}
