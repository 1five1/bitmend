use super::analysis::analyze;
use super::decode::{blank, levels_advance, Coefs, Decoder, Plan, Src, State, Stream};
use super::estimate::fill;
use super::layout::{header, step, Frame, Scan, Step, Tables};
use super::decode::Chain;
use super::predict::low;
use super::splice::{place, Cut};
use std::collections::HashMap;
use super::writer::{can_end, encodable, ending, Bits};

pub struct Ended {
    pub scan: usize,
    pub kept: usize,
    pub blocks: usize,
    pub part: String,
}

pub struct Rebuilt {
    pub data: Vec<u8>,
    pub dropped: Vec<usize>,
    pub ended: Vec<Ended>,
    pub kept: usize,
    pub seen: usize,
    pub skipped: Vec<(usize, usize)>,
    pub tolerant: bool,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Careful,
    Tolerant,
}

#[derive(Clone, Copy)]
enum Part {
    Keep(usize),
    Head(usize, usize, State),
    Gap,
    Splice { seg: usize, t: usize, st: State, at: usize, pos: u32, end: u32, pred: [i32; 4] },
}

enum Fate {
    Whole,
    Parts(Vec<Part>),
    Drop,
}

struct Entry {
    scan: Scan,
    stream: Stream,
    plan: Plan,
    fate: Fate,
    index: usize,
    complete: bool,
}

type Splices = HashMap<usize, (Cut, Chain)>;

enum Item {
    Bytes(usize, usize),
    Scan(Entry),
}

struct Work {
    frame: Frame,
    first: usize,
    items: Vec<Item>,
    coefs: Coefs,
    unknown: Vec<Vec<bool>>,
    dropped: Vec<usize>,
    kept: usize,
    seen: usize,
    skipped: Vec<(usize, usize)>,
    tails: Vec<(usize, Vec<i32>)>,
    held: u64,
    by_scan: Vec<(usize, u64)>,
}

struct Held {
    total: u64,
    scans: Vec<(usize, u64)>,
    heads: Vec<(usize, u64)>,
}

fn decodes(data: &[u8], frame: &Frame, scan: &Scan, coefs: &mut Coefs, levels: &mut [[i8; 64]], commit: bool) -> bool {
    let mut next = levels.to_vec();
    if !levels_advance(&mut next, scan) {
        return false;
    }
    let stream = Stream::new(data, scan);
    let plan = Plan::new(frame, scan);
    let saved: Vec<(usize, Vec<i16>)> = scan.comps.iter().map(|&c| (c, coefs[c].clone())).collect();
    let dec = Decoder { scan, plan: &plan, stream: &stream };
    let st = State { pos: stream.segs[0].0, ..Default::default() };
    let mut budget = u64::MAX;
    let ok = dec.run(&Src::Work, coefs, 0, st, None, None, &mut budget).is_ok();
    if !ok || !commit {
        for (c, v) in saved {
            coefs[c] = v;
        }
    }
    if ok && commit {
        levels.copy_from_slice(&next);
    }
    ok
}

fn resync(data: &[u8], from: usize, frame: &Frame, tables: &Tables, coefs: &mut Coefs, levels: &mut [[i8; 64]]) -> Option<usize> {
    let mut q = from;
    while q + 1 < data.len() {
        if data[q] == 255 && matches!(data[q + 1], 0xc4 | 0xda | 0xdd | 0xd9) {
            let mut t = tables.clone();
            let mut i = q;
            for _ in 0..8 {
                let (s, next) = step(data, i, frame, &mut t);
                match s {
                    Step::Tables if data[i + 1] != 0xfe && !(0xe0..=0xef).contains(&data[i + 1]) => i = next,
                    Step::Scan(s) if decodes(data, frame, &s, coefs, levels, false) || (s.ah > 0 && levels_advance(&mut levels.to_vec(), &s)) => return Some(q),
                    Step::Eoi(_) if q + 2 == data.len() => return Some(q),
                    _ => break,
                }
            }
        }
        q += 1;
    }
    None
}

fn dropping(data: &[u8]) -> Option<Rebuilt> {
    let (frame, mut tables, first) = header(data)?;
    let mut out = data[..first].to_vec();
    let mut coefs = blank(&frame);
    let mut levels = vec![[-1i8; 64]; frame.comps.len()];
    let mut pending: Vec<u8> = Vec::new();
    let mut dropped = Vec::new();
    let mut skipped = Vec::new();
    let (mut kept, mut seen) = (0, 0);
    let mut i = first;
    let mut doubtful = false;
    loop {
        let (s, next) = step(data, i, &frame, &mut tables);
        let app = data.get(i + 1).is_some_and(|&m| m == 0xfe || (0xe0..=0xef).contains(&m));
        match s {
            Step::Tables if !(doubtful && app) => {
                pending.extend_from_slice(&data[i..next]);
                i = next;
            }
            Step::Scan(s) => {
                seen += 1;
                out.append(&mut pending);
                if decodes(data, &frame, &s, &mut coefs, &mut levels, true) {
                    out.extend_from_slice(&data[s.sos..s.end]);
                    kept += 1;
                    doubtful = false;
                } else {
                    dropped.push(seen);
                    doubtful = true;
                }
                i = next;
            }
            Step::Eoi(_) | Step::Cut => break,
            _ => match resync(data, i + 1, &frame, &tables, &mut coefs, &mut levels) {
                Some(q) => {
                    skipped.push((i, q));
                    i = q;
                    doubtful = false;
                }
                None => {
                    skipped.push((i, data.len()));
                    break;
                }
            },
        }
    }
    if kept == 0 {
        return None;
    }
    out.extend_from_slice(&[255, 0xd9]);
    analyze(&out)?.valid().then_some(Rebuilt { data: out, dropped, ended: Vec::new(), kept, seen, skipped, tolerant: false })
}

#[allow(clippy::too_many_arguments)]
fn decide(
    scan: &Scan,
    stream: &Stream,
    plan: &Plan,
    coefs: &mut Coefs,
    levels: &mut [[i8; 64]],
    doubt: &mut [Vec<u64>],
    unknown: &mut [Vec<bool>],
    mode: Mode,
    complete: bool,
    splice: Option<&(Cut, Chain)>,
    held: &mut u64,
) -> Fate {
    let mut next = levels.to_vec();
    if !levels_advance(&mut next, scan) {
        return Fate::Drop;
    }
    let n = plan.len();
    if n == 0 {
        return Fate::Drop;
    }
    let dec = Decoder { scan, plan, stream };
    let per = dec.per();
    let nint = n.div_ceil(per);
    let segs = &stream.segs;
    let ns = segs.len();
    let front = segs.iter().take_while(|s| s.2).count().min(nint);
    let mut seg_of: Vec<Option<usize>> = (0..nint).map(|iv| (iv < front).then_some(iv)).collect();
    if mode == Mode::Careful && complete {
        let mut d = 0;
        while d < nint && d < ns {
            let (iv, sg) = (nint - 1 - d, ns - 1 - d);
            if iv < front || sg < front || iv == 0 || stream.mark[sg] != 0xd0 + ((iv - 1) % 8) as u8 {
                break;
            }
            seg_of[iv] = Some(sg);
            d += 1;
        }
    }
    let band: u64 = (scan.ss..=scan.se).fold(0, |m, k| m | (1u64 << k));
    let refine_ac = scan.ss > 0 && scan.ah > 0;
    let before: Vec<(usize, Vec<i16>)> = scan.comps.iter().map(|&c| (c, coefs[c].clone())).collect();
    let (lo_k, hi_k) = (scan.ss, scan.se + 1);
    let restore = |coefs: &mut Coefs, from: usize, to: usize| {
        for j in from..to {
            let c = plan.comp[j] as usize;
            let at = plan.at[j] as usize * 64;
            if let Some((_, b)) = before.iter().find(|(k, _)| *k == c) {
                coefs[c][at + lo_k..at + hi_k].copy_from_slice(&b[at + lo_k..at + hi_k]);
            }
        }
    };
    let mut parts = Vec::with_capacity(nint);
    let mut doubtful_from: Vec<(usize, usize)> = Vec::new();
    let mut lost: Vec<(usize, usize)> = Vec::new();
    let mut states = Vec::new();
    let mut ended = false;
    if let (Some((cut, ch)), 1) = (splice, nint) {
        let _ = dec.interval(coefs, 0, 0, &mut states);
        let t = cut.head;
        let Some(&st) = states.get(t) else {
            return Fate::Drop;
        };
        if st.eob != 0 || !can_end(scan, cut.at - t) {
            return Fate::Drop;
        }
        restore(coefs, t, n);
        let w = scan.se - scan.ss + 1;
        for (k, i) in (cut.tail..ch.pos.len()).enumerate() {
            let j = cut.at + k;
            let c = plan.comp[j] as usize;
            let at = plan.at[j] as usize * 64;
            coefs[c][at + lo_k..at + hi_k].copy_from_slice(&ch.vals[i * w..i * w + w]);
        }
        levels.copy_from_slice(&next);
        for j in t..cut.at {
            let c = plan.comp[j] as usize;
            let at = plan.at[j] as usize;
            if scan.ss > 0 {
                doubt[c][at] |= band;
            } else {
                unknown[c][at] = true;
            }
        }
        let pos = ch.pos[cut.tail];
        *held += (st.pos - segs[0].0) as u64 + (ch.end - pos) as u64;
        return Fate::Parts(vec![Part::Splice { seg: 0, t, st, at: cut.at, pos, end: ch.end, pred: ch.pred[cut.tail] }]);
    }
    for iv in 0..nint {
        let (lo, hi) = (iv * per, ((iv + 1) * per).min(n));
        let limit = if refine_ac {
            (lo..hi)
                .find(|&j| doubt[plan.comp[j] as usize][plan.at[j] as usize] & band != 0)
                .unwrap_or(hi)
        } else {
            hi
        };
        let part = match seg_of[iv] {
            Some(sg) if !(ended && mode == Mode::Tolerant) => {
                let r = dec.interval(coefs, iv, sg, &mut states);
                let stop = if mode == Mode::Careful { limit } else { hi };
                let good = |upto: usize| states.get(upto.min(limit) - lo).map_or(0, |s: &State| (s.pos - segs[sg].0) as u64);
                if r.is_ok() && stop == hi {
                    *held += if limit == hi { (segs[sg].1 - segs[sg].0) as u64 } else { good(hi) };
                    if limit < hi {
                        doubtful_from.push((limit, hi));
                    }
                    Part::Keep(sg)
                } else {
                    let tmax = match r {
                        Ok(()) => stop,
                        Err(b) => b.block.min(stop),
                    };
                    let mut t = tmax.max(lo);
                    while t > lo && states.get(t - lo).map_or(true, |s| s.eob != 0) {
                        t -= 1;
                    }
                    *held += good(t);
                    if limit < t {
                        doubtful_from.push((limit, t));
                    }
                    Part::Head(sg, t, states.get(t - lo).copied().unwrap_or_default())
                }
            }
            _ => Part::Gap,
        };
        let from = match part {
            Part::Keep(_) | Part::Splice { .. } => hi,
            Part::Head(_, t, _) => t,
            Part::Gap => lo,
        };
        if from < hi {
            ended = true;
            restore(coefs, from, hi);
            lost.push((from, hi));
            if !can_end(scan, hi - from) {
                for (c, b) in &before {
                    coefs[*c].copy_from_slice(b);
                }
                return Fate::Drop;
            }
        }
        parts.push(part);
    }
    levels.copy_from_slice(&next);
    for &(from, to) in lost.iter().chain(doubtful_from.iter()) {
        for j in from..to {
            let c = plan.comp[j] as usize;
            let at = plan.at[j] as usize;
            if scan.ss > 0 {
                doubt[c][at] |= band;
            } else if scan.ah == 0 {
                unknown[c][at] = true;
            }
        }
    }
    if lost.is_empty() && ns == nint && parts.iter().enumerate().all(|(i, p)| matches!(p, Part::Keep(s) if *s == i)) {
        return Fate::Whole;
    }
    Fate::Parts(parts)
}

fn walk(data: &[u8], mode: Mode, splices: &Splices) -> Option<Work> {
    let (frame, mut tables, first) = header(data)?;
    let mut coefs = blank(&frame);
    let nc = frame.comps.len();
    let mut levels = vec![[-1i8; 64]; nc];
    let mut doubt: Vec<Vec<u64>> = frame.comps.iter().map(|c| vec![0u64; c.stride * c.rows]).collect();
    let mut unknown: Vec<Vec<bool>> = frame.comps.iter().map(|c| vec![false; c.stride * c.rows]).collect();
    let mut items = Vec::new();
    let mut dropped = Vec::new();
    let mut skipped = Vec::new();
    let (mut kept, mut seen) = (0, 0);
    let mut held = 0u64;
    let mut by_scan = Vec::new();
    let mut i = first;
    let mut doubtful = false;
    loop {
        let (s, next) = step(data, i, &frame, &mut tables);
        let app = data.get(i + 1).is_some_and(|&m| m == 0xfe || (0xe0..=0xef).contains(&m));
        match s {
            Step::Tables if !(doubtful && app) => {
                items.push(Item::Bytes(i, next));
                i = next;
            }
            Step::Scan(s) => {
                seen += 1;
                let stream = Stream::new(data, &s);
                let plan = Plan::new(&frame, &s);
                let complete = s.end < data.len();
                let mut h = 0u64;
                let fate = decide(&s, &stream, &plan, &mut coefs, &mut levels, &mut doubt, &mut unknown, mode, complete, splices.get(&(seen)), &mut h);
                held += h;
                by_scan.push((seen, h));
                match fate {
                    Fate::Drop => {
                        dropped.push(seen);
                        doubtful = true;
                    }
                    Fate::Whole => {
                        kept += 1;
                        doubtful = false;
                    }
                    Fate::Parts(_) => {
                        kept += 1;
                        doubtful = true;
                    }
                }
                items.push(Item::Scan(Entry { scan: s, stream, plan, fate, index: seen, complete }));
                i = next;
            }
            Step::Eoi(_) | Step::Cut => break,
            _ => match resync(data, i + 1, &frame, &tables, &mut coefs, &mut levels) {
                Some(q) => {
                    skipped.push((i, q));
                    i = q;
                    doubtful = false;
                }
                None => {
                    skipped.push((i, data.len()));
                    break;
                }
            },
        }
    }
    Some(Work { frame, first, items, coefs, unknown, dropped, kept, seen, skipped, tails: Vec::new(), held, by_scan })
}

fn write(data: &[u8], w: &Work, fills: &[Vec<i32>]) -> Option<Vec<u8>> {
    let mut out = data[..w.first].to_vec();
    let mut pending: Vec<u8> = Vec::new();
    for item in &w.items {
        let e = match item {
            Item::Bytes(a, b) => {
                pending.extend_from_slice(&data[*a..*b]);
                continue;
            }
            Item::Scan(e) => e,
        };
        match &e.fate {
            Fate::Drop => {}
            Fate::Whole => {
                out.append(&mut pending);
                out.extend_from_slice(&data[e.scan.sos..e.scan.end]);
            }
            Fate::Parts(parts) => {
                out.append(&mut pending);
                out.extend_from_slice(&data[e.scan.sos..e.scan.start]);
                let dec = Decoder { scan: &e.scan, plan: &e.plan, stream: &e.stream };
                let per = dec.per();
                let n = e.plan.len();
                let segs = &e.stream.segs;
                for (iv, p) in parts.iter().enumerate() {
                    if iv > 0 {
                        out.push(255);
                        out.push(0xd0 + ((iv - 1) % 8) as u8);
                    }
                    let (lo, hi) = (iv * per, ((iv + 1) * per).min(n));
                    let mut b = Bits::new();
                    let ok = match *p {
                        Part::Keep(sg) => {
                            b.copy(&e.stream.buf, segs[sg].0, segs[sg].1);
                            true
                        }
                        Part::Head(sg, t, st) => {
                            b.copy(&e.stream.buf, segs[sg].0, st.pos);
                            ending(&e.scan, &e.plan, &w.coefs, fills, t, hi, st, &mut b)
                        }
                        Part::Gap => ending(&e.scan, &e.plan, &w.coefs, fills, lo, hi, State::default(), &mut b),
                        Part::Splice { seg, t, st, at, pos, end, .. } => {
                            b.copy(&e.stream.buf, segs[seg].0, st.pos);
                            let ok = ending(&e.scan, &e.plan, &w.coefs, fills, t, at, st, &mut b);
                            b.copy(&e.stream.buf, pos, end);
                            ok
                        }
                    };
                    if !ok {
                        return None;
                    }
                    out.extend(b.finish());
                }
            }
        }
    }
    out.extend_from_slice(&[255, 0xd9]);
    Some(out)
}

fn part_name(frame: &Frame, scan: &Scan) -> String {
    let ids: Vec<String> = scan.comps.iter().map(|&c| frame.comps[c].id.to_string()).collect();
    let what = if scan.ss == 0 { "DC".to_string() } else { format!("coefficients {}-{}", scan.ss, scan.se) };
    let pass = if scan.ah > 0 { " refinement" } else { "" };
    let label = if ids.len() == 1 { "component" } else { "components" };
    format!("{label} {} {what}{pass}", ids.join(","))
}

fn lost(parts: &[Part], per: usize, n: usize) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for (iv, p) in parts.iter().enumerate() {
        let (lo, hi) = (iv * per, ((iv + 1) * per).min(n));
        match *p {
            Part::Keep(_) => {}
            Part::Head(_, t, _) if t < hi => out.push((t, hi)),
            Part::Head(..) => {}
            Part::Gap => out.push((lo, hi)),
            Part::Splice { t, at, .. } => {
                if t < at {
                    out.push((t, at))
                }
            }
        }
    }
    out
}

fn guess(w: &mut Work, fills: &[Vec<i32>]) {
    for item in &w.items {
        let Item::Scan(e) = item else { continue };
        let Fate::Parts(parts) = &e.fate else { continue };
        let sc = &e.scan;
        if sc.ss == 0 || sc.ah > 0 || sc.ss > 5 {
            continue;
        }
        let Some(t) = sc.ac[0].as_deref() else { continue };
        let dec = Decoder { scan: sc, plan: &e.plan, stream: &e.stream };
        let top = sc.se.min(5);
        for (from, hi) in lost(parts, dec.per(), e.plan.len()) {
            for j in from..hi {
                let c = e.plan.comp[j] as usize;
                let at = e.plan.at[j] as usize;
                let qt = w.frame.qt[c];
                let est = low(&w.frame, c, &fills[c], at);
                let base = at * 64;
                let mut band = [0i16; 64];
                for k in sc.ss..=top {
                    let q = est[k] / qt[k].max(1) as f32 / (1u32 << sc.al) as f32;
                    let v = (q.round() as i32).clamp(-1023, 1023);
                    band[k] = (v << sc.al) as i16;
                }
                if !encodable(t, &band[sc.ss..=sc.se], sc.al as u32) {
                    continue;
                }
                w.coefs[c][base + sc.ss..=base + top].copy_from_slice(&band[sc.ss..=top]);
            }
        }
    }
}

fn splices(data: &[u8], w: &Work) -> Splices {
    let mut out = Splices::new();
    let _ = data;
    let mut budget = 6_000_000u64;
    for item in &w.items {
        let Item::Scan(e) = item else { continue };
        let Fate::Parts(parts) = &e.fate else { continue };
        if parts.len() != 1 || e.scan.ah > 0 || !e.complete {
            continue;
        }
        let Part::Head(0, _, _) = parts[0] else { continue };
        let dec = Decoder { scan: &e.scan, plan: &e.plan, stream: &e.stream };
        let Some(ch) = dec.chain(0, &mut budget) else { continue };
        if let Some(cut) = place(&w.frame, &e.scan, &e.plan, &ch, &w.coefs) {
            out.insert(e.index, (cut, ch));
        }
    }
    out
}

fn level(w: &mut Work, sp: &Splices) {
    for item in &w.items {
        let Item::Scan(e) = item else { continue };
        if e.scan.ss != 0 || e.scan.ah != 0 {
            continue;
        }
        let Fate::Parts(parts) = &e.fate else { continue };
        let Some(&Part::Splice { at, pred, .. }) = parts.first() else { continue };
        let Some((_, _)) = sp.get(&e.index) else { continue };
        let n = e.plan.len();
        let al = e.scan.al;
        let mut probe = w.unknown.clone();
        for j in at..n {
            probe[e.plan.comp[j] as usize][e.plan.at[j] as usize] = true;
        }
        let est = fill(&w.frame, &w.coefs, &probe);
        let ns = e.scan.comps.len();
        let mut offs = vec![0i32; ns];
        for (s, off) in offs.iter_mut().enumerate() {
            let c = e.scan.comps[s];
            let width = w.frame.comps[c].bw.max(1);
            let mut d: Vec<i32> = (at..n)
                .filter(|&j| e.plan.slot[j] as usize == s)
                .take(2 * width)
                .map(|j| {
                    let a = e.plan.at[j] as usize;
                    est[c][a] - w.coefs[c][a * 64] as i32
                })
                .collect();
            if d.is_empty() {
                continue;
            }
            d.sort_unstable();
            let full = d[d.len() / 2];
            *off = (full as f64 / (1u32 << al) as f64).round() as i32;
        }
        for j in at..n {
            let c = e.plan.comp[j] as usize;
            let a = e.plan.at[j] as usize * 64;
            let s = e.plan.slot[j] as usize;
            let v = w.coefs[c][a] as i32 + (offs[s] << al);
            w.coefs[c][a] = v.clamp(-32768, 32767) as i16;
        }
        w.tails.push((e.index, offs.iter().enumerate().map(|(s, o)| pred[s] + o).collect()));
    }
}

fn attempt(data: &[u8], mode: Mode) -> Option<(Rebuilt, Held)> {
    let mut w = walk(data, mode, &Splices::new())?;
    if w.kept == 0 {
        return None;
    }
    if mode == Mode::Careful {
        let sp = splices(data, &w);
        if !sp.is_empty() {
            w = walk(data, mode, &sp)?;
            level(&mut w, &sp);
        }
    }
    let mut fills = fill(&w.frame, &w.coefs, &w.unknown);
    for (index, preds) in &w.tails {
        for item in &w.items {
            let Item::Scan(e) = item else { continue };
            if e.index != *index {
                continue;
            }
            let Fate::Parts(parts) = &e.fate else { continue };
            let Some(&Part::Splice { t, at, .. }) = parts.first() else { continue };
            for (s, &p) in preds.iter().enumerate() {
                if let Some(j) = (t..at).rev().find(|&j| e.plan.slot[j] as usize == s) {
                    let c = e.plan.comp[j] as usize;
                    fills[c][e.plan.at[j] as usize] = p << e.scan.al;
                }
            }
        }
    }
    guess(&mut w, &fills);
    let out = write(data, &w, &fills)?;
    if !analyze(&out)?.valid() {
        return None;
    }
    let mut ended = Vec::new();
    for item in &w.items {
        let Item::Scan(e) = item else { continue };
        let Fate::Parts(parts) = &e.fate else { continue };
        let dec = Decoder { scan: &e.scan, plan: &e.plan, stream: &e.stream };
        let per = dec.per();
        let n = e.plan.len();
        let have = n - lost(parts, per, n).iter().map(|(a, b)| b - a).sum::<usize>();
        if have < n {
            ended.push(Ended { scan: e.index, kept: have, blocks: n, part: part_name(&w.frame, &e.scan) });
        }
    }
    let mut heads = Vec::new();
    for item in &w.items {
        let Item::Scan(e) = item else { continue };
        let Fate::Parts(parts) = &e.fate else { continue };
        if let Some(&Part::Splice { st, .. }) = parts.first() {
            heads.push((e.index, (st.pos - e.stream.segs[0].0) as u64));
        }
    }
    let held = Held { total: w.held, scans: w.by_scan.clone(), heads };
    Some((Rebuilt { data: out, dropped: w.dropped, ended, kept: w.kept, seen: w.seen, skipped: w.skipped, tolerant: mode == Mode::Tolerant }, held))
}

pub fn rebuild(data: &[u8]) -> Option<Rebuilt> {
    let careful = attempt(data, Mode::Careful);
    let tolerant = attempt(data, Mode::Tolerant);
    match (careful, tolerant) {
        (Some((c, hc)), Some((t, ht))) => {
            let tol: u64 = ht.scans.iter().map(|&(i, h)| hc.heads.iter().find(|x| x.0 == i).map_or(h, |x| h.min(x.1))).sum();
            Some(if tol > hc.total { t } else { c })
        }
        (Some((c, _)), None) => Some(c),
        (None, Some((t, _))) => Some(t),
        (None, None) => dropping(data),
    }
}
