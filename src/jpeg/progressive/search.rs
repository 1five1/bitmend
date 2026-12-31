use super::analysis::{analyze, resume, Analysis, Fault, Kind};
use super::decode::{levels_advance, Coefs, Decoder, Plan, Src, State, Stop, Stream, Sync, Trace};
use super::fit::Pool;
use super::rank::{later, Ranker};
use super::shift::{self, Shifted};
use super::layout::{parse, Frame, Layout, Scan, Tail};

const BUDGET: u64 = if cfg!(target_arch = "wasm32") { 24_000_000 } else { 120_000_000 };
const EARLIER: u64 = if cfg!(target_arch = "wasm32") { 32_000_000 } else { 120_000_000 };
const SURVIVORS: usize = 60000;
const PLAIN: usize = 24;
const KEEP: usize = 12;
const ROUNDS: usize = 3;
const GAP: f64 = 0.0;
const RATIO: f64 = 0.18;
const SEAM: f64 = 0.17;

pub type Flip = (usize, u8);

fn flipped(data: &[u8], f: Flip) -> Vec<u8> {
    let mut d = data.to_vec();
    d[f.0] ^= 0x80 >> f.1;
    d
}

fn same_prefix(a: &Layout, b: &Layout, k: usize) -> bool {
    b.scans.len() >= k
        && a.scans[..k.min(a.scans.len())]
            .iter()
            .zip(&b.scans)
            .all(|(x, y)| x.start == y.start && x.end == y.end && x.sos == y.sos)
}

fn trial(data: &[u8], base: &Layout, fault: &Fault, work: &mut Coefs, budget: &mut u64) -> bool {
    let Some(layout) = parse(data) else {
        return false;
    };
    let k = fault.k;
    if !same_prefix(base, &layout, k) {
        return false;
    }
    let Some(scan) = layout.scans.get(k) else {
        return matches!(layout.tail, Tail::Eoi(_));
    };
    let mut levels = fault.levels.clone();
    if !levels_advance(&mut levels, scan) {
        return false;
    }
    let stream = Stream::new(data, scan);
    let plan = Plan::new(&layout.frame, scan);
    let dec = Decoder { scan, plan: &plan, stream: &stream };
    let st = State { pos: stream.segs[0].0, ..Default::default() };
    dec.run(&Src::Snap(&fault.before), work, 0, st, None, None, budget).is_ok()
}

fn evaluate(data: &[u8], base: &Layout, fault: &Fault) -> Option<Analysis> {
    let layout = parse(data)?;
    if !same_prefix(base, &layout, fault.k) {
        return None;
    }
    Some(resume(data, layout, fault.k, fault.before.clone(), fault.levels.clone()))
}

fn region_flips(from: usize, to: usize, out: &mut Vec<Flip>) {
    for o in (from..to).rev() {
        for bit in 0..8 {
            out.push((o, bit));
        }
    }
}

pub fn near_marker(data: &[u8], o: usize, bit: u8) -> bool {
    let x = data[o];
    x == 255 || x ^ (0x80 >> bit) == 255 || (x == 0 && o > 0 && data[o - 1] == 255)
}

struct Found {
    ranked: Vec<Flip>,
    deltas: Vec<f64>,
    excluded: Option<f64>,
    other: Vec<Flip>,
    early: Option<super::parents::Early>,
    skipped: bool,
}

struct Survivor {
    flip: Flip,
    p: usize,
    b: usize,
    shifted: Option<Shifted>,
}

struct Ctx<'a> {
    coefs: &'a Coefs,
    before: &'a Coefs,
    scan: &'a Scan,
    plan: &'a Plan,
    trace: &'a Trace,
    frame: &'a Frame,
}

fn rank(x: &Ctx, stream: &mut Stream, found: &[Survivor], extra: &Coefs, budget: &mut u64) -> Option<Vec<f64>> {
    let r = &found[0];
    let mut base = x.coefs.clone();
    let mut rt = Trace { states: x.trace.states[..r.b].to_vec() };
    stream.flip(r.p);
    let ok = Decoder { scan: x.scan, plan: x.plan, stream }
        .run(&Src::Snap(x.before), &mut base, r.b, x.trace.states[r.b], Some(&mut rt), None, budget)
        .is_ok();
    stream.flip(r.p);
    if !ok {
        return None;
    }
    let mut ranker = Ranker::new(x.frame, x.plan, x.coefs, &base, extra, x.scan.ss == 0);
    let mut work = x.before.clone();
    let mut ends = Vec::with_capacity(found.len());
    for c in &found[1..] {
        stream.flip(c.p);
        let r2 = Decoder { scan: x.scan, plan: x.plan, stream }.run(
            &Src::Snap(x.before),
            &mut work,
            c.b,
            x.trace.states[c.b],
            None,
            Some(Sync { trace: &rt, after: 0, upto: x.plan.len(), full: true, shift: false, memo: None, seen: None, past: 0 }),
            budget,
        );
        stream.flip(c.p);
        match r2 {
            Ok(()) => ends.push(x.plan.len()),
            Err(Stop::Synced(j)) => ends.push(j),
            Err(_) => return None,
        }
    }
    let mut out = vec![0.0];
    let mut again = u64::MAX;
    for (c, &upto) in found[1..].iter().zip(&ends) {
        stream.flip(c.p);
        let _ = Decoder { scan: x.scan, plan: x.plan, stream }.run(
            &Src::Snap(x.before),
            &mut work,
            c.b,
            x.trace.states[c.b],
            None,
            Some(Sync { trace: &rt, after: 0, upto: x.plan.len(), full: true, shift: false, memo: None, seen: None, past: 0 }),
            &mut again,
        );
        stream.flip(c.p);
        out.push(ranker.delta(&work, c.b, upto, c.b.min(r.b)));
    }
    Some(out)
}

fn slipped(found: &mut [Survivor], scan: &Scan, plan: &Plan, stream: &Stream, before: &Coefs, extra: &Coefs, frame: &Frame) -> Option<Vec<f64>> {
    let n = plan.len();
    let (_, vals, preds) = Decoder { scan, plan, stream }.free_run(true);
    let mut cands: Vec<Shifted> = found.iter_mut().map(|f| f.shifted.take()).collect::<Option<_>>()?;
    let first = cands.iter().find(|c| c.j < n).map_or((0, 0), |c| (c.j, c.q));
    let delta = first.0 as isize - first.1 as isize;
    for c in &mut cands {
        if c.q == usize::MAX {
            c.q = (c.j as isize - delta).max(0) as usize;
        }
    }
    shift::costs(&shift::Input { frame, scan, plan, before, extra, vals: &vals, preds: &preds }, delta, &cands)
}

fn candidates(data: &[u8], a: &mut Analysis, log: &mut Vec<String>) -> Option<Found> {
    let fault = a.fault.as_mut()?;
    let k = fault.k;
    let mut out = Found { ranked: Vec::new(), deltas: Vec::new(), excluded: None, other: Vec::new(), early: None, skipped: false };
    let mut slow = Vec::new();
    let mut budget = BUDGET;
    let scans = &a.layout.scans;
    match &mut fault.kind {
        Kind::Data { brk, stream, trace, plan } => {
            let scan = &scans[k];
            let iv = stream
                .segs
                .iter()
                .position(|s| (s.0 as usize) <= brk.pos && brk.pos <= s.1 as usize)
                .unwrap_or(stream.segs.len() - 1);
            let (lo, hi_seg) = (stream.segs[iv].0 as usize, stream.segs[iv].1 as usize);
            let hi = (brk.pos + 40).min(hi_seg);
            let mut work = fault.before.clone();
            let upto = brk.block.min(trace.states.len().saturating_sub(1));
            let mut found: Vec<Survivor> = Vec::new();
            let mut tried = 0usize;
            let shift = scan.ah == 0 && stream.segs.len() == 1;
            let (ends, _, _) = if shift { Decoder { scan, plan, stream }.free_run(false) } else { Default::default() };
            let n = plan.len();
            let mut plain = 0usize;
            let raw = Decoder { scan, plan, stream }.raw_bits(&fault.before);
            let mut memo = super::decode::Memo::new();
            let seen = std::cell::RefCell::new(Vec::new());
            let extra = later(data, &a.layout, k, &a.coefs);
            let (mut window, mut thin) = ((lo, hi), 1);
            'again: loop {
            for p in (window.0..window.1).rev() {
                if thin > 1 && (p >> 3) % thin != 0 {
                    continue;
                }
                let o = stream.raw[p >> 3] as usize;
                let bit = (p & 7) as u8;
                if near_marker(data, o, bit) || (p < brk.pos && (raw[p >> 6] >> (p & 63)) & 1 == 1) {
                    continue;
                }
                let b = trace.states[..=upto].partition_point(|s| s.pos as usize <= p);
                if b == 0 {
                    continue;
                }
                let b = b - 1;
                tried += 1;
                stream.flip(p);
                let dec = Decoder { scan, plan, stream };
                seen.borrow_mut().clear();
                let sync = Sync { trace, after: 0, upto, full: false, shift, memo: (!shift).then_some(&memo), seen: (!shift).then_some(&seen), past: p as u32 };
                let r = dec.run(&Src::Snap(&fault.before), &mut work, b, trace.states[b], None, Some(sync), &mut budget);
                stream.flip(p);
                if !shift {
                    let verdict = match &r {
                        Ok(()) | Err(Stop::Known(true)) => Some(true),
                        Err(Stop::Broke(_)) | Err(Stop::Synced(_)) | Err(Stop::Known(false)) => Some(false),
                        _ => None,
                    };
                    if let Some(v) = verdict {
                        for key in seen.borrow().iter() {
                            memo.insert(*key, v);
                        }
                    }
                }
                let r = match r {
                    Err(Stop::Known(true)) => Ok(()),
                    other => other,
                };
                let good = match r {
                    Ok(()) if shift => {
                        plain += 1;
                        if plain > PLAIN {
                            out.skipped = true;
                            if scan.ss == 0 && plan.bpm > 1 {
                                break;
                            }
                            continue;
                        }
                        let local = (b..n)
                            .map(|i| {
                                let at = plan.at[i] as usize * 64;
                                let c = plan.comp[i] as usize;
                                let mut blk = [0i16; 64];
                                blk.copy_from_slice(&work[c][at..at + 64]);
                                blk
                            })
                            .collect();
                        Some(Some(Shifted { b, j: n, q: usize::MAX, pred: [0; 4], local }))
                    }
                    Ok(()) => Some(None),
                    Err(Stop::Shifted(j, q, pred)) if q + n >= j && ends.contains(&(q + n - j)) => {
                        let local = (b..j)
                            .map(|i| {
                                let at = plan.at[i] as usize * 64;
                                let c = plan.comp[i] as usize;
                                let mut blk = [0i16; 64];
                                blk.copy_from_slice(&work[c][at..at + 64]);
                                blk
                            })
                            .collect();
                        Some(Some(Shifted { b, j, q, pred, local }))
                    }
                    Err(Stop::Spent) => {
                        log.push(format!("scan {}: search budget spent at bit {p}, byte {o}, {} found", k + 1, found.len()));
                        return None;
                    }
                    Err(_) => None,
                };
                if let Some(shifted) = good {
                    found.push(Survivor { flip: (o, bit), p, b, shifted });
                    if found.len() > SURVIVORS {
                        if shift && thin == 1 && window == (lo, hi) {
                            thin = 16;
                            plain = 0;
                            found.clear();
                            continue 'again;
                        }
                        log.push(format!("scan {}: too many surviving flips", k + 1));
                        return None;
                    }
                }
            }
            if thin == 1 {
                break;
            }
            let costs = if found.len() > 1 { slipped(&mut found, scan, plan, stream, &fault.before, &extra, &a.layout.frame) } else { None };
            let best = costs.and_then(|c| (0..c.len()).min_by(|&x, &y| c[x].total_cmp(&c[y]))).map(|i| found[i].p);
            let Some(best) = best else {
                log.push(format!("scan {}: too many surviving flips", k + 1));
                return None;
            };
            let span = (hi - lo) / 24;
            window = (best.saturating_sub(span).max(lo), (best + span).min(hi));
            log.push(format!("scan {}: looking closely at bits {}..{}", k + 1, window.0, window.1));
            thin = 1;
            plain = 0;
            found.clear();
            }
            log.push(format!(
                "scan {}: {} at bit {} of {} (byte {} of {}..{}), block {}; tried {} data flips in bits {}..{}, {} survive",
                k + 1,
                brk.why.text(),
                brk.pos,
                stream.bits(),
                stream.raw.get(brk.pos >> 3).copied().unwrap_or(scan.end as u32),
                scan.start,
                scan.end,
                brk.block,
                tried,
                lo,
                hi,
                found.len()
            ));
            let slips = if out.skipped && scan.ss == 0 && plan.bpm > 1 {
                let slip = super::slip::Slip { data, frame: &a.layout.frame, scan, plan, states: &trace.states[..=upto], coefs: &a.coefs };
                slip.place(stream, hi, KEEP)
            } else {
                None
            };
            if let Some(list) = slips {
                log.push(format!("scan {}: placed the slip among {} flips", k + 1, list.len()));
                out.skipped = false;
                out.deltas = vec![0.0; list.len()];
                out.ranked = list;
                out.early = super::parents::none();
            } else if found.len() > KEEP {
                let t = super::parents::Target { k, block: brk.block, before: &fault.before, stream: &*stream, plan: &*plan, trace: &*trace };
                let mut eb = EARLIER;
                out.early = super::parents::search(data, &a.layout, &t, &mut eb, log);
                out.skipped |= out.early.is_none();
                let x = Ctx { coefs: &a.coefs, before: &fault.before, scan, plan, trace, frame: &a.layout.frame };
                let all_shifted = found.iter().all(|f| f.shifted.is_some()) && found.iter().any(|f| f.shifted.as_ref().is_some_and(|x| x.j < n));
                let ranked = if all_shifted {
                    slipped(&mut found, scan, plan, stream, &fault.before, &extra, &a.layout.frame)
                } else {
                    let mut own = BUDGET;
                    rank(&x, stream, &found, &extra, &mut own)
                };
                let Some(d) = ranked else {
                    log.push(format!("scan {}: ranking failed", k + 1));
                    return None;
                };
                let mut order: Vec<usize> = (0..found.len()).collect();
                order.sort_by(|&x, &y| d[x].total_cmp(&d[y]));
                let d0 = d[order[0]];
                out.excluded = Some(d[order[KEEP]] - d0);
                for &i in &order[..KEEP] {
                    out.ranked.push(found[i].flip);
                    out.deltas.push(d[i] - d0);
                }
                log.push(format!(
                    "ranked by edges, first left out {:+.1}: {}",
                    d[order[KEEP]] - d0,
                    order[..KEEP]
                        .iter()
                        .map(|&i| format!("{}.{}:{:+.0}", found[i].flip.0, found[i].flip.1, d[i] - d0))
                        .collect::<Vec<_>>()
                        .join(" ")
                ));
            } else {
                out.ranked = found.iter().map(|s| s.flip).collect();
                out.deltas = vec![0.0; found.len()];
            }
            let at = stream.raw.get(brk.pos >> 3).map_or(scan.end, |&r| r as usize);
            let mut near: Vec<usize> = (at.saturating_sub(12)..at + 12).collect();
            near.extend(scan.end.saturating_sub(12)..scan.end + 2);
            near.sort_unstable();
            near.dedup();
            for o in scan.end..(scan.end + 4).min(data.len()) {
                for bit in 0..8 {
                    if !near_marker(data, o, bit) {
                        slow.push((o, bit));
                    }
                }
            }
            for o in near.into_iter().rev() {
                if o < scan.start || o >= data.len() {
                    continue;
                }
                for bit in 0..8 {
                    if near_marker(data, o, bit) {
                        slow.push((o, bit));
                    }
                }
            }
            if k > 0 {
                region_flips(scan.region, scan.start, &mut slow);
            }
        }
        Kind::Header => {
            if k > 0 {
                let s = &scans[k];
                region_flips(s.region, s.start, &mut slow);
            }
        }
        Kind::Structure(at) => {
            let from = scans.last().map_or(a.layout.first, |s| s.end);
            region_flips(from, (*at + 64).min(data.len()), &mut slow);
            if let Some(s) = scans.last() {
                for o in s.end.saturating_sub(12).max(s.start)..s.end {
                    for bit in 0..8 {
                        if near_marker(data, o, bit) {
                            slow.push((o, bit));
                        }
                    }
                }
            }
        }
        Kind::Cut => return None,
    }
    if fault.before.is_empty() {
        fault.before = a.coefs.clone();
    }
    let mut work = fault.before.clone();
    let n = slow.len();
    for f in slow {
        if budget == 0 {
            log.push(format!("scan {}: search budget spent", k + 1));
            return None;
        }
        let d = flipped(data, f);
        if trial(&d, &a.layout, fault, &mut work, &mut budget) {
            out.other.push(f);
        }
    }
    out.other.sort_unstable();
    out.other.dedup();
    log.push(format!("scan {}: tried {} marker and header flips, {} survive", k + 1, n, out.other.len()));
    if out.other.len() > KEEP {
        return None;
    }
    Some(out)
}

fn round(data: &[u8], mut a: Analysis, log: &mut Vec<String>) -> Option<(Flip, Analysis, bool)> {
    let mut sure = true;
    let mut found = candidates(data, &mut a, log)?;
    let fault = a.fault.as_ref()?;
    let reach = a.reach();
    let mut pool = Pool::new();
    let mut fits = true;
    for &f in found.ranked.iter().chain(&found.other) {
        let d = flipped(data, f);
        let Some(next) = evaluate(&d, &a.layout, fault) else {
            continue;
        };
        if next.valid() || next.reach().0 > reach.0 {
            fits &= pool.add(f, next.reach().0, next.coefs);
        }
    }
    if let Kind::Data { brk, stream, trace, plan } = &fault.kind {
        let more = match found.early.take() {
            Some(m) => Some(m),
            None if found.skipped && found.ranked.len() >= KEEP => None,
            None => {
                let mut budget = EARLIER;
                let t = super::parents::Target { k: fault.k, block: brk.block, before: &fault.before, stream, plan, trace };
                super::parents::search(data, &a.layout, &t, &mut budget, log)
            }
        };
        sure &= more.is_some() && !found.skipped;
        fits &= more.is_none_or(|more| more.each(data, |f, next| {
            !(next.valid() || next.reach().0 > fault.k) || pool.add(f, next.reach().0, next.coefs)
        }));
    }
    let n = pool.picks.len();
    log.push(format!("{n} flips let the picture decode furthest"));
    if !fits {
        log.push("the flips that fit differ too much to compare".into());
        return None;
    }
    if n == 0 {
        log.push("no flip lets the damaged scan decode".into());
        return None;
    }
    let winner = if n == 1 {
        0
    } else {
        let all: Vec<usize> = (0..n).collect();
        let c = pool.costs(&a.layout.frame, &all);
        let mut order = all;
        order.sort_by(|&x, &y| c[x].total_cmp(&c[y]));
        let gap = c[order[1]] - c[order[0]];
        let two = pool.costs(&a.layout.frame, &order[..2]);
        let (lw, lv) = (two[0], two[1]);
        log.push(format!("local {lw:.1} {lv:.1} ratio {:.3}", (lv - lw) / lw.max(1.0)));
        if (lv - lw) / lw.max(1.0) < RATIO {
            log.push(format!("{n} flips survive and no clear winner"));
            sure = false;
        }
        log.push(format!(
            "final edges gap {gap:.1}: {}",
            order.iter().map(|&i| format!("{}.{}:{:+.0}", pool.picks[i].flip.0, pool.picks[i].flip.1, c[i] - c[order[0]])).collect::<Vec<_>>().join(" ")
        ));
        sure &= gap > GAP;
        order[0]
    };
    let f = pool.picks[winner].flip;
    if let Some(left) = found.excluded {
        let own = found.ranked.iter().position(|&x| x == f).map_or(0.0, |i| found.deltas[i]);
        log.push(format!("stage gap {:.1}", left - own));
        if left - own <= GAP {
            log.push(format!("flip byte {} bit {} is not clearly better than the flips left out", f.0, f.1));
            sure = false;
        }
    }
    log.push(format!("flip byte {} bit {} chosen from {n}", f.0, f.1));
    drop(pool);
    Some((f, analyze(&flipped(data, f))?, sure))
}

pub fn hidden(data: &[u8], a: Analysis) -> Option<Vec<u8>> {
    let scan = a.layout.scans.iter().find(|s| s.ss == 0 && s.ah == 0)?;
    let mut stream = Stream::new(data, scan);
    if stream.segs.len() != 1 {
        return None;
    }
    let frame = &a.layout.frame;
    let plan = Plan::new(frame, scan);
    let mut trace = Trace::default();
    let mut work = super::decode::blank(frame);
    let st = State { pos: stream.segs[0].0, ..Default::default() };
    let mut budget = u64::MAX;
    Decoder { scan, plan: &plan, stream: &stream }.run(&Src::Work, &mut work, 0, st, Some(&mut trace), None, &mut budget).ok()?;
    let slip = super::slip::Slip { data, frame, scan, plan: &plan, states: &trace.states, coefs: &a.coefs };
    let flips = slip.hidden(&mut stream, KEEP);
    if flips.is_empty() {
        return None;
    }
    let mut pool = Pool::new();
    pool.add((0, 0), 1, a.coefs.clone());
    for f in flips {
        if let Some(next) = analyze(&flipped(data, f)).filter(|n| n.valid()) {
            if !pool.add(f, 1, next.coefs) {
                return None;
            }
        }
    }
    let (ratio, best) = (1..pool.picks.len())
        .map(|i| {
            let (old, new) = pool.borders(frame, i);
            (new / old.max(1.), i)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))?;
    (ratio < SEAM).then(|| flipped(data, pool.picks[best].flip))
}

pub fn exact(data: &[u8], mut a: Analysis, log: &mut Vec<String>) -> Option<(Vec<u8>, Vec<Flip>, bool)> {
    let mut sure = true;
    let mut cur = data.to_vec();
    let mut flips = Vec::new();
    for _ in 0..ROUNDS {
        if a.valid() {
            break;
        }
        let (f, next, clear) = round(&cur, a, log)?;
        sure &= clear;
        cur[f.0] ^= 0x80 >> f.1;
        flips.push(f);
        a = next;
    }
    (a.valid() && !flips.is_empty()).then_some((cur, flips, sure))
}
