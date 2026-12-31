use super::analysis::{resume, Analysis};
use super::decode::{blank, levels_advance, Coefs, Decoder, Memo, Plan, Src, State, Stop, Stream, Sync, Trace};
use std::cell::RefCell;
use super::layout::{parse, Layout};

const PASSING: usize = if cfg!(target_arch = "wasm32") { 160 } else { 600 };

pub type Flip = (usize, u8);

pub struct Target<'a> {
    pub k: usize,
    pub block: usize,
    pub before: &'a Coefs,
    pub stream: &'a Stream,
    pub plan: &'a Plan,
    pub trace: &'a Trace,
}

struct Rec {
    i: usize,
    full: Option<(Coefs, Vec<[i8; 64]>)>,
    before: Vec<i16>,
    stream: Stream,
    plan: Plan,
    trace: Trace,
}

fn overlaps(a: (usize, usize), b: (usize, usize)) -> bool {
    a.0 <= b.1 && b.0 <= a.1
}

fn record(data: &[u8], layout: &Layout, k: usize, first: usize, parent: &[usize]) -> Option<Vec<Rec>> {
    let c = layout.scans[k].comps[0];
    let mut coefs = blank(&layout.frame);
    let mut levels = vec![[-1i8; 64]; layout.frame.comps.len()];
    let mut out = Vec::new();
    let mut budget = u64::MAX;
    for (i, scan) in layout.scans[..k].iter().enumerate() {
        let lv = levels.clone();
        if !levels_advance(&mut levels, scan) {
            return None;
        }
        let stream = Stream::new(data, scan);
        let plan = Plan::new(&layout.frame, scan);
        let st = State { pos: stream.segs[0].0, ..Default::default() };
        if i >= first && scan.ss > 0 && scan.comps == [c] {
            let full = parent.contains(&i).then(|| (coefs.clone(), lv));
            let before = coefs[c].clone();
            let mut trace = Trace::default();
            Decoder { scan, plan: &plan, stream: &stream }
                .run(&Src::Work, &mut coefs, 0, st, Some(&mut trace), None, &mut budget)
                .ok()?;
            out.push(Rec { i, full, before, stream, plan, trace });
        } else {
            Decoder { scan, plan: &plan, stream: &stream }
                .run(&Src::Work, &mut coefs, 0, st, None, None, &mut budget)
                .ok()?;
        }
    }
    Some(out)
}

fn near_marker(data: &[u8], o: usize, bit: u8) -> bool {
    let x = data[o];
    x == 255 || x ^ (0x80 >> bit) == 255 || (x == 0 && o > 0 && data[o - 1] == 255)
}

fn take(work: &Coefs, c: usize, plan: &Plan, lo: usize, hi: usize) -> Vec<[i16; 64]> {
    (lo..hi)
        .map(|j| {
            let at = plan.at[j] as usize * 64;
            let mut b = [0i16; 64];
            b.copy_from_slice(&work[c][at..at + 64]);
            b
        })
        .collect()
}

pub fn search(data: &[u8], layout: &Layout, t: &Target, budget: &mut u64, log: &mut Vec<String>) -> Option<Early> {
    let k = t.k;
    let sk = &layout.scans[k];
    if sk.ss == 0 || sk.ah == 0 {
        return Some(Early { flips: Vec::new(), starts: Vec::new() });
    }
    let c = sk.comps[0];
    let parent: Vec<usize> = (0..k)
        .filter(|&j| {
            let s = &layout.scans[j];
            s.ss > 0 && s.comps == sk.comps && overlaps((s.ss, s.se), (sk.ss, sk.se))
        })
        .collect();
    let &first = parent.first()?;
    let mut recs = record(data, layout, k, first, &parent)?;
    let mut work = t.before.clone();
    let mut work2 = t.before.clone();
    let mut passing: Vec<(Flip, usize)> = Vec::new();
    let mut tried = 0usize;
    let mut kmemo = Memo::new();
    let kseen = RefCell::new(Vec::new());
    for pi in (0..recs.len()).rev() {
        if recs[pi].full.is_none() {
            continue;
        }
        let (head, tail) = recs.split_at_mut(pi + 1);
        let p = &mut head[pi];
        let scan = &layout.scans[p.i];
        let n = p.plan.len();
        let top = p.trace.states.get(t.block + 1).map_or(p.stream.bits(), |s| s.pos as usize).min(p.stream.bits());
        let Some((pbefore, _)) = &p.full else {
            continue;
        };
        let raw = Decoder { scan: &layout.scans[p.i], plan: &p.plan, stream: &p.stream }.raw_bits(pbefore);
        let mut pmemo = Memo::new();
        let pseen = RefCell::new(Vec::new());
        for bit in (0..top).rev() {
            let o = p.stream.raw[bit >> 3] as usize;
            let bi = (bit & 7) as u8;
            if near_marker(data, o, bi) || (raw[bit >> 6] >> (bit & 63)) & 1 == 1 {
                continue;
            }
            let b = p.trace.states.partition_point(|s| s.pos as usize <= bit);
            if b == 0 {
                continue;
            }
            let b = b - 1;
            if b > t.block {
                continue;
            }
            tried += 1;
            let shift = scan.ah == 0 && p.stream.segs.len() == 1;
            p.stream.flip(bit);
            pseen.borrow_mut().clear();
            let mut r = Decoder { scan, plan: &p.plan, stream: &p.stream }.run(
                &Src::Snap(pbefore),
                &mut work,
                b,
                p.trace.states[b],
                None,
                Some(Sync { trace: &p.trace, after: 0, upto: n - 1, full: false, shift, memo: Some(&pmemo), seen: Some(&pseen), past: bit as u32 }),
                budget,
            );
            let verdict = match &r {
                Ok(()) | Err(Stop::Synced(_)) | Err(Stop::Known(true)) => Some(true),
                Err(Stop::Broke(_)) | Err(Stop::Shifted(..)) | Err(Stop::Known(false)) => Some(false),
                Err(Stop::Spent) => None,
            };
            if let Some(v) = verdict {
                for key in pseen.borrow().iter() {
                    pmemo.insert(*key, v);
                }
            }
            if matches!(r, Err(Stop::Known(true))) {
                r = Decoder { scan, plan: &p.plan, stream: &p.stream }.run(
                    &Src::Snap(pbefore),
                    &mut work,
                    b,
                    p.trace.states[b],
                    None,
                    Some(Sync { trace: &p.trace, after: 0, upto: n - 1, full: false, shift, memo: None, seen: None, past: 0 }),
                    budget,
                );
            }
            p.stream.flip(bit);
            let upto = match r {
                Ok(()) => n,
                Err(Stop::Synced(s)) => s,
                Err(Stop::Spent) => {
                    log.push(format!("earlier scans: budget spent after {tried} flips"));
                    return None;
                }
                Err(_) => continue,
            };
            let mut cur = take(&work, c, &p.plan, b, upto);
            let mut mask = [false; 64];
            for m in &mut mask[scan.ss..=scan.se] {
                *m = true;
            }
            let mut ok = true;
            for ch in tail.iter() {
                let s = &layout.scans[ch.i];
                if s.ah == 0 || !(s.ss..=s.se).any(|q| mask[q]) {
                    continue;
                }
                let src = Src::Overlay { base: &ch.before, cur: &cur, lo: b, mask: &mask };
                let sync = Sync { trace: &ch.trace, after: b + cur.len() - 1, upto: ch.plan.len(), full: false, shift: false, memo: None, seen: None, past: 0 };
                let st = ch.trace.states[b];
                let r = Decoder { scan: s, plan: &ch.plan, stream: &ch.stream }.run(&src, &mut work2, b, st, None, Some(sync), budget);
                let hi = match r {
                    Ok(()) => ch.plan.len(),
                    Err(Stop::Synced(h)) => h,
                    Err(_) => {
                        ok = false;
                        break;
                    }
                };
                let mut next = Vec::with_capacity(hi - b);
                for jj in b..hi {
                    let at = ch.plan.at[jj] as usize * 64;
                    let mut blk = [0i16; 64];
                    blk.copy_from_slice(&ch.before[at..at + 64]);
                    if let Some(v) = cur.get(jj - b) {
                        for q in 0..64 {
                            if mask[q] {
                                blk[q] = v[q];
                            }
                        }
                    }
                    blk[s.ss..=s.se].copy_from_slice(&work2[c][at + s.ss..at + s.se + 1]);
                    next.push(blk);
                }
                cur = next;
                for m in &mut mask[s.ss..=s.se] {
                    *m = true;
                }
            }
            if !ok || b >= t.trace.states.len() {
                continue;
            }
            let base = &t.before[c];
            let src = Src::Overlay { base, cur: &cur, lo: b, mask: &mask };
            kseen.borrow_mut().clear();
            let sync = Sync { trace: t.trace, after: b + cur.len() - 1, upto: t.block, full: false, shift: false, memo: Some(&kmemo), seen: Some(&kseen), past: 0 };
            let r = Decoder { scan: sk, plan: t.plan, stream: t.stream }.run(&src, &mut work2, b, t.trace.states[b], None, Some(sync), budget);
            let pass = matches!(r, Ok(()) | Err(Stop::Known(true)));
            if !matches!(r, Err(Stop::Spent)) {
                for key in kseen.borrow().iter() {
                    kmemo.insert(*key, pass);
                }
            }
            if pass {
                passing.push(((o, bi), p.i));
                if passing.len() > PASSING {
                    log.push(format!("earlier scans: more than {PASSING} flips let scan {} decode", k + 1));
                    return None;
                }
            }
        }
    }
    log.push(format!(
        "earlier scans {:?}: tried {tried} flips, {} let scan {} decode",
        parent.iter().map(|j| j + 1).collect::<Vec<_>>(),
        passing.len(),
        k + 1
    ));
    let starts = recs.into_iter().filter_map(|r| r.full.map(|(before, levels)| (r.i, before, levels))).collect();
    Some(Early { flips: passing, starts })
}

pub fn none() -> Option<Early> {
    Some(Early { flips: Vec::new(), starts: Vec::new() })
}

pub struct Early {
    flips: Vec<((usize, u8), usize)>,
    starts: Vec<(usize, Coefs, Vec<[i8; 64]>)>,
}

impl Early {
    pub fn each(&self, data: &[u8], mut take: impl FnMut((usize, u8), Analysis) -> bool) -> bool {
        let mut d = data.to_vec();
        self.flips.iter().all(|&(f, i)| {
            let Some((_, before, levels)) = self.starts.iter().find(|s| s.0 == i) else {
                return true;
            };
            d[f.0] ^= 0x80 >> f.1;
            let done = parse(&d).map(|l| resume(&d, l, i, before.clone(), levels.clone()));
            d[f.0] ^= 0x80 >> f.1;
            done.is_none_or(|a| take(f, a))
        })
    }
}
