use super::decode::{blank, levels_advance, Break, Coefs, Decoder, Plan, Src, Stop, Stream, Trace, Why};
use super::layout::{parse, Layout, Tail};

pub enum Kind {
    Data { brk: Break, stream: Stream, trace: Trace, plan: Plan },
    Header,
    Structure(usize),
    Cut,
}

pub struct Fault {
    pub k: usize,
    pub kind: Kind,
    pub before: Coefs,
    pub levels: Vec<[i8; 64]>,
}

pub struct Analysis {
    pub layout: Layout,
    pub coefs: Coefs,
    pub fault: Option<Fault>,
}

impl Analysis {
    pub fn valid(&self) -> bool {
        self.fault.is_none()
    }

    pub fn reach(&self) -> (usize, usize) {
        match &self.fault {
            None => (usize::MAX, usize::MAX),
            Some(f) => match &f.kind {
                Kind::Data { brk, .. } => (f.k, brk.pos),
                _ => (f.k, 0),
            },
        }
    }

    pub fn describe(&self) -> String {
        let Some(f) = &self.fault else {
            return "progressive JPEG decodes strictly".into();
        };
        match &f.kind {
            Kind::Data { brk, plan, .. } => format!(
                "Detected {} in progressive scan {} of {} at block {} of {}",
                brk.why.text(),
                f.k + 1,
                self.layout.scans.len(),
                brk.block + 1,
                plan.len()
            ),
            Kind::Header => format!(
                "Progressive scan {} has an inconsistent header or refinement order",
                f.k + 1
            ),
            Kind::Structure(at) => format!(
                "Expected a JPEG marker at byte offset {at} after progressive scan {}",
                f.k
            ),
            Kind::Cut => format!(
                "Progressive JPEG ends after scan {} without an end marker",
                f.k
            ),
        }
    }
}

pub fn analyze(data: &[u8]) -> Option<Analysis> {
    let layout = parse(data)?;
    let coefs = blank(&layout.frame);
    let levels = vec![[-1i8; 64]; layout.frame.comps.len()];
    Some(resume(data, layout, 0, coefs, levels))
}

pub fn resume(data: &[u8], layout: Layout, k0: usize, mut coefs: Coefs, mut levels: Vec<[i8; 64]>) -> Analysis {
    let mut budget = u64::MAX;
    for k in k0..layout.scans.len() {
        let scan = &layout.scans[k];
        let mut next = levels.clone();
        if !levels_advance(&mut next, scan) {
            return Analysis {
                fault: Some(Fault { k, kind: Kind::Header, before: coefs.clone(), levels }),
                layout,
                coefs,
            };
        }
        let stream = Stream::new(data, scan);
        let plan = Plan::new(&layout.frame, scan);
        let mut before: Coefs = vec![Vec::new(); coefs.len()];
        for &c in &scan.comps {
            before[c] = coefs[c].clone();
        }
        let mut trace = Trace::default();
        let dec = Decoder { scan, plan: &plan, stream: &stream };
        let st = super::decode::State { pos: stream.segs[0].0, ..Default::default() };
        match dec.run(&Src::Work, &mut coefs, 0, st, Some(&mut trace), None, &mut budget) {
            Ok(()) => levels = next,
            Err(stop) => {
                let brk = match stop {
                    Stop::Broke(b) => b,
                    _ => Break { why: Why::Short, pos: 0, block: 0 },
                };
                for (c, v) in before.iter_mut().enumerate() {
                    if v.is_empty() {
                        *v = coefs[c].clone();
                    }
                }
                let kind = if brk.why == Why::Table {
                    Kind::Header
                } else {
                    Kind::Data { brk, stream, trace, plan }
                };
                return Analysis { fault: Some(Fault { k, kind, before, levels }), layout, coefs };
            }
        }
    }
    let k = layout.scans.len();
    let kind = match layout.tail {
        Tail::Eoi(_) => return Analysis { layout, coefs, fault: None },
        Tail::Cut => Kind::Cut,
        Tail::Broken(at) => Kind::Structure(at),
    };
    Analysis { fault: Some(Fault { k, kind, before: Vec::new(), levels }), layout, coefs }
}
