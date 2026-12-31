use super::{
    byte_evidence, byte_markers, byte_restarts, byte_scan, repair::Repairer, scan::parse_headers,
};
use crate::byte_repair::{Edit, Outcome};
use std::collections::HashSet;

const MAX_BYTES: usize = 16 << 20;
const MAX_BLOCKS: usize = 512 * 1024;
const MAX_CANDIDATES: usize = 4096;
const TOTAL_BLOCKS: usize = 2_000_000;
const TOTAL_BYTES: usize = 128 << 20;
const LIMIT: &str = "JPEG byte-search limit reached";
const AMBIGUOUS: &str = "several plausible JPEG repairs";

pub(super) fn decode(data: &[u8]) -> Result<Option<Repairer>, ()> {
    if !data.starts_with(&[255, 216]) {
        return Ok(None);
    }
    let Ok(end) = byte_markers::walk(&data[2..]) else {
        return Ok(None);
    };
    let Ok(hdr) = parse_headers(data) else {
        return Ok(None);
    };
    if end + 2 != hdr.scan_start
        || !(1..=4).contains(&hdr.comps.len())
        || hdr.scan.len() != hdr.comps.len()
    {
        return Ok(None);
    }
    let mut h = 1;
    let mut v = 1;
    let mut slots = 0;
    for (i, c) in hdr.comps.iter().enumerate() {
        if !(1..=4).contains(&c.h)
            || !(1..=4).contains(&c.v)
            || hdr.comps[..i].iter().any(|b| b.id == c.id)
            || hdr.scan.iter().filter(|s| s.id == c.id).count() != 1
        {
            return Ok(None);
        }
        h = h.max(c.h);
        v = v.max(c.v);
        slots += c.h * c.v;
    }
    if slots > 10 {
        return Ok(None);
    }
    if hdr.comps.len() == 1 {
        h = 1;
        v = 1;
        slots = 1;
    }
    let blocks = hdr.x.div_ceil(8 * h) * hdr.y.div_ceil(8 * v) * slots;
    if blocks > MAX_BLOCKS {
        return Err(());
    }
    let Ok(sh) = super::scan::Shared::from_header(hdr) else {
        return Ok(None);
    };
    Ok(Some(Repairer::from_shared(data.to_vec(), sh, false)))
}

pub(super) fn complete(r: &Repairer) -> bool {
    r.d.valid && r.d.eoi == r.data.len().checked_sub(2)
}

#[derive(Default)]
struct Ranking {
    first: Option<(f64, Edit)>,
    runner: Option<f64>,
}
impl Ranking {
    fn add(&mut self, cost: f64, edit: Edit) {
        if self.first.as_ref().is_none_or(|(v, _)| cost < *v) {
            self.runner = self.first.replace((cost, edit)).map(|x| x.0);
        } else if self.runner.is_none_or(|v| cost < v) {
            self.runner = Some(cost);
        }
    }
    fn result(self) -> Outcome {
        let Some((score, pick)) = self.first else {
            return Outcome::skip("no physically plausible single-byte repair");
        };
        match self.runner {
            None => Outcome::corrected(pick, "one JPEG repair passes scan and sample checks"),
            Some(runner) if runner - score >= byte_evidence::MIN_MARGIN => Outcome::corrected(
                pick,
                "JPEG scan and sample checks pass with a clear edge and texture preference",
            ),
            _ => Outcome::skip(AMBIGUOUS),
        }
    }
}

pub(super) struct Interval {
    pub(super) offset: usize,
    pub(super) end: usize,
    pub(super) mcu: usize,
    pub(super) count: usize,
}

impl Interval {
    fn broken(r: &Repairer) -> Option<Self> {
        let d = &r.d;
        if d.iv.len() != d.intervals.len() || d.eoi != r.data.len().checked_sub(2) {
            return None;
        }
        let mut bad = d.iv.iter().filter(|iv| !iv.valid);
        let failed = bad.next()?;
        if bad.next().is_some() {
            return None;
        }
        let mut offset = d.start;
        let mut k = 0;
        let mut result = None;
        for (pos, pair) in r.data[d.start..].windows(2).enumerate() {
            if pair[0] != 255 || !(0xd0..=0xd7).contains(&pair[1]) {
                continue;
            }
            if pair[1] != 0xd0 + (k % 8) as u8 {
                return None;
            }
            let end = d.start + pos;
            if k == failed.k {
                result = Some((offset, end));
            }
            offset = end + 2;
            k += 1;
        }
        if k + 1 != d.iv.len() {
            return None;
        }
        let (offset, end) = result.unwrap_or((offset, d.eoi?));
        Some(Self {
            offset,
            end,
            mcu: failed.m0 as usize,
            count: (failed.m1 - failed.m0) as usize,
        })
    }

    pub(super) fn decode_interval(
        &self,
        r: &Repairer,
        edit: &Edit,
    ) -> Option<(Vec<i64>, Vec<super::scan::Block>)> {
        let mut decoder = PatchDecoder::default();
        decoder.decode(self, r, edit)?;
        Some((decoder.record.rd, decoder.pixels))
    }
}

use super::scan::{Block, Rec};

#[derive(Default)]
struct PatchDecoder {
    raw: Vec<u8>,
    words: Vec<u32>,
    record: Rec,
    coefficients: Vec<Block>,
    previous: Vec<Block>,
    pixels: Vec<Block>,
}

impl PatchDecoder {
    fn decode(&mut self, iv: &Interval, r: &Repairer, edit: &Edit) -> Option<()> {
        use super::scan::{decode_span, idct_block, padding_ok, Kind, FAR, ZIGZAG};
        let src = &r.data[iv.offset..iv.end];
        let at = edit.offset.saturating_sub(iv.offset);
        let after = at + edit.remove.len();
        if src.get(at..after)? != edit.remove {
            return None;
        }
        let buf = &mut self.raw;
        buf.clear();
        buf.extend_from_slice(&src[..at]);
        buf.extend_from_slice(&edit.insert);
        buf.extend_from_slice(&src[after..]);
        let mut pos = 0;
        let mut size = 0;
        while pos < buf.len() {
            let v = buf[pos];
            if v == 255 {
                if buf.get(pos + 1) != Some(&0) {
                    return None;
                }
                pos += 1;
            }
            buf[size] = v;
            size += 1;
            pos += 1;
        }
        buf.truncate(size);
        buf.extend([0; 8]);
        self.words.clear();
        self.words.extend(
            buf.windows(4)
                .map(|w| u32::from_be_bytes([w[0], w[1], w[2], w[3]])),
        );
        self.words.resize(size + 224, 0);
        let bits = size as i64 * 8;
        let rec = &mut self.record;
        rec.rp.clear();
        rec.rd.clear();
        rec.ra.clear();
        let end = decode_span(
            &self.words,
            0,
            0,
            0,
            &mut [0; 4],
            iv.count as i64,
            iv.count as i64,
            bits,
            &r.sh.ctx,
            rec,
            0,
            None,
            FAR,
            None,
        );
        if end.kind != Kind::End
            || !padding_ok(buf, end.pos, bits)
            || rec.rd.len() != iv.count * r.ns
        {
            return None;
        }
        let n = rec.rd.len();
        self.coefficients.clear();
        self.coefficients.resize(n, [0.; 64]);
        self.pixels.resize(n, [0.; 64]);
        for &a in &rec.ra {
            self.coefficients[(a >> 17) as usize][ZIGZAG[((a >> 11) & 63) as usize]] =
                ((a & 2047) - 1024) as f32;
        }
        for (j, b) in self.coefficients.iter_mut().enumerate() {
            b[0] = rec.rd[j] as f32;
            if self.previous.get(j) != Some(&*b) {
                self.pixels[j] = idct_block(b, &r.qt[r.geo().slot_comp[j % r.ns]]);
            }
        }
        if n <= 8192 {
            std::mem::swap(&mut self.coefficients, &mut self.previous);
        }
        Some(())
    }
}

pub(super) struct Evaluator<'a> {
    iv: &'a Interval,
    input: &'a Repairer,
    decoder: PatchDecoder,
    costs: byte_evidence::PatchCosts<'a>,
}

impl<'a> Evaluator<'a> {
    pub(super) fn new(iv: &'a Interval, input: &'a Repairer) -> Self {
        Self {
            iv,
            input,
            decoder: PatchDecoder::default(),
            costs: byte_evidence::PatchCosts::new(input, iv.mcu, iv.count * input.ns),
        }
    }
    pub(super) fn cost(&mut self, edit: &Edit) -> Option<f64> {
        self.decoder.decode(self.iv, self.input, edit)?;
        self.costs
            .score(&self.decoder.record.rd, &self.decoder.pixels)
    }
}

fn entropy(
    r: &mut Repairer,
    data: &[u8],
    seen: &mut HashSet<Edit>,
    framing: Option<Edit>,
) -> Outcome {
    let sh = r.sh.clone();
    let interval = Interval::broken(r);
    let (blocks, bytes) = interval.as_ref().map_or((r.pix.len(), data.len()), |iv| {
        (iv.count * r.ns, iv.end - iv.offset + 1)
    });
    let limit = MAX_CANDIDATES
        .min(TOTAL_BLOCKS / blocks)
        .min(TOTAL_BYTES / bytes);
    let mut proposals = Vec::new();
    let done = byte_scan::scan(data, &sh, |at, remove, insert| {
        let Some(edit) = Edit::new(data, at, remove, insert) else {
            return true;
        };
        if seen.insert(edit.clone()) {
            proposals.push(edit);
        }
        proposals.len() <= limit
    });
    if !done {
        return Outcome::skip(LIMIT);
    }
    if let Some(edit) = framing {
        return if proposals.is_empty() {
            Outcome::corrected(edit, "one JPEG framing repair passes strict decoding")
        } else {
            Outcome::skip(AMBIGUOUS)
        };
    }
    let mut rank = Ranking::default();
    if let Some(iv) = &interval {
        let mut evaluator = Evaluator::new(iv, r);
        for edit in proposals {
            if let Some(cost) = evaluator.cost(&edit) {
                rank.add(cost, edit);
            }
        }
    } else {
        for edit in proposals {
            r.load(edit.apply(data));
            if complete(r) {
                if let Some(cost) = byte_evidence::score(r) {
                    rank.add(cost, edit);
                }
            }
        }
    }
    let result = rank.result();
    if let Some(pick) = &result.edit {
        r.load(pick.apply(data));
        if !complete(r) || byte_evidence::score(r).is_none() {
            return Outcome::skip("final JPEG validation failed");
        }
    }
    result
}

pub(crate) fn conflicts(data: &[u8], proposed: &[u8]) -> bool {
    let result = repair(data);
    result.reason == LIMIT || result.edit.is_some_and(|edit| edit.apply(data) != proposed)
}

pub(crate) fn repair(data: &[u8]) -> Outcome {
    if data.len() > MAX_BYTES {
        return Outcome::skip(LIMIT);
    }
    let Ok(mut initial) = decode(data) else {
        return Outcome::skip(LIMIT);
    };
    if let Some(r) = &initial {
        if r.d.valid || byte_restarts::valid_with_fill(data, &r.sh) {
            return Outcome::clean();
        }
    }
    let mut fixed = None;
    let mut seen = HashSet::new();
    let mut stopped = LIMIT;
    let mut framing = |at, remove, insert: &[u8]| {
        let Some(edit) = Edit::new(data, at, remove, insert) else {
            return true;
        };
        if !seen.insert(edit.clone()) {
            return true;
        }
        if seen.len() > 32 {
            return false;
        }
        let Ok(candidate) = decode(&edit.apply(data)) else {
            return false;
        };
        if candidate.as_ref().is_some_and(complete) && fixed.replace(edit).is_some() {
            stopped = AMBIGUOUS;
            return false;
        }
        true
    };
    if !byte_markers::scan(data, &mut framing)
        || initial
            .as_ref()
            .is_some_and(|r| !byte_restarts::scan(data, &r.sh, &mut framing))
    {
        return Outcome::skip(stopped);
    }
    if let Some(r) = &mut initial {
        return entropy(r, data, &mut seen, fixed);
    }
    if let Some(edit) = fixed {
        return Outcome::corrected(edit, "one JPEG framing repair passes strict decoding");
    }
    Outcome::skip("no unique JPEG framing repair")
}
