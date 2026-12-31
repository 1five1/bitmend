use super::{normal::log_probability, surface_fit::Prediction};
use crate::jpeg::{
    byte_repair,
    detect::bit_length,
    scan::{decode_span, Block, Kind, Rec, SyncRef, Words, ZIGZAG},
    Repairer,
};
use std::collections::HashMap;

type Gains = [f64; 2];
type Flip = (usize, u8);
const MAX_BITS: usize = 32768;
const MAX_BLOCKS: usize = 256;

#[derive(Clone, Copy, Debug)]
pub(super) struct Reading {
    pub offset: usize,
    pub bit: u8,
    pub g: usize,
    pub k: usize,
    pub value: i64,
    pub changes: usize,
    pub amplitude: bool,
    pub gain: f64,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Ranking {
    pub best: Reading,
    pub next: Reading,
}

#[derive(Default)]
struct Leaders {
    best: Option<Reading>,
    next: Option<Reading>,
}

impl Leaders {
    fn add(&mut self, r: Reading) {
        if self.best.is_none_or(|b| r.gain > b.gain) {
            self.next = self.best.replace(r);
        } else if self.next.is_none_or(|b| r.gain > b.gain) {
            self.next = Some(r);
        }
    }

    fn finish(self, prior: Option<Flip>) -> Option<Ranking> {
        let best = self.best?;
        if prior.is_some_and(|(at, _)| at == best.offset) {
            return None;
        }
        Some(Ranking {
            best,
            next: self.next?,
        })
    }
}

struct Stream<'a> {
    source: &'a [u32],
    at: usize,
    head: u32,
    shift: i64,
}

impl<'a> Stream<'a> {
    fn new(source: &'a [u32], at: usize, byte: u8, shift: i64) -> Self {
        let tail = match shift {
            1 => source[at + 1] >> 16,
            -1 => source[at + 2] >> 8,
            _ => source[at + 1] >> 8,
        };
        Self {
            source,
            at,
            head: (u32::from(byte) << 24) | tail,
            shift,
        }
    }
}

impl Words for Stream<'_> {
    #[inline(always)]
    fn word(&self, j: usize) -> u32 {
        if j > self.at {
            if self.shift == 1 && j == self.at + 1 {
                return self.source[j] >> 8;
            }
            return self.source[(j as i64 - self.shift) as usize];
        }
        let gap = self.at - j;
        if gap >= 4 {
            return self.source[j];
        }
        let bits = 8 * gap;
        (self.source[j] & !(u32::MAX >> bits)) | (self.head >> bits)
    }
}

struct Scores<'a> {
    blocks: Vec<Block>,
    q: &'a Block,
    models: [&'a [Prediction]; 2],
    base: Vec<Gains>,
    tails: HashMap<i64, Vec<Gains>>,
    work: usize,
}

fn add(a: &mut Gains, b: Gains) {
    for i in 0..2 {
        a[i] += b[i];
    }
}

impl Scores<'_> {
    fn mass(&self, g: usize, k: usize, value: i64) -> Option<Gains> {
        let score = self.models.map(|model| {
            let p = &model[g * 64 + k];
            log_probability(value as f64, f64::from(self.q[k]), p.mean, p.sd)
        });
        score.iter().all(|v| v.is_finite()).then_some(score)
    }

    fn gain(&mut self, g: usize, k: usize, value: i64) -> Option<Gains> {
        self.work = self.work.checked_sub(1)?;
        let old = self.base[g * 64 + k];
        let new = self.mass(g, k, value)?;
        Some([new[0] - old[0], new[1] - old[1]])
    }

    fn suffix(&mut self, first: usize, delta: i64) -> Option<Gains> {
        let n = self.blocks.len();
        let length = n.checked_sub(first)?;
        if length == 0 || delta == 0 {
            return Some([0.; 2]);
        }
        if let Some(v) = self.tails.get(&delta).and_then(|t| t.get(length - 1)) {
            return Some(*v);
        }
        let cache = self.tails.len() < 64 || self.tails.contains_key(&delta);
        let mut tail = self.tails.remove(&delta).unwrap_or_default();
        let mut gain = tail.last().copied().unwrap_or([0.; 2]);
        for g in (first..n - tail.len()).rev() {
            let value = self.blocks[g][0] as i64 + delta;
            add(&mut gain, self.gain(g, 0, value)?);
            if cache {
                tail.push(gain);
            }
        }
        if cache {
            self.tails.insert(delta, tail);
        }
        Some(gain)
    }
}

struct Scan<'a> {
    r: &'a Repairer,
    scores: Scores<'a>,
    rec: Rec,
    remaining: usize,
    leaders: [Leaders; 2],
}

impl Scan<'_> {
    fn offer(&mut self, reading: Reading, gain: Gains) -> Option<()> {
        for (rank, value) in self.leaders.iter_mut().zip(gain) {
            if !value.is_finite() {
                return None;
            }
            rank.add(Reading {
                gain: value,
                ..reading
            });
        }
        Some(())
    }

    fn decode(&mut self, mut reading: Reading, p: usize, byte: u8, shift: i64) -> Option<()> {
        let r = self.r;
        let g = reading.g;
        let n = r.d.n;
        let data = Stream::new(&r.d.w, p / 8, byte, shift);
        let end = 8 * (r.d.buf.len() as i64 + shift);
        let after = 8 * ((p / 8) as i64 + 1 + shift.max(0));
        let sync = SyncRef {
            map: &r.d.sync,
            from: if shift == 0 { p as i64 } else { after - 1 },
            shift_thr: after,
            shift_bits: 8 * shift,
        };
        let rec = &mut self.rec;
        rec.rd.clear();
        rec.ra.clear();
        rec.rp.clear();
        let mut preds = [if g == 0 { 0 } else { r.d.dc[g - 1] }];
        let mut stop = decode_span(
            &data,
            r.d.blk_pos[g],
            g as i64,
            0,
            &mut preds,
            n as i64,
            n as i64,
            end,
            &r.sh.ctx,
            rec,
            0,
            Some(&sync),
            n as i64,
            None,
        );
        if matches!(stop.kind, Kind::Sync { mr } if mr != stop.m) {
            stop = decode_span(
                &data, stop.pos, stop.m, 0, &mut preds, n as i64, n as i64, end, &r.sh.ctx, rec, 0,
                None, n as i64, None,
            );
        }
        self.remaining = self
            .remaining
            .checked_sub(1 + rec.ra.len() + 8 * rec.rd.len())?;
        let tail = match stop.kind {
            Kind::Err(_) => return Some(()),
            Kind::Limit => return None,
            Kind::End => {
                let left = end - stop.pos;
                if !(0..8).contains(&left) {
                    return Some(());
                }
                let mask = (1u32 << left) - 1;
                if left != 0 && (data.word((stop.pos / 8) as usize) >> 24) & mask != mask {
                    return Some(());
                }
                0
            }
            Kind::Sync { mr } => {
                if mr != stop.m || stop.m <= g as i64 {
                    return None;
                }
                preds[0] - r.d.dc[stop.m as usize - 1]
            }
        };
        let finish = usize::try_from(stop.m).ok()?;
        if g + rec.rd.len() != finish || finish > n {
            return None;
        }
        let mut gain = [0.; 2];
        let mut ac = rec.ra.iter().copied().peekable();
        for (i, &dc) in rec.rd.iter().enumerate() {
            let pos = g + i;
            let mut block = [0i64; 64];
            block[0] = dc;
            while let Some(v) = ac.next_if(|&v| (v >> 17) as usize == pos) {
                block[ZIGZAG[((v >> 11) & 63) as usize]] = (v & 2047) - 1024;
            }
            for (k, &value) in block.iter().enumerate() {
                if value == self.scores.blocks[pos][k] as i64 {
                    continue;
                }
                if reading.changes == 0 {
                    reading.g = pos;
                    reading.k = k;
                    reading.value = value;
                }
                reading.changes += 1;
                add(&mut gain, self.scores.gain(pos, k, value)?);
            }
        }
        if ac.next().is_some() {
            return None;
        }
        if tail != 0 {
            if reading.changes == 0 {
                reading.g = finish;
                reading.k = 0;
                reading.value = r.d.dc[finish] + tail;
            }
            reading.changes += n - finish;
            add(&mut gain, self.scores.suffix(finish, tail)?);
        }
        self.offer(reading, gain)
    }

    fn token(&mut self, g: usize, k: usize, begin: usize, end: usize, width: usize) -> Option<()> {
        let r = self.r;
        let split = end.checked_sub(width)?;
        if begin >= end || begin > split || width > 11 || end > 8 * r.d.buf.len() {
            return None;
        }
        for p in begin..end {
            let at = r.d.start + *r.raw_index().get(p / 8)?;
            let bit = (p % 8) as u8;
            let old = r.data[at];
            let new = old ^ (128 >> bit);
            if new == 255 && r.data.get(at + 1) != Some(&0) {
                continue;
            }
            let shift = i64::from(old == 255) - i64::from(new == 255);
            let fast = p >= split && shift == 0;
            let mut reading = Reading {
                offset: at,
                bit,
                g,
                k,
                value: 0,
                changes: 0,
                amplitude: fast,
                gain: 0.,
            };
            if !fast {
                self.decode(reading, p, new, shift)?;
                continue;
            }
            let weight = 1i64 << (end - p - 1);
            let delta = if p == split {
                3 * weight - 1
            } else {
                weight
            };
            let delta = if new & (128 >> bit) != 0 {
                delta
            } else {
                -delta
            };
            reading.value = self.scores.blocks[g][k] as i64 + delta;
            let gain = if k == 0 {
                reading.changes = r.d.n - g;
                self.scores.suffix(g, delta)?
            } else {
                reading.changes = 1;
                self.scores.gain(g, k, reading.value)?
            };
            self.offer(reading, gain)?;
        }
        Some(())
    }

    fn walk(&mut self) -> Option<()> {
        let r = self.r;
        for g in 0..r.d.n {
            let start = usize::try_from(r.d.blk_pos[g]).ok()?;
            let (mut pos, width) = r.dc_amplitude(g);
            self.token(g, 0, start, pos, width)?;
            let end = usize::try_from(r.ac_block_stop(g)).ok()?;
            let mut k = 1;
            while k < 64 && pos < end {
                let peek = (r.d.w[pos / 8] >> (16 - pos % 8)) & 65535;
                let e = r.sh.ctx.acl[0][peek as usize];
                if !e.some() {
                    return None;
                }
                let stop = pos + usize::from(e.n) + usize::from(e.t);
                let width = if e.t == 0 {
                    bit_length(i64::from(e.val)) as usize
                } else {
                    usize::from(e.t)
                };
                let index = if e.run < 0 { 0 } else { k + e.run as usize };
                self.token(g, *ZIGZAG.get(index)?, pos, stop, width)?;
                pos = stop;
                if e.run < 0 {
                    break;
                }
                k = index + 1;
            }
            if pos != end {
                return None;
            }
        }
        Some(())
    }
}

pub(super) fn rank(
    r: &Repairer,
    predictions: [&[Prediction]; 2],
    prior: Option<Flip>,
    tries: &mut i64,
) -> Option<[Ranking; 2]> {
    let d = &r.d;
    if r.ns != 1
        || r.geo().ncomp != 1
        || d.hdr().ri != 0
        || d.iv.len() != 1
        || !byte_repair::complete(r)
        || !(1..=MAX_BLOCKS).contains(&d.n)
        || d.buf.is_empty()
        || !d.bogus.is_empty()
        || predictions.iter().any(|v| v.len() != 64 * d.n)
        || r.qt[0].iter().any(|v| !(1.0..=255.).contains(v))
    {
        return None;
    }
    let bits = d.eoi?.checked_sub(d.start)?.checked_mul(8)?;
    if bits > MAX_BITS || tries.checked_add(bits as i64)? > r.max_tries {
        return None;
    }
    *tries += bits as i64;
    let mut scores = Scores {
        blocks: d.coef_array(),
        q: &r.qt[0],
        models: predictions,
        base: Vec::with_capacity(64 * d.n),
        tails: HashMap::new(),
        work: 1 << 19,
    };
    for g in 0..d.n {
        for k in 0..64 {
            let lp = scores.mass(g, k, scores.blocks[g][k] as i64)?;
            scores.base.push(lp);
        }
    }
    let mut scan = Scan {
        r,
        scores,
        rec: Rec::default(),
        remaining: 1 << 22,
        leaders: Default::default(),
    };
    scan.walk()?;
    let [a, b] = scan.leaders;
    Some([a.finish(prior)?, b.finish(prior)?])
}
