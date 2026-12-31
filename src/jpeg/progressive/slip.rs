use super::decode::{Coefs, Decoder, Plan, State, Stream};
use super::layout::{Frame, Scan};
use super::search::{near_marker, Flip};
use std::collections::HashMap;

const FIRST: usize = 4000;

pub struct Slip<'a> {
    pub data: &'a [u8],
    pub frame: &'a Frame,
    pub scan: &'a Scan,
    pub plan: &'a Plan,
    pub states: &'a [State],
    pub coefs: &'a Coefs,
}

struct Tail {
    first: usize,
    vals: Vec<i32>,
    preds: Vec<[i32; 4]>,
    at: HashMap<u32, usize>,
}

struct Step {
    vals: Vec<i32>,
    end: State,
    block: usize,
    met: bool,
}

impl Slip<'_> {
    fn go(&self, stream: &Stream, b: usize, past: usize, tail: Option<&Tail>, most: usize, mut each: impl FnMut(&State)) -> Option<Step> {
        let dec = Decoder { scan: self.scan, plan: self.plan, stream };
        let n = self.plan.len();
        let end = stream.segs[0].1;
        let mut st = self.states[b];
        let mut vals = Vec::new();
        let mut blk = [0i16; 64];
        for j in b..n {
            if j > b && st.pos as usize > past {
                if let Some(t) = tail {
                    if t.at.get(&st.pos) == Some(&j) {
                        return Some(Step { vals, end: st, block: j, met: true });
                    }
                }
            }
            if vals.len() >= most {
                return None;
            }
            each(&st);
            dec.block(&mut blk, self.plan.slot[j] as usize, &mut st, end).ok()?;
            vals.push(blk[0] as i32);
        }
        dec.padded(st.pos, end).ok()?;
        Some(Step { vals, end: st, block: n, met: false })
    }

    fn block_of(&self, p: usize) -> Option<usize> {
        self.states.partition_point(|s| s.pos as usize <= p).checked_sub(1)
    }

    fn tail(&self, stream: &mut Stream, lo: usize, hi: usize) -> Option<Tail> {
        for p in (lo..hi).take(FIRST * 8) {
            let b = self.block_of(p)?;
            if near_marker(self.data, stream.raw[p >> 3] as usize, (p & 7) as u8) {
                continue;
            }
            stream.flip(p);
            let mut at = HashMap::new();
            let mut preds = Vec::new();
            let step = self.go(stream, b, p, None, usize::MAX, |s| {
                if s.pos as usize > p {
                    at.insert(s.pos, b + preds.len());
                }
                preds.push(s.pred);
            });
            stream.flip(p);
            if let Some(s) = step {
                return Some(Tail { first: b, vals: s.vals, preds, at });
            }
        }
        None
    }

    pub fn hidden(&self, stream: &mut Stream, keep: usize) -> Vec<Flip> {
        let n = self.plan.len();
        let mut at = HashMap::with_capacity(n);
        self.states.iter().enumerate().for_each(|(j, s)| {
            at.insert(s.pos, j);
        });
        let same = Tail { first: 0, vals: Vec::new(), preds: self.states.iter().map(|s| s.pred).collect(), at };
        let mut index: Vec<Vec<u32>> = self.frame.comps.iter().map(|c| vec![u32::MAX; c.stride * c.rows]).collect();
        for j in 0..n {
            index[self.plan.comp[j] as usize][self.plan.at[j] as usize] = j as u32;
        }
        let row = self.frame.mcux * self.plan.bpm;
        let mut found: Vec<(f64, Flip)> = Vec::new();
        for p in stream.segs[0].0 as usize..stream.segs[0].1 as usize {
            let (o, bit) = (stream.raw[p >> 3] as usize, (p & 7) as u8);
            let Some(b) = self.block_of(p).filter(|_| !near_marker(self.data, o, bit)) else { continue };
            stream.flip(p);
            let step = self.go(stream, b, p, Some(&same), 80, |_| ());
            stream.flip(p);
            let Some(step) = step.filter(|s| s.met) else { continue };
            let shift: [i32; 4] = std::array::from_fn(|s| (step.end.pred[s] - same.preds[step.block][s]) << self.scan.al);
            let value = |j: usize| self.coefs[self.plan.comp[j] as usize][self.plan.at[j] as usize * 64] as i64;
            let (mut jump, mut fresh) = (0i64, 0i64);
            for j in b..(step.block + self.plan.bpm).min(n) {
                let (c, at) = (self.plan.comp[j] as usize, self.plan.at[j] as usize);
                if at % self.frame.comps[c].stride == 0 {
                    continue;
                }
                let side = index[c][at - 1] as usize;
                if side < b {
                    let now = if j < step.block { step.vals[j - b] as i64 } else { value(j) + shift[self.plan.slot[j] as usize] as i64 };
                    jump += (value(j) - value(side)).abs();
                    fresh += (now - value(side)).abs();
                }
            }
            if fresh > jump * 13 / 10 + 4 {
                continue;
            }
            let (mut all, mut both, mut least, mut moved) = ([0i64; 2], [0usize; 2], 0, 0);
            for (slot, &c) in self.scan.comps.iter().enumerate() {
                let (move_, q) = (shift[slot], self.frame.qt.get(c).map_or(1, |q| q[0]) as i32);
                if (move_ * q).abs() < 40 {
                    continue;
                }
                let comp = &self.frame.comps[c];
                let (mut old, mut new, mut sides) = (0i64, 0i64, [0usize; 2]);
                let from = step.block;
                for j in from..(from + 2 * row).min(n) {
                    if self.plan.comp[j] as usize != c {
                        continue;
                    }
                    let place = self.plan.at[j] as usize;
                    if place < comp.stride || place % comp.stride >= comp.bw || place / comp.stride >= comp.bh {
                        continue;
                    }
                    let up = index[c][place - comp.stride] as usize;
                    if up >= b {
                        continue;
                    }
                    let gap = self.coefs[c][place * 64] as i64 - self.coefs[c][(place - comp.stride) * 64] as i64;
                    old += gap.abs();
                    new += (gap + move_ as i64).abs();
                    sides[usize::from(j / row > b / row)] += 1;
                }
                all = [all[0] + old, all[1] + new];
                both = [both[0] + sides[0], both[1] + sides[1]];
                least += comp.bw / 7 + 1;
                moved += 1;
            }
            let ratio = all[1] as f64 / all[0].max(1) as f64;
            let wide = both[0] >= least && both[1] >= least;
            let clear = wide && ratio < if moved > 1 { 0.45 } else { 0.25 };
            if moved > 0 && clear {
                found.push((ratio, (o, bit)));
            }
        }
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        found.dedup_by_key(|f| f.1);
        found.truncate(keep);
        found.into_iter().map(|f| f.1).collect()
    }

    pub fn place(&self, stream: &mut Stream, hi: usize, keep: usize) -> Option<Vec<Flip>> {
        let n = self.plan.len();
        let lo = stream.segs[0].0 as usize;
        let tail = self.tail(stream, lo, hi)?;
        let mut index: Vec<Vec<u32>> = self.frame.comps.iter().map(|c| vec![u32::MAX; c.stride * c.rows]).collect();
        for j in 0..n {
            index[self.plan.comp[j] as usize][self.plan.at[j] as usize] = j as u32;
        }
        let near = |j: usize| -> [usize; 2] {
            let (c, at) = (self.plan.comp[j] as usize, self.plan.at[j] as usize);
            let wide = self.frame.comps[c].stride;
            let side = if at % wide > 0 { index[c][at - 1] } else { u32::MAX };
            let up = if at >= wide { index[c][at - wide] } else { u32::MAX };
            [side as usize, up as usize]
        };
        let old = |j: usize| self.coefs[self.plan.comp[j] as usize][self.plan.at[j] as usize * 64] as i32;
        let gap = |a: i32, b: i32| ((a - b).unsigned_abs().min(4000)) as u64;
        let sums = |val: &dyn Fn(usize) -> i32, from: usize| {
            let mut all = vec![0u64; n + 1];
            for j in 0..n {
                let own = if j < from { 0 } else { near(j).into_iter().filter(|&k| k < n && k >= from).map(|k| gap(val(j), val(k))).sum() };
                all[j + 1] = all[j] + own;
            }
            all
        };
        let good = |j: usize| tail.vals[j - tail.first];
        let (before, after) = (sums(&old, 0), sums(&good, tail.first));
        let row = self.frame.mcux * self.plan.bpm;
        let mut found: Vec<(u64, Flip)> = Vec::new();
        for p in lo..hi {
            let (o, bit) = (stream.raw[p >> 3] as usize, (p & 7) as u8);
            let Some(b) = self.block_of(p).filter(|&b| b >= tail.first && !near_marker(self.data, o, bit)) else { continue };
            stream.flip(p);
            let step = self.go(stream, b, p, Some(&tail), 600, |_| ());
            stream.flip(p);
            let Some(step) = step else { continue };
            let shift: [i32; 4] = if step.met { std::array::from_fn(|s| step.end.pred[s] - tail.preds[step.block - tail.first][s]) } else { [0; 4] };
            let val = |j: usize| {
                if j < b {
                    old(j)
                } else if j < step.block {
                    step.vals[j - b]
                } else {
                    good(j) + (shift[self.plan.slot[j] as usize] << self.scan.al)
                }
            };
            let to = (step.block + 2 * row).min(n);
            let middle: u64 = (b..to).map(|j| near(j).into_iter().filter(|&k| k < n).map(|k| gap(val(j), val(k))).sum::<u64>()).sum();
            found.push((before[b] + middle + after[n] - after[to], (o, bit)));
        }
        found.sort_unstable();
        found.truncate(keep);
        (!found.is_empty()).then(|| found.into_iter().map(|f| f.1).collect())
    }
}
