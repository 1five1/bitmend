use super::scan::{ext, Shared, ZIGZAG};
use std::rc::Rc;

const MAX_INTERVAL: usize = 128 * 1024;
const MAX_SLOTS: usize = 10;
const MAX_SYMBOLS: i64 = 200_000_000;
const MAX_TAILS: usize = 1 << 20;
const UNKNOWN: u32 = 0;
const DEAD: u32 = 1;

const fn patch_len(replacement: usize) -> usize {
    4 + replacement + 1 + 4
}

const MAX_HALF: usize = 16;
const MAX_REPEAT: usize = 256;

#[derive(Clone, Copy)]
struct Tail {
    blocks: u32,
    low: [i16; 4],
    high: [i16; 4],
}

impl Tail {
    fn accepts(&self, dc: [i16; 4]) -> bool {
        (0..4).all(|s| (self.low[s]..=self.high[s]).contains(&dc[s]))
    }

    fn prepend(mut self, bounds: &Self, si: usize, diff: i16) -> Option<Self> {
        self.low[si] = (self.low[si] - diff).max(bounds.low[si]);
        self.high[si] = (self.high[si] - diff).min(bounds.high[si]);
        self.blocks += 1;
        (self.low[si] <= self.high[si]).then_some(self)
    }
}

struct Model<'a> {
    sh: &'a Shared,
    bounds: Tail,
    q: Vec<[u64; 64]>,
    energy_limit: Vec<u64>,
}

impl<'a> Model<'a> {
    fn new(sh: &'a Shared) -> Self {
        let mut bounds = Tail {
            blocks: 0,
            low: [0; 4],
            high: [0; 4],
        };
        let mut q = Vec::new();
        let mut energy_limit = Vec::new();
        for (si, &ci) in sh.geo.scomp.iter().enumerate() {
            let table = sh.hdr.qt[sh.hdr.comps[ci].tq as usize].unwrap();
            let dc = f64::from(table[0]);
            bounds.low[si] = ((-1024.25 - dc / 2.) / dc).ceil() as i16;
            bounds.high[si] = ((1016.25 + dc / 2.) / dc).floor() as i16;
            let norm = table
                .iter()
                .map(|&x| f64::from(x).powi(2))
                .sum::<f64>()
                .sqrt();
            energy_limit.push((1024. + norm * 0.5 + 16.).powi(2).ceil() as u64);
            q.push(ZIGZAG.map(|k| u64::from(table[k]).pow(2)));
        }
        Self {
            sh,
            bounds,
            q,
            energy_limit,
        }
    }
}

#[derive(Default, Copy, Clone)]
struct Cursor {
    bit: usize,
    block: usize,
    k: usize,
    dc: [i16; 4],
    energy: u64,
}

impl Cursor {
    #[inline]
    fn step<const INDEPENDENT: bool, const STRUCTURE_ONLY: bool>(
        &mut self,
        bytes: &[u8],
        model: &Model<'_>,
    ) -> bool {
        let ctx = &model.sh.ctx;
        let slot = self.block % ctx.nslots;
        let si = ctx.slot_comp[slot];
        let lut = if self.k == 0 {
            &ctx.dcl[slot]
        } else {
            &ctx.acl[slot]
        };
        let byte = self.bit >> 3;
        let word = u32::from_be_bytes(bytes[byte..byte + 4].try_into().unwrap()) << (self.bit & 7);
        let e = lut[(word >> 16) as usize];
        if !e.some() {
            return false;
        }
        self.bit += usize::from(e.n) + usize::from(e.t);
        let magnitude = || {
            if e.t == 0 {
                e.val
            } else {
                let pos = self.bit - usize::from(e.t);
                let k = pos >> 3;
                let bits = u32::from_be_bytes([bytes[k], bytes[k + 1], bytes[k + 2], 0])
                    << (pos & 7)
                    >> (32 - e.t);
                ext(i64::from(bits), u32::from(e.t)) as i16
            }
        };
        if self.k == 0 {
            if !STRUCTURE_ONLY {
                self.dc[si] += magnitude();
                if !INDEPENDENT
                    && !(model.bounds.low[si]..=model.bounds.high[si]).contains(&self.dc[si])
                {
                    return false;
                }
            }
            self.k = 1;
            self.energy = 0;
            return true;
        }
        if e.run >= 0 {
            self.k += e.run as usize;
            if self.k >= 64 {
                return false;
            }
            if !STRUCTURE_ONLY {
                let amp = i64::from(magnitude());
                self.energy += model.q[si][self.k] * (amp * amp) as u64;
                if self.energy > model.energy_limit[si] {
                    return false;
                }
            }
            self.k += 1;
            if self.k < 64 {
                return true;
            }
        }
        self.block += 1;
        self.k = 0;
        true
    }
}

struct Stream<'a> {
    raw: &'a [u8],
    bytes: Vec<u8>,
    at: Vec<usize>,
    bad: Option<(usize, usize)>,
}

impl<'a> Stream<'a> {
    fn new(raw: &'a [u8]) -> Self {
        let mut at = Vec::with_capacity(raw.len() + 1);
        let mut bytes = Vec::with_capacity(raw.len() + 4);
        let mut bad = None;
        for (i, &b) in raw.iter().enumerate() {
            at.push(bytes.len());
            if b == 0 && i > 0 && raw[i - 1] == 255 {
                continue;
            }
            if b == 255 && raw.get(i + 1) != Some(&0) {
                bad.get_or_insert((i, i)).1 = i;
            }
            bytes.push(b);
        }
        at.push(bytes.len());
        bytes.extend([0; 4]);
        Self {
            raw,
            bytes,
            at,
            bad,
        }
    }

    fn end(&self) -> usize {
        (self.bytes.len() - 4) * 8
    }

    fn padding(&self, bit: usize) -> bool {
        bit <= self.end()
            && self.end() - bit < 8
            && (bit == self.end() || self.bytes[bit >> 3] << (bit & 7) == 255 << (bit & 7))
    }

    fn valid(&self, model: &Model<'_>, blocks: usize) -> bool {
        if self.bad.is_some() {
            return false;
        }
        let mut cur = Cursor::default();
        while cur.block < blocks {
            if cur.bit >= self.end() || !cur.step::<false, true>(&self.bytes, model) {
                return false;
            }
        }
        self.padding(cur.bit)
    }
}

#[derive(Clone, Copy, Default)]
struct PartialBlock {
    key: usize,
    allowance: u64,
    tail: Option<Tail>,
}

const PARTIAL_SLOTS: usize = 1024;

struct Memo {
    partial: Vec<PartialBlock>,
    index: Vec<u32>,
    valid: Vec<Tail>,
    path: Vec<(usize, usize, i16)>,
    budget: i64,
}

impl Memo {
    fn new(bits: usize, slots: usize) -> Self {
        Self {
            partial: vec![PartialBlock::default(); PARTIAL_SLOTS],
            index: vec![UNKNOWN; bits * slots],
            valid: Vec::new(),
            path: Vec::new(),
            budget: MAX_SYMBOLS,
        }
    }

    fn suffix(
        &mut self,
        stream: &Stream<'_>,
        model: &Model<'_>,
        mut bit: usize,
        mut slot: usize,
    ) -> Option<Tail> {
        let ctx = &model.sh.ctx;
        self.path.clear();
        let mut answer = loop {
            if self.budget < 0 {
                return None;
            }
            if slot == 0 && stream.padding(bit) {
                break Some(model.bounds);
            }
            if bit >= stream.end() {
                break None;
            }
            let key = bit * ctx.nslots + slot;
            match self.index[key] {
                DEAD => break None,
                UNKNOWN => (),
                mark => break Some(self.valid[(mark - 2) as usize]),
            }
            let mut cur = Cursor {
                bit,
                block: slot,
                ..Cursor::default()
            };
            let si = ctx.slot_comp[slot];
            loop {
                self.budget -= 1;
                if !cur.step::<true, false>(&stream.bytes, model) || cur.bit > stream.end() {
                    self.index[key] = DEAD;
                    break;
                }
                if cur.k == 0 {
                    break;
                }
            }
            if self.index[key] == DEAD {
                break None;
            }
            self.path.push((key, si, cur.dc[si]));
            if self.path.len() > MAX_TAILS {
                self.budget = -1;
                return None;
            }
            bit = cur.bit;
            slot = (slot + 1) % ctx.nslots;
        };
        for &(key, si, diff) in self.path.iter().rev() {
            answer = answer.and_then(|tail| tail.prepend(&model.bounds, si, diff));
            self.index[key] = if let Some(t) = answer {
                if self.valid.len() >= MAX_TAILS {
                    self.budget = -1;
                    return None;
                }
                self.valid.push(t);
                self.valid.len() as u32 + 1
            } else {
                DEAD
            };
        }
        answer
    }

    fn finish(
        &mut self,
        mut cur: Cursor,
        stream: &Stream<'_>,
        model: &Model<'_>,
        blocks: usize,
    ) -> bool {
        let ctx = &model.sh.ctx;
        let slot = cur.block % ctx.nslots;
        if cur.k == 0 {
            return self
                .suffix(stream, model, cur.bit, slot)
                .is_some_and(|tail| {
                    tail.blocks as usize + cur.block == blocks && tail.accepts(cur.dc)
                });
        }
        let key = (cur.bit * ctx.nslots + slot) * 64 + cur.k;
        let index = ((cur.bit * 37 + cur.k) ^ (slot * 107)) & (PARTIAL_SLOTS - 1);
        let mut entry = self.partial[index];
        let energy = cur.energy;
        let next = cur.block + 1;
        if entry.key != key {
            cur.energy = 0;
            while cur.k != 0 {
                self.budget -= 1;
                if cur.bit >= stream.end() || !cur.step::<false, false>(&stream.bytes, model) {
                    self.partial[index] = PartialBlock {
                        key,
                        allowance: 0,
                        tail: None,
                    };
                    return false;
                }
            }
            entry = PartialBlock {
                key,
                allowance: model.energy_limit[ctx.slot_comp[slot]] - cur.energy,
                tail: self.suffix(stream, model, cur.bit, next % ctx.nslots),
            };
            self.partial[index] = entry;
        }
        energy <= entry.allowance
            && entry
                .tail
                .is_some_and(|tail| tail.blocks as usize + next == blocks && tail.accepts(cur.dc))
    }
}

struct Probe<'a, 'b> {
    stream: &'a Stream<'b>,
    model: &'a Model<'b>,
    blocks: usize,
    memo: Memo,
}

impl Probe<'_, '_> {
    fn test<const CAP: usize>(
        &mut self,
        mut cur: Cursor,
        pos: usize,
        remove: usize,
        insert: &[u8],
    ) -> bool {
        debug_assert!(patch_len(insert.len()) <= CAP);
        let stream = self.stream;
        let raw = stream.raw;
        if let Some((first, last)) = stream.bad {
            if first + 1 < pos || last >= pos + remove {
                return false;
            }
        }
        let mut ff = pos > 0 && raw[pos - 1] == 255;
        let mut patch = [0u8; CAP];
        let start = cur.bit / 8;
        let mut end = stream.at[pos] - start;
        debug_assert!(end <= 4);
        patch[..end].copy_from_slice(&stream.bytes[start..start + end]);
        cur.bit -= 8 * start;
        for &b in insert {
            if ff {
                if b != 0 {
                    return false;
                }
            } else {
                patch[end] = b;
                end += 1;
            }
            ff = b == 255;
        }
        let next = pos + remove;
        let mut tail = stream.at[next];
        if ff {
            if raw.get(next) != Some(&0) {
                return false;
            }
            tail = stream.at[next + 1];
        } else if next < raw.len() && stream.at[next + 1] == tail {
            patch[end] = 0;
            end += 1;
        }
        patch[end..end + 4].copy_from_slice(&stream.bytes[tail..tail + 4]);
        while cur.bit < 8 * end {
            if cur.block == self.blocks {
                return tail * 8 == stream.end()
                    && 8 * end - cur.bit < 8
                    && patch[cur.bit / 8] << (cur.bit & 7) == 255 << (cur.bit & 7);
            }
            self.memo.budget -= 1;
            if !cur.step::<false, false>(&patch, self.model) {
                return false;
            }
        }
        cur.bit = cur.bit - 8 * end + 8 * tail;
        self.memo.finish(cur, stream, self.model, self.blocks)
    }

    fn enumerate<const DEEP: bool, const REVERSIBLE: bool>(
        &mut self,
        offset: usize,
        starts: usize,
        emit: &mut impl FnMut(usize, usize, &[u8]) -> bool,
    ) -> bool {
        let raw = self.stream.raw;
        let mut head = Cursor::default();
        for i in 0..starts.min(raw.len() + 1) {
            let limit = self.stream.at[i] * 8;
            while head.bit < limit && head.block < self.blocks {
                let mut next = head;
                if !next.step::<false, false>(&self.stream.bytes, self.model) {
                    if limit - head.bit >= 27 {
                        return true;
                    }
                    break;
                }
                if next.bit > limit {
                    break;
                }
                head = next;
            }
            if head.block == self.blocks && limit - head.bit >= 8 {
                break;
            }
            if self.stream.bad.is_some_and(|(first, _)| i > first + 1) {
                break;
            }
            let reach = if DEEP { MAX_REPEAT } else { 2 };
            if self.stream.bad.is_some_and(|(_, last)| i + reach <= last) {
                continue;
            }
            let only_wide = DEEP && self.stream.bad.is_some_and(|(_, last)| i + 2 <= last);
            let mut probe = |remove: usize, insert: &[u8]| {
                if REVERSIBLE && remove != insert.len() {
                    return true;
                }
                let good = if DEEP && insert.len() > 2 {
                    self.test::<{ patch_len(2 * MAX_HALF) }>(head, i, remove, insert)
                } else {
                    self.test::<{ patch_len(2) }>(head, i, remove, insert)
                };
                self.memo.budget >= 0 && (!good || emit(offset + i, remove, insert))
            };
            if DEEP && !wider_edits::<REVERSIBLE>(raw, i, &mut probe) {
                return false;
            }
            if only_wide {
                continue;
            }
            if i < raw.len() {
                if !REVERSIBLE && (i == 0 || raw[i] != raw[i - 1]) && !probe(1, &[]) {
                    return false;
                }
                if i + 1 < raw.len() && raw[i] != raw[i + 1] && !probe(2, &[raw[i + 1], raw[i]]) {
                    return false;
                }
            }
            if REVERSIBLE {
                if i < raw.len() {
                    for bit in 0..8 {
                        if !probe(1, &[raw[i] ^ (1 << bit)]) {
                            return false;
                        }
                    }
                }
                continue;
            }
            for b in 0..=255u8 {
                if i < raw.len() && b != raw[i] && !probe(1, &[b]) {
                    return false;
                }
                if (i == 0 || b != raw[i - 1]) && !probe(0, &[b]) {
                    return false;
                }
            }
        }
        true
    }
}

fn wider_edits<const REVERSIBLE: bool>(
    raw: &[u8],
    i: usize,
    probe: &mut impl FnMut(usize, &[u8]) -> bool,
) -> bool {
    let tail = &raw[i..];
    let mut replacement = [0u8; 2 * MAX_HALF];

    if !REVERSIBLE {
        let distinct = |n: usize| i == 0 || raw[i - 1] != tail[n - 1];
        for n in 2..=tail.len().min(16) {
            if distinct(n) && !probe(n, &[]) {
                return false;
            }
        }
        for n in [32, 64] {
            if tail.len() >= n && distinct(n) && !probe(n, &[]) {
                return false;
            }
        }
        for n in 17..=MAX_REPEAT.min(tail.len() / 2) {
            if n != 32 && n != 64 && distinct(n) && tail[..n] == tail[n..2 * n] && !probe(n, &[]) {
                return false;
            }
        }
    }
    for n in 2..=tail.len().min(8) {
        if n.is_power_of_two() && (0..n / 2).all(|j| tail[j] == !tail[j + n / 2]) {
            continue;
        }
        for j in 0..n {
            replacement[j] = !tail[j];
        }
        if !probe(n, &replacement[..n]) {
            return false;
        }
    }

    for width in [2, 4, 8, MAX_HALF] {
        let Some(pair) = tail.get(..2 * width) else {
            break;
        };
        let (a, b) = pair.split_at(width);
        if a == b || (i != 0 && a[width - 1] == b[width - 1] && raw[i - 1] == a[width - 1]) {
            continue;
        }
        replacement[..width].copy_from_slice(b);
        replacement[width..2 * width].copy_from_slice(a);
        if !probe(2 * width, &replacement[..2 * width]) {
            return false;
        }
    }
    true
}

fn supported(sh: &Shared) -> bool {
    (1..=MAX_SLOTS).contains(&sh.ctx.nslots)
        && (1..=4).contains(&sh.geo.ncomp)
        && !sh.ctx.dcl.iter().any(|t| t[65535].some())
}

pub(super) fn deep_interval(
    raw: &[u8],
    sh: &Rc<Shared>,
    blocks: usize,
    emit: impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    interval_candidates(raw, sh, blocks, false, emit)
}

pub(super) fn reversible_interval(
    raw: &[u8],
    sh: &Rc<Shared>,
    blocks: usize,
    starts: usize,
    mut emit: impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    if raw.len() > MAX_INTERVAL
        || !supported(sh)
        || blocks == 0
        || blocks % sh.ctx.nslots != 0
        || blocks / sh.ctx.nslots > sh.geo.nmcu
    {
        return false;
    }
    let stream = Stream::new(raw);
    let model = Model::new(sh);
    let mut probe = Probe {
        stream: &stream,
        model: &model,
        blocks,
        memo: Memo::new(stream.end(), sh.ctx.nslots),
    };
    probe.enumerate::<true, true>(0, starts, &mut emit)
}

pub(super) fn suspect_interval(
    raw: &[u8],
    sh: &Rc<Shared>,
    blocks: usize,
    emit: impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    interval_candidates(raw, sh, blocks, true, emit)
}

pub(super) fn interval_candidates(
    raw: &[u8],
    sh: &Rc<Shared>,
    blocks: usize,
    allow_valid: bool,
    mut emit: impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    let slots = sh.ctx.nslots;
    if raw.len() > MAX_INTERVAL
        || !supported(sh)
        || blocks == 0
        || blocks % slots != 0
        || blocks / slots > sh.geo.nmcu
    {
        return false;
    }
    let stream = Stream::new(raw);
    let model = Model::new(sh);
    if !allow_valid && stream.valid(&model, blocks) {
        return true;
    }
    let mut probe = Probe {
        stream: &stream,
        model: &model,
        blocks,
        memo: Memo::new(stream.end(), slots),
    };
    probe.enumerate::<true, false>(0, raw.len() + 1, &mut emit)
}

fn layouts(data: &[u8], need: usize) -> Vec<Vec<usize>> {
    let markers: Vec<_> = data
        .windows(2)
        .enumerate()
        .filter(|(_, p)| p[0] == 255 && (0xd0..=0xd7).contains(&p[1]))
        .map(|(k, _)| k)
        .collect();
    let matches = |k: usize, expected: usize| data[markers[k] + 1] == 0xd0 + (expected as u8 & 7);
    if markers.len() == need && (0..need).all(|k| matches(k, k)) {
        return vec![markers];
    }
    if markers.len() != need + 1 {
        return Vec::new();
    }
    let mismatch = (0..need).find(|&k| !matches(k, k)).unwrap_or(need);
    let mut result = Vec::new();
    for skip in mismatch.saturating_sub(1)..=mismatch {
        if (skip..need).all(|k| matches(k + 1, k)) {
            let mut v = markers.clone();
            v.remove(skip);
            result.push(v);
        }
    }
    result
}

pub(super) fn scan(
    data: &[u8],
    sh: &Rc<Shared>,
    mut emit: impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    let start = sh.hdr.scan_start;
    if !data.ends_with(&[255, 217]) || start > data.len() - 2 {
        return true;
    }
    let raw = &data[start..data.len() - 2];
    let ns = sh.ctx.nslots;
    if !supported(sh) {
        return false;
    }
    let mcus = sh.geo.nmcu;
    let ri = if sh.hdr.ri == 0 { mcus } else { sh.hdr.ri };
    let model = Model::new(sh);
    for markers in layouts(raw, mcus.div_ceil(ri) - 1) {
        let mut failed = None;
        let mut lo = 0;
        for (k, hi) in markers
            .into_iter()
            .chain(std::iter::once(raw.len()))
            .enumerate()
        {
            if hi - lo > MAX_INTERVAL {
                return false;
            }
            let blocks = (mcus - k * ri).min(ri) * ns;
            let stream = Stream::new(&raw[lo..hi]);
            if !stream.valid(&model, blocks) {
                if failed.is_some() {
                    failed = None;
                    break;
                }
                failed = Some((start + lo, stream, blocks));
            }
            lo = hi + 2;
        }
        if let Some((offset, stream, blocks)) = failed {
            let mut probe = Probe {
                stream: &stream,
                model: &model,
                blocks,
                memo: Memo::new(stream.end(), ns),
            };
            if !probe.enumerate::<false, false>(offset, stream.raw.len() + 1, &mut emit) {
                return false;
            }
        }
    }
    true
}
