use super::{shared_over, subframe::Bits, Budget, Parts};
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};

const BLOCK: u64 = 0x314159265359;
const END: u64 = 0x177245385090;
const MANY: usize = (5_600_000_000u64 / if cfg!(target_arch = "wasm32") { 4 } else { 1 }) as usize;

fn near(x: u64) -> bool {
    x.count_ones() <= 2 || x >> x.trailing_zeros().min(63) <= 255
}
fn put(d: &mut [u8], pos: usize, n: usize, v: u64) {
    for j in 0..n {
        let i = pos + j;
        let mask = 128 >> (i % 8);
        d[i / 8] = (d[i / 8] & !mask) | if v >> (n - 1 - j) & 1 != 0 { mask } else { 0 };
    }
}

struct Tree {
    count: [usize; 21],
    codes: Vec<usize>,
}
impl Tree {
    fn read(r: &mut Bits, n: usize) -> Option<Self> {
        let mut len = r.read(5)?;
        let mut count = [0; 21];
        let mut lengths = [0; 258];
        for x in &mut lengths[..n] {
            loop {
                if !(1..=20).contains(&len) {
                    return None;
                }
                if r.read(1)? == 0 {
                    break;
                }
                len += 1 - 2 * r.read(1)?;
            }
            *x = len as usize;
            count[*x] += 1;
        }
        let mut offsets = [0; 21];
        let mut room = 1;
        for i in 1..=20 {
            room = (room * 2usize).checked_sub(count[i])?;
            offsets[i] = offsets[i - 1] + count[i - 1];
        }
        let mut codes = vec![0; n];
        for (j, &l) in lengths[..n].iter().enumerate() {
            codes[offsets[l]] = j;
            offsets[l] += 1
        }
        Some(Self { count, codes })
    }
    fn symbol(&self, r: &mut Bits) -> Option<usize> {
        let (mut code, mut base) = (0, 0);
        for &n in &self.count[1..] {
            code = 2 * code + r.read(1)? as usize;
            if code < n {
                return self.codes.get(base + code).copied();
            }
            base += n;
            code -= n;
        }
        None
    }
}

fn move_front(v: &mut [u8], i: usize) -> Option<u8> {
    let x = *v.get(i)?;
    v[..=i].rotate_right(1);
    Some(x)
}

const TABLE: [u32; 256] = {
    let mut t = [0; 256];
    let mut i = 0;
    while i < 256 {
        let mut v = (i as u32) << 24;
        let mut j = 0;
        while j < 8 {
            v = if v >> 31 != 0 {
                (v << 1) ^ 0x04c11db7
            } else {
                v << 1
            };
            j += 1;
        }
        t[i] = v;
        i += 1;
    }
    t
};

fn invert(last: &[u8], mut row: usize, budget: &mut Budget) -> Option<u32> {
    if row >= last.len() {
        return None;
    }
    let mut at = [0usize; 257];
    for &v in last {
        at[v as usize + 1] += 1
    }
    for i in 1..257 {
        at[i] += at[i - 1]
    }
    let mut next = vec![0u32; last.len()];
    for (i, &v) in last.iter().enumerate() {
        let p = &mut at[v as usize];
        next[*p] = i as u32;
        *p += 1
    }
    let mut crc = !0u32;
    let (mut old, mut run) = (0, 0);
    for _ in last {
        row = next[row] as usize;
        let x = last[row];
        let n = if run == 4 {
            run = 0;
            x as usize
        } else {
            run = if old == x { run + 1 } else { 1 };
            old = x;
            1
        };
        budget.spend(n)?;
        for _ in 0..n {
            crc = (crc << 8) ^ TABLE[((crc >> 24) as u8 ^ old) as usize]
        }
    }
    (run != 4).then_some(!crc)
}

struct Setup {
    origin: usize,
    alphabet: Vec<u8>,
    selectors: Vec<u8>,
    trees: Vec<Tree>,
}

struct Reverse {
    spans: Vec<(usize, usize, usize)>,
    eob: (usize, usize),
}
impl Reverse {
    fn new(t: &Tree, eob: usize) -> Option<Self> {
        let mut spans = Vec::new();
        let (mut base, mut code) = (0, 0);
        let mut stop = None;
        for (len, &count) in t.count.iter().enumerate().skip(1) {
            code *= 2;
            if count == 0 {
                continue;
            }
            for i in 0..count {
                if t.codes[base + i] == eob {
                    stop = Some((len, code + i))
                }
            }
            spans.push((len, code, count));
            code += count;
            base += count;
        }
        Some(Self { spans, eob: stop? })
    }
    fn before(&self, d: &[u8], at: usize, start: usize, next: &mut Vec<usize>) -> Option<()> {
        if at <= start {
            return Some(());
        }
        let v = Bits {
            src: d,
            bit: at - 20,
        }
        .read(20)? as usize;
        for &(n, lo, count) in &self.spans {
            if at < start + n {
                break;
            }
            let code = v & ((1 << n) - 1);
            if code.wrapping_sub(lo) < count && (n, code) != self.eob {
                next.push(at - n)
            }
        }
        Some(())
    }
}
fn viable(
    d: &[u8],
    start: usize,
    end: usize,
    t: &Setup,
    budget: &mut Budget,
    cap: usize,
) -> Option<Vec<usize>> {
    let eob = t.alphabet.len() + 1;
    let rev = t
        .trees
        .iter()
        .map(|x| Reverse::new(x, eob))
        .collect::<Option<Vec<_>>>()?;
    let mut prefix = Vec::new();
    let mut r = Bits { src: d, bit: start };
    let count = t.selectors.len() * 50;
    for i in 0..count {
        if r.bit >= end {
            break;
        }
        prefix.push(r.bit);
        let tree = &t.trees[t.selectors[i / 50] as usize];
        if tree.symbol(&mut r).is_none_or(|v| v == eob) {
            break;
        }
    }
    let mut good = Vec::new();
    let mut suffix = Vec::new();
    let mut next = Vec::new();
    for i in (0..count).rev() {
        let tree = &rev[t.selectors[i / 50] as usize];
        let final_group = i + 50 >= count;
        let (n, stop) = tree.eob;
        budget.spend(32 + suffix.len().saturating_mul(tree.spans.len() + 1))?;
        if let Some(&p) = prefix.get(i) {
            let width = 20.min(end - p);
            let code = Bits { src: d, bit: p }.read(width)? as usize;
            if final_group && p + n == end {
                let diff = code ^ stop;
                if diff.is_power_of_two() {
                    good.push(end - 1 - diff.trailing_zeros() as usize)
                }
            }
            for &at in &suffix {
                if at <= p || at > p + width {
                    continue;
                }
                let len = at - p;
                if let Some(&(_, lo, k)) = tree.spans.iter().find(|x| x.0 == len) {
                    let symbol = code >> (width - len);
                    for bit in 0..len {
                        let value = symbol ^ (1 << bit);
                        if value.wrapping_sub(lo) < k && (len, value) != tree.eob {
                            good.push(at - 1 - bit);
                        }
                    }
                }
            }
            if good.len() > cap {
                return None;
            }
        }
        next.clear();
        if final_group
            && start + n <= end
            && (Bits {
                src: d,
                bit: end - n,
            }
            .read(n)? as usize)
                == stop
        {
            next.push(end - n)
        }
        for &at in &suffix {
            tree.before(d, at, start, &mut next)?;
            if next.len() > 4096 {
                return None;
            }
        }
        std::mem::swap(&mut suffix, &mut next);
        if !final_group && suffix.is_empty() {
            break;
        }
    }
    good.sort_unstable();
    good.dedup();
    Some(good)
}

fn setup(r: &mut Bits, limit: usize, budget: &mut Budget) -> Option<Setup> {
    budget.spend(512)?;
    if r.read(1)? != 0 {
        return None;
    }
    let origin = r.read(24)? as usize;
    if origin >= limit {
        return None;
    }
    let used = r.read(16)?;
    let mut alphabet = Vec::new();
    for i in 0..16 {
        if used & (32768 >> i) != 0 {
            let mask = r.read(16)?;
            for j in 0..16 {
                if mask & (32768 >> j) != 0 {
                    alphabet.push(i * 16 + j)
                }
            }
        }
    }
    let groups = r.read(3)? as usize;
    let n = r.read(15)? as usize;
    if !(2..=6).contains(&groups) || n == 0 || n > 18002 || alphabet.is_empty() {
        return None;
    }
    let mut order = [0, 1, 2, 3, 4, 5];
    let mut selectors = Vec::with_capacity(n);
    for _ in 0..n {
        let mut k = 0;
        while r.read(1)? == 1 {
            k += 1;
            if k >= groups {
                return None;
            }
        }
        selectors.push(move_front(&mut order, k)?)
    }
    let mut trees = Vec::new();
    for _ in 0..groups {
        trees.push(Tree::read(r, alphabet.len() + 2)?)
    }
    Some(Setup {
        origin,
        alphabet,
        selectors,
        trees,
    })
}
fn decode(r: &mut Bits, end: usize, limit: usize, budget: &mut Budget) -> Option<u32> {
    let Setup {
        origin,
        mut alphabet,
        selectors,
        trees,
    } = setup(r, limit, budget)?;
    let mut last = Vec::new();
    let mut weight = 1;
    for s in selectors {
        let tree = &trees[s as usize];
        for _ in 0..50 {
            let x = tree.symbol(r)?;
            if r.bit > end {
                return None;
            }
            if x == alphabet.len() + 1 {
                if end != usize::MAX && r.bit != end {
                    return None;
                }
                return invert(&last, origin, budget);
            }
            let (v, len) = if x < 2 {
                let n = (x + 1) * weight;
                weight *= 2;
                (alphabet[0], n)
            } else {
                weight = 1;
                (move_front(&mut alphabet, x - 1)?, 1)
            };
            if last.len() + len > limit {
                return None;
            }
            budget.spend(len * 4 + 8)?;
            last.resize(last.len() + len, v);
        }
    }
    None
}

struct Trial {
    runs: Vec<(u8, u32)>,
    next: Vec<u32>,
    symbols: Vec<u16>,
}
#[derive(Clone)]
struct Prefix {
    order: [u8; 256],
    counts: [usize; 256],
    len: usize,
    weight: usize,
    odd: [u64; 4],
    parity: u8,
    above: [u8; 4],
}
impl Prefix {
    fn new(t: &Setup) -> Self {
        let mut order = [0u8; 256];
        order[..t.alphabet.len()].copy_from_slice(&t.alphabet);
        Self {
            order,
            counts: [0; 256],
            len: 0,
            weight: 1,
            odd: [0; 4],
            parity: 0,
            above: [0; 4],
        }
    }
    fn append(&mut self, symbols: &[u16], runs: &mut Vec<(u8, u32)>, limit: usize) -> bool {
        for &x in symbols {
            let x = x as usize;
            let (v, n) = if x < 2 {
                let n = (x + 1) * self.weight;
                self.weight *= 2;
                (self.order[0], n)
            } else {
                self.weight = 1;
                let v = self.order[x - 1];
                self.order.copy_within(..x - 1, 1);
                self.order[0] = v;
                (v, 1)
            };
            self.len += n;
            if self.len > limit {
                return false;
            }
            if x < 2 && !runs.is_empty() {
                let i = runs.len() - 1;
                let last = &mut runs[i];
                last.1 += n as u32;
            } else {
                runs.push((v, n as u32));
            }
            if n & 1 != 0 {
                let word = (v / 64) as usize;
                let bit = 1u64 << (v % 64);
                self.parity ^= self.above[word]
                    ^ ((self.odd[word] & !(bit | (bit - 1))).count_ones() as u8 & 1);
                self.odd[word] ^= bit;
                for entry in &mut self.above[..word] {
                    *entry ^= 1
                }
            }
            self.counts[v as usize] += n;
        }

        true
    }
}
impl Trial {
    fn check(
        &mut self,
        t: &Setup,
        prefix: &Prefix,
        limit: usize,
        want: u32,
        budget: &mut Budget,
    ) -> Option<bool> {
        let mut state = prefix.clone();
        if !state.append(&self.symbols, &mut self.runs, limit) {
            return Some(false);
        }
        let Prefix {
            len,
            mut counts,
            odd,
            parity,
            ..
        } = state;
        if t.origin >= len || t.alphabet.iter().any(|&x| counts[x as usize] == 0) {
            return Some(false);
        }
        if odd != [0; 4] && parity as usize == len & 1 {
            return Some(false);
        }
        let mut base = 0;
        for x in &mut counts {
            let n = *x;
            *x = base;
            base += n
        }
        budget.spend(len / 4)?;
        if self.next.len() < len {
            self.next.resize(len, 0)
        }
        let mut pos = 0;
        for &(v, n) in &self.runs {
            let p = &mut counts[v as usize];
            if *p == pos && t.alphabet.len() > 1 {
                return Some(false);
            }
            let end = pos + n as usize;
            for (i, x) in self.next[pos..end].iter_mut().enumerate() {
                *x = (*p + i) as u32;
            }
            *p += n as usize;
            pos = end;
        }
        let mut row = t.origin;
        for n in 1..=len {
            row = self.next[row] as usize;
            if row == t.origin {
                budget.spend(n / 4)?;
                if len % n != 0 {
                    return Some(false);
                }
                break;
            }
        }
        let mut last = Vec::with_capacity(len);
        for &(x, n) in &self.runs {
            last.resize(last.len() + n as usize, x);
        }
        let got = invert(&last, t.origin, budget);
        Some(got == Some(want))
    }
}
fn lookup(tree: &Tree) -> Vec<u16> {
    let mut table = vec![0; 4096];
    let (mut start, mut pos) = (0, 0);
    for len in 1..=12 {
        let n = 1 << (12 - len);
        for _ in 0..tree.count[len] {
            table[start..start + n].fill(((tree.codes[pos] << 4) | len) as u16);
            start += n;
            pos += 1;
        }
    }
    table
}

fn fast(r: &mut Bits, tree: &Tree, table: &[u16]) -> Option<usize> {
    if r.bit + 12 <= r.src.len() * 8 {
        let p = r.bit / 8;
        let x = ((r.src[p] as usize) << 16)
            | ((r.src[p + 1] as usize) << 8)
            | r.src.get(p + 2).copied().unwrap_or(0) as usize;
        let v = table[(x >> (12 - r.bit % 8)) & 4095];
        if v != 0 {
            r.bit += (v & 15) as usize;
            return Some((v >> 4) as usize);
        }
    }
    tree.symbol(r)
}

fn replay(
    d: &mut [u8],
    start: usize,
    end: usize,
    t: &Setup,
    limit: usize,
    bits: &[usize],
    want: u32,
    done: &AtomicBool,
    budget: &mut Budget,
) -> Option<Vec<usize>> {
    let mut r = Bits { src: d, bit: start };
    let tables: Vec<_> = t.trees.iter().map(lookup).collect();
    let mut positions = Vec::new();
    let mut original = Vec::new();
    let stop = t.alphabet.len() + 1;
    let max = t.selectors.len() * 50;
    for i in 0..max {
        if r.bit >= end {
            break;
        }
        positions.push(r.bit);
        let Some(x) = fast(
            &mut r,
            &t.trees[t.selectors[i / 50] as usize],
            &tables[t.selectors[i / 50] as usize],
        ) else {
            break;
        };
        original.push(x as u16);
        if x == stop {
            break;
        }
    }
    let complete = original.last() == Some(&(stop as u16)) && r.bit == end;
    let mut trial = Trial {
        runs: Vec::new(),
        next: Vec::new(),
        symbols: Vec::new(),
    };
    let mut answers = Vec::new();
    let mut prefix = Prefix::new(t);
    let mut cursor = 0;
    for &bit in bits {
        if done.load(Relaxed) {
            break;
        }
        let from = positions.partition_point(|&p| p <= bit).checked_sub(1)?;
        budget.spend(from + 128)?;
        trial.symbols.clear();
        if !prefix.append(&original[cursor..from], &mut trial.runs, limit) {
            break;
        }
        cursor = from;
        d[bit / 8] ^= 128 >> (bit % 8);
        let mut r = Bits {
            src: d,
            bit: positions[from],
        };
        let mut ok = false;
        for i in from..max {
            if r.bit > bit && positions.get(i) == Some(&r.bit) {
                if complete && i < original.len() {
                    trial
                        .symbols
                        .extend_from_slice(&original[i..original.len() - 1]);
                    ok = true;
                }
                break;
            }
            let Some(x) = fast(
                &mut r,
                &t.trees[t.selectors[i / 50] as usize],
                &tables[t.selectors[i / 50] as usize],
            ) else {
                break;
            };
            if x == stop {
                ok = r.bit == end;
                break;
            }
            if r.bit >= end {
                break;
            }
            trial.symbols.push(x as u16)
        }
        d[bit / 8] ^= 128 >> (bit % 8);
        budget.spend(trial.symbols.len())?;
        let runs = trial.runs.len();
        let tail = trial.runs.last().copied();
        if ok && trial.check(t, &prefix, limit, want, budget)? {
            answers.push(bit);
            done.store(true, Relaxed);
        }
        trial.runs.truncate(runs);
        if let Some(v) = tail {
            *trial.runs.last_mut()? = v
        }
    }
    Some(answers)
}

struct Block {
    start: usize,
    end: usize,
    stored: u32,
    actual: Option<u32>,
    failed: usize,
}

impl Block {
    fn read(d: &[u8], start: usize, end: usize, limit: usize, budget: &mut Budget) -> Option<Self> {
        if end < start + 81 {
            return None;
        }
        let mut r = Bits {
            src: d,
            bit: start + 48,
        };
        let stored = r.read(32)? as u32;
        let actual = decode(&mut r, end, limit, budget);
        Some(Self {
            start,
            end,
            stored,
            actual,
            failed: r.bit,
        })
    }
    fn fix(&self, d: &mut [u8], limit: usize, budget: &mut Budget) -> Option<()> {
        let begin = self.start + 80;
        let end = self.end.min(self.failed + 1);
        let mut prefix = Bits { src: d, bit: begin };
        let setup = setup(&mut prefix, limit, budget);
        let span = self.end - begin;
        let candidates = if let Some(t) = setup.filter(|_| prefix.bit < self.end && span > 12000) {
            let cap = (MANY / (t.selectors.len() * 50)).clamp(256, 200_000);
            let mut list = viable(d, prefix.bit, self.end, &t, budget, cap)?;
            if !list.is_empty() {
                let base = self.start / 8;
                let piece = &d[base..(self.end / 8 + 16).min(d.len())];
                let list: Vec<usize> = list.iter().map(|b| b - base * 8).collect();
                let done = AtomicBool::new(false);
                let parts: Vec<&[usize]> = list.chunks((list.len() / 64).clamp(64, 1024)).collect();
                let tried = shared_over(&parts, |part| {
                    let mut mine = Budget { left: MANY, ..budget.fresh() };
                    let (from, to) = (prefix.bit - base * 8, self.end - base * 8);
                    replay(&mut piece.to_vec(), from, to, &t, limit, part, self.stored, &done, &mut mine)
                });
                let hits: Vec<usize> = tried.into_iter().collect::<Option<Vec<_>>>()?.concat();
                let [bit] = hits[..] else { return None };
                let bit = bit + base * 8;
                d[bit / 8] ^= 128 >> (bit % 8);
                return Some(());
            }
            let lo = prefix.bit.saturating_sub(256).max(begin);
            list.extend((lo..prefix.bit).rev());
            list
        } else {
            let width = (40_000_000 / (end - begin + 256)).clamp(64, 16000);
            (begin.max(end.saturating_sub(width))..end).rev().collect()
        };
        let mut answer = None;
        for i in candidates {
            d[i / 8] ^= 128 >> (i % 8);
            let mut r = Bits { src: d, bit: begin };
            let ok = decode(&mut r, self.end, limit, budget) == Some(self.stored);
            d[i / 8] ^= 128 >> (i % 8);
            if budget.limited || (ok && answer.replace(i).is_some()) {
                return None;
            }
        }
        let bit = answer?;
        d[bit / 8] ^= 128 >> (bit % 8);
        Some(())
    }
}

fn combine(crcs: impl Iterator<Item = u32>) -> u32 {
    crcs.fold(0u32, |a, c| a.rotate_left(1) ^ c)
}

fn healthy(mut d: &[u8], budget: &mut Budget) -> Option<()> {
    while !d.is_empty() {
        if !d.starts_with(b"BZh") || !matches!(d.get(3), Some(b'1'..=b'9')) {
            return None;
        }
        let limit = (d[3] - 48) as usize * 100000;
        let mut r = Bits { src: d, bit: 32 };
        let mut combined = 0u32;
        loop {
            let mark = r.read(48)? as u64;
            let want = r.read(32)? as u32;
            if mark == END {
                if combined != want {
                    return None;
                }
                d = &d[r.bit.div_ceil(8)..];
                if d.first() == Some(&0) && d.iter().all(|&x| x == 0) {
                    return Some(());
                }
                break;
            }
            if mark != BLOCK || decode(&mut r, usize::MAX, limit, budget)? != want {
                return None;
            }
            combined = combined.rotate_left(1) ^ want;
        }
    }
    Some(())
}

pub(super) fn repair(d: &mut Vec<u8>, budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    parts.foreign = true;
    if !d.starts_with(b"BZh") || !matches!(d.get(3), Some(b'1'..=b'9')) || d.len() > 128 << 20 {
        return None;
    }
    if healthy(d, budget).is_some() {
        parts.foreign = false;
        return Some(());
    }
    if budget.limited {
        return None;
    }
    let limit = (d[3] - 48) as usize * 100000;
    let mut marks = Vec::new();
    let mut window = 0;
    let mut footer = None;
    for i in 32..d.len() * 8 {
        window = ((window << 1) | ((d[i / 8] >> (7 - i % 8)) & 1) as u64) & 0xffffffffffff;
        if i < 79 {
            continue;
        }
        let pos = i - 47;
        if near(window ^ END) {
            if i + 33 <= d.len() * 8 {
                if (i + 33).div_ceil(8) != d.len() {
                    return None;
                }
                footer = Some((pos, Bits { src: d, bit: i + 1 }.read(32)? as u32));
            }
            break;
        }
        if near(window ^ BLOCK) {
            if marks.len() >= 32768 {
                return None;
            }
            marks.push(pos)
        }
    }
    if marks.is_empty() {
        return (footer == Some((32, 0))).then(|| parts.foreign = false);
    }
    let stop = footer.map_or(d.len() * 8, |x| x.0);
    marks.push(stop);
    let mut blocks = Vec::new();
    for pair in marks.windows(2) {
        if let Some(b) = Block::read(d, pair[0], pair[1], limit, budget) {
            if budget.limited {
                return None;
            }
            if d[(b.start + 80) / 8] & (128 >> ((b.start + 80) % 8)) != 0 {
                return None;
            }
            blocks.push(b)
        }
    }
    let whole = footer.is_some() && marks[0] == 32 && blocks.len() + 1 == marks.len();
    let stored = combine(blocks.iter().map(|b| b.stored));
    let actual = combine(blocks.iter().map(|b| b.actual.unwrap_or(b.stored)));
    let verified = footer.is_some_and(|(_, c)| c == actual) && whole;
    let reserve = budget
        .left
        .min(d.len().saturating_mul(24).saturating_add(8 << 20));
    budget.left -= reserve;
    let mut kept = Vec::new();
    let mut marker = false;
    for (i, b) in blocks.iter().enumerate() {
        let label = format!("block {}", i + 1);
        let crc = if b.actual == Some(b.stored) {
            Some(b.stored)
        } else if verified && b.actual.is_some_and(|c| near((c ^ b.stored) as u64)) {
            let c = b.actual?;
            put(d, b.start + 48, 32, c as u64);
            Some(c)
        } else if !super::erased(&d[b.start / 8..b.end / 8]) && b.fix(d, limit, budget).is_some() {
            Some(b.stored)
        } else {
            None
        };
        if let Some(c) = crc {
            marker |= Bits {
                src: d,
                bit: b.start,
            }
            .read(48)? as u64
                != BLOCK;
            put(d, b.start, 48, BLOCK);
            kept.push((b, c));
            parts.intact.push(label)
        } else {
            parts.damaged.push(label)
        }
    }
    parts.foreign = false;
    if kept.is_empty() {
        return None;
    }
    let crc = combine(kept.iter().map(|x| x.1));
    if whole && parts.damaged.is_empty() {
        let (pos, want) = footer?;
        if want != crc && (!near((want ^ crc) as u64) || stored != crc) {
            return None;
        }
        marker |= Bits { src: d, bit: pos }.read(48)? as u64 != END;
        put(d, pos, 48, END);
        put(d, pos + 48, 32, crc as u64);
        parts.unconfirmed = marker;
    } else {
        let mut out = d[..4].to_vec();
        let mut dest: usize = 32;
        for (b, _) in kept {
            let mut r = Bits {
                src: d,
                bit: b.start,
            };
            while r.bit < b.end {
                let n = (b.end - r.bit).min(48);
                out.resize((dest + n).div_ceil(8), 0);
                put(&mut out, dest, n, r.read(n)? as u64);
                dest += n;
            }
        }
        out.resize((dest + 80).div_ceil(8), 0);
        put(&mut out, dest, 48, END);
        put(&mut out, dest + 48, 32, crc as u64);
        if marks[0] != 32 {
            parts.damaged.push("leading data".into())
        }
        if footer.is_none() {
            parts.damaged.push("stream ending".into())
        }
        parts.rebuilt = true;
        *d = out;
    }
    budget.left += reserve;
    healthy(d, budget)?;
    parts.foreign = false;
    Some(())
}
