use super::Bits;

const LOGS: [(usize, u64); 14] = [(5, 17), (4, 11), (4, 15), (4, 3), (4, 9), (4, 7), (3, 4), (3, 2), (3, 5), (3, 6), (3, 0), (6, 33), (7, 1), (7, 65)];
const TOP: usize = 4096;

#[derive(Clone, Copy, Default)]
struct Slot {
    cut: usize,
    right: usize,
    shift: usize,
}

struct Table {
    slots: Vec<Slot>,
    counts: Vec<usize>,
    size: usize,
}

#[derive(Clone, Copy)]
struct Split {
    at: usize,
    high: usize,
    low: usize,
}

struct Tree {
    count: [usize; 16],
    signs: Vec<usize>,
}

impl Tree {
    fn new(lens: &[usize]) -> Self {
        let mut count = [0; 16];
        let mut signs = Vec::new();
        for n in 1..16 {
            for (s, _) in lens.iter().enumerate().filter(|l| *l.1 == n) {
                signs.push(s);
                count[n] += 1;
            }
        }
        Tree { count, signs }
    }

    fn sign(&self, b: &mut Bits) -> Option<usize> {
        if self.signs.len() < 2 {
            return Some(self.signs.first().copied().unwrap_or(0));
        }
        let (mut code, mut from) = (0, 0);
        for &n in &self.count[1..] {
            code = code * 2 + b.get(1)? as usize;
            if code < n {
                return Some(self.signs[from + code]);
            }
            code -= n;
            from += n;
        }
        None
    }

    fn read(b: &mut Bits, size: usize) -> Option<Self> {
        let mut lens = vec![0; size];
        if size == 1 {
            return Some(Tree::new(&lens));
        }
        let skip = b.get(2)? as usize;
        if skip == 1 {
            let n = b.get(2)? as usize + 1;
            let list: Vec<usize> = (0..n).map(|_| b.get(above(size - 1)).map(|v| v as usize)).collect::<Option<_>>()?;
            let long: &[usize] = match n {
                1 => &[1],
                2 => &[1, 1],
                3 => &[1, 2, 2],
                _ => if b.yes()? { &[1, 2, 3, 3] } else { &[2, 2, 2, 2] },
            };
            for (&s, &l) in list.iter().zip(long) {
                let place = lens.get_mut(s)?;
                if *place != 0 {
                    return None;
                }
                *place = l;
            }
            return Some(Tree::new(&lens));
        }
        let mut inner = [0; 18];
        let (mut space, mut some) = (32i32, 0);
        for &at in &[1, 2, 3, 4, 0, 5, 17, 6, 16, 7, 8, 9, 10, 11, 12, 13, 14, 15][skip..] {
            if space <= 0 {
                break;
            }
            let v = match b.get(2)? {
                0 => 0,
                1 => 4,
                2 => 3,
                _ => if !b.yes()? { 2 } else if b.yes()? { 5 } else { 1 },
            };
            inner[at] = v;
            if v > 0 {
                space -= 32 >> v;
                some += 1;
            }
        }
        if some != 1 && space != 0 {
            return None;
        }
        let tree = Tree::new(&inner);
        let (mut at, mut before, mut again, mut which, mut space) = (0, 8, 0usize, 0, 32768i64);
        while at < size && space > 0 {
            let v = tree.sign(b)?;
            if v < 16 {
                again = 0;
                lens[at] = v;
                at += 1;
                if v > 0 {
                    before = v;
                    space -= 32768 >> v;
                }
                continue;
            }
            let more = v - 14;
            let new = if v == 16 { before } else { 0 };
            if which != new {
                (again, which) = (0, new);
            }
            let old = again;
            if again > 0 {
                again = (again - 2) << more;
            }
            again += b.get(more)? as usize + 3;
            let run = again - old;
            lens.get_mut(at..at + run)?.fill(new);
            at += run;
            if new > 0 {
                space -= (run as i64) << (15 - new);
            }
        }
        (space == 0).then(|| Tree::new(&lens))
    }
}

pub struct Code {
    trees: Vec<Tree>,
    tables: Vec<Table>,
    splits: Vec<Split>,
    map: Vec<usize>,
    state: u32,
}

fn above(v: usize) -> usize {
    (usize::BITS - v.leading_zeros()) as usize
}

fn small(b: &mut Bits) -> Option<usize> {
    if !b.yes()? {
        return Some(0);
    }
    let n = b.get(3)? as usize;
    Some(if n == 0 { 1 } else { b.get(n)? as usize + (1 << n) })
}

fn split(b: &mut Bits, log: usize) -> Option<Split> {
    let at = b.get(above(log))? as usize;
    if at > log {
        return None;
    }
    if at == log {
        return Some(Split { at, high: 0, low: 0 });
    }
    let high = b.get(above(at))? as usize;
    let low = b.get(above(at.checked_sub(high)?))? as usize;
    (high + low <= at).then_some(Split { at, high, low })
}

fn counts(b: &mut Bits) -> Option<Vec<usize>> {
    if b.yes()? {
        let two = b.yes()?;
        let first = small(b)?;
        if !two {
            let mut c = vec![0; first + 1];
            c[first] = TOP;
            return Some(c);
        }
        let second = small(b)?;
        if first == second {
            return None;
        }
        let mut c = vec![0; first.max(second) + 1];
        c[first] = b.get(12)? as usize;
        c[second] = TOP - c[first];
        return Some(c);
    }
    if b.yes()? {
        let n = small(b)? + 1;
        return Some((0..n).map(|k| TOP / n + usize::from(k < TOP % n)).collect());
    }
    let mut log = 0;
    while log < 3 && b.yes()? {
        log += 1;
    }
    let shift = (b.get(log)? as usize | 1 << log) - 1;
    if shift > 13 {
        return None;
    }
    let n = small(b)? + 3;
    let mut logs = vec![0usize; n];
    let mut same = vec![0usize; n];
    let (mut top, mut place) = (0, None);
    let mut k = 0;
    while k < n {
        let mut hit = None;
        for (v, &(len, bits)) in LOGS.iter().enumerate() {
            let mut t = Bits { d: b.d, at: b.at };
            if t.get(len) == Some(bits) {
                hit = Some((v, len));
            }
        }
        let (v, len) = hit?;
        b.at += len;
        if v == 13 {
            let run = small(b)?;
            same[k] = run + 5;
            k += run + 4;
            continue;
        }
        logs[k] = v;
        if v > top {
            (top, place) = (v, Some(k));
        }
        k += 1;
    }
    let place = place?;
    let mut c = vec![0usize; n];
    let (mut before, mut again) = (0, 0);
    for k in 0..n {
        if same[k] > 0 {
            again = same[k] - 1;
            before = if k > 0 { c[k - 1] } else { 0 };
        }
        if again > 0 {
            c[k] = before;
            again -= 1;
        } else if k != place && logs[k] > 0 {
            let log = logs[k] - 1;
            let fine = shift.saturating_sub((12 - log) >> 1).min(log);
            c[k] = (1 << log) + ((b.get(fine)? as usize) << (log - fine));
        }
    }
    let sum: usize = c.iter().sum::<usize>() - c[place];
    c[place] = TOP.checked_sub(sum).filter(|&v| v > 0)?;
    Some(c)
}

impl Table {
    fn new(mut counts: Vec<usize>, log: usize) -> Option<Self> {
        while counts.last() == Some(&0) {
            counts.pop();
        }
        let n = 1 << log;
        let size = TOP >> log;
        if counts.is_empty() || counts.len() > n {
            return None;
        }
        counts.resize(n, 0);
        if let Some(one) = counts.iter().position(|&c| c == TOP) {
            let slots = (0..n).map(|k| Slot { cut: 0, right: one, shift: size * k }).collect();
            return Some(Table { slots, counts, size });
        }
        let mut cuts = counts.clone();
        let mut slots = vec![Slot::default(); n];
        let mut over: Vec<usize> = (0..n).filter(|&k| cuts[k] > size).collect();
        let mut under: Vec<usize> = (0..n).filter(|&k| cuts[k] < size).collect();
        while let Some(&o) = over.last() {
            let u = under.pop()?;
            cuts[o] -= size - cuts[u];
            slots[u].right = o;
            slots[u].shift = cuts[o];
            if cuts[o] < size {
                over.pop();
                under.push(o);
            } else if cuts[o] == size {
                over.pop();
            }
        }
        for k in 0..n {
            if cuts[k] == size {
                slots[k] = Slot { cut: 0, right: k, shift: 0 };
            } else {
                slots[k].shift = slots[k].shift.checked_sub(cuts[k])?;
                slots[k].cut = cuts[k];
            }
        }
        Some(Table { slots, counts, size })
    }
}

impl Code {
    pub fn read(b: &mut Bits, contexts: usize) -> Option<Self> {
        if b.yes()? {
            return None;
        }
        let mut map = vec![0; contexts];
        if contexts > 1 {
            if b.yes()? {
                let n = b.get(2)? as usize;
                for m in &mut map {
                    *m = b.get(n)? as usize;
                }
            } else {
                let turned = b.yes()?;
                let mut inner = Code::read(b, 1)?;
                for m in &mut map {
                    *m = inner.number(b, 0)?;
                }
                if !inner.closed() {
                    return None;
                }
                if turned {
                    let mut order: Vec<usize> = (0..256).collect();
                    for m in &mut map {
                        let v = order.remove(*m.min(&mut 255));
                        order.insert(0, v);
                        *m = v;
                    }
                }
            }
        }
        let n = map.iter().max()? + 1;
        if n > contexts {
            return None;
        }
        if b.yes()? {
            let splits = (0..n).map(|_| split(b, 15)).collect::<Option<_>>()?;
            let sizes: Vec<usize> = (0..n)
                .map(|_| {
                    if !b.yes()? {
                        return Some(1);
                    }
                    let k = b.get(4)? as usize;
                    Some(1 + if k == 0 { 1 } else { b.get(k)? as usize + (1 << k) })
                })
                .collect::<Option<_>>()?;
            let trees = sizes.into_iter().map(|z| Tree::read(b, z)).collect::<Option<_>>()?;
            return Some(Code { trees, tables: Vec::new(), splits, map, state: 0x130000 });
        }
        let log = b.get(2)? as usize + 5;
        let splits = (0..n).map(|_| split(b, log)).collect::<Option<_>>()?;
        let tables = (0..n).map(|_| Table::new(counts(b)?, log)).collect::<Option<_>>()?;
        let state = b.get(32)? as u32;
        Some(Code { trees: Vec::new(), tables, splits, map, state })
    }

    pub fn number(&mut self, b: &mut Bits, context: usize) -> Option<usize> {
        let k = self.map[context];
        let sign = if let Some(tree) = self.trees.get(k) {
            tree.sign(b)?
        } else {
            let t = &self.tables[k];
            let low = self.state as usize & (TOP - 1);
            let (at, pos) = (low / t.size, low % t.size);
            let s = t.slots[at];
            let (sign, shift) = if pos >= s.cut { (s.right, s.shift + pos) } else { (at, pos) };
            self.state = (t.counts[sign] as u32).wrapping_mul(self.state >> 12).wrapping_add(shift as u32);
            if self.state < 1 << 16 {
                self.state = self.state << 16 | b.get(16)? as u32;
            }
            sign
        };
        let p = self.splits[k];
        if sign < 1 << p.at {
            return Some(sign);
        }
        let both = p.high + p.low;
        let bits = p.at - both + ((sign - (1 << p.at)) >> both);
        if bits > 30 {
            return None;
        }
        let low = sign & ((1 << p.low) - 1);
        let head = 1 << p.high | sign >> p.low & ((1 << p.high) - 1);
        Some((head << bits | b.get(bits)? as usize) << p.low | low)
    }

    pub fn closed(&self) -> bool {
        self.state == 0x130000
    }
}

pub fn order(b: &mut Bits, size: usize) -> Option<()> {
    let context = |v: usize| above(v).min(7);
    let mut code = Code::read(b, 8)?;
    let end = code.number(b, context(size))?;
    if end > size {
        return None;
    }
    let mut last = 0;
    for k in 0..end {
        last = code.number(b, context(last))?;
        if last >= size - k {
            return None;
        }
    }
    code.closed().then_some(())
}
