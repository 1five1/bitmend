use crate::detail::{percent, Detail};
use crate::mend::{Mended, Verdict};

const MAGIC: [u8; 8] = [0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1];
const END: u32 = 0xffff_fffe;
const FREE: u32 = u32::MAX;
const TABLE: u32 = 0xffff_fffd;
const MASTER: u32 = 0xffff_fffc;
const LAST: u32 = 0xffff_fffa;
const SMALL: usize = 4096;
const WORK: usize = 1 << 27;

fn half(d: &[u8], at: usize) -> usize {
    d.get(at..at + 2).map_or(0, |b| u16::from_le_bytes([b[0], b[1]]) as usize)
}

fn long(d: &[u8], at: usize) -> u32 {
    d.get(at..at + 4).map_or(FREE, |b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
}

pub(crate) fn looks(d: &[u8]) -> bool {
    d.len() >= 1536 && d.iter().zip(MAGIC).map(|(a, b)| (a ^ b).count_ones()).sum::<u32>() <= 3
}

struct Entry {
    at: usize,
    sort: u8,
    start: u32,
    size: usize,
}

struct Book {
    size: usize,
    sectors: usize,
    fat: Vec<u32>,
    places: Vec<usize>,
    masters: Vec<u32>,
    folder: Vec<u32>,
    entries: Vec<Entry>,
    mini: Vec<u32>,
    minis: Vec<u32>,
}

fn chain(fat: &[u32], start: u32) -> (Vec<u32>, bool) {
    let (mut list, mut at) = (Vec::new(), start);
    let mut seen = vec![0u64; fat.len().div_ceil(64)];
    while (at as usize) < fat.len() && seen[at as usize / 64] >> (at % 64) & 1 == 0 {
        seen[at as usize / 64] |= 1 << (at % 64);
        list.push(at);
        at = fat[at as usize];
    }
    (list, at == END)
}

impl Book {
    fn sector(&self, n: u32) -> usize {
        (n as usize + 1) * self.size
    }

    fn read(d: &[u8]) -> Option<Book> {
        let size = match (half(d, 26), half(d, 30)) {
            (3, 9) => 512,
            (4, 12) => 4096,
            _ => return None,
        };
        if !d.starts_with(&MAGIC) || half(d, 28) != 0xfffe || half(d, 32) != 6 || d[34..40].iter().any(|&b| b != 0) || long(d, 56) as usize != SMALL {
            return None;
        }
        let sectors = (d.len().saturating_sub(size)).div_ceil(size);
        let count = long(d, 44) as usize;
        if count == 0 || count > sectors {
            return None;
        }
        let mut tables: Vec<u32> = (0..109).map(|k| long(d, 76 + 4 * k)).take_while(|&s| s != FREE).collect();
        let (mut next, mut masters) = (long(d, 68), Vec::new());
        while next < LAST && masters.len() < 4096 {
            let at = (next as usize + 1) * size;
            masters.push(next);
            tables.extend((0..size / 4 - 1).map(|k| long(d, at + 4 * k)).take_while(|&s| s != FREE));
            next = long(d, at + size - 4);
        }
        if tables.len() != count || masters.len() != long(d, 72) as usize {
            return None;
        }
        let places: Vec<usize> = tables.iter().map(|&s| (s as usize).checked_add(1)?.checked_mul(size)).collect::<Option<_>>()?;
        let mut book = Book { size, sectors, fat: Vec::with_capacity(count * size / 4), places, masters, folder: Vec::new(), entries: Vec::new(), mini: Vec::new(), minis: Vec::new() };
        for &at in &book.places {
            book.fat.extend((0..size / 4).map(|k| long(d, at + 4 * k)));
        }
        book.folder = chain(&book.fat, long(d, 48)).0;
        for &s in &book.folder {
            let at = book.sector(s);
            for k in 0..size / 128 {
                let at = at + 128 * k;
                let Some(e) = d.get(at..at + 128) else { break };
                let big = if size == 4096 { long(e, 124) as u64 } else { 0 };
                book.entries.push(Entry { at, sort: e[66], start: long(e, 116), size: usize::try_from(long(e, 120) as u64 | big << 32).unwrap_or(usize::MAX) });
            }
        }
        if book.entries.first().is_none_or(|e| e.sort != 5) {
            return None;
        }
        book.minis = chain(&book.fat, long(d, 60)).0;
        for &s in &book.minis {
            let at = book.sector(s);
            book.mini.extend((0..size / 4).map(|k| long(d, at + 4 * k)));
        }
        Some(book)
    }

    fn streams(&self, small: bool) -> impl Iterator<Item = (u32, usize)> + '_ {
        self.entries.iter().enumerate().filter(move |(k, e)| (e.sort == 2 && (e.size < SMALL) == small || *k == 0 && !small) && e.size > 0).map(move |(_, e)| (e.start, e.size.div_ceil(if small { 64 } else { self.size })))
    }

    fn whole(&self, d: &[u8], deep: bool) -> Trace {
        let count = |n: usize| if n == 0 { usize::MAX } else { n };
        let mut list: Vec<(u32, usize)> = self.streams(false).collect();
        list.push((long(d, 48), if self.size == 4096 { count(long(d, 40) as usize) } else { usize::MAX }));
        if long(d, 64) > 0 {
            list.push((long(d, 60), long(d, 64) as usize));
        }
        let fixed = self.places.iter().map(|p| ((p / self.size - 1) as u32, TABLE)).chain(self.masters.iter().map(|&s| (s, MASTER)));
        Trace::run(&self.fat, &list, fixed, self.sectors, deep)
    }

    fn tiny(&self, deep: bool) -> Trace {
        let room = self.entries[0].size.div_ceil(64).min(self.mini.len());
        Trace::run(&self.mini[..room.max(self.mini.len().min(1))], &self.streams(true).collect::<Vec<_>>(), std::iter::empty(), usize::MAX, deep)
    }

    fn tree(&self, d: &[u8]) -> usize {
        let mut seen = vec![false; self.entries.len()];
        let (mut todo, mut bad) = (vec![0u32], 0);
        while let Some(k) = todo.pop() {
            let Some(e) = self.entries.get(k as usize) else { bad += 1; continue };
            if std::mem::replace(&mut seen[k as usize], true) || !matches!(e.sort, 1 | 2 | 5) || (e.sort == 5) != (k == 0) {
                bad += 1;
                continue;
            }
            let n = half(d, e.at + 64);
            if !(4..=64).contains(&n) || n % 2 == 1 || half(d, e.at + n - 2) != 0 || (0..n / 2 - 1).any(|i| half(d, e.at + 2 * i) == 0) || d[e.at + n..e.at + 64].iter().any(|&b| b != 0) || d[e.at + 67] > 1 {
                bad += 1;
            }
            todo.extend((0..3).map(|i| long(d, e.at + 68 + 4 * i)).filter(|&x| x != FREE));
        }
        bad + self.entries.iter().zip(&seen).filter(|(e, s)| e.sort != 0 && !**s).count()
    }
}

#[derive(Default)]
struct Trace {
    hard: usize,
    loose: usize,
    suspects: Vec<usize>,
}

impl Trace {
    fn run(fat: &[u32], chains: &[(u32, usize)], fixed: impl Iterator<Item = (u32, u32)>, room: usize, deep: bool) -> Trace {
        let mut t = Trace::default();
        let mut from: Vec<u32> = vec![FREE; fat.len()];
        for (s, mark) in fixed {
            match fat.get(s as usize) {
                Some(&m) if m == mark => from[s as usize] = s,
                Some(_) => { t.loose += 1; t.suspects.push(s as usize); from[s as usize] = s }
                None => t.hard += 1,
            }
        }
        for &(start, n) in chains {
            if !deep && t.hard > 0 {
                return t;
            }
            let (mut at, mut last, mut count) = (start, FREE, 0usize);
            while (at as usize) < fat.len() && (at as usize) < room && from[at as usize] == FREE {
                from[at as usize] = if last == FREE { at } else { last };
                last = at;
                count += 1;
                if count == n {
                    t.suspects.extend((fat[at as usize] != END).then_some(at as usize));
                }
                at = fat[at as usize];
            }
            if at != END || n != usize::MAX && count != n {
                t.hard += usize::from(at != END || count < n);
                t.loose += usize::from(at == END && count > n);
                t.suspects.extend((last != FREE).then_some(last as usize));
                t.suspects.extend(from.get(at as usize).filter(|&&f| f != FREE).map(|&f| f as usize));
            }
        }
        if !deep {
            t.loose += fat.iter().zip(&from).filter(|(&v, &f)| v != FREE && f == FREE).count();
            return t;
        }
        let pointed: std::collections::HashSet<u32> = fat.iter().copied().collect();
        let mut heads = 0;
        for (k, &v) in fat.iter().enumerate() {
            if v == FREE || from[k] != FREE {
                continue;
            }
            t.loose += 1;
            if t.loose < 64 {
                t.suspects.push(k);
            }
            if !pointed.contains(&(k as u32)) && heads < 8 {
                heads += 1;
                t.suspects.extend(fat.iter().enumerate().filter(|(_, &x)| (x ^ k as u32).count_ones() == 1).map(|(e, _)| e));
            }
        }
        t.suspects.sort_unstable();
        t.suspects.dedup();
        t
    }
}

fn faults(d: &[u8]) -> Option<(usize, usize)> {
    let b = Book::read(d)?;
    let tree = b.tree(d);
    if tree > 0 {
        return Some((tree, 0));
    }
    let whole = b.whole(d, false);
    if whole.hard > 0 {
        return Some((whole.hard, 0));
    }
    let tiny = b.tiny(false);
    Some((tiny.hard, whole.loose + tiny.loose))
}

fn flips(d: &[u8]) -> Option<Vec<u8>> {
    let mut places: Vec<usize> = (0..512).collect();
    if let Some(b) = Book::read(d) {
        if b.places.iter().any(|&p| d.get(p..p + b.size).is_some_and(|s| s.windows(24).any(|w| w.iter().all(|&x| x == 0)))) {
            return None;
        }
        let place = |list: &[usize], k: usize| list[k / (b.size / 4)] + 4 * (k % (b.size / 4));
        places.extend(b.whole(d, true).suspects.iter().flat_map(|&k| { let p = place(&b.places, k); p..p + 4 }));
        let minis: Vec<usize> = b.minis.iter().map(|&s| b.sector(s)).collect();
        places.extend(b.tiny(true).suspects.iter().flat_map(|&k| { let p = place(&minis, k); p..p + 4 }));
        places.extend(b.entries.iter().take(4096).flat_map(|e| (e.at..e.at + 80).chain(e.at + 116..e.at + 128)));
    }
    if places.len() * (d.len() / 64 + 256) > WORK {
        places.truncate(512);
    }
    let mut trial = d.to_vec();
    let mut best: Option<(usize, usize, u8)> = None;
    let mut tied = false;
    for at in places.into_iter().filter(|&p| p < d.len()) {
        for bit in 0..8 {
            trial[at] ^= 1 << bit;
            if let Some((0, loose)) = faults(&trial) {
                match best {
                    Some((l, ..)) if l < loose => (),
                    Some((l, a, m)) if l == loose => tied |= (a, m) != (at, 1 << bit),
                    _ => { best = Some((loose, at, 1 << bit)); tied = false }
                }
            }
            trial[at] ^= 1 << bit;
        }
    }
    let (_, at, mask) = best.filter(|_| !tied)?;
    trial[at] ^= mask;
    Some(trial)
}

fn relink(d: &[u8]) -> Option<Vec<u8>> {
    let b = Book::read(d)?;
    if b.tree(d) > 0 {
        return None;
    }
    let mut out = d.to_vec();
    let mut lists: Vec<(u32, usize)> = b.streams(false).collect();
    lists.push((long(d, 48), b.folder.len()));
    if long(d, 64) > 0 {
        lists.push((long(d, 60), long(d, 64) as usize));
    }
    let mut owner = vec![false; b.fat.len()];
    let mut mark = |k: u32| owner.get_mut(k as usize).is_some_and(|o| !std::mem::replace(o, true));
    for p in &b.places {
        mark((p / b.size - 1) as u32);
    }
    for &s in &b.masters {
        mark(s);
    }
    let whole = |c: &(u32, usize)| { let (l, good) = chain(&b.fat, c.0); (good && l.len() == c.1).then_some(l) };
    let mut done: Vec<Option<Vec<u32>>> = lists.iter().map(whole).collect();
    for list in done.iter().flatten() {
        if !list.iter().all(|&s| mark(s)) {
            return None;
        }
    }
    for (c, slot) in lists.iter().zip(&mut done).filter(|(_, s)| s.is_none()) {
        let mut list = Vec::with_capacity(c.1);
        let mut at = c.0;
        while list.len() < c.1 {
            if !mark(at) || at as usize >= b.sectors {
                return None;
            }
            list.push(at);
            let next = b.fat[at as usize];
            at = if next < LAST && next == at + 1 { next } else { at + 1 };
        }
        *slot = Some(list);
    }
    let mut set = |k: u32, v: u32| {
        let p = b.places[k as usize / (b.size / 4)] + 4 * (k as usize % (b.size / 4));
        if let Some(s) = out.get_mut(p..p + 4) {
            s.copy_from_slice(&v.to_le_bytes())
        }
    };
    for list in done.iter().flatten() {
        for (i, &s) in list.iter().enumerate() {
            set(s, list.get(i + 1).copied().unwrap_or(END));
        }
    }
    b.places.iter().for_each(|p| set((p / b.size - 1) as u32, TABLE));
    faults(&out).filter(|f| f.0 == 0).map(|_| out)
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    let make = |verdict, output, note: &str, detail| Mended { kind: "ole", verdict, output, note: note.into(), detail };
    let state = faults(d);
    if state.is_some_and(|s| s.0 == 0) && (state == Some((0, 0)) || flips(d).is_none_or(|o| faults(&o).is_none_or(|f| f.1 > 0))) {
        return make(Verdict::Healthy, None, "nothing wrong was found; this kind has no checksums, so a wrong bit inside the text cannot be seen", Detail::default());
    }
    let need = Book::read(d).map_or(0, |b| {
        let used = b.streams(false).filter_map(|(s, _)| chain(&b.fat, s).0.into_iter().max()).max().unwrap_or(0);
        b.sector(used) + b.size
    });
    if need > d.len() && need < d.len().saturating_mul(4) {
        let mut out = d.to_vec();
        out.resize(need, 0);
        if faults(&out).is_some_and(|f| f.0 == 0) {
            let p = d.len() as f64 / need as f64;
            let detail = Detail { percent: Some(p), fixed: vec![format!("the first {} of the file, which can be opened again", percent(p))], lost: vec![(format!("the last {}", percent(1. - p)), "the file stops too early".into())], sort: "partly", ..Detail::default() };
            return make(Verdict::Rebuilt, Some(out), "the part that is left can be opened again", detail);
        }
    }
    if let Some(out) = flips(d) {
        return make(Verdict::Likely, Some(out), "one flipped bit was put back, and every part fits together again", Detail::default());
    }
    if let Some(out) = relink(d) {
        let detail = Detail { fixed: vec!["everything in the file".into()], why: "the list that says which piece belongs where was damaged, so it was worked out from how such files are usually laid out".into(), sort: "guess", ..Detail::default() };
        return make(Verdict::Rebuilt, Some(out), "the list of pieces inside was damaged, and a new one was worked out", detail);
    }
    let mut m = Mended::plain("ole", Verdict::Broken, "no safe repair was found");
    m.detail.why = if state.is_none() { "the start, or the list of what is inside, is too damaged to read" } else { "the pieces inside no longer fit together" }.into();
    m
}
