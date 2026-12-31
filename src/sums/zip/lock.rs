use super::{checksum, crc32, deflate, fix_data, headers, le16, le32, name, Budget, Parts};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Opened {
    Fine,
    Fixed,
    Lucky,
    Refused,
    Damaged,
    Unreadable,
}

#[derive(Clone)]
struct Sha1 {
    h: [u32; 5],
    left: Vec<u8>,
    total: u64,
}

impl Sha1 {
    fn new() -> Self {
        Sha1 {
            h: [0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476, 0xc3d2e1f0],
            left: Vec::with_capacity(64),
            total: 0,
        }
    }
    fn block(h: &mut [u32; 5], b: &[u8]) {
        let mut w = [0u32; 80];
        for (v, c) in w.iter_mut().zip(b.chunks_exact(4)) {
            *v = u32::from_be_bytes([c[0], c[1], c[2], c[3]]);
        }
        for i in 16..80 {
            w[i] = (w[i - 3] ^ w[i - 8] ^ w[i - 14] ^ w[i - 16]).rotate_left(1);
        }
        let [mut a, mut b, mut c, mut d, mut e] = *h;
        for (i, &v) in w.iter().enumerate() {
            let (f, k) = match i {
                0..=19 => ((b & c) | (!b & d), 0x5a827999),
                20..=39 => (b ^ c ^ d, 0x6ed9eba1),
                40..=59 => ((b & c) | (b & d) | (c & d), 0x8f1bbcdc),
                _ => (b ^ c ^ d, 0xca62c1d6u32),
            };
            let t = a.rotate_left(5).wrapping_add(f).wrapping_add(e).wrapping_add(k).wrapping_add(v);
            e = d;
            d = c;
            c = b.rotate_left(30);
            b = a;
            a = t;
        }
        for (x, y) in h.iter_mut().zip([a, b, c, d, e]) {
            *x = x.wrapping_add(y);
        }
    }
    fn update(&mut self, mut d: &[u8]) {
        self.total += d.len() as u64;
        if !self.left.is_empty() {
            let n = (64 - self.left.len()).min(d.len());
            self.left.extend_from_slice(&d[..n]);
            d = &d[n..];
            if self.left.len() < 64 {
                return;
            }
            Self::block(&mut self.h, &self.left);
            self.left.clear();
        }
        let whole = d.len() / 64 * 64;
        for b in d[..whole].chunks_exact(64) {
            Self::block(&mut self.h, b);
        }
        self.left.extend_from_slice(&d[whole..]);
    }
    fn finish(mut self) -> [u8; 20] {
        let bits = self.total * 8;
        self.left.push(128);
        while self.left.len() % 64 != 56 {
            self.left.push(0);
        }
        self.left.extend_from_slice(&bits.to_be_bytes());
        for b in self.left.chunks_exact(64) {
            Self::block(&mut self.h, b);
        }
        let mut out = [0; 20];
        for (o, v) in out.chunks_exact_mut(4).zip(self.h) {
            o.copy_from_slice(&v.to_be_bytes());
        }
        out
    }
}

#[derive(Clone)]
struct Hmac {
    inner: Sha1,
    outer: Sha1,
}

impl Hmac {
    fn new(key: &[u8]) -> Self {
        let mut pad = [0u8; 64];
        if key.len() > 64 {
            let mut s = Sha1::new();
            s.update(key);
            pad[..20].copy_from_slice(&s.finish());
        } else {
            pad[..key.len()].copy_from_slice(key);
        }
        let (mut inner, mut outer) = (Sha1::new(), Sha1::new());
        inner.update(&pad.map(|b| b ^ 0x36));
        outer.update(&pad.map(|b| b ^ 0x5c));
        Hmac { inner, outer }
    }
    fn finish(self) -> [u8; 20] {
        let mut outer = self.outer;
        outer.update(&self.inner.finish());
        outer.finish()
    }
    fn sum(&self, d: &[u8]) -> [u8; 20] {
        let mut h = self.clone();
        h.inner.update(d);
        h.finish()
    }
}

fn stretch(password: &[u8], salt: &[u8], len: usize) -> Vec<u8> {
    let base = Hmac::new(password);
    let mut out = Vec::new();
    let mut i = 1u32;
    while out.len() < len {
        let mut first = salt.to_vec();
        first.extend_from_slice(&i.to_be_bytes());
        let mut u = base.sum(&first);
        let mut t = u;
        for _ in 1..1000 {
            u = base.sum(&u);
            t.iter_mut().zip(u).for_each(|(a, b)| *a ^= b);
        }
        out.extend_from_slice(&t);
        i += 1;
    }
    out.truncate(len);
    out
}

fn double(v: u8) -> u8 {
    (v << 1) ^ if v & 128 != 0 { 0x1b } else { 0 }
}

struct Aes {
    keys: Vec<[u8; 16]>,
    sbox: [u8; 256],
}

impl Aes {
    fn new(key: &[u8]) -> Self {
        let mut sbox = [0u8; 256];
        let (mut p, mut q) = (1u8, 1u8);
        loop {
            p ^= double(p);
            q ^= q << 1;
            q ^= q << 2;
            q ^= q << 4;
            if q & 128 != 0 {
                q ^= 9;
            }
            sbox[p as usize] =
                q ^ q.rotate_left(1) ^ q.rotate_left(2) ^ q.rotate_left(3) ^ q.rotate_left(4) ^ 0x63;
            if p == 1 {
                break;
            }
        }
        sbox[0] = 0x63;
        let n = key.len() / 4;
        let mut words: Vec<[u8; 4]> = key.chunks_exact(4).map(|c| [c[0], c[1], c[2], c[3]]).collect();
        let mut round = 1u8;
        for i in n..4 * (n + 7) {
            let mut t = words[i - 1];
            if i % n == 0 {
                t.rotate_left(1);
                t = t.map(|b| sbox[b as usize]);
                t[0] ^= round;
                round = double(round);
            } else if n > 6 && i % n == 4 {
                t = t.map(|b| sbox[b as usize]);
            }
            let old = words[i - n];
            words.push([0, 1, 2, 3].map(|k| t[k] ^ old[k]));
        }
        let keys = words
            .chunks_exact(4)
            .map(|w| {
                let mut k = [0; 16];
                k.chunks_exact_mut(4).zip(w).for_each(|(a, b)| a.copy_from_slice(b));
                k
            })
            .collect();
        Aes { keys, sbox }
    }
    fn block(&self, mut s: [u8; 16]) -> [u8; 16] {
        let last = self.keys.len() - 1;
        for (r, key) in self.keys.iter().enumerate() {
            if r > 0 {
                let old = s;
                for (i, v) in s.iter_mut().enumerate() {
                    *v = self.sbox[old[(i + 4 * (i % 4)) % 16] as usize];
                }
                if r < last {
                    for c in s.chunks_exact_mut(4) {
                        let all = c[0] ^ c[1] ^ c[2] ^ c[3];
                        let first = c[0];
                        for i in 0..4 {
                            let next = if i == 3 { first } else { c[i + 1] };
                            c[i] ^= all ^ double(c[i] ^ next);
                        }
                    }
                }
            }
            s.iter_mut().zip(key).for_each(|(a, b)| *a ^= b);
        }
        s
    }
    fn stream(&self, d: &mut [u8]) {
        for (i, chunk) in d.chunks_mut(16).enumerate() {
            let pad = self.block((i as u128 + 1).to_le_bytes());
            chunk.iter_mut().zip(pad).for_each(|(a, b)| *a ^= b);
        }
    }
}

#[derive(Clone, Copy)]
struct Keys([u32; 3]);

struct Old {
    table: [u32; 256],
    start: Keys,
}

impl Old {
    fn new(password: &[u8]) -> Self {
        let mut table = [0u32; 256];
        for (i, v) in table.iter_mut().enumerate() {
            *v = (0..8).fold(i as u32, |c, _| (c >> 1) ^ if c & 1 != 0 { 0xedb88320 } else { 0 });
        }
        let mut old = Old {
            table,
            start: Keys([0x12345678, 0x23456789, 0x34567890]),
        };
        let mut keys = old.start;
        for &b in password {
            old.step(&mut keys, b);
        }
        old.start = keys;
        old
    }
    fn step(&self, k: &mut Keys, plain: u8) {
        let crc = |c: u32, b: u8| (c >> 8) ^ self.table[(c as u8 ^ b) as usize];
        k.0[0] = crc(k.0[0], plain);
        k.0[1] = k.0[1].wrapping_add(k.0[0] & 255).wrapping_mul(134775813).wrapping_add(1);
        k.0[2] = crc(k.0[2], (k.0[1] >> 24) as u8);
    }
    fn open(&self, k: &mut Keys, byte: u8) -> u8 {
        let t = (k.0[2] | 2) as u16;
        let plain = byte ^ (t.wrapping_mul(t ^ 1) >> 8) as u8;
        self.step(k, plain);
        plain
    }
}

struct Item {
    name: String,
    start: usize,
    len: usize,
    method: usize,
    size: usize,
    crc: u32,
    check: [u8; 2],
    lock: Lock,
}

enum Lock {
    Open,
    Old,
    Aes { strength: usize, summed: bool },
}

fn items(d: &[u8]) -> Option<Vec<Item>> {
    headers::rows(d)?
        .into_iter()
        .map(|(c, p)| {
            let flags = le16(d, c + 8);
            let mut method = le16(d, c + 10);
            let end = c + 46 + le16(d, c + 28) + le16(d, c + 30);
            let mut q = c + 46 + le16(d, c + 28);
            let mut lock = if flags & 1 != 0 { Lock::Old } else { Lock::Open };
            if method == 99 {
                while q + 4 <= end && le16(d, q) != 0x9901 {
                    q += 4 + le16(d, q + 2);
                }
                let e = d.get(q..q + 11).filter(|_| q + 11 <= end)?;
                let strength = e[8] as usize;
                if !(1..=3).contains(&strength) || flags & 1 == 0 {
                    return None;
                }
                method = le16(e, 9);
                lock = Lock::Aes {
                    strength,
                    summed: le16(e, 4) == 1,
                };
            }
            let start = p + 30 + le16(d, p + 26) + le16(d, p + 28);
            let len = le32(d, c + 20) as usize;
            let crc = le32(d, c + 16);
            d.get(start..start.checked_add(len)?)?;
            matches!(method, 0 | 8).then(|| Item {
                name: name(&d[c + 46..c + 46 + le16(d, c + 28)]),
                start,
                len,
                method,
                size: le32(d, c + 24) as usize,
                crc,
                check: [(crc >> 24) as u8, d[p + 11]],
                lock,
            })
        })
        .collect()
}

fn right(i: &Item, plain: &[u8], budget: &mut Budget) -> bool {
    if i.method == 0 {
        return plain.len() == i.size && crc32(plain) == i.crc;
    }
    checksum(i.method, plain, budget) == Some((i.size, i.crc))
}

fn sealed(i: &Item, d: &mut [u8], password: &[u8], strength: usize, summed: bool, alone: bool, budget: &mut Budget) -> Opened {
    let (salt, key) = (4 + 4 * strength, 8 + 8 * strength);
    let Some(body) = i.len.checked_sub(salt + 12) else {
        return Opened::Damaged;
    };
    let derive = |s: &[u8]| {
        let k = stretch(password, s, 2 * key + 2);
        let check = [k[2 * key], k[2 * key + 1]];
        (k, check)
    };
    let (head, rest) = d.split_at_mut(salt + 2);
    let (data, seal) = rest.split_at_mut(body);
    let (mut keys, mut check) = derive(&head[..salt]);
    let mut changed = false;
    let mut mac = Hmac::new(&keys[key..2 * key]);
    let mut sum = mac.sum(data);
    if check != head[salt..] && sum[..10] != *seal {
        if !alone {
            return Opened::Refused;
        }
        let mut found = false;
        for bit in 0..salt * 8 {
            head[bit / 8] ^= 1 << (bit % 8);
            (keys, check) = derive(&head[..salt]);
            if check == head[salt..] {
                mac = Hmac::new(&keys[key..2 * key]);
                sum = mac.sum(data);
                if sum[..10] == *seal {
                    found = true;
                    break;
                }
            }
            head[bit / 8] ^= 1 << (bit % 8);
        }
        return if found { Opened::Fixed } else { Opened::Refused };
    }
    if check != head[salt..] {
        head[salt..].copy_from_slice(&check);
        changed = true;
    }
    if sum[..10] == *seal {
        return if changed { Opened::Fixed } else { Opened::Fine };
    }
    let aes = Aes::new(&keys[..key]);
    if summed {
        aes.stream(data);
        let whole = right(i, data, budget);
        let fixed = whole || fix_data(i.method, data, i.size, i.crc, budget).is_some();
        aes.stream(data);
        sum = mac.sum(data);
        if whole {
            seal.copy_from_slice(&sum[..10]);
            return Opened::Fixed;
        }
        return if fixed && sum[..10] == *seal { Opened::Fixed } else { Opened::Damaged };
    }
    let near = sum.iter().zip(seal.iter()).map(|(a, b)| (a ^ b).count_ones()).sum::<u32>();
    if near <= 2 {
        seal.copy_from_slice(&sum[..10]);
        return Opened::Fixed;
    }
    if budget.spend(data.len().saturating_mul(data.len()).saturating_mul(4)).is_none() {
        return Opened::Damaged;
    }
    let mut before = mac.clone();
    for at in (0..data.len()).step_by(64) {
        let end = (at + 64).min(data.len());
        for bit in at * 8..end * 8 {
            data[bit / 8] ^= 1 << (bit % 8);
            let mut trial = before.clone();
            trial.inner.update(&data[at..]);
            if trial.finish()[..10] == *seal {
                return Opened::Fixed;
            }
            data[bit / 8] ^= 1 << (bit % 8);
        }
        before.inner.update(&data[at..end]);
    }
    Opened::Damaged
}

fn older(i: &Item, d: &mut [u8], old: &Old, sure: bool, budget: &mut Budget) -> Opened {
    if d.len() < 12 {
        return Opened::Damaged;
    }
    let mut keys = old.start;
    let mut states = Vec::with_capacity(d.len());
    let mut plain = Vec::with_capacity(d.len());
    for &b in d.iter() {
        states.push(keys);
        plain.push(old.open(&mut keys, b));
    }
    if right(i, &plain[12..], budget) {
        return Opened::Fine;
    }
    let likely = i.check.contains(&plain[11]);
    let end = if !likely {
        12
    } else if i.method == 8 {
        (12 + deflate::reach(&plain[12..], i.size, budget) / 8 + 2).min(d.len())
    } else {
        d.len()
    };
    let mut trial = plain.clone();
    for at in (0..end).rev() {
        for bit in 0..8 {
            if budget.spend(d.len() - at).is_none() {
                return if sure || likely { Opened::Damaged } else { Opened::Refused };
            }
            let mut keys = states[at];
            trial[at] = old.open(&mut keys, d[at] ^ (1 << bit));
            for k in at + 1..d.len() {
                trial[k] = old.open(&mut keys, d[k]);
            }
            if right(i, &trial[12..], budget) {
                d[at] ^= 1 << bit;
                return Opened::Fixed;
            }
        }
        trial[at..].copy_from_slice(&plain[at..]);
    }
    if sure {
        Opened::Damaged
    } else {
        Opened::Refused
    }
}

pub(crate) fn open(d: &mut [u8], password: &[u8], budget: &mut Budget, parts: &mut Parts) -> Opened {
    let Some(items) = items(d) else {
        return Opened::Unreadable;
    };
    let old = Old::new(password);
    let locked = items.iter().filter(|i| !matches!(i.lock, Lock::Open)).count();
    let mut states = vec![None; items.len()];
    let mut sure = false;
    for round in 0..2 {
        for (i, state) in items.iter().zip(states.iter_mut()) {
            if state.is_some_and(|s| s != Opened::Refused) {
                continue;
            }
            let data = &mut d[i.start..i.start + i.len];
            let result = match i.lock {
                Lock::Open if right(i, data, budget) => Opened::Fine,
                Lock::Open => match fix_data(i.method, data, i.size, i.crc, budget) {
                    Some(()) => Opened::Fixed,
                    None => Opened::Damaged,
                },
                Lock::Old => older(i, data, &old, sure, budget),
                Lock::Aes { strength, summed } => {
                    sealed(i, data, password, strength, summed, sure || locked == 1, budget)
                }
            };
            sure |= !matches!(i.lock, Lock::Open) && matches!(result, Opened::Fine | Opened::Fixed);
            *state = Some(result);
        }
        if !sure || round == 1 || !states.contains(&Some(Opened::Refused)) {
            break;
        }
    }
    if !sure {
        return Opened::Refused;
    }
    for (i, s) in items.iter().zip(&states) {
        if matches!(s, Some(Opened::Fine | Opened::Fixed)) {
            parts.intact.push(i.name.clone());
        } else {
            parts.damaged.push(i.name.clone());
        }
    }
    if !parts.damaged.is_empty() {
        Opened::Damaged
    } else if states.contains(&Some(Opened::Fixed)) {
        Opened::Fixed
    } else {
        Opened::Fine
    }
}
