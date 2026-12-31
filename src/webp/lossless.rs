use crate::sums::shared;
use std::collections::HashMap;
use std::sync::OnceLock;

type Pixel = [u8; 4];
const ORDER: [usize; 19] = [
    17, 18, 0, 1, 2, 3, 4, 5, 16, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
];

struct Bits<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl Bits<'_> {
    fn read(&mut self, n: usize) -> Option<usize> {
        if self.pos.checked_add(n)? > self.bytes.len().checked_mul(8)? {
            return None;
        }
        let v = self.peek() & ((1 << n) - 1);
        self.pos += n;
        Some(v as usize)
    }
    fn peek(&self) -> u64 {
        let p = self.pos / 8;
        let v = match self.bytes.get(p..p + 8) {
            Some(s) => u64::from_le_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]]),
            None => self.bytes[p.min(self.bytes.len())..].iter().rev().fold(0, |v, &b| v << 8 | b as u64),
        };
        v >> (self.pos % 8)
    }
    fn prefix(&mut self, k: usize) -> Option<usize> {
        if k < 4 {
            return Some(k + 1);
        }
        let n = (k >> 1) - 1;
        Some(((2 + (k & 1)) << n) + self.read(n)? + 1)
    }
}

struct Tree {
    count: [usize; 16],
    values: Vec<usize>,
    quick: Vec<(u16, u8)>,
}

impl Tree {
    fn build(lengths: &[usize]) -> Option<Self> {
        let mut count = [0; 16];
        let mut values = Vec::new();
        let mut left = 1;
        for i in 1..=15 {
            for (symbol, &n) in lengths.iter().enumerate() {
                if i == n {
                    values.push(symbol);
                    count[i] += 1
                }
            }
            left = 2 * left - count[i] as i32;
            if left < 0 {
                return None;
            }
        }
        if left != 0 && values.len() != 1 {
            return None;
        }
        let mut quick = vec![(0, 0); 256];
        let (mut code, mut at) = (0usize, 0);
        for len in 1..=8 {
            code <<= 1;
            for _ in 0..count[len] {
                let turned = code.reverse_bits() >> (usize::BITS as usize - len);
                for k in (turned..256).step_by(1 << len) {
                    quick[k] = (values[at] as u16, len as u8);
                }
                code += 1;
                at += 1;
            }
        }
        Some(Self { count, values, quick })
    }

    fn symbol(&self, b: &mut Bits) -> Option<usize> {
        if self.values.len() == 1 {
            return Some(self.values[0]);
        }
        let (value, len) = self.quick[b.peek() as usize & 255];
        if len > 0 && b.pos + len as usize <= b.bytes.len() * 8 {
            b.pos += len as usize;
            return Some(value as usize);
        }
        let (mut code, mut offset) = (0, 0);
        for &n in &self.count[1..] {
            code = code * 2 + b.read(1)?;
            if code < n {
                return Some(self.values[offset + code]);
            }
            code -= n;
            offset += n;
        }
        None
    }

    fn read(b: &mut Bits, size: usize) -> Option<Self> {
        let mut lengths = vec![0; size];
        if b.read(1)? != 0 {
            let pair = b.read(1)?;
            let width = if b.read(1)? == 1 { 8 } else { 1 };
            *lengths.get_mut(b.read(width)?)? = 1;
            if pair == 1 {
                *lengths.get_mut(b.read(8)?)? = 1
            }
        } else {
            let mut lens = [0; 19];
            for &k in &ORDER[..4 + b.read(4)?] {
                lens[k] = b.read(3)?
            }
            let tree = Self::build(&lens)?;
            let limit = if b.read(1)? == 0 {
                size
            } else {
                let n = 2 + 2 * b.read(3)?;
                2 + b.read(n)?
            };
            if limit > size {
                return None;
            }
            let (mut p, mut last) = (0, 8);
            for _ in 0..limit {
                if p == size {
                    break;
                }
                let sym = tree.symbol(b)?;
                let (value, repeat) = match sym {
                    16 => (last, 3 + b.read(2)?),
                    17 => (0, 3 + b.read(3)?),
                    18 => (0, 11 + b.read(7)?),
                    _ => (sym, 1),
                };
                if value != 0 {
                    last = value
                }
                lengths.get_mut(p..p + repeat)?.fill(value);
                p += repeat;
            }
        }
        Self::build(&lengths)
    }
}

fn distance(code: usize, w: usize) -> usize {
    if code > 120 {
        return code - 120;
    }
    static PLANE: OnceLock<Vec<(i32, i32)>> = OnceLock::new();
    let &(x, y) = &PLANE.get_or_init(|| {
        let mut points = vec![];
        for y in 0..8 {
            for x in -7..=8 {
                if y > 0 || x > 0 {
                    points.push((x, y))
                }
            }
        }
        points.sort_by_key(|&(x, y)| (x * x + y * y, -y, -x));
        points
    })[code - 1];
    (y * w as i32 + x).max(1) as usize
}

struct Plan {
    cache: usize,
    group_bits: usize,
    cols: usize,
    map: Vec<Pixel>,
    tables: Vec<[Tree; 5]>,
}

impl Plan {
    fn group(&self, at: usize, w: usize) -> &[Tree; 5] {
        if self.map.is_empty() {
            return &self.tables[0];
        }
        let p = self.map[((at / w) >> self.group_bits) * self.cols + ((at % w) >> self.group_bits)];
        &self.tables[p[1] as usize + 256 * p[2] as usize]
    }
}

fn stream(b: &mut Bits, w: usize, h: usize, main: bool, out: &mut Vec<Pixel>) -> Option<()> {
    let plan = plan(b, w, h, main)?;
    pixels(b, &plan, w, h, out)
}

fn plan(b: &mut Bits, w: usize, h: usize, main: bool) -> Option<Plan> {
    let cache_bits = b.read(1)?;
    let bits = if cache_bits == 0 {
        0
    } else {
        let k = b.read(4)?;
        if !(1..=11).contains(&k) {
            return None;
        }
        k
    };
    let cache = if bits == 0 { 0 } else { 1 << bits };
    let mut map = vec![];
    let mut group_bits = 0;
    let mut cols = 0;
    let mut groups = 1;
    if main && b.read(1)? == 1 {
        group_bits = 2 + b.read(3)?;
        cols = w.div_ceil(1 << group_bits);
        stream(b, cols, h.div_ceil(1 << group_bits), false, &mut map)?;
        groups = 1 + map
            .iter()
            .map(|p| p[1] as usize + 256 * p[2] as usize)
            .max()?;
        if groups > 2048 {
            return None;
        }
    }
    let mut tables = Vec::new();
    for _ in 0..groups {
        tables.push([
            Tree::read(b, 280 + cache)?,
            Tree::read(b, 256)?,
            Tree::read(b, 256)?,
            Tree::read(b, 256)?,
            Tree::read(b, 40)?,
        ]);
    }
    Some(Plan { cache, group_bits, cols, map, tables })
}

fn pixels(b: &mut Bits, plan: &Plan, w: usize, h: usize, out: &mut Vec<Pixel>) -> Option<()> {
    let mut cache = vec![[0; 4]; plan.cache];
    let bits = plan.cache.trailing_zeros() as usize * usize::from(plan.cache > 0);
    while out.len() < w * h {
        let at = out.len();
        let t = plan.group(at, w);
        let code = t[0].symbol(b)?;
        if code < 256 {
            let red = t[1].symbol(b)? as u8;
            let blue = t[2].symbol(b)? as u8;
            out.push([blue, code as u8, red, t[3].symbol(b)? as u8]);
        } else if code < 280 {
            let n = b.prefix(code - 256)?;
            let prefix = t[4].symbol(b)?;
            let back = distance(b.prefix(prefix)?, w);
            if back > at || n > w * h - at {
                return None;
            }
            for i in at..at + n {
                out.push(out[i - back])
            }
        } else {
            out.push(*cache.get(code - 280)?)
        }
        if bits > 0 {
            for px in &out[at..] {
                let key = u32::from_le_bytes(*px).wrapping_mul(0x1e35a7bd) >> (32 - bits);
                cache[key as usize] = *px;
            }
        }
    }
    Some(())
}

fn avg(a: Pixel, b: Pixel) -> Pixel {
    std::array::from_fn(|i| ((a[i] as u16 + b[i] as u16) / 2) as u8)
}
fn predict(mode: u8, l: Pixel, t: Pixel, tl: Pixel, tr: Pixel) -> Option<Pixel> {
    let clamp = |x: i32| x.clamp(0, 255) as u8;
    Some(match mode {
        0 => [0, 0, 0, 255],
        1 => l,
        2 => t,
        3 => tr,
        4 => tl,
        5 => avg(avg(l, tr), t),
        6 => avg(l, tl),
        7 => avg(l, t),
        8 => avg(tl, t),
        9 => avg(t, tr),
        10 => avg(avg(l, tl), avg(t, tr)),
        11 => {
            let dist = |a: Pixel| (0..4).map(|i| a[i].abs_diff(tl[i]) as u32).sum::<u32>();
            if dist(t) < dist(l) {
                l
            } else {
                t
            }
        }
        12 => std::array::from_fn(|i| clamp(l[i] as i32 + t[i] as i32 - tl[i] as i32)),
        13 => std::array::from_fn(|i| {
            let a = (t[i] as i32 + l[i] as i32) / 2;
            clamp(a + (a - tl[i] as i32) / 2)
        }),
        _ => return None,
    })
}
fn add(a: Pixel, b: Pixel) -> Pixel {
    std::array::from_fn(|i| a[i].wrapping_add(b[i]))
}

pub(super) struct Image {
    pub pixels: Vec<Pixel>,
    pub end: usize,
    pub complete: bool,
}

type Step = (usize, usize, usize, Vec<Pixel>);

fn front(b: &mut Bits, width: usize, h: usize) -> Option<(Vec<Step>, usize)> {
    let mut transforms = vec![];
    let mut seen = [false; 4];
    let mut w = width;
    while b.read(1)? == 1 {
        let kind = b.read(2)?;
        if std::mem::replace(&mut seen[kind], true) {
            return None;
        }
        let mut map = vec![];
        let mut bits = 0;
        let original = w;
        if kind < 2 {
            bits = 2 + b.read(3)?;
            stream(
                b,
                w.div_ceil(1 << bits),
                h.div_ceil(1 << bits),
                false,
                &mut map,
            )?;
        } else if kind == 3 {
            let n = 1 + b.read(8)?;
            stream(b, n, 1, false, &mut map)?;
            for i in 1..n {
                map[i] = add(map[i], map[i - 1])
            }
            bits = match n {
                1..=2 => 3,
                3..=4 => 2,
                5..=16 => 1,
                _ => 0,
            };
            w = w.div_ceil(1 << bits);
        }
        transforms.push((kind, original, bits, map))
    }
    Some((transforms, w))
}

pub(super) fn decode(data: &[u8], width: usize, h: usize) -> Option<Image> {
    let mut b = Bits { bytes: data, pos: 0 };
    let (transforms, mut w) = front(&mut b, width, h)?;
    let mut px = vec![];
    let complete = stream(&mut b, w, h, true, &mut px).is_some();
    let rows = px.len() / w;
    px.truncate(rows * w);
    if rows == 0 {
        return None;
    }
    for (kind, original, bits, map) in transforms.into_iter().rev() {
        if kind == 3 {
            let stride = 8 >> bits;
            let mask = 255 >> (8 - stride);
            let mut unpack = Vec::with_capacity(original * rows);
            for y in 0..rows {
                for x in 0..original {
                    let k = (px[y * w + (x >> bits)][1] >> ((x % (1 << bits)) * stride)) & mask;
                    unpack.push(map.get(k as usize).copied().unwrap_or([0; 4]));
                }
            }
            w = original;
            px = unpack;
            continue;
        }
        for i in 0..px.len() {
            let (x, y) = (i % w, i / w);
            let mut p = px[i];
            if kind == 2 {
                p[0] = p[0].wrapping_add(p[1]);
                p[2] = p[2].wrapping_add(p[1]);
            } else {
                let field = map[(y >> bits) * w.div_ceil(1 << bits) + (x >> bits)];
                if kind == 1 {
                    let delta = |c: u8, x: u8| ((c as i8 as i32 * x as i8 as i32) >> 5) as u8;
                    p[2] = p[2].wrapping_add(delta(field[0], p[1]));
                    p[0] = p[0]
                        .wrapping_add(delta(field[1], p[1]))
                        .wrapping_add(delta(field[2], p[2]));
                } else {
                    let v = if i == 0 {
                        [0, 0, 0, 255]
                    } else if y == 0 {
                        px[i - 1]
                    } else if x == 0 {
                        px[i - w]
                    } else {
                        predict(field[1], px[i - 1], px[i - w], px[i - w - 1], px[i - w + 1])?
                    };
                    p = add(p, v);
                }
            }
            px[i] = p;
        }
    }
    Some(Image {
        pixels: px,
        end: b.pos,
        complete,
    })
}

struct Path {
    turns: Vec<(u32, u32)>,
    index: Vec<u32>,
    ends: Vec<i64>,
}

struct Hunt<'a> {
    plan: &'a Plan,
    w: usize,
    all: usize,
    bits: usize,
    path: &'a Path,
}

fn step(b: &mut Bits, plan: &Plan, at: usize, w: usize) -> Option<usize> {
    let t = plan.group(at, w);
    let code = t[0].symbol(b)?;
    if code < 256 {
        t[1].symbol(b)?;
        t[2].symbol(b)?;
        t[3].symbol(b)?;
        return Some(1);
    }
    if code >= 280 {
        return Some(1);
    }
    let n = b.prefix(code - 256)?;
    let far = t[4].symbol(b)?;
    (distance(b.prefix(far)?, w) <= at).then_some(n)
}

pub(super) fn blank(bytes: &[u8], from: usize) -> bool {
    if from > bytes.len() * 8 {
        return from < bytes.len() * 8 + 17;
    }
    from + 7 >= bytes.len() * 8 && (from == bytes.len() * 8 || bytes[from / 8] >> (from % 8) == 0)
}

impl Path {
    fn new(bytes: &[u8], start: usize, plan: &Plan, w: usize, all: usize) -> Self {
        let mut b = Bits { bytes, pos: start };
        let mut p = Path { turns: Vec::new(), index: vec![u32::MAX; bytes.len() * 8 + 1], ends: Vec::new() };
        let mut at = 0;
        loop {
            p.index[b.pos] = p.turns.len() as u32;
            p.turns.push((b.pos as u32, at as u32));
            if blank(bytes, b.pos) {
                p.ends.push(all as i64 - at as i64);
            }
            let was = b.pos;
            let place = if plan.map.is_empty() { at } else if at < all { at } else { break };
            match step(&mut b, plan, place.min(all - 1), w) {
                Some(n) if b.pos > was && at + n < 2 * all => at += n,
                Some(n) if at + n <= all => {
                    at += n;
                    p.turns.pop();
                }
                _ => break,
            }
        }
        p
    }
}

impl Hunt<'_> {
    fn fits(&self, d: &[u8], bit: usize, memo: &mut HashMap<(u32, i64), bool>) -> bool {
        let turns = &self.path.turns;
        let i = turns.partition_point(|t| t.0 as usize <= bit).saturating_sub(1);
        let mut b = Bits { bytes: d, pos: turns[i].0 as usize };
        let mut at = turns[i].1 as usize;
        let mut seen = Vec::new();
        let answer = loop {
            if at >= self.all {
                break at == self.all && b.pos <= self.path.index.len() && blank(d, b.pos);
            }
            if b.pos > bit {
                let j = self.path.index[b.pos];
                if j != u32::MAX {
                    let shift = at as i64 - turns[j as usize].1 as i64;
                    if shift == 0 {
                        break self.path.ends.contains(&0);
                    }
                    if self.plan.map.is_empty() {
                        break self.path.ends.contains(&shift);
                    }
                    if j % 32 == 0 {
                        if let Some(&known) = memo.get(&(j, shift)) {
                            break known;
                        }
                        seen.push((j, shift));
                    }
                }
            }
            match step(&mut b, self.plan, at, self.w) {
                Some(n) => at += n,
                None => break false,
            }
        };
        if memo.len() < 4_000_000 {
            memo.extend(seen.into_iter().map(|s| (s, answer)));
        }
        answer
    }
}

pub(super) fn rough(px: &[Pixel], w: usize) -> u64 {
    let gap = |a: &Pixel, b: &Pixel| (0..4).map(|k| u64::from(a[k].abs_diff(b[k]))).sum::<u64>();
    let down: u64 = px.iter().zip(&px[w.min(px.len())..]).map(|(a, b)| gap(a, b)).sum();
    down + px.chunks_exact(w).flat_map(|r| r.windows(2)).map(|p| gap(&p[0], &p[1])).sum::<u64>()
}

pub(super) enum Hit {
    Sure(usize),
    Maybe(usize),
}

pub(super) fn hunt(bytes: &[u8], width: usize, h: usize) -> Option<Hit> {
    let n = bytes.len() * 8;
    if bytes.len() > 6 << 20 {
        return None;
    }
    let mut b = Bits { bytes, pos: 0 };
    let head = front(&mut b, width, h);
    let main = head.as_ref().and_then(|(_, w)| Some((plan(&mut b, *w, h, true)?, *w)));
    let start = b.pos;
    let mut list: Vec<usize> = Vec::new();
    if let Some((plan, w)) = &main {
        let all = w * h;
        let path = Path::new(bytes, start, plan, *w, all);
        let stop = path.turns.last().map_or(n, |t| t.0 as usize + 64).min(n);
        let hunt = Hunt { plan, w: *w, all, bits: stop - start, path: &path };
        let hits = shared(hunt.bits, |range| {
            let mut trial = bytes.to_vec();
            let mut memo = HashMap::new();
            let mut found = Vec::new();
            for bit in range.rev().map(|k| k + start) {
                trial[bit / 8] ^= 1 << (bit % 8);
                if hunt.fits(&trial, bit, &mut memo) {
                    found.push(bit);
                }
                trial[bit / 8] ^= 1 << (bit % 8);
            }
            found
        });
        list.extend(hits);
    }
    let most = (300_000_000 / (width * h + bytes.len())).clamp(24, 4000) / if cfg!(target_arch = "wasm32") { 6 } else { 1 };
    let score = |list: &[usize]| {
        shared(list.len(), |range| {
            let mut trial = bytes.to_vec();
            let mut found = Vec::new();
            for &bit in &list[range] {
                trial[bit / 8] ^= 1 << (bit % 8);
                if let Some(im) = decode(&trial, width, h).filter(|im| im.complete && blank(bytes, im.end)) {
                    found.push((rough(&im.pixels, width), bit));
                }
                trial[bit / 8] ^= 1 << (bit % 8);
            }
            found
        })
    };
    list.sort_unstable();
    let mut scores = score(&(0..start.min(n).min(8 * most)).collect::<Vec<_>>());
    if list.len() <= most {
        scores.extend(score(&list));
    } else {
        let gap = list.len().div_ceil(most / 3);
        let mut coarse = score(&list.iter().copied().step_by(gap).collect::<Vec<_>>());
        coarse.sort_unstable();
        let near = 2 * gap;
        let mut wide = Vec::new();
        for &(_, bit) in coarse.iter().take((most / 3 / near).clamp(2, 6)) {
            let k = list.partition_point(|&b| b < bit);
            wide.extend_from_slice(&list[k.saturating_sub(near)..(k + near).min(list.len())]);
        }
        wide.sort_unstable();
        wide.dedup();
        scores.extend(score(&wide));
    }
    scores.sort_unstable();
    scores.dedup();
    match scores[..] {
        [] => None,
        [(_, bit)] => Some(Hit::Sure(bit)),
        [(a, bit), (b, _), ..] => Some(if b as f64 > a as f64 * 1.02 + 200. { Hit::Sure(bit) } else { Hit::Maybe(bit) }),
    }
}

#[derive(Default)]
struct Writer {
    data: Vec<u8>,
    pos: usize,
}

impl Writer {
    fn put(&mut self, v: usize, n: usize) {
        for i in 0..n {
            if self.pos % 8 == 0 {
                self.data.push(0)
            }
            self.data[self.pos / 8] |= (((v >> i) & 1) as u8) << (self.pos % 8);
            self.pos += 1;
        }
    }
}

pub(super) fn encode(pixels: &[Pixel], w: usize, h: usize) -> Vec<u8> {
    let mut b = Writer::default();
    b.put(47, 8);
    b.put(w - 1, 14);
    b.put(h - 1, 14);
    b.put(pixels.iter().any(|p| p[3] != 255) as usize, 1);
    b.put(0, 6);
    for channel in 0..4 {
        b.put(0, 1);
        b.put(8, 4);
        for &n in &ORDER[..12] {
            b.put(usize::from(n == 0 || n == 8), 3)
        }
        b.put(0, 1);
        for _ in 0..256 {
            b.put(1, 1)
        }
        if channel == 0 {
            b.put(0, 24)
        }
    }
    b.put(1, 4);
    for p in pixels {
        for i in [1, 2, 0, 3] {
            b.put(p[i].reverse_bits() as usize, 8)
        }
    }
    let mut d = b"RIFF".to_vec();
    d.extend_from_slice(&((12 + b.data.len().next_multiple_of(2)) as u32).to_le_bytes());
    d.extend_from_slice(b"WEBPVP8L");
    d.extend_from_slice(&(b.data.len() as u32).to_le_bytes());
    d.extend(b.data);
    if d.len() % 2 != 0 {
        d.push(0)
    }
    d
}
