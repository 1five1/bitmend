use super::inflate::{dynamic_tables, Bits, DBASE, DEXT, LBASE, LEXT};
use super::{be32, crc32, for_each_syndrome, header_loose, parse_ihdr, SIGNATURE};

const MAX_TWO: usize = 128 * 1024;
const MAX_THREE: usize = 1800;
pub(super) const MAX_LARGE_THREE: usize = 6144;
const MAX_DYNAMIC: usize = 32 << 10;
const MAX_PROBES: usize = 12_000_000;
const MAX_TOKENS: usize = 500_000;
const MAX_FOUR: usize = 128;
const EMPTY: u32 = u32::MAX;
type Emit<'a> = dyn FnMut(&[usize]) -> bool + 'a;

struct Buckets {
    heads: Vec<u32>,
    links: Vec<u32>,
}
impl Buckets {
    fn new(count: usize) -> Self {
        Self {
            heads: vec![EMPTY; 2 * count.next_power_of_two()],
            links: vec![EMPTY; count],
        }
    }

    fn add(&mut self, key: u32, index: usize) {
        let bucket = (key as usize) & (self.heads.len() - 1);
        self.links[index] = std::mem::replace(&mut self.heads[bucket], index as u32);
    }

    #[inline]
    fn first(&self, key: u32) -> u32 {
        self.heads[(key as usize) & (self.heads.len() - 1)]
    }
}

fn pairs(s: &[u32], target: u32, emit: &mut Emit<'_>) -> bool {
    let mut table = Buckets::new(s.len());
    for j in (0..s.len() - 1).rev() {
        table.add(s[j + 1], j + 1);
        let need = target ^ s[j];
        let mut k = table.first(need);
        while k != EMPTY {
            let pos = k as usize;
            if s[pos] == need && !emit(&[j, pos]) {
                return false;
            }
            k = table.links[pos];
        }
    }
    true
}

fn triples(s: &[u32], target: u32, emit: &mut Emit<'_>) -> bool {
    if s.len() >= 1024 {
        let mut groups: [Vec<(u32, usize)>; 256] = std::array::from_fn(|_| Vec::new());
        for (i, &key) in s.iter().enumerate() {
            groups[(key >> 24) as usize].push((key, i));
        }
        return grouped_triples(&groups, target, emit);
    }
    let mut table = Buckets::new(s.len());
    for j in (1..s.len() - 1).rev() {
        table.add(s[j + 1], j + 1);
        let residual = target ^ s[j];
        for (i, &item) in s[..j].iter().enumerate() {
            let need = residual ^ item;
            let mut k = table.first(need);
            while k != EMPTY {
                let pos = k as usize;
                if s[pos] == need && !emit(&[i, j, pos]) {
                    return false;
                }
                k = table.links[pos];
            }
        }
    }
    true
}

fn fours(s: &[u32], target: u32, emit: &mut Emit<'_>) -> bool {
    let count = s.len() * (s.len() - 1) / 2;
    let mut table = Buckets::new(count);
    let mut earlier = Vec::with_capacity(count);
    for k in 2..s.len() - 1 {
        let j = k - 1;
        for i in 0..j {
            let syn = s[i] ^ s[j];
            table.add(syn, earlier.len());
            earlier.push((syn, i as u16, j as u16));
        }
        let residual = target ^ s[k];
        for l in k + 1..s.len() {
            let need = residual ^ s[l];
            let mut p = table.first(need);
            while p != EMPTY {
                let (syn, a, b) = earlier[p as usize];
                if syn == need && !emit(&[a as usize, b as usize, k, l]) {
                    return false;
                }
                p = table.links[p as usize];
            }
        }
    }
    true
}

pub(super) fn scan(record: &[u8], mut emit: impl FnMut(&[usize]) -> bool) -> bool {
    if !(8..=MAX_TWO).contains(&record.len()) {
        return true;
    }
    let m = record.len() - 4;
    let mismatch = crc32(&record[..m]) ^ be32(record, m);
    if mismatch == 0 {
        return true;
    }
    let mut syndromes = vec![0; record.len() * 8];
    for_each_syndrome(m, |i, s| syndromes[i] = s);
    pairs(&syndromes, mismatch, &mut emit)
        && (record.len() > MAX_THREE || triples(&syndromes, mismatch, &mut emit))
        && (record.len() > MAX_FOUR || fours(&syndromes, mismatch, &mut emit))
}

fn geometry(data: &[u8], start: usize, record: &[u8]) -> Option<Vec<bool>> {
    if data.len() > 1 << 20
        || !data.starts_with(&SIGNATURE)
        || data.get(12..16) != Some(b"IHDR")
        || be32(data, 8) != 13
        || start > data.len()
        || data.get(start..start + record.len())? != record
    {
        return None;
    }
    let h = parse_ihdr(data.get(16..29)?)?;
    if u64::from(h.width) * u64::from(h.height) > 8 << 20 || h.raw_size() > 1 << 20 {
        return None;
    }
    let mut found = false;
    let mut off = 8;
    for _ in 0..4096 {
        if !header_loose(data, off) {
            return None;
        }
        let n = be32(data, off) as usize;
        if &data[off + 4..off + 8] == b"IDAT" {
            if off + 4 != start || n + 8 != record.len() {
                return None;
            }
            found = true;
        }
        off += n + 12;
        if off == data.len() {
            break;
        }
    }
    if !found || off != data.len() {
        return None;
    }
    let mut filters = vec![false; h.raw_size() as usize];
    let mut at = 0;
    for (w, rows) in h.passes() {
        let size = 1 + (w * h.bits_pp()).div_ceil(8) as usize;
        for _ in 0..rows {
            filters[at] = true;
            at += size;
        }
    }
    Some(filters)
}

fn used(b: &Bits<'_>) -> usize {
    b.pos * 8 - b.cnt as usize
}

fn bounds(z: &[u8], filters: &[bool], tokens: &mut usize) -> Option<(usize, usize)> {
    let all = (z.len() + 4) * 8;
    if z[0] & 15 != 8
        || z[0] >> 4 > 7
        || z[1] & 32 != 0
        || u16::from_be_bytes([z[0], z[1]]) % 31 != 0
    {
        return Some((16, 16));
    }
    let mut b = Bits::new(&z[..z.len() - 4], 2);
    if b.bits(3) != 5 {
        return Some((19, all));
    }
    let tables = dynamic_tables(&mut b);
    let header = used(&b).min(b.src.len() * 8);
    let Ok((lit, dist)) = tables else {
        return Some((header, header));
    };
    let window = 1usize << (8 + (z[0] >> 4));
    let mut out = 0usize;
    while !b.overrun() {
        *tokens = tokens.checked_sub(1)?;
        let Ok(sym) = lit.decode(&mut b) else { break };
        if sym < 256 {
            if out >= filters.len() || (filters[out] && sym > 4) {
                break;
            }
            out += 1;
        } else if sym == 256 {
            if !b.overrun() && out == filters.len() && used(&b).div_ceil(8) == b.src.len() {
                return Some((header, all));
            }
            break;
        } else {
            let k = sym as usize - 257;
            if k >= LBASE.len() {
                break;
            }
            let len = LBASE[k] as usize + b.bits(LEXT[k] as u32) as usize;
            let Ok(d) = dist.decode(&mut b) else { break };
            let d = d as usize;
            if d >= DBASE.len() {
                break;
            }
            let distance = DBASE[d] as usize + b.bits(DEXT[d] as u32) as usize;
            if distance > out || distance > window || out + len > filters.len() {
                break;
            }
            out += len;
        }
    }
    Some((header, used(&b).min(b.src.len() * 8)))
}

fn prefix_limits(z: &[u8], filters: &[bool]) -> Option<Vec<usize>> {
    let mut tokens = MAX_TOKENS;
    let (header, first) = bounds(z, filters, &mut tokens)?;
    let all = (z.len() + 4) * 8;
    let count = first.min(all - 2).saturating_sub(header);
    let body_work = count as u64 * (2 * (all - header - 2) + 1 - count) as u64 / 2;
    if body_work > MAX_PROBES as u64 {
        return None;
    }
    let mut probes = MAX_PROBES;
    let mut limits = Vec::new();
    let mut trial = z.to_vec();
    for i in 0..first.min(all - 2) {
        let end = if i < header {
            trial[i / 8] ^= 1 << (i % 8);
            let (_, second) = bounds(&trial, filters, &mut tokens)?;
            trial[i / 8] ^= 1 << (i % 8);
            second
        } else {
            all
        }
        .min(all - 1);
        probes = probes.checked_sub(end.saturating_sub(i + 1))?;
        limits.push(end);
    }
    Some(limits)
}

fn prefix_triples(record: &[u8], target: u32, limits: &[usize], emit: &mut Emit<'_>) -> bool {
    let mut syndromes = vec![0; (record.len() - 4) * 8];
    for_each_syndrome(record.len() - 4, |pos, key| {
        if pos >= 32 {
            syndromes[(pos - 32) ^ 7] = key;
        }
    });
    let mut table = Buckets::new(syndromes.len());
    for (i, &s) in syndromes.iter().enumerate() {
        table.add(s, i);
    }
    for (i, &end) in limits.iter().enumerate() {
        let residual = syndromes[i] ^ target;
        for j in i + 1..end {
            let need = residual ^ syndromes[j];
            let mut link = table.first(need);
            while link != EMPTY {
                let k = link as usize;
                if j < k && syndromes[k] == need {
                    let mut positions = [32 + (i ^ 7), 32 + (j ^ 7), 32 + (k ^ 7)];
                    positions.sort_unstable();
                    if !emit(&positions) {
                        return false;
                    }
                }
                link = table.links[k];
            }
        }
    }
    true
}

pub(super) fn disagreements(h: &super::Ihdr, raw: &[u8]) -> Option<Vec<bool>> {
    let channels = h.channels() as usize;
    if channels < 2 || !matches!(h.depth, 8 | 16) || raw.len() > 1 << 20 || !h.check_raw(raw) {
        return None;
    }
    let step = (h.depth / 8) as usize;
    let pixel = channels * step;
    let mut suspect = vec![false; raw.len()];
    let mut useful = false;
    for a in 0..channels {
        for b in a + 1..channels {
            let mut pos = 0;
            let mut mismatches = Vec::new();
            let mut values = [false; 256];
            let mut count = 0;
            'passes: for (w, height) in h.passes() {
                let size = w as usize * pixel;
                for _ in 0..height {
                    pos += 1;
                    for j in (pos..pos + size).step_by(pixel) {
                        for byte in 0..step {
                            let left = j + a * step + byte;
                            let right = j + b * step + byte;
                            count += 1;
                            if raw[left] != raw[right] {
                                mismatches.push((left, right));
                                if mismatches.len() > 256 {
                                    break 'passes;
                                }
                            } else {
                                values[raw[left] as usize] = true;
                            }
                        }
                    }
                    pos += size;
                }
            }
            if mismatches.is_empty()
                || mismatches.len() > 256
                || mismatches.len() * 32 > count
                || count < 256
                || values.iter().filter(|&&v| v).count() < 8
            {
                continue;
            }
            for (left, right) in mismatches {
                suspect[left] = true;
                suspect[right] = true;
                useful = true;
            }
        }
    }
    useful.then_some(suspect)
}

fn nearby(record: &[u8], target: u32, near: &[bool], emit: &mut Emit<'_>) -> bool {
    let m = record.len() - 4;
    let candidates: Vec<_> = near
        .iter()
        .enumerate()
        .filter_map(|(p, &v)| v.then_some(32 + p))
        .collect();
    if !(2..=4096).contains(&candidates.len()) {
        return true;
    }
    let mut s = vec![0; 8 * m];
    let mut table = Buckets::new(s.len());
    for_each_syndrome(m, |k, key| {
        if (48..8 * (m - 4)).contains(&k) {
            s[k] = key;
            table.add(key, k);
        }
    });
    for (n, &i) in candidates.iter().enumerate() {
        let residual = target ^ s[i];
        for &j in &candidates[n + 1..] {
            let key = residual ^ s[j];
            let mut p = table.first(key);
            while p != EMPTY {
                let k = p as usize;
                if k != i && k != j && s[k] == key && (k > j || !near[k - 32]) {
                    let mut triple = [i, j, k];
                    triple.sort_unstable();
                    if !emit(&triple) {
                        return false;
                    }
                }
                p = table.links[k];
            }
        }
    }
    true
}

fn repeated_channels(data: &[u8], z: &[u8], filters: &[bool]) -> Option<Vec<bool>> {
    let h = parse_ihdr(data.get(16..29)?)?;
    if h.channels() < 2 {
        return None;
    }
    let raw = super::inflate::zlib_prefix(z, filters.len());
    if raw.len() != filters.len() || super::inflate::adler32(&raw) == be32(z, z.len() - 4) {
        return None;
    }
    let mask = disagreements(&h, &raw)?;
    super::token_index::neighborhoods(z, &mask)
}

pub(super) fn large_triples(
    data: &[u8],
    start: usize,
    record: &[u8],
    mut emit: impl FnMut(&[usize]) -> bool,
) -> bool {
    if !(MAX_THREE + 1..=MAX_DYNAMIC).contains(&record.len()) || &record[..4] != b"IDAT" {
        return true;
    }
    let m = record.len() - 4;
    let target = crc32(&record[..m]) ^ be32(record, m);
    if target == 0 {
        return true;
    }
    if record[6] & 7 == 5 {
        if let Some(filters) = geometry(data, start, record) {
            let z = &record[4..m];
            if let Some(limits) = prefix_limits(z, &filters) {
                return prefix_triples(record, target, &limits, &mut emit);
            }
            if record.len() > MAX_LARGE_THREE {
                if let Some(near) = repeated_channels(data, z, &filters) {
                    return nearby(record, target, &near, &mut emit);
                }
            }
        }
    }
    if record.len() > MAX_LARGE_THREE {
        return true;
    }
    let mut groups: [Vec<(u32, usize)>; 256] = std::array::from_fn(|_| Vec::new());
    for_each_syndrome(m, |p, key| groups[(key >> 24) as usize].push((key, p)));
    grouped_triples(&groups, target, &mut emit)
}

fn grouped_triples(groups: &[Vec<(u32, usize)>; 256], target: u32, emit: &mut Emit<'_>) -> bool {
    let tag = (target >> 24) as usize;
    const NONE: u16 = u16::MAX;
    const MASK: usize = (1 << 14) - 1;
    const _: () = assert!(MAX_LARGE_THREE * 8 < NONE as usize);
    let mut heads = vec![NONE; MASK + 1];
    let mut links = Vec::new();
    for (z, high) in groups.iter().enumerate() {
        if high.is_empty() {
            continue;
        }
        links.clear();
        for (j, &(s, _)) in high.iter().enumerate() {
            links.push(std::mem::replace(&mut heads[s as usize & MASK], j as u16));
        }
        for x in 0..=z {
            let y = x ^ z ^ tag;
            if y < x || y > z {
                continue;
            }
            for &(a, i) in &groups[x] {
                let need = a ^ target;
                for &(b, j) in &groups[y] {
                    if x == y && i >= j {
                        continue;
                    }
                    let key = need ^ b;
                    let mut slot = heads[key as usize & MASK];
                    while slot != NONE {
                        let (s, k) = high[slot as usize];
                        if s == key && (y != z || j < k) {
                            let mut bits = [i, j, k];
                            bits.sort_unstable();
                            if !emit(&bits) {
                                return false;
                            }
                        }
                        slot = links[slot as usize];
                    }
                }
            }
        }
        for &(s, _) in high {
            heads[s as usize & MASK] = NONE;
        }
    }
    true
}
