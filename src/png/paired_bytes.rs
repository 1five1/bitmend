use super::{be32, crc32, crc_tables, zero_byte};

const MAX_RECORD: usize = 32 * 1024;
const EMPTY: u16 = u16::MAX;

pub(super) fn scan(record: &[u8], mut emit: impl FnMut(&[usize]) -> bool) -> bool {
    if !(10..=MAX_RECORD).contains(&record.len()) || &record[..4] != b"IDAT" {
        return true;
    }
    let end = record.len() - 4;
    let mismatch = crc32(&record[..end]) ^ be32(record, end);
    if mismatch == 0 {
        return true;
    }

    let n = end - 4;
    let buckets = 2 * n.next_power_of_two();
    let mut heads = vec![EMPTY; buckets];
    let mut links = vec![EMPTY; n];
    let mut keys = vec![0u32; n];

    for mask in 1..=255u8 {
        heads.fill(EMPTY);
        let mut key = crc_tables()[0][mask as usize];
        let mut remaining = 8 * n;
        for i in (0..n).rev() {
            let need = key ^ mismatch;
            let mut j = heads[need as usize & (buckets - 1)];
            while j != EMPTY {
                if remaining == 0 {
                    return false;
                }
                remaining -= 1;
                let k = j as usize;
                if keys[k] == need {
                    let mut bits = [0usize; 16];
                    let mut count = 0;
                    for byte in [i + 4, k + 4] {
                        for bit in 0..8 {
                            if mask & (0x80 >> bit) != 0 {
                                bits[count] = byte * 8 + bit;
                                count += 1;
                            }
                        }
                    }
                    if !emit(&bits[..count]) {
                        return false;
                    }
                }
                j = links[k];
            }
            keys[i] = key;
            let bucket = key as usize & (buckets - 1);
            links[i] = std::mem::replace(&mut heads[bucket], i as u16);
            key = zero_byte(key);
        }
    }
    true
}

const MAX_WORD_RECORD: usize = 6 * 1024;
const MAX_WORD_MATCHES: usize = 8192;

struct WordMap {
    rows: [u64; 32],
    free: [u16; 16],
    count: usize,
}

impl WordMap {
    fn new(columns: [u32; 16]) -> Self {
        let mut map = Self {
            rows: [0; 32],
            free: [0; 16],
            count: 0,
        };
        for (k, source) in columns.into_iter().enumerate() {
            let mut row = u64::from(source) | (1u64 << (32 + k));
            loop {
                if row as u32 == 0 {
                    map.free[map.count] = (row >> 32) as u16;
                    map.count += 1;
                    break;
                }
                let pivot = 31 - (row as u32).leading_zeros() as usize;
                if map.rows[pivot] == 0 {
                    map.rows[pivot] = row;
                    break;
                }
                row ^= map.rows[pivot];
            }
        }
        map
    }

    fn reduce(&self, error: u32) -> u64 {
        let mut v = u64::from(error);
        for k in (0..32).rev() {
            if v & (1 << k) != 0 {
                v ^= self.rows[k];
            }
        }
        v
    }

    fn prepare(&self, lookup: &mut [[u64; 256]; 4]) {
        for (byte, tab) in lookup.iter_mut().enumerate() {
            for bit in 0..8 {
                let value = self.reduce(1u32 << (8 * byte + bit));
                let start = 1usize << bit;
                for offset in 0..start {
                    tab[start + offset] = tab[offset] ^ value;
                }
            }
        }
    }

    fn masks(
        &self,
        answer: u64,
        remaining: &mut usize,
        mut visit: impl FnMut(u16) -> bool,
    ) -> bool {
        if answer as u32 != 0 {
            return true;
        }
        let mut mask = (answer >> 32) as u16;
        for order in 0..1usize << self.count {
            if *remaining == 0 {
                return false;
            }
            *remaining -= 1;
            if order != 0 {
                mask ^= self.free[order.trailing_zeros() as usize];
            }
            if mask & 255 != 0 && mask >> 8 != 0 && !visit(mask) {
                return false;
            }
        }
        true
    }
}

pub(super) fn scan_words(record: &[u8], mut emit: impl FnMut(&[usize]) -> bool) -> bool {
    if !(12..=MAX_WORD_RECORD).contains(&record.len()) || &record[..4] != b"IDAT" {
        return true;
    }
    let end = record.len() - 4;
    let n = end - 4;
    let mismatch = crc32(&record[..end]) ^ be32(record, end);
    if mismatch == 0 {
        return true;
    }

    let table = &crc_tables()[0];
    let mut inverse = [0u32; 256];
    for (i, &v) in table.iter().enumerate() {
        inverse[(v >> 24) as usize] = (v << 8) | i as u32;
    }
    let mut errors = Vec::with_capacity(n - 3);
    let mut error = mismatch;
    for _ in 0..n - 3 {
        errors.push(error);
        error = (error << 8) ^ inverse[(error >> 24) as usize];
    }
    let trailing: [u32; 16] = std::array::from_fn(|k| {
        let contribution = table[1usize << (k % 8)];
        if k < 8 {
            contribution
        } else {
            zero_byte(contribution)
        }
    });
    let mut leading = trailing.map(zero_byte);
    let mut remaining = MAX_WORD_MATCHES;
    let mut lookup = [[0u64; 256]; 4];
    for distance in 2..=n - 2 {
        leading = leading.map(zero_byte);
        let map = WordMap::new(std::array::from_fn(|k| leading[k] ^ trailing[k]));
        let count = n - 1 - distance;
        let cached = count >= 128;
        if cached {
            map.prepare(&mut lookup);
        }
        for (tail, &target) in errors[..count].iter().enumerate() {
            let answer = if cached {
                let [a, b, c, d] = target.to_le_bytes();
                lookup[0][a as usize]
                    ^ lookup[1][b as usize]
                    ^ lookup[2][c as usize]
                    ^ lookup[3][d as usize]
            } else {
                map.reduce(target)
            };
            let second = end - 2 - tail;
            if !map.masks(answer, &mut remaining, |mask| {
                let mut bits = [0usize; 32];
                let mut len = 0;
                for byte in [second - distance, second] {
                    for bit in 0..16 {
                        if mask & (0x8000u16 >> bit) != 0 {
                            bits[len] = 8 * byte + bit;
                            len += 1;
                        }
                    }
                }
                emit(&bits[..len])
            }) {
                return false;
            }
        }
    }
    true
}
