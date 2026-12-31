use super::{be32, crc32, crc_tables};
use std::cmp::Ordering;
use std::sync::OnceLock;

fn inverse(table: &[u32; 256]) -> &'static [u8; 256] {
    static INDEX: OnceLock<[u8; 256]> = OnceLock::new();
    INDEX.get_or_init(|| {
        let mut index = [0; 256];
        for (byte, &value) in table.iter().enumerate() {
            index[(value >> 24) as usize] = byte as u8;
        }
        index
    })
}

pub(super) fn scan(
    record: &[u8],
    nominal: usize,
    mut emit: impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    if nominal < 8 || record.len().abs_diff(nominal) > 1 {
        return true;
    }
    let m = nominal - 4;
    let n = record.len() - 4;
    let table = &crc_tables()[0];
    let index = inverse(table);
    let rewind = |s: u32| {
        let i = index[(s >> 24) as usize];
        ((s ^ table[i as usize]) << 8) | u32::from(i)
    };
    let advance = |s: u32, b: u8| (s >> 8) ^ table[(s as u8 ^ b) as usize];

    let crc = crc32(&record[..m]);
    if !trailer(record, m, crc.to_be_bytes(), &mut emit) {
        return false;
    }

    let mut actual = !crc;
    let mut needed = !be32(record, n);
    match n.cmp(&m) {
        Ordering::Less => actual = rewind(actual) ^ u32::from(record[m - 1]),
        Ordering::Greater => actual = advance(actual, record[m]),
        Ordering::Equal => {
            let mut diff = actual ^ needed;
            for i in (0..m).rev() {
                let mask = record[i] ^ record[i + 1];
                let next = if i + 1 == m {
                    u32::from(mask) << 24
                } else {
                    u32::from(mask)
                };
                if mask != 0
                    && diff == table[mask as usize] ^ next
                    && !emit(i, 2, &[record[i + 1], record[i]])
                {
                    return false;
                }
                diff = rewind(diff);
                if (1..=255).contains(&diff) && !emit(i, 1, &[record[i] ^ diff as u8]) {
                    return false;
                }
            }
            return true;
        }
    }

    for i in (0..=n).rev() {
        let before = rewind(needed);
        if n < m {
            let byte = before ^ actual;
            if byte <= 255 && (i == 0 || record[i - 1] != byte as u8) && !emit(i, 0, &[byte as u8])
            {
                return false;
            }
        }
        if i == 0 {
            break;
        }
        let b = record[i - 1];
        actual = rewind(actual) ^ u32::from(b);
        if n > m && actual == needed && (i == 1 || record[i - 2] != b) && !emit(i - 1, 1, &[]) {
            return false;
        }
        needed = before ^ u32::from(b);
    }
    true
}

fn trailer(
    record: &[u8],
    m: usize,
    crc: [u8; 4],
    emit: &mut impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    let tail = &record[m..];
    if tail.len() == 4 {
        let Some(i) = (0..4).find(|&k| tail[k] != crc[k]) else {
            return true;
        };
        if tail[i + 1..] == crc[i + 1..] {
            return emit(m + i, 1, &crc[i..i + 1]);
        }
        if tail[i] == crc[i + 1] && tail[i + 1] == crc[i] && tail[i + 2..] == crc[i + 2..] {
            return emit(m + i, 2, &crc[i..i + 2]);
        }
        return true;
    }

    let missing = tail.len() < 4;
    let (long, short) = if missing {
        (crc.as_slice(), tail)
    } else {
        (tail, crc.as_slice())
    };
    for i in 0..long.len() {
        if long[..i] == short[..i] && long[i + 1..] == short[i..] {
            if i == 0 && (!missing || record[m - 1] == crc[0]) {
                return true;
            }
            return if missing {
                emit(m + i, 0, &crc[i..i + 1])
            } else {
                emit(m + i, 1, &[])
            };
        }
    }
    true
}
