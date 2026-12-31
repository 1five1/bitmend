use super::{be32, crc32, crc_tables, crc_update};
use std::sync::OnceLock;

const MAX_EXTRA: usize = 65536;
pub(super) const MAX_FOUR_GAP: usize = 8192;
type Emit<'a> = dyn FnMut(usize, usize, &[u8]) -> bool + 'a;

struct Steps {
    reverse: [u32; 256],
}

impl Steps {
    fn get() -> &'static Self {
        static STEPS: OnceLock<Steps> = OnceLock::new();
        STEPS.get_or_init(|| {
            let forward = &crc_tables()[0];
            let mut reverse = [0; 256];
            for (i, &v) in forward.iter().enumerate() {
                reverse[(v >> 24) as usize] = (v << 8) | i as u32;
            }
            Self { reverse }
        })
    }

    #[inline]
    fn undo(&self, state: u32) -> u32 {
        (state << 8) ^ self.reverse[(state >> 24) as usize]
    }

    #[inline]
    fn bridge(&self, before: u32, mut after: u32, width: usize) -> Option<[u8; 4]> {
        for _ in 0..width {
            after = self.undo(after);
        }
        let word = before ^ after;
        (word.leading_zeros() as usize >= 8 * (4 - width)).then(|| word.to_le_bytes())
    }
}

fn image_type(record: &[u8], i: usize, remove: usize, insert: &[u8]) -> bool {
    let mut chunk = [0; 4];
    if i >= 4 {
        chunk.copy_from_slice(&record[..4]);
    } else {
        let changed = record[..i]
            .iter()
            .chain(insert)
            .chain(&record[i + remove..]);
        for (a, b) in chunk.iter_mut().zip(changed) {
            *a = *b;
        }
    }
    matches!(&chunk, b"IDAT" | b"IHDR")
}

fn surplus(r: &[u8], m: usize, size: usize, end: u32, emit: &mut Emit<'_>) -> bool {
    let steps = Steps::get();
    let mut before = end;
    let mut needed = !be32(r, m + size);
    for i in (0..=m).rev() {
        if before == needed && (i == 0 || r[i - 1] != r[i + size - 1]) && !emit(i, size, &[]) {
            return false;
        }
        if i == 0 {
            break;
        }
        before = steps.undo(before) ^ u32::from(r[i - 1]);
        needed = steps.undo(needed) ^ u32::from(r[i + size - 1]);
    }
    let expected = (!end).to_be_bytes();
    for j in 1..=4 {
        let i = m + j;
        if r[m..i] == expected[..j]
            && r[i + size..] == expected[j..]
            && r[i - 1] != r[i + size - 1]
            && !emit(i, size, &[])
        {
            return false;
        }
    }
    true
}

fn across_crc(
    r: &[u8],
    m: usize,
    end: u32,
    body: usize,
    width: usize,
    mut use_patch: impl FnMut(&[u8]) -> bool,
) -> bool {
    let stored = width - body;
    let steps = Steps::get();
    let mut before = end;
    for &b in r[m - body..m].iter().rev() {
        before = steps.undo(before) ^ u32::from(b);
    }
    let mask = u32::MAX >> (8 * stored);
    let low = be32(r, r.len() - 4) & mask;
    for word in 0..1u32 << (8 * body.min(stored)) {
        let (bytes, crc) = if body < stored {
            let bytes = word.to_le_bytes();
            let crc = !crc_update(before, &bytes[..body]);
            if crc & mask != low {
                continue;
            }
            (bytes, crc)
        } else {
            let crc = low | (word << (8 * (4 - stored)));
            let Some(bytes) = steps.bridge(before, !crc, body) else {
                continue;
            };
            (bytes, crc)
        };
        let mut patch = bytes;
        patch[body..width].copy_from_slice(&crc.to_be_bytes()[..stored]);
        if !use_patch(&patch[..width]) {
            return false;
        }
    }
    true
}

fn missing(r: &[u8], m: usize, width: usize, end: u32, emit: &mut Emit<'_>) -> bool {
    let n = m - width;
    if width == 4 && m + 4 > MAX_FOUR_GAP && image_type(r, 4, 0, &[]) {
        return false;
    }
    let mut propose = |i: usize, patch: &[u8]| {
        if i > 0 && r[i - 1] == patch[width - 1] {
            return true;
        }
        if width > 2 && !image_type(r, i, 0, patch) {
            return true;
        }
        if width == 4 && m + 4 > MAX_FOUR_GAP {
            return false;
        }
        emit(i, 0, patch)
    };
    let steps = Steps::get();
    let mut before = end;
    for &b in r[n..m].iter().rev() {
        before = steps.undo(before) ^ u32::from(b);
    }
    let mut needed = !be32(r, n);
    for i in (0..=n).rev() {
        if let Some(bytes) = steps.bridge(before, needed, width) {
            if !propose(i, &bytes[..width]) {
                return false;
            }
        }
        if i == 0 {
            break;
        }
        let b = u32::from(r[i - 1]);
        before = steps.undo(before) ^ b;
        needed = steps.undo(needed) ^ b;
    }
    for body in 1..width {
        if !across_crc(r, m, end, body, width, |bytes| propose(m - body, bytes)) {
            return false;
        }
    }
    let crc = (!end).to_be_bytes();
    for j in 0..=4 - width {
        if r[m..m + j] == crc[..j]
            && r[m + j..] == crc[j + width..]
            && !propose(m + j, &crc[j..j + width])
        {
            return false;
        }
    }
    true
}

fn erased(r: &[u8], i: usize) -> bool {
    matches!(r[i], 0 | 255)
        && r[i..i + 4].iter().all(|&b| b == r[i])
        && (i == 0 || r[i - 1] != r[i])
        && r.get(i + 4) != Some(&r[i])
}

#[derive(Clone, Copy)]
struct Run {
    width: usize,
    mask: [u8; 9],
    crc_bytes: usize,
}

struct Inversions {
    filter: [u64; 1024],
    entries: Vec<(u32, Run)>,
}

impl Inversions {
    fn get() -> &'static Self {
        static INDEX: OnceLock<Inversions> = OnceLock::new();
        INDEX.get_or_init(|| {
            let mut filter = [0u64; 1024];
            let mut entries = Vec::new();
            let steps = Steps::get();
            for start in 0..8 {
                let mut mask = [0u8; 9];
                for last in start..start + 64 {
                    mask[last / 8] |= 128 >> (last % 8);
                    let width = last / 8 + 1;
                    if width < 4 {
                        continue;
                    }
                    for crc_bytes in 0..=4 {
                        let body = width - crc_bytes;
                        let mut key = crc_update(0, &mask[..body]);
                        if crc_bytes == 0 {
                            for _ in 0..width {
                                key = steps.undo(key);
                            }
                        } else {
                            let mut tail = [0u8; 4];
                            tail[..crc_bytes].copy_from_slice(&mask[body..width]);
                            key ^= u32::from_be_bytes(tail);
                        }
                        filter[(key as usize >> 6) & 1023] |= 1u64 << (key & 63);
                        entries.push((
                            key,
                            Run {
                                width,
                                mask,
                                crc_bytes,
                            },
                        ));
                    }
                }
            }
            entries.sort_unstable_by_key(|p| p.0);
            Inversions { filter, entries }
        })
    }

    fn matches(&self, key: u32) -> impl Iterator<Item = Run> + '_ {
        let i = if self.filter[(key as usize >> 6) & 1023] & (1u64 << (key & 63)) == 0 {
            self.entries.len()
        } else {
            self.entries.partition_point(|p| p.0 < key)
        };
        self.entries[i..]
            .iter()
            .take_while(move |p| p.0 == key)
            .map(|p| p.1)
    }
}

fn inverted_runs(r: &[u8], m: usize, mismatch: u32, emit: &mut Emit<'_>) -> bool {
    let index = Inversions::get();
    let steps = Steps::get();
    let mut propose = |i: usize, run: Run| {
        if run.width == 4 && erased(r, i) {
            return true;
        }
        let mut patch = run.mask;
        for j in 0..run.width {
            patch[j] ^= r[i + j];
        }
        !image_type(r, i, run.width, &patch[..run.width]) || emit(i, run.width, &patch[..run.width])
    };
    let mut diff = mismatch;
    for i in (0..m).rev() {
        diff = steps.undo(diff);
        for run in index.matches(diff) {
            if run.crc_bytes == 0 && i + run.width <= m && !propose(i, run) {
                return false;
            }
        }
    }
    for run in index.matches(mismatch) {
        let body = run.width - run.crc_bytes;
        if run.crc_bytes > 0 && body <= m && !propose(m - body, run) {
            return false;
        }
    }
    true
}

const WIDTHS: [usize; 4] = [2, 4, 8, 16];
struct Swap {
    head: [u32; 256],
    drop: [u32; 256],
}

impl Swap {
    fn tables() -> &'static [Swap; 4] {
        static TABLES: OnceLock<[Swap; 4]> = OnceLock::new();
        TABLES.get_or_init(|| {
            std::array::from_fn(|k| {
                let rewind = |mut v| {
                    for _ in 0..WIDTHS[k] {
                        v = Steps::get().undo(v);
                    }
                    v
                };
                let head = std::array::from_fn(|i| i as u32 ^ rewind(i as u32));
                Swap {
                    head,
                    drop: head.map(rewind),
                }
            })
        })
    }
}

fn swapped_groups(r: &[u8], m: usize, mismatch: u32, emit: &mut Emit<'_>) -> bool {
    if &r[..4] != b"IDAT" || m < 8 {
        return true;
    }
    let tables = Swap::tables();
    let steps = Steps::get();
    let mut diff = mismatch;
    let mut rolls = [0u32; 4];
    for i in (4..m).rev() {
        diff = steps.undo(diff);
        for (k, width) in WIDTHS.into_iter().enumerate() {
            if i + width >= m {
                break;
            }
            let mid = i + width;
            let end = mid + width;
            let t = &tables[k];
            let mut rolled = steps.undo(rolls[k]) ^ t.head[(r[i] ^ r[mid]) as usize];
            if end < m {
                rolled ^= t.drop[(r[mid] ^ r[end]) as usize];
            }
            rolls[k] = rolled;
            if end > m || rolled != diff {
                continue;
            }
            if i > 4 && r[i - 1] == r[mid - 1] && r[mid - 1] == r[end - 1] {
                continue;
            }
            if width == 2 && (r[i] == r[mid] || r[i + 1] == r[mid + 1]) {
                continue;
            }
            if width <= 4 && (0..width).all(|j| r[i + j] ^ r[mid + j] == 255) {
                continue;
            }
            let mut patch = [0u8; 32];
            patch[..width].copy_from_slice(&r[mid..end]);
            patch[width..2 * width].copy_from_slice(&r[i..mid]);
            if !emit(i, 2 * width, &patch[..2 * width]) {
                return false;
            }
        }
    }
    true
}

fn overwrites(r: &[u8], m: usize, end: u32, emit: &mut Emit<'_>) -> bool {
    let mismatch = (!end) ^ be32(r, m);
    if mismatch == 0 {
        return true;
    }
    let steps = Steps::get();
    for width in 1..=4 {
        let mut propose = |i: usize, bytes: &[u8]| {
            if r[i] == bytes[0] || r[i + width - 1] == bytes[width - 1] {
                return true;
            }
            if width > 2 && !image_type(r, i, width, bytes) {
                return true;
            }
            emit(i, width, bytes)
        };
        let mut diff = mismatch;
        for i in (0..m).rev() {
            diff = steps.undo(diff);
            if i + width > m
                || diff as u8 == 0
                || (diff.leading_zeros() as usize) < 8 * (4 - width)
                || (width == 4 && !erased(r, i))
            {
                continue;
            }
            let mut bytes = diff.to_le_bytes();
            for j in 0..width {
                bytes[j] ^= r[i + j];
            }
            if !propose(i, &bytes[..width]) {
                return false;
            }
        }
        for body in 1..width {
            if width == 4 && !erased(r, m - body) {
                continue;
            }
            if !across_crc(r, m, end, body, width, |b| propose(m - body, b)) {
                return false;
            }
        }
        let crc = (!end).to_be_bytes();
        if let Some(j) = (0..4).find(|&k| crc[k] != r[m + k]) {
            if j + width <= 4
                && crc[j + width..] == r[m + j + width..]
                && (width < 4 || erased(r, m + j))
                && !propose(m + j, &crc[j..j + width])
            {
                return false;
            }
        }
    }
    inverted_runs(r, m, mismatch, emit) && swapped_groups(r, m, mismatch, emit)
}

pub(super) fn word_damage(record: &[u8], mut offer: impl FnMut(usize, &[u8]) -> bool) -> bool {
    if !(18..=MAX_FOUR_GAP).contains(&record.len()) || &record[..4] != b"IDAT" {
        return true;
    }
    let m = record.len() - 4;
    let mut diff = crc32(&record[..m]) ^ be32(record, m);
    let steps = Steps::get();
    for i in (6..m).rev() {
        diff = steps.undo(diff);
        if i + 8 > m || diff as u8 == 0 || diff >> 24 == 0 {
            continue;
        }
        let word = u32::from_le_bytes(record[i..i + 4].try_into().unwrap()) ^ diff;
        if !offer(i, &word.to_le_bytes()) {
            return false;
        }
    }
    true
}

pub(super) fn scan(
    record: &[u8],
    nominal: usize,
    mut emit: impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    if nominal < 8 || record.len() < 4 {
        return true;
    }
    let m = nominal - 4;
    if m > record.len() {
        return true;
    }
    let end = !crc32(&record[..m]);
    match record.len().cmp(&nominal) {
        std::cmp::Ordering::Equal => overwrites(record, m, end, &mut emit),
        std::cmp::Ordering::Less => missing(record, m, nominal - record.len(), end, &mut emit),
        std::cmp::Ordering::Greater => {
            let size = record.len() - nominal;
            size > MAX_EXTRA || surplus(record, m, size, end, &mut emit)
        }
    }
}
