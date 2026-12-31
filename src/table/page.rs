use super::{long, word};
use std::ops::Range;

pub(super) fn var(d: &[u8], p: &mut usize) -> Option<u64> {
    let mut v = 0;
    for i in 0..9 {
        let b = *d.get(*p)?;
        *p += 1;
        if i == 8 {
            return Some((v << 8) | b as u64);
        }
        v = (v << 7) | (b & 127) as u64;
        if b < 128 {
            return Some(v);
        }
    }
    None
}

pub(super) struct Cell {
    pub child: Option<usize>,
    pub rowid: Option<i64>,
    pub bytes: Range<usize>,
    pub rest: usize,
    pub extent: Range<usize>,
}
fn cell(d: &[u8], at: usize, kind: u8) -> Option<Cell> {
    let usable = d.len();
    let inner = kind < 8;
    let table = kind == 5 || kind == 13;
    let child = if inner { Some(long(d, at)?) } else { None };
    let mut p = at + 4 * usize::from(inner);
    let size = if kind == 5 {
        0
    } else {
        usize::try_from(var(d, &mut p)?).ok()?
    };
    if size > 512 << 20 {
        return None;
    }
    let rowid = if table {
        Some(var(d, &mut p)? as i64)
    } else {
        None
    };
    let low = (usable - 12) * 32 / 255 - 23;
    let high = if table {
        usable - 35
    } else {
        (usable - 12) * 64 / 255 - 23
    };
    let mut local = size;
    if size > high {
        local = low + (size - low) % (usable - 4);
        if local > high {
            local = low
        }
    }
    let end = (p + local + 4 * usize::from(local < size)).max(at + 4);
    if end > usable {
        return None;
    }
    Some(Cell {
        child,
        rowid,
        bytes: p..p + local,
        rest: size - local,
        extent: at..end,
    })
}

pub(super) struct Page {
    pub kind: u8,
    pub cells: Vec<Cell>,
    pub right: Option<usize>,
}
impl Page {
    pub fn read(d: &[u8], h: usize) -> Option<Self> {
        let kind = *d.get(h)?;
        if !matches!(kind, 2 | 5 | 10 | 13) {
            return None;
        }
        let right = if kind < 8 {
            Some(long(d, h + 8)?)
        } else {
            None
        };
        let pointers = h + if right.is_some() { 12 } else { 8 };
        let count = word(d, h + 3)?;
        let first = match word(d, h + 5)? {
            0 => 65536,
            x => x,
        };
        let fragments = d[h + 7] as usize;
        if first > d.len() || pointers + count * 2 > first || fragments > 60 {
            return None;
        }
        let mut ranges = Vec::new();
        let mut free = word(d, h + 1)?;
        while free != 0 {
            let len = word(d, free + 2)?;
            if free < first || len < 4 || free + len > d.len() {
                return None;
            }
            ranges.push(free..free + len);
            let next = word(d, free)?;
            if next != 0 && next < free + len {
                return None;
            }
            free = next;
        }
        let mut cells = Vec::new();
        let mut prev = None;
        for j in 0..count {
            let at = word(d, pointers + 2 * j)?;
            if at < first {
                return None;
            }
            let c = cell(d, at, kind)?;
            if let Some(key) = c.rowid {
                if prev.is_some_and(|x| x >= key) {
                    return None;
                }
                prev = Some(key)
            }
            ranges.push(c.extent.clone());
            cells.push(c)
        }
        ranges.sort_unstable_by_key(|r| r.start);
        let mut end = first;
        let mut gaps = 0;
        for r in ranges {
            gaps += r.start.checked_sub(end)?;
            end = r.end;
        }
        if gaps + d.len() - end != fragments {
            return None;
        }
        Some(Self { kind, cells, right })
    }

    pub fn alternatives(d: &[u8], h: usize) -> Vec<(usize, usize, usize)> {
        let mut edits = Vec::new();
        let current = word(d, h + 3).unwrap_or(0);
        let kind = d[h];
        for k in [2, 5, 10, 13] {
            if k != kind {
                edits.push((h, 1, k as usize))
            }
        }
        if !matches!(kind, 2 | 5 | 10 | 13) {
            return edits;
        }
        let base = h + if kind < 8 { 12 } else { 8 };
        let mut free = word(d, h + 1).unwrap_or(0);
        let mut free_bytes = 0;
        let mut min = d.len();
        while free != 0 {
            let Some(n) = word(d, free + 2) else { break };
            if n < 4 || free + n > d.len() {
                break;
            }
            min = min.min(free);
            free_bytes += n;
            let Some(next) = word(d, free) else { break };
            if next != 0 && next < free + n {
                break;
            }
            free = next;
        }
        let first = match word(d, h + 5) {
            Some(0) => 65536,
            Some(n) => n,
            _ => return edits,
        };
        let mut total = free_bytes + d[h + 7] as usize;
        for n in 0..=(d.len() - base) / 2 {
            if n != current && first + total == d.len() {
                edits.push((h + 3, 2, n))
            }
            if n == current {
                let used = first + total - d[h + 7] as usize;
                if let Some(n) = d
                    .len()
                    .checked_sub(used)
                    .filter(|&n| n <= 60 && n != d[h + 7] as usize)
                {
                    edits.push((h + 7, 1, n))
                }
                if first != min && min + total == d.len() {
                    edits.push((h + 5, 2, min & 65535))
                }
                if free_bytes == 0 && word(d, h + 1) != Some(0) {
                    edits.push((h + 1, 2, 0))
                }
            }
            let Some(at) = word(d, base + 2 * n) else {
                break;
            };
            if at < base + 2 * (n + 1) || total > d.len() {
                break;
            }
            let Some(c) = cell(d, at, kind) else { break };
            min = min.min(at);
            total += c.extent.len();
        }
        edits
    }
}
