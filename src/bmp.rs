use crate::fit::{broken, flipped, healthy, only, part, saved};
use crate::mend::Mended;

fn half(d: &[u8], at: usize) -> usize {
    d.get(at..at + 2).map_or(0, |b| u16::from_le_bytes([b[0], b[1]]) as usize)
}

fn long(d: &[u8], at: usize) -> usize {
    d.get(at..at + 4).map_or(0, |b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize)
}

pub(crate) fn looks(d: &[u8]) -> bool {
    if d.len() < 64 || (half(d, 0) ^ 0x4d42).count_ones() > 1 {
        return false;
    }
    let signs = [matches!(long(d, 14), 40 | 52 | 56 | 64 | 108 | 124), half(d, 26) == 1, matches!(half(d, 28), 1 | 4 | 8 | 16 | 24 | 32), long(d, 6) == 0, (54..=1500).contains(&long(d, 10)), long(d, 2) == d.len()];
    signs.iter().filter(|s| **s).count() >= 5
}

struct Shape {
    start: usize,
    row: usize,
    rows: usize,
    exact: bool,
}

fn shape(d: &[u8]) -> Option<Shape> {
    let (head, start, wide, high, bits, pack) = (long(d, 14), long(d, 10), long(d, 18) as i32, long(d, 22) as i32, half(d, 28), long(d, 30));
    if !d.starts_with(b"BM") || !matches!(head, 40 | 52 | 56 | 64 | 108 | 124) || half(d, 26) != 1 || !matches!(bits, 1 | 4 | 8 | 16 | 24 | 32) || !(1..=1 << 20).contains(&wide) || high == 0 || high.unsigned_abs() > 1 << 20 {
        return None;
    }
    let masks = if head == 40 { match pack { 3 => 12, 6 => 16, _ => 0 } } else { 0 };
    let colours = match long(d, 46) {
        0 if bits <= 8 => 1 << bits,
        n => n,
    };
    if !matches!(pack, 0..=3 | 6) || colours > 256 || bits <= 8 && colours > 1 << bits || matches!(pack, 1 | 2) != (pack > 0 && bits <= 8) || matches!(pack, 3 | 6) && !matches!(bits, 16 | 32) {
        return None;
    }
    let (row, rows) = ((wide as usize * bits).div_ceil(32) * 4, high.unsigned_abs() as usize);
    let packed = matches!(pack, 1 | 2);
    let body = if packed { long(d, 34) } else { row * rows };
    let said = long(d, 34);
    let first = 14 + head + masks + 4 * colours;
    let sized = packed || said == 0 || said >= body && said - body <= 4;
    let end = start + body;
    let exact = long(d, 6) == 0 && (start == first || start == first + 2 || start % 4 == 0 && start == (first + 3) / 4 * 4) && sized && d.len() >= end && d.len() - end <= 4 && long(d, 2).abs_diff(d.len()) <= 4 && (!packed || said > 0);
    (start >= 14 + head && start < d.len()).then_some(Shape { start, row: if packed { 1 } else { row }, rows: if packed { body } else { rows }, exact })
}

pub(crate) fn mend(d: &[u8]) -> Mended {
    let now = shape(d);
    if now.as_ref().is_some_and(|s| s.exact) {
        return healthy("bmp");
    }
    if let Some(out) = only(d, 0..54, |t| shape(t).is_some_and(|s| s.exact)) {
        return flipped("bmp", out);
    }
    let Some(s) = now else { return broken("bmp", "the part that says how big the picture is, is damaged") };
    let whole = s.start + s.row * s.rows;
    if whole <= d.len() {
        return healthy("bmp");
    }
    if whole > d.len().saturating_mul(20) {
        return broken("bmp", "almost nothing of the picture is left");
    }
    let mut out = d.to_vec();
    out.resize(whole, 0);
    out[2..6].copy_from_slice(&(whole as u32).to_le_bytes());
    saved("bmp", out, "the part of the picture that is left opens again", part(d.len() - s.start, whole - s.start, "picture"))
}
