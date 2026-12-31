use super::scan::{decode_span, padding_ok, Kind, Rec, Shared, Words, FAR};
use std::rc::Rc;

#[derive(Default)]
pub(super) struct Interval(Vec<u8>);

impl Words for Interval {
    #[inline]
    fn word(&self, j: usize) -> u32 {
        self.0
            .get(j..j + 4)
            .map_or(0, |b| u32::from_be_bytes(b.try_into().unwrap()))
    }
}

impl Interval {
    pub(super) fn boundary(&mut self, raw: &[u8], sh: &Shared, mcus: usize) -> Option<usize> {
        if sh.geo.ncomp > 4 {
            return None;
        }
        self.0.clear();
        let mut p = 0;
        while let Some(&b) = raw.get(p) {
            if b == 0xff {
                if raw.get(p + 1) != Some(&0) {
                    break;
                }
                p += 1;
            }
            self.0.push(b);
            p += 1;
        }
        let bits = (self.0.len() * 8) as i64;
        self.0.extend([0; 4]);
        let end = decode_span(
            self,
            0,
            0,
            0,
            &mut [0; 4],
            0,
            mcus as i64,
            bits,
            &sh.ctx,
            &mut Rec::default(),
            0,
            None,
            FAR,
            None,
        );
        if end.kind != Kind::End {
            return None;
        }
        let used = (end.pos as usize).div_ceil(8);
        if !padding_ok(&self.0, end.pos, (8 * used) as i64) {
            return None;
        }
        Some(used + self.0[..used].iter().filter(|&&b| b == 0xff).count())
    }
}

fn code(k: usize) -> u8 {
    0xd0 + (k % 8) as u8
}

pub(super) fn valid_with_fill(data: &[u8], sh: &Rc<Shared>) -> bool {
    let Some(mut raw) = data.get(sh.hdr.scan_start..) else {
        return false;
    };
    if !raw.ends_with(&[0xff, 0xd9]) || !raw.windows(2).any(|p| p == [0xff, 0xff]) {
        return false;
    }
    let mut work = Interval::default();
    let mut remaining = sh.geo.nmcu;
    let mut filled = false;
    let mut k = 0;
    while remaining > 0 {
        let count = if sh.hdr.ri == 0 {
            remaining
        } else {
            remaining.min(sh.hdr.ri)
        };
        let Some(pos) = work.boundary(raw, sh, count) else {
            return false;
        };
        remaining -= count;
        let marker = if remaining == 0 { 0xd9 } else { code(k) };
        let rest = &raw[pos..];
        let n = rest.iter().take_while(|&&b| b == 0xff).count();
        if n == 0 || rest.get(n) != Some(&marker) {
            return false;
        }
        filled |= n > 1;
        raw = &rest[n + 1..];
        k += 1;
    }
    filled && raw.is_empty()
}

fn suggest(
    data: &[u8],
    at: usize,
    expected: u8,
    emit: &mut impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    let rest = &data[at..];
    if rest.starts_with(&[expected, 0xff]) && !emit(at, 2, &[0xff, expected]) {
        return false;
    }
    if rest.first() == Some(&expected) && !emit(at, 0, &[0xff]) {
        return false;
    }
    if rest.get(1) == Some(&expected) && !emit(at, 1, &[0xff]) {
        return false;
    }
    if rest.get(1..3) == Some(&[0xff, expected]) && !emit(at, 1, &[]) {
        return false;
    }
    if rest.first() == Some(&0xff) {
        if !emit(at + 1, 0, &[expected]) {
            return false;
        }
        if rest.len() >= 2 && !emit(at + 1, 1, &[expected]) {
            return false;
        }
        if rest.get(2) == Some(&expected) && rest[1] != 0xff {
            if !emit(at + 1, 1, &[]) || !emit(at + 1, 2, &[expected, rest[1]]) {
                return false;
            }
        }
    }
    true
}

pub(super) fn scan(
    data: &[u8],
    sh: &Rc<Shared>,
    mut emit: impl FnMut(usize, usize, &[u8]) -> bool,
) -> bool {
    let ri = sh.hdr.ri;
    if ri == 0 || ri >= sh.geo.nmcu || !data.ends_with(&[0xff, 0xd9]) {
        return true;
    }
    let mut work = Interval::default();
    let mut start = sh.hdr.scan_start;
    for k in 0..(sh.geo.nmcu - 1) / ri {
        let Some(raw) = data.get(start..) else {
            return true;
        };
        let Some(n) = work.boundary(raw, sh, ri) else {
            return true;
        };
        let at = start + n;
        let tail = &data[at..];
        let expected = code(k);
        if tail.starts_with(&[0xff, expected]) {
            start = at + 2;
            continue;
        }
        if tail.starts_with(&[0xff, 0xff]) && valid_with_fill(data, sh) {
            return true;
        }
        if at >= data.len() - 2 {
            return true;
        }
        return suggest(&data[..data.len() - 2], at, expected, &mut emit);
    }
    true
}
