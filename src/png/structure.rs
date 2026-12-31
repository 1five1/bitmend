use super::{
    be32, byte_repair::valid, crc32, crc_tables, crc_update, header_plausible, parse_ihdr, type_ok,
    SIGNATURE,
};
use std::ops::Range;

const END: &[u8; 12] = b"\0\0\0\0IEND\xaeB\x60\x82";
const MAX_INPUT: usize = 64 << 20;
const MAX_GAP: usize = 65536;
const MAX_RECORDS: usize = 131072;
const MAX_SEARCH_BYTES: usize = 256 << 20;

fn digest(kind: &[u8; 4], body: &[u8]) -> u32 {
    !crc_update(crc_update(u32::MAX, kind), body)
}

fn first(data: &[u8]) -> Option<usize> {
    let mut end = (data.len().checked_sub(25)?).min(MAX_GAP);
    if data.get(12..16) == Some(b"IHDR") {
        end = end.min(8);
    }
    (0..=end).find(|&pos| {
        let d = &data[pos..];
        if &d[4..8] != b"IHDR" && !(pos == 8 && data.starts_with(&SIGNATURE)) {
            return false;
        }
        parse_ihdr(&d[8..21]).is_some() && digest(b"IHDR", &d[8..21]) == be32(d, 21)
    })
}

pub(crate) fn looks_like(data: &[u8]) -> bool {
    data.starts_with(&SIGNATURE) || first(data).is_some()
}

fn follows(d: &[u8]) -> bool {
    END.starts_with(d) || (d.len() >= 12 && type_ok(&d[4..8]))
}

#[derive(Clone, Copy)]
struct Record {
    kind: [u8; 4],
    length: usize,
    consumed: usize,
}

impl Record {
    fn new(kind: [u8; 4], length: usize) -> Self {
        Self {
            kind,
            length,
            consumed: 12 + length,
        }
    }
}

fn intact(d: &[u8]) -> Option<Record> {
    if !header_plausible(d, 0) {
        return None;
    }
    let n = be32(d, 0) as usize;
    (crc32(&d[4..8 + n]) == be32(d, 8 + n)).then(|| Record::new(d[4..8].try_into().unwrap(), n))
}

struct Scan {
    remaining: usize,
}

impl Scan {
    fn charge(&mut self, n: usize) -> Result<(), ()> {
        self.remaining = self.remaining.checked_sub(n).ok_or(())?;
        Ok(())
    }

    fn boundary(&mut self, d: &[u8], kind: [u8; 4], choice: &mut Option<Record>) -> Result<(), ()> {
        self.charge(d.len())?;
        let table = &crc_tables()[0];
        let mut crc = crc_update(u32::MAX, &kind);
        for pos in 8..=d.len() - 4 {
            if !crc == be32(d, pos) && follows(&d[pos + 4..]) {
                if choice.is_some() {
                    return Err(());
                }
                *choice = Some(Record::new(kind, pos - 8));
            }
            crc = (crc >> 8) ^ table[(crc as u8 ^ d[pos]) as usize];
        }
        Ok(())
    }

    fn next(&mut self, d: &[u8]) -> Result<Option<Record>, ()> {
        if let Some(r) = intact(d) {
            return Ok(Some(r));
        }
        if d.len() < 8 {
            return Err(());
        }
        let kind: [u8; 4] = d[4..8].try_into().unwrap();
        let size = be32(d, 0) as usize;
        let mut choice = None;
        if d.len() >= 12 {
            if type_ok(&kind) {
                self.boundary(d, kind, &mut choice)?;
            }
            if kind != *b"IDAT" {
                self.boundary(d, *b"IDAT", &mut choice)?;
            }
            if size <= d.len() - 12 && follows(&d[size + 12..]) {
                for name in [
                    b"PLTE", b"tRNS", b"pHYs", b"gAMA", b"cHRM", b"iCCP", b"sRGB", b"tIME",
                    b"tEXt", b"zTXt", b"iTXt", b"bKGD", b"sBIT", b"eXIf", b"hIST",
                ] {
                    if name == &kind {
                        continue;
                    }
                    self.charge(size)?;
                    if digest(name, &d[8..size + 8]) == be32(d, size + 8) {
                        if choice.is_some() {
                            return Err(());
                        }
                        choice = Some(Record::new(*name, size));
                    }
                }
            }
        }
        if choice.is_some() {
            return Ok(choice);
        }
        if &kind == b"IDAT" && size <= d.len() - 8 {
            let tail = &d[8 + size..];
            if tail.len() >= 4 && follows(&tail[4..]) {
                return Ok(Some(Record::new(kind, size)));
            }
            let crc = digest(&kind, &d[8..8 + size]).to_be_bytes();
            for kept in 0..=3.min(tail.len()) {
                if tail[..kept] == crc[..kept]
                    && (tail.len() == kept || header_plausible(tail, kept))
                {
                    if choice.is_some() {
                        return Err(());
                    }
                    choice = Some(Record {
                        kind,
                        length: size,
                        consumed: 8 + size + kept,
                    });
                }
            }
        }
        Ok(choice)
    }

    fn gap(&mut self, d: &[u8]) -> Option<usize> {
        if header_plausible(d, 0) {
            return None;
        }
        let end = MAX_GAP.min(d.len().checked_sub(12)?);
        self.charge(end).ok()?;
        for pos in 1..=end {
            if !header_plausible(d, pos) {
                continue;
            }
            self.charge(12 + be32(d, pos) as usize).ok()?;
            if intact(&d[pos..]).is_some() {
                if pos >= 12 && be32(d, 0) as usize == pos - 12 {
                    return None;
                }
                return Some(pos);
            }
        }
        None
    }
}

fn write_record(out: &mut Vec<u8>, kind: &[u8; 4], body: &[u8]) {
    out.extend_from_slice(&(body.len() as u32).to_be_bytes());
    out.extend_from_slice(kind);
    out.extend_from_slice(body);
    out.extend_from_slice(&digest(kind, body).to_be_bytes());
}

fn at_end(d: &[u8]) -> bool {
    END.starts_with(d)
        || (d.len() == 12 && (&d[4..8] == b"IEND" || &d[8..] == &END[8..]))
        || (d.len() > 12 && d.chunks(12).all(|part| part == END))
}

pub(crate) fn repair(data: &[u8]) -> Option<(Vec<u8>, &'static str)> {
    if data.len() > MAX_INPUT {
        return None;
    }
    let start = first(data)?;
    let mut d = &data[start + 25..];
    let mut out = Vec::with_capacity(data.len());
    out.extend_from_slice(&SIGNATURE);
    write_record(&mut out, b"IHDR", &data[start + 8..start + 21]);
    let mut scan = Scan {
        remaining: MAX_SEARCH_BYTES,
    };
    let mut images: Vec<Range<usize>> = Vec::new();
    let mut count = 1;
    let mut checksum = false;
    loop {
        if at_end(d) {
            out.extend_from_slice(END);
            break;
        }
        if count >= MAX_RECORDS - 1 || d.len() < 8 {
            return None;
        }
        let Some(item) = scan.next(d).ok()? else {
            d = &d[scan.gap(d)?..];
            continue;
        };
        if item.kind == *b"IEND" {
            return None;
        }
        if item.kind == *b"IHDR" {
            if count != 1 || d.get(..25) != Some(&out[8..33]) {
                return None;
            }
            d = &d[25..];
            count += 1;
            continue;
        }
        let pos = out.len();
        if pos + 12 + item.length > MAX_INPUT {
            return None;
        }
        let body = &d[8..item.length + 8];
        if item.kind == *b"IDAT" {
            if images.last().is_some_and(|r| r.end != pos) {
                return None;
            }
            images.push(pos..pos + 12 + item.length);
            checksum |= item.consumed != 12 + item.length
                || digest(&item.kind, body) != be32(d, 8 + item.length);
        }
        write_record(&mut out, &item.kind, body);
        d = &d[item.consumed..];
        count += 1;
    }
    if images.is_empty() || out.len() > MAX_INPUT {
        return None;
    }
    if valid(&out) {
        if out == data {
            return None;
        }
        return Some((
            out,
            if checksum {
                "PNG image stream independently confirms restored IDAT checksum"
            } else {
                "PNG signature, chunk boundaries and end marker validated"
            },
        ));
    }
    if checksum {
        return None;
    }
    reorder(&out, &images).map(|file| {
        (
            file,
            "unique IDAT arrangement passes complete PNG validation",
        )
    })
}

fn reorder(data: &[u8], images: &[Range<usize>]) -> Option<Vec<u8>> {
    let header = parse_ihdr(&data[16..29])?;
    if u64::from(header.width) * u64::from(header.height) > 1 << 30 {
        return None;
    }
    let raw = usize::try_from(header.raw_size()).ok()?;
    if raw > 128 << 20 {
        return None;
    }
    let n = images.len();
    let mut remaining = MAX_SEARCH_BYTES;
    let mut trials = 512usize;
    let mut winner = None;
    let mut consider = |order: &[usize]| -> Option<()> {
        trials = trials.checked_sub(1)?;
        let prefix = &data[..images[0].start];
        let suffix = &data[images[n - 1].end..];
        let total =
            prefix.len() + suffix.len() + order.iter().map(|&i| images[i].len()).sum::<usize>();
        if total > MAX_INPUT {
            return None;
        }
        let mut h = order.iter().flat_map(|&i| {
            let range = &images[i];
            data[range.start + 8..range.end - 4].iter().copied()
        });
        let (Some(cmf), Some(flg)) = (h.next(), h.next()) else {
            return Some(());
        };
        if cmf & 15 != 8
            || cmf >> 4 > 7
            || flg & 32 != 0
            || u16::from_be_bytes([cmf, flg]) % 31 != 0
        {
            return Some(());
        }
        remaining = remaining.checked_sub(total + raw)?;
        let mut file = Vec::with_capacity(total);
        file.extend_from_slice(prefix);
        for &i in order {
            file.extend_from_slice(&data[images[i].clone()]);
        }
        file.extend_from_slice(suffix);
        if file != data && winner.as_ref() != Some(&file) && valid(&file) {
            if winner.is_some() {
                return None;
            }
            winner = Some(file);
        }
        Some(())
    };
    let mut order: Vec<_> = (0..n).collect();
    if n <= 5 {
        while next_permutation(&mut order) {
            consider(&order)?;
        }
        order.reverse();
    } else if n <= 128 {
        for i in 0..n - 1 {
            let end = if n <= 12 { n } else { i + 2 };
            for j in i + 1..end {
                order.swap(i, j);
                consider(&order)?;
                order.swap(i, j);
            }
        }
    }
    if n <= 12 {
        for i in 0..n {
            if images[i].len() > 12 {
                for j in 0..=n {
                    if j == i + 1 {
                        continue;
                    }
                    order.insert(j, i);
                    consider(&order)?;
                    order.remove(j);
                }
            }
            if (0..n).any(|j| i != j && data[images[i].clone()] == data[images[j].clone()]) {
                order.remove(i);
                consider(&order)?;
                order.insert(i, i);
            }
        }
        if n > 5 {
            for i in 0..n {
                for j in 0..n {
                    if i.abs_diff(j) < 2 {
                        continue;
                    }
                    let part = order.remove(i);
                    order.insert(j, part);
                    consider(&order)?;
                    order.remove(j);
                    order.insert(i, part);
                }
            }
        }
    }
    let max_width = if n <= 64 { n / 2 } else { 1 };
    let mut comparisons = MAX_SEARCH_BYTES;
    for width in 1..=max_width {
        if width == 1 && n <= 12 {
            continue;
        }
        for first in 0..=n - 2 * width {
            let a = images[first].start;
            let b = images[first + width].start;
            let c = images[first + 2 * width - 1].end;
            if b - a != c - b {
                continue;
            }
            comparisons = comparisons.checked_sub(b - a)?;
            if data[a..b] == data[b..c] {
                let mut trial = order.clone();
                trial.drain(first..first + width);
                consider(&trial)?;
            }
        }
    }
    winner
}

fn next_permutation(order: &mut [usize]) -> bool {
    let Some(i) = order.windows(2).rposition(|p| p[0] < p[1]) else {
        return false;
    };
    let j = order.iter().rposition(|&v| v > order[i]).unwrap();
    order.swap(i, j);
    order[i + 1..].reverse();
    true
}
