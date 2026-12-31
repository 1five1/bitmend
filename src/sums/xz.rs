use super::{crc, le32, lzma, sha256::sha256, Budget, Parts, LIMIT};
use crate::png::crc32;

pub(super) const MAGIC: &[u8] = b"\xfd7zXZ\0";
fn vli(d: &[u8], p: &mut usize) -> Option<usize> {
    let mut n = 0u64;
    for i in 0..9 {
        let b = *d.get(*p)?;
        *p += 1;
        n |= ((b & 127) as u64) << (7 * i);
        if b < 128 {
            if n > LIMIT as u64 || (b == 0 && i != 0) {
                return None;
            }
            return Some(n as usize);
        }
    }
    None
}
fn write(d: &mut Vec<u8>, mut n: usize) {
    while n >= 128 {
        d.push(n as u8 | 128);
        n >>= 7
    }
    d.push(n as u8)
}
fn step(mut c: u64) -> u64 {
    for _ in 0..8 {
        c = (c >> 1) ^ if c & 1 != 0 { 0xc96c5795d7870f42 } else { 0 }
    }
    c
}
fn checksum(data: &[u8], width: usize) -> Vec<u8> {
    match width {
        4 => crc32(data).to_le_bytes().to_vec(),
        8 => (!data.iter().fold(!0u64, |v, &x| step(v ^ x as u64)))
            .to_le_bytes()
            .to_vec(),
        _ => sha256(data).to_vec(),
    }
}
fn near(a: &[u8], b: &[u8]) -> bool {
    let mut n = 0;
    let mut bits = 0;
    for (x, y) in a.iter().zip(b) {
        if x != y {
            n += 1;
            bits += (x ^ y).count_ones()
        }
    }
    n == 1 || bits == 2
}
fn body(
    data: &mut [u8],
    size: usize,
    prop: u8,
    sum: &mut [u8],
    budget: &mut Budget,
    fix: bool,
) -> Option<()> {
    let mut failed = 0;
    let mut field = None;
    if let Some(plain) = lzma::two(data, size, prop, &mut failed, budget) {
        budget.spend(size)?;
        let got = checksum(&plain, sum.len());
        if got == sum {
            return Some(());
        }
        if near(&got, sum) {
            field = Some(got)
        }
    }
    if !fix || budget.limited || super::erased(data) {
        return None;
    }
    let end = (failed + 6).min(data.len());
    let window = (14_000_000 / (size + data.len() + 256)).clamp(16, 16384);
    let raw =
        if data.first() == Some(&1) && size + 4 == data.len() && size <= 65536 && sum.len() != 32 {
            Some(checksum(&data[3..3 + size], sum.len()))
        } else {
            None
        };
    let mut answer = None;
    let mut trial = |i: usize, mask: u8| -> Option<()> {
        data[i] ^= mask;
        let got = lzma::two(data, size, prop, &mut 0, budget);
        data[i] ^= mask;
        if budget.limited {
            return None;
        }
        if let Some(out) = got {
            budget.spend(size.saturating_mul(3))?;
            if checksum(&out, sum.len()) == sum
                && (field.is_some() || answer.replace((i, mask)).is_some())
            {
                return None;
            }
        }
        Some(())
    };
    if let Some(got) = raw {
        let delta = got
            .iter()
            .zip(sum.iter())
            .rev()
            .fold(0u64, |v, (x, y)| (v << 8) | (x ^ y) as u64);
        let poly = if sum.len() == 4 {
            0xedb88320
        } else {
            0xc96c5795d7870f42
        };
        let mut effect = poly;
        for i in (3..3 + size).rev() {
            for b in (0..8).rev() {
                if effect == delta {
                    trial(i, 1 << b)?
                }
                effect = (effect >> 1) ^ if effect & 1 == 1 { poly } else { 0 };
            }
        }
        for i in [0, 1, 2, size + 3] {
            for b in 0..8 {
                trial(i, 1 << b)?
            }
        }
    } else if field.is_none() {
        let mut trace = lzma::Trace::default();
        let mut plain = Vec::new();
        let _ = lzma::traced(data, size, &[prop], true, &mut plain, &mut trace, budget);
        if budget.limited {
            return None;
        }
        let want = sum.to_vec();
        let right = |p: &[u8]| checksum(p, want.len()) == want;
        let hunt = lzma::Hunt { base: &plain, size, props: &[prop], two: true, trace: &trace, right: &right };
        let lower = if super::patient() { 0 } else { end.saturating_sub(1 << 18) };
        answer = hunt.sweep(data, &plain, lower..end, budget)?;
    } else {
        for i in (end.saturating_sub(window)..end).rev() {
            for b in 0..8 {
                trial(i, 1 << b)?
            }
        }
    }
    if let Some(got) = field {
        sum.copy_from_slice(&got)
    } else {
        let (i, m) = answer?;
        data[i] ^= m
    }
    Some(())
}

#[derive(Clone, Copy)]
struct Record {
    unpadded: usize,
    size: usize,
}
impl Record {
    fn len(self) -> usize {
        self.unpadded.next_multiple_of(4)
    }
}

fn block(
    d: &mut [u8],
    rec: Record,
    width: usize,
    budget: &mut Budget,
    fix: bool,
    unsupported: &mut bool,
) -> Option<()> {
    let total = d.len();
    if total < width + 12 {
        return None;
    }
    let mut header = (*d.first()? as usize + 1) * 4;
    let valid =
        |d: &[u8], n: usize| n >= 8 && n <= total - width && crc32(&d[..n - 4]) == le32(d, n - 4);
    if !valid(d, header) {
        if !fix {
            return None;
        }
        let mut answer = None;
        for n in (8..=1024.min(total - width)).step_by(4) {
            let v = d[0];
            d[0] = (n / 4 - 1) as u8;
            let good = valid(d, n);
            d[0] = v;
            if good && answer.replace(n).is_some() {
                return None;
            }
        }
        if let Some(n) = answer {
            header = n;
            d[0] = (n / 4 - 1) as u8
        } else {
            if header < 8 || header > total - width {
                return None;
            }
            crc::correct(d, 0..header - 4, header - 4, budget)?;
            if header != (d[0] as usize + 1) * 4 {
                return None;
            }
        }
    }
    let h = &d[..header - 4];
    if h[1] & 63 != 0 {
        *unsupported = true;
        return None;
    }
    let mut p = 2;
    let packed = rec.unpadded.checked_sub(width + header)?;
    if h[1] & 64 != 0 && vli(h, &mut p)? != packed {
        return None;
    }
    if h[1] & 128 != 0 && vli(h, &mut p)? != rec.size {
        return None;
    }
    if vli(h, &mut p)? != 33 || vli(h, &mut p)? != 1 {
        *unsupported = true;
        return None;
    }
    let prop = *h.get(p)?;
    if prop > 40 || h[p + 1..].iter().any(|&x| x != 0) || rec.size > 128 << 20 {
        *unsupported = true;
        return None;
    }
    let (front, sum) = d.split_at_mut(total - width);
    if front.get(header + packed..)?.iter().any(|&b| b != 0) {
        return None;
    }
    body(
        &mut front[header..header + packed],
        rec.size,
        prop,
        sum,
        budget,
        fix,
    )
}

fn index(d: &mut [u8], budget: &mut Budget) -> Option<Vec<Record>> {
    let n = d.len().checked_sub(4)?;
    crc::correct(d, 0..n, n, budget)?;
    if d[0] != 0 {
        return None;
    }
    let mut p = 1;
    let count = vli(d, &mut p)?;
    if count > 32768 {
        return None;
    }
    let mut entries = Vec::new();
    for _ in 0..count {
        let unpadded = vli(d, &mut p)?;
        let size = vli(d, &mut p)?;
        if unpadded < 5 {
            return None;
        }
        entries.push(Record { unpadded, size });
    }
    if p.next_multiple_of(4) != n || d[p..n].iter().any(|&x| x != 0) {
        return None;
    }
    Some(entries)
}
fn finish(out: &mut Vec<u8>, records: &[Record]) {
    let start = out.len();
    out.push(0);
    write(out, records.len());
    for r in records {
        write(out, r.unpadded);
        write(out, r.size)
    }
    out.resize(out.len().next_multiple_of(4), 0);
    let size = (out.len() - start) / 4;
    out.extend_from_slice(&crc32(&out[start..]).to_le_bytes());
    let end = out.len();
    out.extend_from_slice(&[0; 4]);
    out.extend_from_slice(&(size as u32).to_le_bytes());
    out.extend_from_within(6..8);
    let crc = crc32(&out[end + 4..]);
    out[end..end + 4].copy_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(b"YZ");
}

fn measure(d: &[u8], width: usize) -> Option<Record> {
    let mut p = (*d.first()? as usize + 1) * 4;
    if p < 8 || p > d.len() || crc32(&d[..p - 4]) != le32(d, p - 4) {
        return None;
    }
    let mut size = 0;
    loop {
        let c = *d.get(p)?;
        p += 1;
        if c == 0 {
            return Some(Record {
                unpadded: p + width,
                size,
            });
        }
        if (3..128).contains(&c) {
            return None;
        }
        let read = |i| Some(1 + u16::from_be_bytes(d.get(i..i + 2)?.try_into().ok()?) as usize);
        let n = read(p)?;
        size += n + if c >= 128 {
            ((c & 31) as usize) << 16
        } else {
            0
        };
        if size > 128 << 20 {
            return None;
        }
        p += if c <= 2 {
            2 + n
        } else {
            4 + usize::from(c >= 192) + read(p + 2)?
        };
    }
}

pub(super) fn repair(d: &mut Vec<u8>, budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    parts.foreign = true;
    if d.len() < 24 {
        return None;
    }
    crc::correct(d, 6..8, 8, budget)?;
    let width = match &d[6..8] {
        [0, 1] => 4,
        [0, 4] => 8,
        [0, 10] => 32,
        _ => return None,
    };
    parts.unconfirmed = !d.starts_with(MAGIC);
    d[..6].copy_from_slice(MAGIC);
    let mut end = d.len();
    while end >= 28 && d[end - 4..end] == [0; 4] {
        end -= 4
    }
    let f = end - 12;
    let mut records = Vec::new();
    let mut missing = 0;
    let mut lost_tail = false;
    if super::close(&d[f + 10..end], b"YZ") && crc::correct(d, f + 4..f + 10, f, budget).is_some() {
        if d[f + 8..f + 10] != d[6..8] {
            return None;
        }
        parts.unconfirmed |= d[f + 10..end] != *b"YZ";
        d[f + 10..end].copy_from_slice(b"YZ");
        let size = (le32(d, f + 4) as usize).checked_add(1)?.checked_mul(4)?;
        let start = f.checked_sub(size)?;
        if start < 12 {
            return None;
        }
        records = index(&mut d[start..f], budget)?;
        let total = records
            .iter()
            .try_fold(12usize, |n, r| n.checked_add(r.len()))?;
        if total > LIMIT {
            return None;
        }
        missing = total.checked_sub(start)?;
    } else {
        if d.windows(6).skip(1).any(|x| x == MAGIC) {
            return None;
        }
        let mut p = 12;
        while let Some(r) = measure(&d[p..], width) {
            if p + r.len() > d.len() {
                break;
            }
            if records.len() >= 32768 {
                return None;
            }
            records.push(r);
            p += r.len();
        }
        if records.is_empty() || d.get(p) == Some(&0) && d.ends_with(b"YZ") {
            return None;
        }
        lost_tail = true;
        parts
            .damaged
            .push("stream ending and any following blocks".into());
    }
    let mut kept = Vec::new();
    let mut pos: usize = 12;
    let mut dest = 12;
    let mut unsupported = false;
    for (i, r) in records.iter().enumerate() {
        let label = format!("block {}", i + 1);
        let mut found = None;
        for at in [
            Some(pos),
            (missing != 0).then(|| pos.checked_sub(missing)).flatten(),
        ]
        .into_iter()
        .flatten()
        {
            if at < dest {
                continue;
            }
            if let Some(b) = d.get_mut(at..at + r.len()) {
                if block(
                    b,
                    *r,
                    width,
                    budget,
                    missing == 0 && !lost_tail,
                    &mut unsupported,
                )
                .is_some()
                    && found.replace(at).is_some()
                {
                    return None;
                }
            }
        }
        if unsupported || budget.limited {
            return None;
        }
        if let Some(at) = found {
            if dest != at {
                d.copy_within(at..at + r.len(), dest)
            }
            dest += r.len();
            kept.push(*r);
            parts.intact.push(label)
        } else {
            parts.damaged.push(label)
        }
        pos += r.len();
    }
    if !parts.damaged.is_empty() || missing != 0 {
        if kept.is_empty() || missing != 0 && kept.len() == records.len() {
            return None;
        }
        d.truncate(dest);
        finish(d, &kept);
        parts.rebuilt = true;
    }
    parts.foreign = false;
    Some(())
}
