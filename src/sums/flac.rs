use super::{
    crc::{flip, Crc, Edit},
    md5::Md5,
    subframe::Bits,
    Budget,
};

struct Info {
    rate: usize,
    channels: usize,
    bits: usize,
    total: u64,
    min_block: usize,
    max_block: usize,
    min_frame: usize,
    max_frame: usize,
    digest: [u8; 16],
}
fn be(d: &[u8]) -> usize {
    d.iter().fold(0, |v, &b| (v << 8) | b as usize)
}

fn comments(mut d: &[u8]) -> Option<()> {
    fn take(d: &mut &[u8]) -> Option<usize> {
        let n = super::le32(d.get(..4)?, 0);
        *d = &d[4..];
        Some(n as usize)
    }
    let vendor = take(&mut d)?;
    std::str::from_utf8(d.get(..vendor)?).ok()?;
    d = &d[vendor..];
    let count = take(&mut d)?;
    for _ in 0..count {
        let len = take(&mut d)?;
        let text = std::str::from_utf8(d.get(..len)?).ok()?;
        if !text.contains('=') {
            return None;
        }
        d = &d[len..];
    }
    d.is_empty().then_some(())
}

fn metadata(d: &mut [u8]) -> Option<(Info, usize)> {
    if d.len() < 42 || d[4] & 127 != 0 || be(&d[5..8]) != 34 {
        return None;
    }
    let packed = u64::from_be_bytes(d[18..26].try_into().ok()?);
    let info = Info {
        rate: (packed >> 44) as usize,
        channels: ((packed >> 41) & 7) as usize + 1,
        bits: ((packed >> 36) & 31) as usize + 1,
        total: packed & 0xfffffffff,
        min_block: be(&d[8..10]),
        max_block: be(&d[10..12]),
        min_frame: be(&d[12..15]),
        max_frame: be(&d[15..18]),
        digest: d[26..42].try_into().ok()?,
    };
    if info.min_block < 16 || info.max_block < info.min_block || info.rate == 0 || info.bits < 4 {
        return None;
    }
    let mut p = 4;
    loop {
        let header = d.get(p..p + 4)?;
        let kind = header[0] & 127;
        if kind == 127 || (kind == 0 && p != 4) {
            return None;
        }
        let last = header[0] & 128 != 0;
        let begin = p + 4;
        p += 4 + be(&header[1..]);
        if p > d.len() {
            return None;
        }
        if kind == 4 {
            comments(&d[begin..p])?
        }
        if kind == 3 && (p - begin) % 18 != 0 {
            return None;
        }
        if kind == 1 {
            let padding = &mut d[begin..p];
            let mut bits = 0;
            let mut bytes = 0;
            for &b in padding.iter().filter(|&&b| b != 0) {
                bits += b.count_ones();
                bytes += 1;
                if bits > 2 && bytes > 1 {
                    return None;
                }
            }
            padding.fill(0);
        }
        if last {
            return Some((info, p));
        }
    }
}

struct Header {
    bytes: usize,
    number: u64,
    variable: bool,
    n: usize,
    mode: usize,
}
fn header(d: &[u8], info: &Info) -> Option<Header> {
    if d.len() < 6 || d[0] != 255 || d[1] & 254 != 248 || d[3] & 1 != 0 {
        return None;
    }
    let variable = d[1] & 1 != 0;
    let mode = (d[3] >> 4) as usize;
    if mode > 10 || info.channels != if mode < 8 { mode + 1 } else { 2 } {
        return None;
    }
    let bits = [info.bits, 8, 12, 0, 16, 20, 24, 32][(d[3] >> 1 & 7) as usize];
    if bits != info.bits {
        return None;
    }
    let count = d[4].leading_ones() as usize;
    if count == 1 || count > if variable { 7 } else { 6 } {
        return None;
    }
    let mut number = if count == 0 {
        d[4]
    } else {
        d[4] & (127 >> count)
    } as u64;
    let mut p = 4 + count.max(1);
    for &b in d.get(5..p)? {
        if b & 192 != 128 {
            return None;
        }
        number = (number << 6) | (b & 63) as u64;
    }
    if count > 1 && number < [0, 0, 128, 2048, 65536, 2097152, 67108864, 2147483648][count] {
        return None;
    }
    let n = match d[2] >> 4 {
        0 => return None,
        1 => 192,
        v @ 2..=5 => 576 << (v - 2),
        v @ 6..=7 => {
            let q = p + (v - 5) as usize;
            let x = be(d.get(p..q)?);
            p = q;
            x + 1
        }
        v => 256 << (v - 8),
    };
    let rate = match d[2] & 15 {
        v @ 0..=11 => [
            info.rate, 88200, 176400, 192000, 8000, 16000, 22050, 24000, 32000, 44100, 48000, 96000,
        ][v as usize],
        12 => {
            p += 1;
            *d.get(p - 1)? as usize * 1000
        }
        v @ 13..=14 => {
            p += 2;
            be(d.get(p - 2..p)?) * if v == 14 { 10 } else { 1 }
        }
        _ => return None,
    };
    if rate != info.rate || n > info.max_block || *d.get(p)? as u32 != Crc::Header.sum(&d[..p]) {
        return None;
    }
    Some(Header {
        bytes: p + 1,
        number,
        variable,
        n,
        mode,
    })
}

fn decode(d: &[u8], info: &Info, h: &Header) -> Option<(usize, Vec<u8>)> {
    let mut reader = Bits {
        src: d,
        bit: h.bytes * 8,
    };
    let mut channels = Vec::new();
    for c in 0..info.channels {
        let side = matches!((h.mode, c), (8 | 10, 1) | (9, 0));
        channels.push(reader.channel(h.n, info.bits + side as usize)?);
    }
    if reader.read((8 - reader.bit % 8) % 8)? != 0 {
        return None;
    }
    let pos = reader.bit / 8;
    if be(d.get(pos..pos + 2)?) as u32 != Crc::Frame.sum(&d[..pos]) {
        return None;
    }
    let end = pos + 2;
    if end < info.min_frame || (info.max_frame != 0 && end > info.max_frame) {
        return None;
    }
    let bytes = info.bits.div_ceil(8);
    let mut pcm = Vec::with_capacity(h.n * bytes * info.channels);
    let bound = 1i64 << (info.bits - 1);
    for j in 0..h.n {
        match h.mode {
            8 => channels[1][j] = channels[0][j] - channels[1][j],
            9 => channels[0][j] += channels[1][j],
            10 => {
                let side = channels[1][j];
                let mid = channels[0][j] * 2 + (side & 1);
                channels[0][j] = (mid + side) >> 1;
                channels[1][j] = (mid - side) >> 1;
            }
            _ => (),
        }
        for ch in &channels {
            let v = ch[j];
            if !(-bound..bound).contains(&v) {
                return None;
            }
            pcm.extend_from_slice(&v.to_le_bytes()[..bytes])
        }
    }
    Some((end, pcm))
}

#[derive(Clone)]
struct Path {
    md5: Md5,
    edit: Edit,
}

#[derive(Default)]
struct Sequence {
    samples: u64,
    frame: u64,
    variable: Option<bool>,
}
impl Sequence {
    fn accepts(&self, h: &Header) -> bool {
        self.variable.is_none_or(|v| v == h.variable)
            && h.number == if h.variable { self.samples } else { self.frame }
    }
}

fn valid_block(h: &Header, end: usize, len: usize, info: &Info) -> bool {
    end == len || (h.n >= info.min_block && (h.variable || h.n == info.max_block))
}

fn recover(
    d: &mut [u8],
    offset: usize,
    info: &Info,
    seq: &Sequence,
    paths: &mut Vec<Path>,
    budget: &mut Budget,
) -> Option<(usize, Header)> {
    let max = if info.max_frame == 0 {
        1 << 20
    } else {
        info.max_frame
    };
    let mut end = d.len();
    for pos in 6..d.len().min(max + 1) {
        if d[pos] == 255
            && header(&d[pos..], info).is_some_and(|h| {
                if h.variable {
                    h.number > seq.samples && h.number <= seq.samples + info.max_block as u64
                } else {
                    h.number == seq.frame + 1
                }
            })
        {
            end = pos;
            break;
        }
    }
    if end > max || end > 1 << 20 {
        return budget.stop();
    }
    if end < 8 || end < info.min_frame || super::erased(&d[..end]) {
        return None;
    }
    let delta = Crc::Frame.sum(&d[..end - 2]) ^ be(&d[end - 2..end]) as u32;
    if delta == 0 {
        return None;
    }
    let mut result: Option<Header> = None;
    let mut next = Vec::new();
    for edit in Crc::Frame.solve(0..end - 2, Some(end - 2), delta, budget)? {
        budget.spend(end + info.max_block * info.channels * 2)?;
        flip(d, &edit);
        let candidate = header(&d[..end], info)
            .filter(|h| seq.accepts(h) && valid_block(h, end, d.len(), info))
            .and_then(|h| {
                let (used, pcm) = decode(&d[..end], info, &h)?;
                (used == end).then_some((h, pcm))
            });
        flip(d, &edit);
        if let Some((h, pcm)) = candidate {
            if result
                .as_ref()
                .is_some_and(|prev| prev.n != h.n || prev.variable != h.variable)
            {
                return None;
            }
            result = Some(h);
            for path in paths.iter() {
                if next.len() >= 2048 || path.edit.len() > 32 {
                    return budget.stop();
                }
                budget.spend(pcm.len())?;
                let mut path = path.clone();
                path.md5.update(&pcm);
                path.edit.extend(edit.iter().map(|&(p, m)| (offset + p, m)));
                next.push(path);
            }
            if info.digest == [0; 16] && next.len() > 1 {
                return None;
            }
        }
    }
    *paths = next;
    Some((end, result?))
}

pub(super) fn repair(d: &mut [u8], budget: &mut Budget) -> Option<()> {
    let (info, mut p) = metadata(d)?;
    let mut paths = vec![Path {
        md5: Md5::new(),
        edit: Vec::new(),
    }];
    let mut seq = Sequence::default();
    while p < d.len() {
        let data = &mut d[p..];
        let clean = header(data, &info)
            .filter(|h| seq.accepts(h))
            .and_then(|h| {
                let (end, pcm) = decode(data, &info, &h)?;
                valid_block(&h, end, data.len(), &info).then_some((end, h, pcm))
            });
        let (used, h) = if let Some((end, h, pcm)) = clean {
            for path in &mut paths {
                budget.spend(pcm.len())?;
                path.md5.update(&pcm);
            }
            (end, h)
        } else {
            recover(data, p, &info, &seq, &mut paths, budget)?
        };
        p += used;
        seq.variable = Some(h.variable);
        seq.samples += h.n as u64;
        seq.frame += 1;
    }
    if seq.frame == 0 || (info.total != 0 && seq.samples != info.total) {
        return None;
    }
    let mut matches = paths
        .into_iter()
        .filter(|path| info.digest == [0; 16] || path.md5.clone().finish() == info.digest);
    let answer = matches.next()?;
    if matches.next().is_some() {
        return None;
    }
    flip(d, &answer.edit);
    d[..4].copy_from_slice(b"fLaC");
    Some(())
}
