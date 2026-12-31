use super::{be32, byte_repair, crc_ok, crc_update, header_plausible, type_ok, Chunk, SIGNATURE};
use std::ops::Range;

const MAX_FILE: usize = 4 << 20;
const MAX_BODY: usize = 256 << 10;
const MAX_CUTS: usize = 65536;
const MAX_HOLE: usize = 8192;
const MAX_RUNS: usize = 8;
const RADIUS: usize = 32768;
const FLANK: usize = 4;
const MAX_WINDOWS: usize = 2_000_000;
const MAX_COMPARED: usize = 16 << 20;

struct Fault {
    body: Range<usize>,
    logical: Range<usize>,
    missing: usize,
}

fn boundary(data: &[u8], start: usize, end: usize) -> Option<usize> {
    if header_plausible(data, end) {
        return Some(end);
    }
    let mut work = MAX_COMPARED;
    for pos in end.saturating_sub(MAX_HOLE).max(start + 12)..end.min(data.len()) {
        if !header_plausible(data, pos) {
            continue;
        }
        let next = Chunk {
            offset: pos,
            length: be32(data, pos) as usize,
            ctype: data[pos + 4..pos + 8].try_into().ok()?,
        };
        work = work.checked_sub(next.length + 12)?;
        if crc_ok(data, &next) {
            return Some(pos);
        }
    }
    None
}

fn locate(data: &[u8]) -> Option<(Fault, Vec<u8>)> {
    if data.len() > MAX_FILE || !data.starts_with(&SIGNATURE) {
        return None;
    }
    let mut offset = 8;
    let mut fault = None;
    let mut z = Vec::new();
    for i in 0..65536 {
        let header = data.get(offset..offset + 12)?;
        let c = Chunk {
            offset,
            length: be32(header, 0) as usize,
            ctype: header[4..8].try_into().ok()?,
        };
        if !type_ok(&c.ctype)
            || c.length > MAX_FILE
            || (i == 0 && (&c.ctype != b"IHDR" || c.length != 13))
        {
            return None;
        }
        if c.end() <= data.len() && crc_ok(data, &c) {
            if &c.ctype == b"IDAT" {
                z.extend_from_slice(&data[c.data_range()]);
            }
            offset = c.end();
            if &c.ctype == b"IEND" {
                if c.length != 0 || offset != data.len() {
                    return None;
                }
                return Some((fault?, z));
            }
            continue;
        }
        if fault.is_some() || &c.ctype != b"IDAT" || !(5..=MAX_BODY).contains(&c.length) {
            return None;
        }
        let next = boundary(data, offset, c.end())?;
        let missing = c.end() - next;
        let body = offset + 8..next - 4;
        if missing > 0
            && (missing < 5
                || body.is_empty()
                || body.len() + 1 > MAX_CUTS
                || data.len() + missing > MAX_FILE)
        {
            return None;
        }
        let begin = z.len();
        z.extend_from_slice(&data[body.clone()]);
        fault = Some(Fault {
            body,
            logical: begin..z.len(),
            missing,
        });
        offset = next;
    }
    None
}

fn word(z: &[u8], at: usize, shift: usize) -> u32 {
    let v = u32::from_le_bytes(z[at..at + 4].try_into().unwrap());
    if shift == 0 {
        v
    } else {
        (v >> shift) | (u32::from(z[at + 4]) << (32 - shift))
    }
}

fn context(z: &[u8], at: usize, width: usize, shift: usize) -> u64 {
    (u64::from(word(z, at - FLANK, shift)) << 32) | u64::from(word(z, at + width, shift))
}

struct Search<'a> {
    data: &'a [u8],
    fault: Fault,
    z: Vec<u8>,
    windows: usize,
    compared: usize,
    winner: Option<Vec<u8>>,
}
impl Search<'_> {
    fn propose(
        &mut self,
        cut: usize,
        remove: usize,
        src: usize,
        width: usize,
        shift: usize,
    ) -> Option<()> {
        if src + width + FLANK + usize::from(shift != 0) > cut && src - FLANK < cut + remove {
            return Some(());
        }
        let body = &self.data[self.fault.body.clone()];
        self.compared = self.compared.checked_sub(body.len() + width)?;
        let i = cut - self.fault.logical.start;
        let mut patch = self.z[src..src + width].to_vec();
        if shift != 0 {
            for (j, b) in patch.iter_mut().enumerate() {
                *b = (*b >> shift) | (self.z[src + j + 1] << (8 - shift));
            }
        }
        let prefix = crc_update(
            u32::MAX,
            &self.data[self.fault.body.start - 4..self.fault.body.start + i],
        );
        let crc = !crc_update(crc_update(prefix, &patch), &body[i + remove..]);
        if crc != be32(self.data, self.fault.body.end) {
            return Some(());
        }
        let mut repaired = Vec::with_capacity(body.len() + self.fault.missing);
        repaired.extend_from_slice(&body[..i]);
        repaired.extend_from_slice(&patch);
        repaired.extend_from_slice(&body[i + remove..]);
        if let Some(first) = &self.winner {
            return (first == &repaired).then_some(());
        }
        self.winner = Some(repaired);
        Some(())
    }

    fn search(&mut self, cuts: Range<usize>, remove: usize, width: usize) -> Option<()> {
        let mut targets = Vec::new();
        for pos in cuts {
            if pos < FLANK || pos + remove + FLANK > self.z.len() {
                continue;
            }
            let key = context(&self.z, pos, remove, 0);
            if key.to_le_bytes().iter().all(|&b| b == key as u8) {
                continue;
            }
            targets.push((key, pos));
        }
        if targets.is_empty() {
            return Some(());
        }
        let begin = targets.first()?.1.saturating_sub(RADIUS).max(FLANK);
        let end =
            (targets.last()?.1 + RADIUS + 1).min(self.z.len().saturating_sub(width + FLANK) + 1);
        targets.sort_unstable();
        let mut first = vec![false; 65536];
        for &(key, _) in &targets {
            first[(key >> 32) as u16 as usize] = true;
        }
        for src in begin..end {
            let phases = if src + width + FLANK < self.z.len() {
                8
            } else {
                1
            };
            self.windows = self.windows.checked_sub(phases)?;
            for shift in 0..phases {
                let left = word(&self.z, src - FLANK, shift);
                if !first[left as u16 as usize] {
                    continue;
                }
                let key = (u64::from(left) << 32) | u64::from(word(&self.z, src + width, shift));
                let i = targets.partition_point(|&(v, _)| v < key);
                for &(v, pos) in &targets[i..] {
                    if v != key {
                        break;
                    }
                    self.windows = self.windows.checked_sub(1)?;
                    self.propose(pos, remove, src, width, shift)?;
                }
            }
        }
        Some(())
    }
}

pub(super) fn repair(data: &[u8]) -> Option<Vec<u8>> {
    let (fault, z) = locate(data)?;
    let region = fault.logical.clone();
    let mut s = Search {
        data,
        fault,
        z,
        windows: MAX_WINDOWS,
        compared: MAX_COMPARED,
        winner: None,
    };
    if s.fault.missing != 0 {
        s.search(region.start..region.end + 1, 0, s.fault.missing)?;
    } else {
        let mut pos = region.start;
        let mut runs = 0;
        while pos < region.end {
            let start = pos;
            let fill = s.z[pos];
            pos += 1;
            if !matches!(fill, 0 | 255) {
                continue;
            }
            while pos < region.end && s.z[pos] == fill {
                pos += 1;
            }
            if (5..=MAX_HOLE).contains(&(pos - start)) {
                runs += 1;
                if runs > MAX_RUNS {
                    return None;
                }
                s.search(start..start + 1, pos - start, pos - start)?;
            }
        }
    }
    let body = s.winner?;
    let mut out = Vec::with_capacity(data.len() + s.fault.missing);
    out.extend_from_slice(&data[..s.fault.body.start]);
    out.extend_from_slice(&body);
    out.extend_from_slice(&data[s.fault.body.end..]);
    drop(s.z);
    byte_repair::valid(&out).then_some(out)
}
