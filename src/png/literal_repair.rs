use super::{be32, byte_repair, crc_ok, header_loose, inflate, parse_ihdr, Chunk, SIGNATURE};

const MAX_FILE: usize = 1 << 20;
const MAX_RAW: usize = 4 << 20;
const MAX_RUNS: usize = 4;
const MAX_WORK: usize = 48 << 20;

fn project(prefix: &[u8], stride: usize, count: usize) -> Vec<u8> {
    if prefix.len() < 4 * stride {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let p = prefix.len() - stride + i % stride;
        let a = prefix[p];
        let b = prefix[p - stride];
        let c = prefix[p - 2 * stride];
        let d = prefix[p - 3 * stride];
        let step = a.wrapping_sub(b);
        if b.wrapping_sub(c) != step || c.wrapping_sub(d) != step {
            break;
        }
        out.push(a.wrapping_add(step.wrapping_mul((1 + i / stride) as u8)));
    }
    out
}

fn fixed(values: &[u8], before: u8, after: u8, len: usize, skip: u32) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(len);
    let mut bits = 0u32;
    let mut width = 0;
    for (i, &v) in values.iter().enumerate() {
        let (code, n) = if v < 144 {
            (48 + u32::from(v), 8)
        } else {
            (256 + u32::from(v), 9)
        };
        let word = code.reverse_bits() >> (32 - n);
        let used = if i == 0 { skip } else { 0 };
        if used >= n || (word & ((1 << used) - 1)) != u32::from(before) >> (8 - used) {
            return None;
        }
        bits |= (word >> used) << width;
        width += n - used;
        while width >= 8 {
            out.push(bits as u8);
            bits >>= 8;
            width -= 8;
            if out.len() == len {
                return (bits == (u32::from(after) & ((1 << width) - 1))).then_some(out);
            }
        }
    }
    None
}

pub(super) fn resolve(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    let mut winner = None;
    if search(data, &mut winner).is_none() && winner.is_some() {
        return Err("inconclusive PNG literal sequence repair");
    }
    Ok(winner)
}

fn search(data: &[u8], winner: &mut Option<Vec<u8>>) -> Option<()> {
    if data.len() > MAX_FILE
        || !data.starts_with(&SIGNATURE)
        || data.get(12..16) != Some(b"IHDR")
        || be32(data, 8) != 13
    {
        return None;
    }
    let h = parse_ihdr(data.get(16..29)?)?;
    if h.interlace != 0
        || u64::from(h.width) * u64::from(h.height) > (MAX_RAW * 8) as u64
        || h.raw_size() > MAX_RAW as u64
    {
        return None;
    }
    let raw = h.raw_size() as usize;
    let row = raw / h.height as usize;
    let pixel = h.bits_pp().div_ceil(8) as usize;
    let mut pos = 8;
    let mut bad = None;
    let mut z = Vec::new();
    for _ in 0..8192 {
        if !header_loose(data, pos) {
            return None;
        }
        let c = Chunk {
            offset: pos,
            length: be32(data, pos) as usize,
            ctype: data[pos + 4..pos + 8].try_into().ok()?,
        };
        if !crc_ok(data, &c) {
            if &c.ctype != b"IDAT" || bad.is_some() {
                return None;
            }
            bad = Some((c.clone(), z.len()));
        }
        if &c.ctype == b"IDAT" {
            z.extend_from_slice(&data[c.data_range()]);
        }
        pos = c.end();
        if &c.ctype == b"IEND" {
            break;
        }
    }
    let (chunk, offset) = bad?;
    if pos != data.len() || z.len() < 11 {
        return None;
    }
    let stored = match z[2] & 7 {
        1 if z.len() == raw + 11
            && raw <= 65535
            && z[3..5] == (raw as u16).to_le_bytes()
            && z[5..7] == (!(raw as u16)).to_le_bytes() =>
        {
            true
        }
        3 => false,
        _ => return None,
    };

    let body = chunk.data_range();
    let first_literal = if stored { 7 } else { 3 };
    let mut gaps = Vec::new();
    let mut i = body.start;
    while i < body.end {
        let from = i;
        i += 1;
        if !matches!(data[from], 0 | 255) {
            continue;
        }
        while i < body.end && data[i] == data[from] {
            i += 1;
        }
        let start = offset + from - body.start;
        let end = start + i - from;
        if !(7..=256).contains(&(i - from)) || start < first_literal || end > z.len() - 4 {
            continue;
        }
        if gaps.len() == MAX_RUNS {
            return None;
        }
        gaps.push((from..i, start..end));
    }
    if gaps.is_empty()
        || inflate::zlib_decompress(&z, raw)
            .is_ok_and(|v| v.consumed == z.len() && h.check_raw(&v.data))
    {
        return None;
    }

    let mut probe = data.to_vec();
    let mut work = MAX_WORK;
    for (file, gap) in gaps {
        work = work.checked_sub(raw + z.len())?;
        let prefix = inflate::zlib_prefix(&z[..gap.start], raw);
        let col = prefix.len() % row;
        let mut proposals = std::collections::BTreeSet::new();
        for (history, stride, remaining) in [
            (
                &prefix[prefix.len() - col.saturating_sub(1)..],
                pixel,
                row - col,
            ),
            (&prefix[..], row, raw - prefix.len()),
        ] {
            let values = project(history, stride, remaining.min(gap.len() + 1));
            if stored {
                if let Some(patch) = values.get(..gap.len()) {
                    proposals.insert(patch.to_vec());
                }
            } else if !values.is_empty() {
                for skip in 0..=8 {
                    if let Some(patch) =
                        fixed(&values, z[gap.start - 1], z[gap.end], gap.len(), skip)
                    {
                        proposals.insert(patch);
                    }
                }
            }
        }
        for patch in proposals {
            work = work.checked_sub(chunk.length + 512)?;
            probe[file.clone()].copy_from_slice(&patch);
            if !crc_ok(&probe, &chunk) {
                continue;
            }
            work = work.checked_sub(data.len() + raw)?;
            if byte_repair::valid(&probe) {
                if winner.as_ref().is_some_and(|prior| prior != &probe) {
                    return None;
                }
                winner.get_or_insert_with(|| probe.clone());
            }
        }
        probe[file.clone()].copy_from_slice(&data[file]);
    }
    Some(())
}
