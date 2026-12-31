use super::{
    be32, byte_repair, crc_ok, crc_tables, crc_update, type_ok, zero_byte, Chunk, SIGNATURE,
};

const MAX_FILE: usize = 16 << 20;
const MAX_BODY: usize = 1 << 20;
const MAX_CHUNKS: usize = 131_072;
const MAX_COMPARED: usize = 64 << 20;

pub(super) struct Missing {
    pub(super) at: usize,
    pub(super) width: usize,
    pub(super) crc: u32,
    pub(super) split: usize,
}

pub(super) fn locate(data: &[u8]) -> Option<(Missing, Vec<u8>)> {
    if data.len() > MAX_FILE || !data.starts_with(&SIGNATURE) {
        return None;
    }
    let mut compressed = Vec::new();
    let mut offset = SIGNATURE.len();
    let mut missing = None;
    for i in 0..MAX_CHUNKS {
        let head = data.get(offset..offset + 12)?;
        let c = Chunk {
            offset,
            length: be32(head, 0) as usize,
            ctype: head[4..8].try_into().ok()?,
        };
        if !type_ok(&c.ctype) || (i == 0 && (&c.ctype != b"IHDR" || c.length != 13)) {
            return None;
        }
        if c.length > data.len() - offset - 12 || !crc_ok(data, &c) {
            if &c.ctype != b"IDAT"
                || missing.is_some()
                || !(1..=MAX_BODY).contains(&c.length)
                || data.len() + c.length > MAX_FILE
            {
                return None;
            }
            missing = Some(Missing {
                at: offset + 8,
                width: c.length,
                crc: be32(head, 8),
                split: compressed.len(),
            });
            offset += 12;
            continue;
        }
        if &c.ctype == b"IDAT" {
            compressed.extend_from_slice(&data[c.data_range()]);
        }
        offset = c.end();
        if &c.ctype == b"IEND" {
            if c.length != 0 || offset != data.len() {
                return None;
            }
            return Some((missing?, compressed));
        }
    }
    None
}

pub(super) struct Window {
    required: u32,
    width: usize,
    outgoing: [u32; 256],
}

impl Window {
    pub(super) fn new(width: usize, crc: u32) -> Self {
        let mut prefix = crc_update(u32::MAX, b"IDAT");
        let mut basis: [u32; 8] = std::array::from_fn(|bit| crc_tables()[0][1 << bit]);
        for _ in 0..width {
            prefix = zero_byte(prefix);
            basis = basis.map(zero_byte);
        }
        let mut outgoing = [0; 256];
        for (bit, &contribution) in basis.iter().enumerate() {
            let start = 1 << bit;
            for j in 0..start {
                outgoing[start + j] = outgoing[j] ^ contribution;
            }
        }
        Self {
            required: !crc ^ prefix,
            width,
            outgoing,
        }
    }

    pub(super) fn visit<'a>(
        &self,
        bytes: &'a [u8],
        mut emit: impl FnMut(&'a [u8]) -> bool,
    ) -> bool {
        if bytes.len() < self.width {
            return true;
        }
        let table = &crc_tables()[0];
        let mut state = crc_update(0, &bytes[..self.width]);
        for start in 0..=bytes.len() - self.width {
            let end = start + self.width;
            if state == self.required && !emit(&bytes[start..end]) {
                return false;
            }
            if end == bytes.len() {
                break;
            }
            state = zero_byte(state)
                ^ self.outgoing[bytes[start] as usize]
                ^ table[bytes[end] as usize];
        }
        true
    }
}

pub(super) fn matching_copy(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    const INCONCLUSIVE: &str = "conflicting PNG donors or incomplete copy search";
    let Some((missing, compressed)) = locate(data) else {
        return Ok(None);
    };
    let (before, after) = compressed.split_at(missing.split);
    if before.len().max(after.len()) < missing.width {
        return Ok(None);
    }
    let window = Window::new(missing.width, missing.crc);
    let mut donor: Option<Vec<u8>> = None;
    let mut remaining = MAX_COMPARED;
    for region in [before, after] {
        if !window.visit(region, |fragment| {
            if let Some(previous) = donor.as_deref() {
                if remaining < fragment.len() {
                    return false;
                }
                remaining -= fragment.len();
                fragment == previous
            } else {
                donor = Some(fragment.to_vec());
                true
            }
        }) {
            return Err(INCONCLUSIVE);
        }
    }
    super::truncated::shifted(&window, before, after, &mut donor, &mut remaining)
        .ok_or(INCONCLUSIVE)?;
    let Some(donor) = donor else { return Ok(None) };
    let mut out = Vec::with_capacity(data.len() + missing.width);
    out.extend_from_slice(&data[..missing.at]);
    out.extend_from_slice(&donor);
    out.extend_from_slice(&data[missing.at..]);
    drop(compressed);
    Ok(byte_repair::valid(&out).then_some(out))
}
