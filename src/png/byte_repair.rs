use super::{
    be32, byte_scan, crc_ok, crc_update, header_loose, header_plausible, inflate, parse_ihdr,
    type_ok, Chunk, SIGNATURE,
};
use crate::byte_repair::{Edit, Outcome};
use std::collections::HashSet;

const MAX_INPUT: usize = 64 << 20;
const MAX_RAW: u64 = 128 << 20;
const MAX_CHUNKS: usize = 131072;
const MAX_PROPOSALS: usize = 32;

enum Check {
    Valid,
    Bad(usize),
    Invalid,
    Limit,
}

pub(crate) fn valid(data: &[u8]) -> bool {
    matches!(check(data), Check::Valid)
}

pub(crate) fn reached(data: &[u8]) -> (bool, usize) {
    match check(data) {
        Check::Valid => (true, data.len()),
        Check::Bad(at) => (false, at),
        _ => (false, 0),
    }
}

fn check(data: &[u8]) -> Check {
    Validator::default().check(data, false)
}

#[derive(Default)]
pub(super) struct Validator {
    chunks: Vec<Chunk>,
    compressed: Vec<u8>,
    scratch: inflate::Scratch,
}
impl Validator {
    pub(super) fn valid(&mut self, data: &[u8]) -> bool {
        matches!(self.check(data, true), Check::Valid)
    }

    fn check(&mut self, data: &[u8], defer_crc: bool) -> Check {
        if !data.starts_with(&SIGNATURE) {
            return Check::Bad(0);
        }
        let chunks = &mut self.chunks;
        chunks.clear();
        let mut off = 8;
        loop {
            if chunks.len() >= MAX_CHUNKS {
                return Check::Limit;
            }
            if !header_loose(data, off) {
                return Check::Bad(off);
            }
            let c = Chunk {
                offset: off,
                length: be32(data, off) as usize,
                ctype: data[off + 4..off + 8].try_into().unwrap(),
            };
            if !type_ok(&c.ctype) || (!defer_crc && !crc_ok(data, &c)) {
                return Check::Bad(off);
            }
            let last = &c.ctype == b"IEND";
            off = c.end();
            chunks.push(c);
            if last {
                break;
            }
        }
        if off != data.len() {
            return Check::Bad(off);
        }
        let first = &chunks[0];
        if &first.ctype != b"IHDR" {
            return Check::Invalid;
        }
        let Some(header) = parse_ihdr(&data[first.data_range()]) else {
            return Check::Invalid;
        };
        let pixels = u64::from(header.width) * u64::from(header.height);
        if pixels > MAX_RAW * 8 || header.raw_size() > MAX_RAW {
            return Check::Limit;
        }
        let mut palette = false;
        let mut started = false;
        let mut ended = false;
        for c in &chunks[1..] {
            if started && &c.ctype != b"IDAT" {
                ended = true;
            }
            match &c.ctype {
                b"PLTE" => {
                    if palette
                        || started
                        || matches!(header.color, 0 | 4)
                        || c.length == 0
                        || c.length > 768
                        || c.length % 3 != 0
                        || (header.color == 3 && c.length / 3 > 1 << header.depth)
                    {
                        return Check::Invalid;
                    }
                    palette = true;
                }
                b"IDAT" => {
                    if ended || (header.color == 3 && !palette) {
                        return Check::Invalid;
                    }
                    started = true;
                }
                b"IEND" if started && c.length == 0 => (),
                _ if c.ctype[0].is_ascii_uppercase() => return Check::Invalid,
                _ => (),
            }
        }
        if !started {
            return Check::Invalid;
        }
        let mut payloads = chunks
            .iter()
            .filter(|c| &c.ctype == b"IDAT")
            .map(|c| &data[c.data_range()]);
        let first = payloads.next().expect("IDAT checked above");
        let compressed = if let Some(second) = payloads.next() {
            self.compressed.clear();
            self.compressed.extend_from_slice(first);
            self.compressed.extend_from_slice(second);
            for payload in payloads {
                self.compressed.extend_from_slice(payload);
            }
            self.compressed.as_slice()
        } else {
            first
        };
        let Some(raw) = self.scratch.exact(compressed, header.raw_size() as usize) else {
            return Check::Invalid;
        };
        if !header.check_raw(raw) || (defer_crc && chunks.iter().any(|c| !crc_ok(data, c))) {
            return Check::Invalid;
        }
        Check::Valid
    }
}

#[derive(Default)]
struct Candidates {
    seen: HashSet<Edit>,
    winner: Option<Edit>,
    stop: Option<&'static str>,
}
impl Candidates {
    fn offer(&mut self, data: &[u8], at: usize, remove: usize, insert: &[u8]) -> bool {
        if self.stop.is_some() {
            return false;
        }
        let Some(edit) = Edit::new(data, at, remove, insert) else {
            return true;
        };
        if !self.seen.insert(edit.clone()) {
            return true;
        }
        if self.seen.len() > MAX_PROPOSALS {
            self.stop = Some("candidate limit reached");
            return false;
        }
        match check(&edit.apply(data)) {
            Check::Valid if self.winner.is_some() => {
                self.stop = Some("multiple distinct PNG repairs validate")
            }
            Check::Valid => self.winner = Some(edit),
            Check::Limit => self.stop = Some("PNG validation limit reached"),
            _ => (),
        }
        self.stop.is_none()
    }
    fn swap(&mut self, d: &[u8], i: usize) {
        if i + 1 < d.len() && d[i] != d[i + 1] {
            self.offer(d, i, 2, &[d[i + 1], d[i]]);
        }
    }
    fn signature(&mut self, d: &[u8]) {
        if d.len() < 7 {
            return;
        }
        for i in 0..8 {
            if d[..i] != SIGNATURE[..i] {
                break;
            }
            if d[i..].starts_with(&SIGNATURE[i + 1..]) {
                self.offer(d, i, 0, &SIGNATURE[i..i + 1]);
            }
            if let Some(tail) = d.get(i + 1..) {
                if tail.starts_with(&SIGNATURE[i + 1..]) {
                    self.offer(d, i, 1, &SIGNATURE[i..i + 1]);
                }
                if tail.starts_with(&SIGNATURE[i..]) {
                    self.offer(d, i, 1, &[]);
                }
            }
        }
        for i in 0..8 {
            self.swap(d, i);
        }
    }

    fn chunk(&mut self, d: &[u8], o: usize) {
        if d.len() - o == 1 {
            self.offer(d, o, 1, &[]);
            return;
        }
        if d.len() - o < 11 {
            return;
        }
        self.length(d, o);
        self.swap(d, o + 3);
        let length = be32(d, o);
        if length > 0x7fff_ffff {
            return;
        }
        let nominal = length as usize + 8;
        let start = o + 4;
        if nominal > d.len() - start + 1 {
            return;
        }
        let end = start + nominal;
        self.swap(d, end - 1);
        for after in [end, end - 1, end + 1] {
            if after > d.len() || (after != d.len() && !header_plausible(d, after)) {
                continue;
            }
            if !byte_scan::scan(&d[start..after], nominal, |i, n, bytes| {
                self.offer(d, start + i, n, bytes)
            }) {
                return;
            }
        }
    }

    fn length(&mut self, d: &[u8], o: usize) {
        for consumed in [3, 4, 5] {
            let start = o + consumed;
            if start + 8 > d.len() || !type_ok(&d[start..start + 4]) {
                continue;
            }
            let mut candidates = Vec::new();
            let mut add = |field: [u8; 4], i: usize, n: usize, b: &[u8]| {
                let len = u32::from_be_bytes(field) as usize;
                if len > d.len() - start - 8 {
                    return;
                }
                let after = start + 8 + len;
                if after == d.len() || header_plausible(d, after) {
                    candidates.push((after - 4, o + i, n, b.to_vec()));
                }
            };
            let current = &d[o..start];
            for i in 0..4 {
                if consumed < 5 {
                    let mut field = [0; 4];
                    field[..i].copy_from_slice(&current[..i]);
                    field[i + 1..].copy_from_slice(&current[consumed - 3 + i..]);
                    for b in 0..=255 {
                        if consumed == 4 && b == current[i] {
                            continue;
                        }
                        field[i] = b;
                        add(field, i, consumed - 3, &[b]);
                    }
                    if consumed == 4 && i < 3 && current[i] != current[i + 1] {
                        let mut field: [u8; 4] = current.try_into().unwrap();
                        field.swap(i, i + 1);
                        add(field, i, 2, &field[i..i + 2]);
                    }
                }
            }
            if consumed == 5 {
                for i in 0..5 {
                    let mut field = [0; 4];
                    field[..i].copy_from_slice(&current[..i]);
                    field[i..].copy_from_slice(&current[i + 1..]);
                    add(field, i, 1, &[]);
                }
            }
            candidates.sort_unstable_by_key(|t| t.0);
            let mut pos = start;
            let mut state = u32::MAX;
            for (crc_at, i, n, bytes) in candidates {
                state = crc_update(state, &d[pos..crc_at]);
                pos = crc_at;
                if !state == be32(d, crc_at) && !self.offer(d, i, n, &bytes) {
                    return;
                }
            }
        }
    }
}

pub(crate) fn repair(data: &[u8]) -> Outcome {
    if data.len() > MAX_INPUT {
        return Outcome::skip("PNG file exceeds byte-search limit");
    }
    let mut c = Candidates::default();
    match check(data) {
        Check::Valid => return Outcome::clean(),
        Check::Limit => return Outcome::skip("PNG validation limit reached"),
        Check::Invalid => {
            return Outcome::skip("invalid PNG structure or compressed data with intact CRCs")
        }
        Check::Bad(0) => c.signature(data),
        Check::Bad(offset) => c.chunk(data, offset),
    }
    if let Some(reason) = c.stop {
        return Outcome::skip(reason);
    }
    match c.winner {
        Some(edit) => Outcome::corrected(
            edit,
            "unique byte repair passes PNG checksums and full image validation",
        ),
        None => Outcome::skip("no single byte edit validated"),
    }
}
