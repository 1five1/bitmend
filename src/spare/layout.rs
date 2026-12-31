use super::sha::{sum, Sum};

pub(super) const LAYOUT: u32 = 1;
pub(super) const MARK: &[u8; 8] = b"\x89BFSPARE";
const PLATE: usize = 96;
const PIECE: usize = 1024;
const MOST_INDEX: u64 = 1 << 30;

pub(super) struct Entry {
    pub path: String,
    pub size: u64,
    pub saved: i64,
}

pub(super) struct Index {
    pub block: usize,
    pub section: usize,
    pub wide: usize,
    pub spares: usize,
    pub files: Vec<Entry>,
    pub data: Vec<(u32, Sum)>,
    pub parity: Vec<Sum>,
}

#[derive(Clone, Copy)]
pub(super) struct Shape {
    pub groups: usize,
    pub spares: usize,
    pub first: usize,
    pub count: usize,
    pub parity: usize,
}

pub(super) fn blocks(files: &[Entry], block: usize) -> usize {
    files.iter().map(|f| f.size.div_ceil(block as u64) as usize).sum()
}

pub(super) fn sections(total: usize, section: usize, wide: usize, spares: usize) -> Vec<Shape> {
    let (mut first, mut parity) = (0, 0);
    let mut list = Vec::new();
    while first < total {
        let count = section.min(total - first);
        let groups = count.div_ceil(wide);
        list.push(Shape {
            groups,
            spares,
            first,
            count,
            parity,
        });
        first += count;
        parity += groups * spares;
    }
    list
}

struct Reader<'a>(&'a [u8]);

impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let (a, b) = self.0.split_at_checked(n)?;
        self.0 = b;
        Some(a)
    }
    fn number(&mut self) -> Option<u64> {
        Some(u64::from_le_bytes(self.take(8)?.try_into().ok()?))
    }
}

impl Index {
    pub fn write(&self) -> Vec<u8> {
        let mut o = Vec::new();
        for n in [self.block, self.section, self.wide, self.spares, self.files.len()] {
            o.extend_from_slice(&(n as u64).to_le_bytes());
        }
        for f in &self.files {
            o.extend_from_slice(&(f.path.len() as u64).to_le_bytes());
            o.extend_from_slice(f.path.as_bytes());
            o.extend_from_slice(&f.size.to_le_bytes());
            o.extend_from_slice(&f.saved.to_le_bytes());
        }
        for (weak, strong) in &self.data {
            o.extend_from_slice(&weak.to_le_bytes());
            o.extend_from_slice(strong);
        }
        self.parity.iter().for_each(|s| o.extend_from_slice(s));
        o
    }
    pub fn read(d: &[u8]) -> Option<Self> {
        let mut r = Reader(d);
        let mut n = || r.number().and_then(|v| usize::try_from(v).ok());
        let (block, section, wide, spares, count) = (n()?, n()?, n()?, n()?, n()?);
        if !(1..=1 << 24).contains(&block) || section == 0 || wide == 0 || wide + spares > 256 || count > d.len() / 24 {
            return None;
        }
        let mut files = Vec::with_capacity(count);
        for _ in 0..count {
            let n = usize::try_from(r.number()?).ok()?;
            let path = String::from_utf8(r.take(n)?.to_vec()).ok()?;
            let safe = !path.contains('\\') && path.split('/').all(|p| !p.is_empty() && p != "." && p != ".." && !p.contains(':'));
            let (size, saved) = (r.number()?, r.number()? as i64);
            if !safe || size / block as u64 > d.len() as u64 {
                return None;
            }
            files.push(Entry { path, size, saved });
        }
        let total = blocks(&files, block);
        let parity: usize = sections(total, section, wide, spares).iter().map(|s| s.groups * s.spares).sum();
        if r.0.len() != total.checked_mul(20)?.checked_add(parity.checked_mul(16)?)? {
            return None;
        }
        let data = (0..total)
            .map(|_| Some((u32::from_le_bytes(r.take(4)?.try_into().ok()?), r.take(16)?.try_into().ok()?)))
            .collect::<Option<_>>()?;
        let parity = (0..parity).map(|_| r.take(16)?.try_into().ok()).collect::<Option<_>>()?;
        Some(Index {
            block,
            section,
            wide,
            spares,
            files,
            data,
            parity,
        })
    }
}

#[derive(Clone, Copy)]
pub(super) struct Plate {
    pub layout: u32,
    pub index: u64,
    pub parity: u64,
    pub sum: Sum,
    pub maker: [u8; 16],
}

impl Plate {
    pub fn write(&self) -> Vec<u8> {
        let mut o = MARK.to_vec();
        o.extend_from_slice(&self.layout.to_le_bytes());
        o.extend_from_slice(&[0; 4]);
        o.extend_from_slice(&self.index.to_le_bytes());
        o.extend_from_slice(&self.parity.to_le_bytes());
        o.extend_from_slice(&self.sum);
        o.extend_from_slice(&self.maker);
        o.resize(PLATE - 16, 0);
        let s = sum(&o);
        o.extend_from_slice(&s);
        o
    }
    pub fn read(d: &[u8]) -> Option<Self> {
        let d = d.get(..PLATE)?;
        if !d.starts_with(MARK) || sum(&d[..PLATE - 16]) != d[PLATE - 16..] {
            return None;
        }
        let n = |p: usize| u64::from_le_bytes(d[p..p + 8].try_into().unwrap());
        Some(Plate {
            layout: n(8) as u32,
            index: n(16),
            parity: n(24),
            sum: d[32..48].try_into().ok()?,
            maker: d[48..64].try_into().ok()?,
        })
    }
    pub fn version(&self) -> String {
        String::from_utf8_lossy(&self.maker).trim_end_matches('\0').to_string()
    }
}

pub(super) const HEAD: usize = 4096;

const ABOUT: &str = "Keep it with them, and keep a copy of the tool too: https://github.com/1five1/bitmend

How this file is built, so that anyone can write a new tool for it.
Numbers are little endian. A fingerprint is the first 16 bytes of a SHA-256.

1. This text, filled with line ends up to byte 4000, then the plate (96 bytes).
2. The index.
3. The spare pieces.
4. The index again.
5. This text and the plate again.

The plate: 8 bytes of mark, layout (4), zero (4), length of the index (8), length of all spare
pieces (8), fingerprint of the index (16), version of the tool (16), zeros up to byte 80,
fingerprint of those 80 bytes (16).

The index is cut into parts of 1024 bytes, the last may be shorter. In front of each part stands
its fingerprint. Joined together without the fingerprints it holds, each number 8 bytes long:
piece size B, pieces per section S, pieces per group W, spares per group P, number of files.
For each file: length of its name, name (UTF-8, parts split by /), size, time it was saved
(seconds since 1970). Then for every piece a quick sum (4) and a fingerprint (16). Then a
fingerprint (16) for every spare piece.

Pieces: each file is cut into pieces of B bytes, its last one filled with zeros. All pieces of
all files, in the order of the list, are counted from 0. The quick sum adds up the bytes (a) and
adds a to b after each byte; it is (a mod 65536) + 65536 * (b mod 65536).

Sections: every S pieces form a section, the last one may be smaller. A section with N pieces has
G = N / W groups, rounded up. Its piece n is in group n mod G, at row n / G rounded down.
A section has P * G spare pieces: first spare 0 of every group, then spare 1 of every group, and
so on. The sections follow each other.

Spare k of a group is the sum over its rows r of piece * 1 / ((255 - k) xor r). This is done byte
by byte in the field GF(256) with the polynomial x^8 + x^4 + x^3 + x^2 + 1, where adding is xor.
With as many good spare pieces as lost pieces in a group, the lost ones are the solution of those
equations.
";

pub(super) fn head(plate: &Plate) -> Vec<u8> {
    let mut o = format!(
        "This is a spare file, layout {}, made by bitmend {}. It can repair the files beside it if they break.\n{ABOUT}",
        plate.layout,
        plate.version()
    )
    .into_bytes();
    o.resize(HEAD - PLATE, b'\n');
    o.extend_from_slice(&plate.write());
    o
}

pub(super) fn sealed(len: u64) -> u64 {
    len.div_ceil(PIECE as u64) * 16 + len
}

pub(super) fn seal(d: &[u8]) -> Vec<u8> {
    d.chunks(PIECE).flat_map(|c| [&sum(c)[..], c].concat()).collect()
}

pub(super) fn unseal(copies: &[&[u8]], plate: &Plate) -> Option<Vec<u8>> {
    if plate.index > MOST_INDEX {
        return None;
    }
    let mut out = Vec::new();
    let mut at = 0usize;
    while (out.len() as u64) < plate.index {
        let n = PIECE.min((plate.index - out.len() as u64) as usize);
        let piece = copies
            .iter()
            .filter_map(|c| c.get(at..at + 16 + n))
            .find(|c| sum(&c[16..]) == c[..16])?;
        out.extend_from_slice(&piece[16..]);
        at += 16 + n;
    }
    (sum(&out) == plate.sum).then_some(out)
}
