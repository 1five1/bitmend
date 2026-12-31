mod filter;
use super::{
    crc::{self, flip, Crc},
    le32, lzma, Budget, Parts, LIMIT,
};
use crate::png::crc32;
pub(super) const MAGIC: &[u8] = b"7z\xbc\xaf\x27\x1c";
const MAX: usize = 32768;
struct Reader<'a>(&'a [u8]);
impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let (a, b) = self.0.split_at_checked(n)?;
        self.0 = b;
        Some(a)
    }
    fn byte(&mut self) -> Option<u8> {
        Some(self.take(1)?[0])
    }
    fn tag(&mut self, v: u8) -> bool {
        if self.0.first() == Some(&v) {
            self.0 = &self.0[1..];
            true
        } else {
            false
        }
    }
    fn need(&mut self, v: u8) -> Option<()> {
        self.tag(v).then_some(())
    }
    fn num(&mut self) -> Option<usize> {
        let first = self.byte()?;
        let n = first.leading_ones() as usize;
        let mut value = if n == 8 {
            0
        } else {
            (first & (127 >> n)) as u64
        };
        for &x in self.take(n)?.iter().rev() {
            value = (value << 8) | x as u64
        }
        (value <= LIMIT as u64).then_some(value as usize)
    }
    fn count(&mut self) -> Option<usize> {
        self.num().filter(|&n| n <= MAX)
    }
    fn sums(&mut self, n: usize) -> Option<Vec<Option<u32>>> {
        if !self.tag(10) {
            return Some(vec![None; n]);
        }
        let all = self.byte()? != 0;
        let mask = self.take(if all { 0 } else { n.div_ceil(8) })?;
        let mut sums = Vec::new();
        for i in 0..n {
            sums.push(if all || mask[i / 8] & (128 >> (i % 8)) != 0 {
                Some(le32(self.take(4)?, 0))
            } else {
                None
            })
        }
        Some(sums)
    }
    fn streams(&mut self, unsupported: &mut bool) -> Option<Streams<'a>> {
        self.need(6)?;
        let offset = self.num()?;
        let n = self.count()?;
        self.need(9)?;
        let mut folders = Vec::new();
        for _ in 0..n {
            folders.push(Folder {
                packed: self.num()?,
                ..Folder::default()
            })
        }
        for (f, c) in folders.iter_mut().zip(self.sums(n)?) {
            f.packed_crc = c
        }
        self.need(0)?;
        self.need(7)?;
        self.need(11)?;
        if self.count()? != n {
            return None;
        }
        self.need(0)?;
        for f in &mut folders {
            self.coders(f, unsupported)?;
        }
        self.need(12)?;
        for f in &mut folders {
            f.size = self.num()?;
            for _ in &f.filters {
                if self.num()? != f.size {
                    return None;
                }
            }
            if f.size > 128 << 20 {
                *unsupported = true;
                return None;
            }
            if !match f.method {
                [0] => f.props.is_empty(),
                [33] => f.props.len() == 1 && f.props[0] <= 40,
                [3, 1, 1] => f.props.len() == 5 && f.props[0] < 225,
                _ => false,
            } {
                *unsupported = true;
                return None;
            }
        }
        for (f, c) in folders.iter_mut().zip(self.sums(n)?) {
            f.crc = c
        }
        self.need(0)?;
        let sub = self.tag(8);
        let counts = sub && self.tag(13);
        let mut total = 0;
        for f in &mut folders {
            let count = if counts { self.count()? } else { 1 };
            total += count;
            if total > MAX || count == 0 {
                return None;
            }
            f.files.resize(count, (0, None));
        }
        let sizes = sub && self.tag(9);
        let mut required = 0;
        for f in &mut folders {
            let mut left = f.size;
            let (last, others) = f.files.split_last_mut()?;
            for x in others {
                if !sizes {
                    return None;
                }
                x.0 = self.num()?;
                left = left.checked_sub(x.0)?
            }
            last.0 = left;
            if f.files.len() == 1 && f.crc.is_some() {
                f.files[0].1 = f.crc
            } else {
                required += f.files.len()
            }
        }
        if sub {
            let mut sums = self.sums(required)?.into_iter();
            for f in &mut folders {
                if f.files.len() != 1 || f.crc.is_none() {
                    for x in &mut f.files {
                        x.1 = sums.next()?
                    }
                }
            }
            self.need(0)?;
        }
        self.need(0)?;
        Some(Streams { offset, folders })
    }
}

#[derive(Default)]
struct Folder<'a> {
    filters: Vec<filter::Filter>,
    method: &'a [u8],
    props: &'a [u8],
    packed: usize,
    packed_crc: Option<u32>,
    size: usize,
    crc: Option<u32>,
    files: Vec<(usize, Option<u32>)>,
}
impl Folder<'_> {
    fn decode(&self, src: &[u8], budget: &mut Budget) -> Option<Vec<u8>> {
        budget.spend(src.len() + self.size)?;
        let mut out = match self.method {
            [0] if src.len() == self.size => Some(src.to_vec()),
            [33] if self.props.len() == 1 => {
                lzma::two(src, self.size, self.props[0], &mut 0, budget)
            }
            [3, 1, 1] => lzma::one(src, self.size, self.props, budget),
            _ => None,
        }?;
        for f in &self.filters {
            f.apply(&mut out)
        }
        Some(out)
    }
    fn checked(&self, plain: &[u8]) -> bool {
        if self.crc.is_some_and(|c| crc32(plain) != c) {
            return false;
        }
        let mut start = 0;
        for &(len, sum) in &self.files {
            if let Some(c) = sum {
                if crc32(&plain[start..start + len]) != c {
                    return false;
                }
            } else if self.crc.is_none() && self.packed_crc.is_none() {
                return false;
            }
            start += len;
        }
        true
    }
    fn read(&self, src: &mut [u8], budget: &mut Budget, prefix: &mut Vec<u8>) -> Option<Vec<u8>> {
        let packed_ok = self
            .packed_crc
            .is_none_or(|c| repair_crc(src, c, budget).is_some());
        if self.filters.is_empty() && self.method == [0] && self.size == src.len() {
            let mut p = 0;
            let mut verified = 0;
            for &(len, sum) in &self.files {
                if let Some(c) = sum {
                    if repair_crc(&mut src[p..p + len], c, budget).is_none() {
                        prefix.extend_from_slice(&src[..verified]);
                        return None;
                    }
                    if p == verified {
                        verified += len
                    }
                }
                p += len;
            }
        }
        if packed_ok || self.method == [0] && self.packed_crc == Some(crc32(src)) {
            if let Some(plain) = self.decode(src, budget).filter(|v| self.checked(v)) {
                return Some(plain);
            }
        }
        if self.method == [0] || budget.limited {
            return None;
        }
        let reserve = budget.left / 10;
        let mut search = Budget {
            left: budget.left - reserve,
            limited: false,
            window_limit: false,
            pair_limit: false,
            doubt: false,
            deep: budget.deep,
        };
        let result = self.search(src, &mut search, prefix);
        budget.left = reserve + search.left;
        result
    }
    fn right(&self, plain: &[u8]) -> bool {
        if self.filters.is_empty() {
            return self.checked(plain);
        }
        let mut filtered = plain.to_vec();
        for f in &self.filters {
            f.apply(&mut filtered)
        }
        self.checked(&filtered)
    }

    fn search(&self, src: &mut [u8], budget: &mut Budget, prefix: &mut Vec<u8>) -> Option<Vec<u8>> {
        let two = self.method == [33];
        let mut trace = lzma::Trace::default();
        let mut plain = Vec::new();
        let _ = lzma::traced(
            src, self.size, self.props, two, &mut plain, &mut trace, budget,
        );
        if budget.limited {
            return None;
        }
        let mut decoded = plain.clone();
        for filter in &self.filters {
            filter.apply(&mut decoded)
        }
        let (mut low, mut high) = (0, self.size);
        let mut failed_sum = None;
        let mut saved = 0;
        let mut offset = 0;
        for &(n, sum) in &self.files {
            let end = offset + n;
            if end > decoded.len() {
                high = end;
                break;
            }
            if let Some(crc) = sum {
                let delta = crc32(&decoded[offset..end]) ^ crc;
                if delta != 0 {
                    high = end;
                    failed_sum = Some((offset, delta));
                    break;
                }
                low = end;
                if offset == saved {
                    saved = end
                }
            }
            offset = end;
        }
        decoded.truncate(saved);
        *prefix = decoded;
        if self.packed_crc.is_some() || super::erased(src) {
            return None;
        }
        let bounds = if self.filters.is_empty() {
            trace.window(low, high, src.len())
        } else {
            trace.window(0, self.size, src.len())
        };
        let framing = if two {
            lzma::damaged_framing(src, self.size)
        } else {
            None
        };
        let mut answer = None;
        let base = plain.clone();
        let hunt = lzma::Hunt { base: &base, size: self.size, props: self.props, two, trace: &trace, right: &|p| self.right(p) };
        let mut trial = |i: usize, mask: u8, budget: &mut Budget| -> Option<()> {
            if hunt.fits(src, &mut plain, i, mask, budget)? && answer.replace((i, mask)).is_some() {
                return None;
            }
            Some(())
        };
        let direct = failed_sum.and_then(|(at, delta)| {
            if !self.filters.is_empty() {
                return None;
            }
            let &(start, input, _) = trace
                .raw
                .iter()
                .find(|&&(start, _, len)| at >= start && high <= start + len)?;
            Some((input + at - start, high - at, delta))
        });
        if let Some(headers) = framing {
            for i in headers.into_iter().rev() {
                for bit in 0..8 {
                    trial(i, 1 << bit, budget)?
                }
            }
        } else if let Some((at, n, delta)) = direct {
            let choices = Crc::Zip.solve(at..at + n, None, delta, budget)?;
            for edit in choices {
                if let [(i, mask)] = edit[..] {
                    trial(i, mask, budget)?
                }
            }
        } else {
            answer = hunt.sweep(src, &plain, bounds, budget)?;
        }
        let (i, mask) = answer?;
        src[i] ^= mask;
        if let Some(found) = self.decode(src, budget).filter(|v| self.checked(v)) {
            return Some(found);
        }
        src[i] ^= mask;
        None
    }
}

struct Streams<'a> {
    offset: usize,
    folders: Vec<Folder<'a>>,
}
fn repair_crc(d: &mut [u8], sum: u32, budget: &mut Budget) -> Option<()> {
    let delta = crc32(d) ^ sum;
    if delta == 0 {
        return Some(());
    }
    if super::erased(d) {
        return None;
    }
    let changes = Crc::Zip.solve(0..d.len(), None, delta, budget)?;
    if changes.len() != 1 {
        return None;
    }
    flip(d, &changes[0]);
    (crc32(d) == sum).then_some(())
}
fn number(out: &mut Vec<u8>, n: usize) {
    if n < 128 {
        out.push(n as u8)
    } else {
        out.push(255);
        out.extend_from_slice(&(n as u64).to_le_bytes())
    }
}
fn rebuild<'a>(
    d: &mut Vec<u8>,
    mut files: Vec<(&'a [u8], Vec<u8>)>,
    empty: &[Entry<'a>],
) -> Option<()> {
    let n = files.len();
    if n == 0 {
        return None;
    }
    let mut h = vec![1, 4, 6, 0];
    number(&mut h, n);
    h.push(9);
    d.truncate(32);
    for (_, v) in &files {
        number(&mut h, v.len());
        d.extend_from_slice(v)
    }
    h.extend_from_slice(&[0, 7, 11]);
    number(&mut h, n);
    h.push(0);
    for _ in &files {
        h.extend_from_slice(&[1, 1, 0])
    }
    h.push(12);
    for (_, v) in &files {
        number(&mut h, v.len())
    }
    h.extend_from_slice(&[0, 8, 10, 1]);
    for (_, v) in &files {
        h.extend_from_slice(&crc32(v).to_le_bytes())
    }
    h.extend_from_slice(&[0, 0, 5]);
    let total = n + empty.len();
    number(&mut h, total);
    if !empty.is_empty() {
        for tag in 14..=16 {
            let len = if tag == 14 { total } else { empty.len() };
            let mut mask = vec![0u8; len.div_ceil(8)];
            for (i, e) in empty.iter().enumerate() {
                let j = if tag == 14 { i + n } else { i };
                if tag == 14 || tag == 15 && e.file || tag == 16 && e.anti {
                    mask[j / 8] |= 128 >> (j % 8)
                }
            }
            if mask.iter().any(|&x| x != 0) {
                h.push(tag);
                number(&mut h, mask.len());
                h.extend(mask)
            }
        }
        files.extend(empty.iter().map(|e| (e.name, Vec::new())));
    }
    h.push(17);
    number(
        &mut h,
        1 + files.iter().map(|x| x.0.len() + 2).sum::<usize>(),
    );
    h.push(0);
    for (name, _) in files {
        h.extend_from_slice(name);
        h.extend_from_slice(&[0, 0])
    }
    h.extend_from_slice(&[0, 0]);
    let offset = (d.len() - 32) as u64;
    d[12..20].copy_from_slice(&offset.to_le_bytes());
    d[20..28].copy_from_slice(&(h.len() as u64).to_le_bytes());
    d[28..32].copy_from_slice(&crc32(&h).to_le_bytes());
    let crc = crc32(&d[12..32]);
    d[8..12].copy_from_slice(&crc.to_le_bytes());
    d.extend_from_slice(&h);
    Some(())
}
#[derive(Clone, Copy)]
struct Entry<'a> {
    name: &'a [u8],
    empty: bool,
    file: bool,
    anti: bool,
}
fn bit(mask: &[u8], i: usize) -> bool {
    mask[i / 8] & (128 >> (i % 8)) != 0
}
fn names<'a>(r: &mut Reader<'a>, streams: usize) -> Option<Vec<Entry<'a>>> {
    r.need(5)?;
    let n = r.count()?;
    let mut entries = vec![
        Entry {
            name: &[],
            empty: false,
            file: false,
            anti: false
        };
        n
    ];
    let mut empty = 0;
    let mut named = false;
    while !r.tag(0) {
        let tag = r.byte()?;
        let size = r.num()?;
        let mut prop = Reader(r.take(size)?);
        match tag {
            14 => {
                let mask = prop.take(n.div_ceil(8))?;
                for (i, e) in entries.iter_mut().enumerate() {
                    e.empty = bit(mask, i);
                    empty += e.empty as usize
                }
            }
            15 | 16 => {
                let mask = prop.take(empty.div_ceil(8))?;
                for (i, e) in entries.iter_mut().filter(|e| e.empty).enumerate() {
                    if tag == 15 {
                        e.file = bit(mask, i)
                    } else {
                        e.anti = bit(mask, i)
                    }
                }
            }
            17 => {
                if named || size > 4 << 20 {
                    return None;
                }
                named = true;
                prop.need(0)?;
                for e in &mut entries {
                    let len = prop.0.chunks_exact(2).position(|s| s == [0, 0])? * 2;
                    e.name = prop.take(len)?;
                    prop.take(2)?;
                }
            }
            18..=21 | 24 => {
                let count = if prop.byte()? != 0 {
                    n
                } else {
                    let mask = prop.take(n.div_ceil(8))?;
                    (0..n).filter(|&i| bit(mask, i)).count()
                };
                prop.need(0)?;
                prop.take(count * if tag == 21 { 4 } else { 8 })?;
            }
            25 => {
                if prop.0.iter().any(|&x| x != 0) {
                    return None;
                }
                continue;
            }
            _ => continue,
        }
        if !prop.0.is_empty() {
            return None;
        }
    }
    r.need(0)?;
    (entries.iter().filter(|e| !e.empty).count() == streams && r.0.is_empty()).then_some(entries)
}

pub(super) fn repair(d: &mut Vec<u8>, budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    if d.len() < 32 {
        return None;
    }
    if d[6] != 0 || !matches!(d[7], 3 | 4) {
        parts.foreign = true;
        return None;
    }
    parts.unconfirmed = !d.starts_with(MAGIC);
    d[..6].copy_from_slice(MAGIC);
    let start_bad = crc32(&d[12..32]) != le32(d, 8);
    crc::correct(d, 12..32, 8, budget)?;
    let offset = usize::try_from(u64::from_le_bytes(d[12..20].try_into().ok()?)).ok()?;
    let size = usize::try_from(u64::from_le_bytes(d[20..28].try_into().ok()?)).ok()?;
    if size > 16 << 20 || offset > LIMIT {
        return None;
    }
    let declared = 32 + offset;
    let shift = (declared + size).saturating_sub(d.len());
    let start = declared.checked_sub(shift)?;
    if start < 32 || (shift != 0 && crc32(&d[start..]) != le32(d, 28)) {
        return None;
    }
    if start + size > d.len() || d[start + size..].iter().any(|&x| x != 0) {
        return None;
    }
    let end_bad = crc32(&d[start..start + size]) != le32(d, 28);
    crc::correct(d, start..start + size, 28, budget)?;
    if crc32(&d[12..32]) != le32(d, 8) {
        return None;
    }
    let mut unsupported = false;
    let result = contents(d, start, size, shift, budget, parts, &mut unsupported);
    parts.foreign = unsupported;
    if result.is_none() && unsupported && (start_bad || end_bad) && shift == 0 && !parts.unconfirmed
    {
        parts.foreign = false;
        parts.headers_only = true;
        return Some(());
    }
    result
}
fn contents(
    d: &mut Vec<u8>,
    start: usize,
    size: usize,
    shift: usize,
    budget: &mut Budget,
    parts: &mut Parts,
    unsupported: &mut bool,
) -> Option<()> {
    let mut header = d[start..start + size].to_vec();
    let mut end = start;
    if header.first() == Some(&23) {
        let mut desc = Reader(&header[1..]);
        let s = desc.streams(unsupported)?;
        if s.folders.len() != 1 || !desc.0.is_empty() {
            return None;
        }
        let f = &s.folders[0];
        end = (32 + s.offset).checked_sub(shift)?;
        if end < 32 {
            return None;
        }
        if f.size > 16 << 20 || end + f.packed != start {
            return None;
        }
        header = f.read(&mut d[end..start], budget, &mut Vec::new())?;
    }
    let mut r = Reader(&header);
    r.need(1)?;
    if r.0 == [0] && end == 32 {
        parts.foreign = false;
        return Some(());
    }
    if r.tag(2) {
        while !r.tag(0) {
            r.byte()?;
            let n = r.num()?;
            r.take(n)?;
        }
    }
    let s = if r.tag(4) {
        r.streams(unsupported)?
    } else {
        Streams {
            offset: 0,
            folders: Vec::new(),
        }
    };
    let count = s.folders.iter().map(|f| f.files.len()).sum();
    let entries = names(&mut r, count)?;
    let names: Vec<_> = entries
        .iter()
        .filter(|e| !e.empty)
        .map(|e| e.name)
        .collect();
    let empty: Vec<_> = entries.iter().filter(|e| e.empty).copied().collect();
    let mut p = 32 + s.offset;
    let mut i = 0;
    let mut kept = Vec::new();
    let mut total = 0;
    let mut broken = false;
    for f in s.folders {
        let stop = p + f.packed;
        if stop > end + shift {
            return None;
        }
        total += f.size;
        if total > 128 << 20 {
            return None;
        }
        if f.crc.is_none() && f.packed_crc.is_none() && f.files.iter().any(|x| x.1.is_none()) {
            return None;
        }
        let mut prefix = Vec::new();
        let data = if shift == 0 {
            f.read(&mut d[p..stop], budget, &mut prefix)
        } else {
            let mut found = None;
            for at in [Some(p), p.checked_sub(shift)].into_iter().flatten() {
                if at < 32 || at + f.packed > end {
                    continue;
                }
                let src = &d[at..at + f.packed];
                if f.packed_crc.is_some_and(|c| crc32(src) != c) {
                    continue;
                }
                if let Some(v) = f.decode(src, budget).filter(|v| f.checked(v)) {
                    if found.replace(v).is_some() {
                        return None;
                    }
                }
            }
            found
        };
        if budget.limited {
            return None;
        }
        broken |= data.is_none();
        let mut at = 0;
        for (n, _) in f.files {
            let name = names[i];
            let label = String::from_utf16_lossy(
                &name
                    .chunks_exact(2)
                    .map(|x| u16::from_le_bytes([x[0], x[1]]))
                    .collect::<Vec<_>>(),
            );
            if let Some(v) = &data {
                kept.push((name, v[at..at + n].to_vec()));
                parts.intact.push(label)
            } else if let Some(bytes) = prefix.get(at..at + n).filter(|_| n > 0) {
                kept.push((name, bytes.to_vec()));
                parts.intact.push(label)
            } else {
                parts.damaged.push(label);
                broken = true
            }
            at += n;
            i += 1;
        }
        p = stop;
    }
    if p != end + shift || shift != 0 && !broken {
        return None;
    }
    if broken {
        if kept.is_empty() {
            return None;
        }
        if entries.iter().any(|e| e.name.is_empty()) {
            return None;
        }
        rebuild(d, kept, &empty)?;
        parts.rebuilt = true;
    }
    parts.foreign = false;
    Some(())
}
