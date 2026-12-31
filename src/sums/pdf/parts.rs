use super::{
    deflate::{self, Flate},
    syntax::*,
    xref, Budget,
};
use std::collections::BTreeMap;
use std::ops::Range;

#[derive(Default)]
pub(crate) struct Summary {
    pub confirmed: usize,
    pub unknown: usize,
    pub damaged: usize,
    pub repaired: usize,
    pub reasons: Vec<String>,
    failures: Vec<String>,
}
impl Summary {
    pub fn note(&self) -> String {
        let checked = self.confirmed + self.damaged;
        let parts = |n: usize| if n == 1 { "1 part".to_string() } else { format!("{n} parts") };
        if self.damaged > 0 {
            let back = if self.repaired > 0 { format!("{} put back, but ", parts(self.repaired)) } else { String::new() };
            return format!("{back}{} of it damaged, so pages or pictures may be missing; the rest can still be read", parts(self.damaged));
        }
        if self.repaired > 0 {
            return format!("{} put back, and the checksums inside it confirm it", parts(self.repaired));
        }
        format!("nothing wrong was found; {checked} of its {} have a checksum", parts(checked + self.unknown))
    }
    pub fn partial(&self) -> bool {
        self.repaired != 0 && self.damaged != 0
    }
    pub fn details(&self) -> String {
        self.failures
            .iter()
            .chain(&self.reasons)
            .map(String::as_str)
            .collect::<Vec<_>>()
            .join("\n")
    }
    pub fn reason(&mut self, msg: String) {
        self.reasons.push(msg)
    }
    fn doubt(&mut self, d: &[u8], span: Range<usize>, msg: String) {
        if d.get(span).is_some_and(|s| s.windows(64).any(|w| w.iter().all(|&b| b == 0))) {
            self.damaged += 1;
            self.failures.push(msg + ", with a blank piece in it");
        } else {
            self.skip(msg);
        }
    }
    fn skip(&mut self, msg: String) {
        self.unknown += 1;
        self.reason(msg)
    }
}

struct Stream {
    data: Range<usize>,
    declared: Option<usize>,
    id: Id,
    flate: bool,
    dct: bool,
    xref: bool,
}

#[derive(Default)]
pub(super) struct Survey {
    pub summary: Summary,
    pub blocked: bool,
    pub locked: bool,
    pub broken: bool,
    pub bad_tree_syntax: bool,
    pub jpeg: Vec<Range<usize>>,
    objects: BTreeMap<Id, usize>,
    headers: BTreeMap<usize, Id>,
    streams: Vec<Stream>,
    integers: BTreeMap<Id, usize>,
    encrypted: bool,
}

fn stream_end(d: &[u8], start: usize, n: Option<usize>) -> Option<(usize, usize)> {
    let exact = n
        .and_then(|len| start.checked_add(len))
        .filter(|&at| at <= d.len());
    let mut cursor = exact.unwrap_or(start);
    loop {
        let marker = cursor + find(&d[cursor..], b"endstream")?;
        let mut c = Cursor { d, p: marker + 9 };
        if c.token() == Some(b"endobj") {
            return Some((marker, c.p));
        }
        if d.get(marker + 9).is_some_and(|&b| space(b)) {
            return Some((marker, marker + 9));
        }
        cursor = marker + 9;
    }
}

fn next_header(d: &[u8], mut p: usize) -> Option<(usize, Id, usize)> {
    while p < d.len() {
        if d[p] == b'%' {
            p += d[p..]
                .iter()
                .position(|c| matches!(c, 10 | 13))
                .unwrap_or(d.len() - p);
            continue;
        }
        if d[p].is_ascii_digit() && (p == 0 || space(d[p - 1])) {
            if let Some((id, end)) = header(&d[..(p + 256).min(d.len())], p) {
                return Some((p, id, end));
            }
        }
        p += 1
    }
    None
}

fn budget(left: usize) -> Budget {
    Budget {
        left,
        ..Budget::world()
    }
}

impl Survey {
    fn scan(&mut self, d: &[u8]) {
        let mut cursor = 0;
        let mut parse = budget(1_000_000_000);
        let mut indirect = Vec::new();
        let mut count = 0;
        while let Some((p, id, body)) = next_header(d, cursor) {
            count += 1;
            if count > 100_000 || parse.limited {
                self.summary.skip("object scanning limit".into());
                break;
            }
            cursor = body;
            self.objects.insert(id, p);
            self.headers.insert(p, id);
            let mut c = Cursor { d, p: body };
            let mut local = budget(64 << 20);
            let value = c.value(&mut local, 0);
            let _ = parse.spend((64 << 20) - local.left);
            let Some(v) = value else {
                let stop = next_header(d, body).map_or(d.len(), |n| n.0);
                self.summary
                    .doubt(d, body..stop, format!("{} {} obj: unsupported object syntax", id.0, id.1));
                continue;
            };
            c.skip();
            if !c.eat(b"stream") {
                if c.token() == Some(b"endobj") {
                    cursor = c.p;
                    if let Some(n) = v.num() {
                        self.integers.insert(id, n);
                    }
                }
                continue;
            }
            while c.eat(b" ") || c.eat(b"\t") {}
            if c.eat(b"\r") {
                c.eat(b"\n");
            } else if !c.eat(b"\n") {
                self.summary.skip(format!(
                    "{} {} obj: unsupported stream delimiter",
                    id.0, id.1
                ));
                continue;
            }
            let declared = v.int(b"Length");
            let at = declared.and_then(|n| c.p.checked_add(n)).filter(|&end| {
                d.get(end..).is_some_and(|t| {
                    [
                        b"endstream".as_slice(),
                        b"\nendstream",
                        b"\rendstream",
                        b"\r\nendstream",
                    ]
                    .iter()
                    .any(|s| t.starts_with(s))
                })
            });
            let Some((end, next)) = stream_end(d, c.p, at.map(|p| p - c.p)) else {
                self.summary
                    .doubt(d, c.p..d.len(), format!("{} {} obj: missing stream terminator", id.0, id.1));
                break;
            };
            if at.is_none() {
                if let Some(p) = find(&d[c.p..end], b"endobj") {
                    if next_header(&d[..end], c.p + p + 6).is_some() {
                        cursor = c.p + p + 6;
                        self.summary.doubt(d, c.p..cursor, format!("{} {} obj: stream boundary missing before next object", id.0, id.1));
                        continue;
                    }
                }
            }
            if let Some(key) = v.get(b"Length").and_then(Value::id) {
                indirect.push((self.streams.len(), key))
            }
            self.streams.push(Stream {
                data: c.p..end,
                declared,
                id,
                flate: v.flate(),
                dct: v.dct(),
                xref: v.is(b"XRef"),
            });
            cursor = next;
        }
        for (i, id) in indirect {
            self.streams[i].declared = self.integers.get(&id).copied()
        }
    }

    fn corroborate(&mut self, d: &[u8], offset: usize, id: Id) {
        if self.headers.get(&offset) == Some(&id) {
            self.headers.remove(&offset);
            self.summary.confirmed += 1;
        } else {
            if d.get(offset..offset + 16).is_some_and(|b| b.iter().all(|&b| b == 0)) {
                self.summary.damaged += 1;
                self.summary.failures.push(format!("{} {} obj at {offset}: blank", id.0, id.1));
                return;
            }
            self.summary
                .skip(format!("{} {} obj: stale xref at {offset}", id.0, id.1));
        }
    }

    fn index(&mut self, d: &[u8]) {
        let Some((p, _)) = xref::start(d) else {
            self.summary.skip("startxref missing or unreadable".into());
            self.broken = true;
            return;
        };
        let mut cursor = Cursor { d, p };
        cursor.skip();
        let p = cursor.p;
        let target = d.get(p..).is_some_and(|s| s.starts_with(b"xref"))
            || self
                .streams
                .iter()
                .any(|s| s.xref && self.objects.get(&s.id) == Some(&p));
        if !target {
            self.summary
                .skip(format!("startxref target {p} is not an xref"));
            self.broken = true;
            return;
        }
        self.summary.confirmed += 1;
        let mut b = budget(350_000_000);
        let Some(index) = xref::read(d, p, &mut b) else {
            self.summary
                .skip("xref chain unavailable, checking physical objects independently".into());
            if cursor.eat(b"xref") {
                if let Some((_, rows)) = xref::table(&mut cursor, &mut budget(32 << 20), false) {
                    for (num, entry) in rows {
                        if let xref::Link::Direct(offset, g, _) = entry {
                            self.corroborate(d, offset, (num, g));
                        }
                    }
                }
            }
            return;
        };
        for (&offset, &id) in &index.direct {
            self.corroborate(d, offset, id)
        }
        let reachable = |key: Id, kind: &[u8]| -> Option<Result<Value, bool>> {
            let mut b = budget(32 << 20);
            let Some(&p) = self.objects.get(&key) else {
                if matches!(index.entries.get(&key.0), Some(xref::Link::Packed(..))) {
                    return None;
                }
                return Some(Err(false));
            };
            let mut c = Cursor {
                d,
                p: header(d, p)?.1,
            };
            let Some(value) = c.value(&mut b, 0) else {
                return if b.limited { None } else { Some(Err(true)) };
            };
            Some(if value.is(kind) {
                Ok(value)
            } else {
                Err(false)
            })
        };
        match reachable(index.root, b"Catalog") {
            Some(Ok(root)) => {
                if let Some(id) = root.get(b"Pages").and_then(Value::id) {
                    match reachable(id, b"Pages") {
                        Some(Err(syntax)) => {
                            self.bad_tree_syntax = syntax;
                            self.broken = !syntax;
                            self.summary
                                .reason("page tree root cannot be parsed".into());
                        }
                        Some(Ok(v)) if v.get(b"Kids").is_none() => {
                            self.bad_tree_syntax = true;
                            self.summary.reason("page tree root lacks Kids".into());
                        }
                        None => self
                            .summary
                            .reason("page tree root cannot be checked independently".into()),
                        _ => (),
                    }
                } else if root.get(b"Pages").is_none() {
                    self.broken = true;
                    self.summary
                        .reason("catalog has no page tree reference".into())
                }
            }
            Some(Err(syntax)) => {
                self.broken = !syntax;
                self.bad_tree_syntax = syntax;
                self.summary.reason("catalog cannot be reached".into())
            }
            None => self
                .summary
                .reason("catalog structure not directly accessible".into()),
        }
    }

    pub fn run(d: &mut [u8], deep: bool) -> Self {
        let mut result = Self::default();
        result.scan(d);
        result.encrypted = has_encryption(d, &result.streams, &result.objects);
        let signed = find(d, b"/ByteRange").is_some();
        result.locked = result.encrypted || signed;
        result.blocked = result.locked || find(d, b"/Linearized").is_some();
        let mut remaining = if deep {
            24_000_000_000u64
        } else {
            4_000_000_000u64
        };
        let mut checks = budget(2_000_000_000);
        for stream in &result.streams {
            let label = format!(
                "{} {} obj at {}",
                stream.id.0, stream.id.1, stream.data.start
            );
            let summary = &mut result.summary;
            if result.encrypted && !stream.xref {
                summary.skip(format!("{label}: encrypted stream"));
                continue;
            }
            if !stream.flate {
                if stream.dct {
                    let n = stream.payload(&d[stream.data.clone()]);
                    result.jpeg.push(stream.data.start..stream.data.start + n);
                }
                summary.skip(format!(
                    "{label}: {}",
                    if stream.dct {
                        "JPEG has no stream checksum"
                    } else {
                        "unfiltered or unsupported filter"
                    }
                ));
                continue;
            }
            let raw = &mut d[stream.data.clone()];
            let len = stream.payload(raw);
            let state = deflate::check_zlib(raw, len, &mut checks);
            match state {
                Flate::Verified(n) => {
                    summary.confirmed += 1;
                    if stream.declared != Some(n) {
                        summary.reason(format!(
                            "{label}: Adler-32 passed, length missing or different"
                        ))
                    }
                }
                Flate::Unknown(reason) if raw.windows(64).any(|w| w.iter().all(|&b| b == 0)) => {
                    summary.damaged += 1;
                    summary.failures.push(format!("{label}: {reason}, with a blank piece in it"));
                }
                Flate::Unknown(reason) => summary.skip(format!("{label}: {reason}")),
                Flate::Damaged(why, exact) => {
                    if exact.is_some_and(|n| n > len) {
                        summary.skip(format!("{label}: incomplete Adler-32"));
                        continue;
                    }
                    let n = exact.unwrap_or(len);
                    let cap =
                        remaining.min(if deep { 4_000_000_000 } else { 950_000_000 }) as usize;
                    let mut search = budget(cap);
                    let repair = if cap == 0 {
                        Err("total search limit")
                    } else {
                        fix(&mut raw[..n], &mut search)
                    };
                    remaining -= (cap - search.left) as u64;
                    match repair {
                        Ok(()) => {
                            summary.confirmed += 1;
                            summary.repaired += 1;
                            summary.reason(format!("{label}: {why}, corrected and verified"))
                        }
                        Err(reason) => {
                            summary.damaged += 1;
                            summary.failures.push(format!("{label}: {why}, {reason}"))
                        }
                    }
                }
            }
        }
        if signed && result.summary.repaired != 0 {
            result
                .summary
                .reason("signed document, PDF signature not verified".into())
        }
        result.index(d);
        if !result.headers.is_empty() {
            let n = result.headers.len();
            result.summary.unknown += n;
            result
                .summary
                .reason(format!("{n} object headers lack a matching xref entry"));
        }
        result
    }
}

fn has_encryption(d: &[u8], streams: &[Stream], objects: &BTreeMap<Id, usize>) -> bool {
    let mut start = 0;
    for end in streams
        .iter()
        .map(|s| s.data.clone())
        .chain(std::iter::once(d.len()..d.len()))
    {
        let mut span = &d[start..end.start];
        while let Some(p) = find(span, b"/Encrypt") {
            span = &span[p + 8..];
            if span.first().is_some_and(|b| space(*b) || *b == b'<') {
                let mut c = Cursor { d: span, p: 0 };
                c.skip();
                if c.eat(b"<<") {
                    return true;
                }
                if let (Some(n), Some(g), Some(b"R")) = (c.num(), c.num(), c.token()) {
                    if let Some(&p) = objects.get(&(n, g)) {
                        if let Some((_, body)) = header(d, p) {
                            let mut enc = Cursor { d, p: body };
                            enc.skip();
                            if enc.eat(b"<<") {
                                return true;
                            }
                        }
                    }
                }
            }
        }
        start = end.end;
    }
    false
}

impl Stream {
    fn payload(&self, raw: &[u8]) -> usize {
        if let Some(n) = self.declared.filter(|&n| {
            raw.get(n..)
                .is_some_and(|s| matches!(s, b"" | b"\n" | b"\r" | b"\r\n"))
        }) {
            return n;
        }
        let mut n = raw.len();
        if n > 0 && raw[n - 1] == 10 {
            n -= 1
        }
        if n > 0 && raw[n - 1] == 13 {
            n -= 1
        }
        n
    }
}

fn fix(data: &mut [u8], b: &mut Budget) -> Result<(), &'static str> {
    let (pos, mask) = deflate::adler_edit(data, b)?;
    data[pos] ^= mask;
    if deflate::zlib(data, b).is_some() {
        return Ok(());
    }
    data[pos] ^= mask;
    Err("candidate failed final decode")
}
