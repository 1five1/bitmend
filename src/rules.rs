use crate::detail::Detail;
use crate::mend::{Mended, Verdict};
use crate::sums::md5;
use crate::util::{hex, sha256};
use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::OnceLock;

static RULES: OnceLock<Vec<Rule>> = OnceLock::new();
const MOST: usize = 64;
const HASHED: usize = 128 << 10;

#[derive(Clone, Copy)]
enum Spot {
    Start(usize),
    End(usize),
}

impl Spot {
    fn at(self, len: usize) -> Option<usize> {
        match self {
            Spot::Start(n) => (n <= len).then_some(n),
            Spot::End(n) => len.checked_sub(n),
        }
    }
}

#[derive(Clone, Copy)]
enum Sum {
    Crc { width: u32, poly: u32, mirrored: bool, start: u32, end: u32 },
    Add(usize),
    Xor,
    Adler,
    Md5,
    Sha256,
}

impl Sum {
    fn named(name: &str) -> Option<Self> {
        let crc = |width, poly, mirrored, start, end| Sum::Crc { width, poly, mirrored, start, end };
        Some(match name {
            "crc32" => crc(32, 0xedb88320, true, !0, !0),
            "crc32c" => crc(32, 0x82f63b78, true, !0, !0),
            "crc16" => crc(16, 0xa001, true, 0, 0),
            "crc16-modbus" => crc(16, 0xa001, true, 0xffff, 0),
            "crc16-ccitt" => crc(16, 0x1021, false, 0xffff, 0),
            "crc16-xmodem" => crc(16, 0x1021, false, 0, 0),
            "sum8" => Sum::Add(1),
            "sum16" => Sum::Add(2),
            "sum32" => Sum::Add(4),
            "xor8" => Sum::Xor,
            "adler32" => Sum::Adler,
            "md5" => Sum::Md5,
            "sha256" => Sum::Sha256,
            _ => return None,
        })
    }

    fn bytes(self) -> usize {
        match self {
            Sum::Crc { width, .. } => width as usize / 8,
            Sum::Add(n) => n,
            Sum::Xor => 1,
            Sum::Adler => 4,
            Sum::Md5 => 16,
            Sum::Sha256 => 32,
        }
    }

    fn strong(self) -> bool {
        matches!(self, Sum::Crc { width: 32, .. } | Sum::Md5 | Sum::Sha256)
    }

    fn of(self, d: &[u8], table: &[u32; 256]) -> Vec<u8> {
        let number = match self {
            Sum::Crc { width, mirrored, start, end, .. } => d.iter().fold(start, |c, &b| advance(c, b, width, mirrored, table)) ^ end,
            Sum::Add(n) => d.iter().fold(0u32, |c, &b| c.wrapping_add(b as u32)) & (u32::MAX >> (32 - 8 * n)),
            Sum::Xor => d.iter().fold(0, |c, &b| c ^ b) as u32,
            Sum::Adler => {
                let (mut a, mut b) = (1u32, 0u32);
                for part in d.chunks(5000) {
                    for &x in part {
                        a += x as u32;
                        b += a;
                    }
                    a %= 65521;
                    b %= 65521;
                }
                b << 16 | a
            }
            Sum::Md5 => {
                let mut m = md5::Md5::new();
                m.update(d);
                return m.finish().to_vec();
            }
            Sum::Sha256 => return sha256(d).to_vec(),
        };
        number.to_be_bytes()[4 - self.bytes()..].to_vec()
    }
}

fn advance(c: u32, b: u8, width: u32, mirrored: bool, table: &[u32; 256]) -> u32 {
    if mirrored {
        c >> 8 ^ table[((c ^ b as u32) & 255) as usize]
    } else {
        (c << 8 ^ table[((c >> (width - 8)) as u8 ^ b) as usize]) & (u32::MAX >> (32 - width))
    }
}

fn table(sum: Sum) -> [u32; 256] {
    let Sum::Crc { width, poly, mirrored, .. } = sum else { return [0; 256] };
    std::array::from_fn(|i| {
        let mut c = if mirrored { i as u32 } else { (i as u32) << (width - 8) };
        for _ in 0..8 {
            let out = if mirrored { c & 1 } else { c >> (width - 1) & 1 };
            c = if mirrored { c >> 1 } else { c << 1 } ^ if out == 1 { poly } else { 0 };
        }
        c & (u32::MAX >> (32 - width))
    })
}

enum Line {
    Bytes { want: Vec<u8>, at: Spot },
    Size { bytes: usize, little: bool, at: Spot, plus: usize },
    Check { sum: Sum, table: Box<[u32; 256]>, little: bool, text: bool, from: Spot, to: Spot, at: Spot },
}

struct Rule {
    endings: Vec<String>,
    lines: Vec<(String, Line)>,
}

enum Fits {
    Bits(Vec<(usize, u8)>),
    Many,
    TooBig,
}

fn number(d: &[u8], little: bool) -> u64 {
    let add = |v: u64, b: &u8| v << 8 | *b as u64;
    if little { d.iter().rev().fold(0, add) } else { d.iter().fold(0, add) }
}

impl Line {
    fn stored(&self, len: usize) -> Option<Range<usize>> {
        let (at, n) = match self {
            Line::Bytes { want, at } => (at, want.len()),
            Line::Size { bytes, at, .. } => (at, *bytes),
            Line::Check { sum, text, at, .. } => (at, sum.bytes() * if *text { 2 } else { 1 }),
        };
        let at = at.at(len)?;
        (at + n <= len).then_some(at..at + n)
    }

    fn wanted(&self, d: &[u8]) -> Option<Vec<u8>> {
        match self {
            Line::Bytes { want, .. } => Some(want.clone()),
            Line::Size { bytes, little, plus, .. } => {
                let v = (d.len() as u64).checked_sub(*plus as u64)?.to_le_bytes();
                let mut v = v[..*bytes].to_vec();
                if !little {
                    v.reverse();
                }
                Some(v)
            }
            Line::Check { sum, table, little, text, from, to, .. } => {
                let mut v = sum.of(&self.covered(d, from, to)?, table);
                if *little && v.len() <= 4 {
                    v.reverse();
                }
                if !*text {
                    return Some(v);
                }
                let old = &d[self.stored(d.len())?];
                let capitals = old.iter().filter(|b| b.is_ascii_uppercase()).count() > old.iter().filter(|b| b.is_ascii_lowercase()).count();
                Some(if capitals { hex(&v).to_uppercase() } else { hex(&v) }.into_bytes())
            }
        }
    }

    fn covered(&self, d: &[u8], from: &Spot, to: &Spot) -> Option<Vec<u8>> {
        let (from, to) = (from.at(d.len())?, to.at(d.len())?);
        let mut part = d.get(from..to)?.to_vec();
        for k in self.stored(d.len())? {
            if (from..to).contains(&k) {
                part[k - from] = 0;
            }
        }
        Some(part)
    }

    fn holds(&self, d: &[u8]) -> bool {
        let Some((at, want)) = self.stored(d.len()).zip(self.wanted(d)) else { return false };
        d[at] == want
    }

    fn fits(&self, d: &[u8]) -> Fits {
        let mut out = Vec::new();
        let Some((at, want)) = self.stored(d.len()).zip(self.wanted(d)) else { return Fits::Bits(out) };
        let wrong: Vec<_> = at.clone().zip(&want).map(|(k, w)| (k, d[k] ^ w)).filter(|e| e.1 != 0).collect();
        if let [(k, mask)] = wrong[..] {
            if mask.count_ones() == 1 {
                out.push((k, mask));
            }
        }
        let Line::Check { sum, table, little, text, from, to, .. } = self else { return Fits::Bits(out) };
        let Some((from, to)) = from.at(d.len()).zip(to.at(d.len())) else { return Fits::Bits(out) };
        let stored = &d[at.clone()];
        let raw = if *text {
            let Some(v) = std::str::from_utf8(stored).ok().and_then(|s| (0..s.len() / 2).map(|k| u8::from_str_radix(s.get(2 * k..2 * k + 2)?, 16).ok()).collect::<Option<Vec<_>>>()) else { return Fits::Bits(out) };
            v
        } else {
            stored.to_vec()
        };
        let part = self.covered(d, &Spot::Start(from), &Spot::Start(to)).unwrap_or_default();
        if raw.len() > 4 {
            if part.len() > HASHED {
                return Fits::TooBig;
            }
            out.extend(hunt(&part, |p| sum.of(p, table) == raw).into_iter().map(|(k, m)| (from + k, m)).filter(|e| !at.contains(&e.0)));
            return Fits::Bits(out);
        }
        let (goal, have) = (number(&raw, *little) as u32, number(&sum.of(&part, table), false) as u32);
        let mut waves: [u32; 8] = match sum {
            Sum::Crc { width, mirrored, .. } => std::array::from_fn(|b| advance(0, 1 << b, *width, *mirrored, table)),
            _ => [0; 8],
        };
        let mask = u32::MAX >> (32 - 8 * sum.bytes());
        for k in (0..part.len()).rev() {
            for (b, wave) in waves.iter_mut().enumerate() {
                let up = part[k] >> b & 1 == 0;
                let step = 1u32 << b;
                let now = match sum {
                    Sum::Crc { width, mirrored, .. } => {
                        let now = have ^ *wave;
                        *wave = advance(*wave, 0, *width, *mirrored, table);
                        now
                    }
                    Sum::Xor => have ^ step,
                    Sum::Adler => {
                        let far = (part.len() - k) as u64 * step as u64 % 65521;
                        let move_by = |v: u32, by: u64| if up { (v as u64 + by) % 65521 } else { (v as u64 + 65521 - by) % 65521 };
                        (move_by(have >> 16, far) as u32) << 16 | move_by(have & 65535, step as u64) as u32
                    }
                    _ => (if up { have.wrapping_add(step) } else { have.wrapping_sub(step) }) & mask,
                };
                if now == goal && !at.contains(&(from + k)) {
                    out.push((from + k, 1 << b));
                    if out.len() > MOST {
                        return Fits::Many;
                    }
                }
            }
        }
        Fits::Bits(out)
    }
}

fn hunt(d: &[u8], good: impl Fn(&[u8]) -> bool + Sync) -> Vec<(usize, u8)> {
    use crate::disk::thread;
    let next = AtomicUsize::new(0);
    let workers = thread::available_parallelism().map_or(1, |n| n.get().min(8));
    thread::scope(|s| {
        let jobs: Vec<_> = (0..workers)
            .map(|_| {
                s.spawn(|| {
                    let mut d = d.to_vec();
                    let mut out = Vec::new();
                    loop {
                        let k = next.fetch_add(1, Relaxed);
                        if k >= d.len() {
                            return out;
                        }
                        for b in 0..8 {
                            d[k] ^= 1 << b;
                            if good(&d) {
                                out.push((k, 1u8 << b));
                            }
                            d[k] ^= 1 << b;
                        }
                    }
                })
            })
            .collect();
        jobs.into_iter().flat_map(|j| j.join().unwrap_or_default()).collect()
    })
}

fn whole(text: &str) -> Option<usize> {
    match text.strip_prefix("0x") {
        Some(h) => usize::from_str_radix(h, 16).ok(),
        None => text.parse().ok(),
    }
}

fn spot(text: &str) -> Result<Spot, String> {
    let found = match text.strip_prefix("end") {
        Some("") => Some(Spot::End(0)),
        Some(rest) => rest.strip_prefix('-').and_then(whole).map(Spot::End),
        None => whole(text).map(Spot::Start),
    };
    found.ok_or(format!("{text} is not a place; use a number like 12 or 0x0c, or end, or end-4"))
}

fn words(line: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    let mut rest = line.trim();
    while !rest.is_empty() {
        let end = if let Some(inner) = rest.strip_prefix('"') {
            inner.find('"').ok_or("a \" is missing at the end of the text")? + 2
        } else {
            rest.find(char::is_whitespace).unwrap_or(rest.len())
        };
        out.push(rest[..end].to_string());
        rest = rest[end..].trim_start();
    }
    Ok(out)
}

fn bytes(list: &[String]) -> Result<Vec<u8>, String> {
    let mut out = Vec::new();
    for w in list {
        match w.strip_prefix('"').and_then(|w| w.strip_suffix('"')) {
            Some(text) => out.extend(text.bytes()),
            None => out.push(u8::from_str_radix(w, 16).ok().filter(|_| w.len() == 2).ok_or(format!("{w} is not a byte; use two hex digits like 0a, or text in \"quotes\""))?),
        }
    }
    if out.is_empty() { Err("the bytes are missing".into()) } else { Ok(out) }
}

fn line(w: &[String]) -> Result<Line, String> {
    let after = |name: &str| w.iter().position(|x| x == name).and_then(|k| w.get(k + 1));
    let place = || after("at").ok_or("it needs \"at\" and a place, like: at 8".to_string()).and_then(|p| spot(p));
    let little = match (w.iter().any(|x| x == "little"), w.iter().any(|x| x == "big")) {
        (true, true) => return Err("it says both little and big".into()),
        (_, big) => !big,
    };
    match w[0].as_str() {
        "starts" => Ok(Line::Bytes { want: bytes(&w[1..])?, at: Spot::Start(0) }),
        "ends" => bytes(&w[1..]).map(|want| Line::Bytes { at: Spot::End(want.len()), want }),
        "bytes" => {
            let k = w.iter().position(|x| x == "at").ok_or("it needs \"at\" and a place, like: at 8")?;
            Ok(Line::Bytes { want: bytes(&w[1..k])?, at: place()? })
        }
        "size" => {
            let bytes = match w.get(1).map(String::as_str) {
                Some("u16") => 2,
                Some("u32") => 4,
                Some("u64") => 8,
                _ => return Err("after size comes u16, u32 or u64".into()),
            };
            let plus = after("plus").map(|n| whole(n).ok_or(format!("{n} is not a number"))).transpose()?.unwrap_or(0);
            Ok(Line::Size { bytes, little, at: place()?, plus })
        }
        "check" => {
            let sum = w.get(1).and_then(|n| Sum::named(n)).ok_or("after check comes one of: crc32, crc32c, crc16, crc16-modbus, crc16-ccitt, crc16-xmodem, adler32, sum8, sum16, sum32, xor8, md5, sha256")?;
            let (from, to) = after("of").and_then(|r| r.split_once("..")).ok_or("it needs \"of\" and a stretch, like: of 12..end")?;
            let text = w.iter().any(|x| x == "hex");
            Ok(Line::Check { sum, table: Box::new(table(sum)), little: little && !text, text, from: spot(from)?, to: spot(to)?, at: place()? })
        }
        other => Err(format!("{other} is not known; a line begins with ending, starts, ends, bytes, size or check")),
    }
}

fn read(text: &str) -> Result<Rule, String> {
    let mut rule = Rule { endings: Vec::new(), lines: Vec::new() };
    for (n, raw) in text.trim_start_matches('\u{feff}').lines().enumerate() {
        let raw = raw.trim();
        if raw.is_empty() || raw.starts_with('#') {
            continue;
        }
        let place = |e: String| format!("line {}: {e}", n + 1);
        let w = words(raw).map_err(place)?;
        if w[0] == "ending" {
            rule.endings.extend(w[1..].iter().map(|e| e.trim_start_matches('.').to_lowercase()));
        } else {
            rule.lines.push((format!("line {} ({})", n + 1, w.join(" ")), line(&w).map_err(place)?));
        }
    }
    if rule.endings.is_empty() {
        return Err("it needs a line that says which files it is for, like: ending sav".into());
    }
    if rule.lines.is_empty() {
        return Err("it needs at least one line that begins with starts, ends, bytes, size or check".into());
    }
    Ok(rule)
}

pub(crate) fn learn(texts: &[(String, String)]) -> Result<(), String> {
    let mut rules = Vec::new();
    for (name, text) in texts {
        rules.push(read(text).map_err(|e| format!("{name}, {e}"))?);
    }
    let _ = RULES.set(rules);
    Ok(())
}

fn rule(ending: &str) -> Option<&'static Rule> {
    RULES.get()?.iter().find(|r| r.endings.iter().any(|e| e == ending))
}

pub(crate) fn known(ending: &str) -> bool {
    rule(ending).is_some()
}

pub(crate) fn mend(data: &[u8], ending: &str) -> Option<Mended> {
    let rule = rule(ending)?;
    let make = |verdict, output, note: String, detail| Some(Mended { kind: "custom", verdict, output, note, detail });
    let failing = |d: &[u8]| (0..rule.lines.len()).filter(|&k| !rule.lines[k].1.holds(d)).collect::<Vec<_>>();
    let checked = rule.lines.iter().any(|l| matches!(l.1, Line::Check { .. }));
    let mut d = data.to_vec();
    let mut bad = failing(&d);
    if bad.is_empty() {
        let note = if checked { "it follows the rule, and its checksums are right" } else { "it follows the rule; the rule has no checksum, so a wrong bit can go unseen" };
        return make(Verdict::Healthy, None, note.into(), Detail::default());
    }
    let mut fixed = Vec::new();
    let mut sure = true;
    let mut reason = "no single flipped bit makes it right, so either there is more damage or the rule does not describe this file";
    while !bad.is_empty() && fixed.len() < MOST {
        let mut tries = Vec::new();
        for &k in &bad {
            match rule.lines[k].1.fits(&d) {
                Fits::Bits(b) => tries.extend(b),
                Fits::Many => reason = "too many different bits would make it right, so there is no telling which one it was",
                Fits::TooBig => reason = "finding the bit from an md5 or sha256 only works up to 128 KB",
            }
        }
        tries.sort_unstable();
        tries.dedup();
        let mut best: Vec<((usize, u8), Vec<usize>)> = Vec::new();
        for (k, mask) in tries.into_iter().take(MOST) {
            d[k] ^= mask;
            let left = failing(&d);
            d[k] ^= mask;
            if left.len() < bad.len() && left.iter().all(|l| bad.contains(l)) {
                match best.first().map(|b| b.1.len()) {
                    Some(n) if n < left.len() => continue,
                    Some(n) if n > left.len() => best.clear(),
                    _ => {}
                }
                best.push(((k, mask), left));
            }
        }
        let ((k, mask), left) = match best.len() {
            0 => break,
            1 => best.remove(0),
            _ => {
                reason = "more than one bit would make it right, so there is no telling which one it was";
                break;
            }
        };
        let proof = bad.iter().filter(|l| !left.contains(l)).map(|&l| match &rule.lines[l].1 {
            Line::Bytes { want, .. } => want.len() * 8,
            Line::Size { bytes, .. } => bytes * 8,
            Line::Check { sum, .. } => sum.bytes() * 8,
        }).sum::<usize>();
        let luck = d.len() as f64 * 8. / 2f64.powi(proof.min(1000) as i32);
        if luck > 0.05 {
            reason = "its checksum is too small for a file this big, so a match would only be luck";
            break;
        }
        sure &= luck < 0.0001;
        d[k] ^= mask;
        fixed.push(format!("bit {} of byte {k}", mask.trailing_zeros()));
        bad = left;
    }
    if let Some(&k) = bad.first() {
        let why = format!("{} does not match, and {reason}", rule.lines[k].0);
        return make(Verdict::Broken, None, why.clone(), Detail { why, ..Detail::default() });
    }
    sure &= rule.lines.iter().any(|l| matches!(&l.1, Line::Check { sum, .. } if sum.strong()));
    let note = if checked { "it follows the rule again, and its checksums are right" } else { "it follows the rule again" };
    let detail = Detail { fixed, ..Detail::default() };
    make(if sure { Verdict::Proven } else { Verdict::Likely }, Some(d), note.into(), detail)
}
