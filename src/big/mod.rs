mod flow;

use crate::detail::{percent, Detail};
use crate::mend::{Mended, Verdict};
use crate::sums;
use std::fs::File;
use std::io::{Read, Result, Seek, SeekFrom, Write};
use std::path::Path;

const LOCAL: &[u8] = b"PK\x03\x04";
const CENTRAL: &[u8] = b"PK\x01\x02";
const WIDE: u64 = 0xffff_ffff;
const FIXABLE: u64 = 128 << 20;

#[derive(Clone, Default)]
struct Entry {
    name: Vec<u8>,
    flags: u16,
    method: u16,
    time: u32,
    crc: u32,
    packed: u64,
    size: u64,
    at: u64,
    data: u64,
    host: u16,
    mode: u32,
}

enum State {
    Good,
    Fixed(Vec<(u64, u8)>),
    Torn { keep: u64, cut: bool, all: bool },
    Gone,
}

fn n16(d: &[u8], p: usize) -> u16 {
    u16::from_le_bytes([d[p], d[p + 1]])
}

fn n32(d: &[u8], p: usize) -> u32 {
    u32::from_le_bytes([d[p], d[p + 1], d[p + 2], d[p + 3]])
}

fn n64(d: &[u8], p: usize) -> u64 {
    n32(d, p) as u64 | (n32(d, p + 4) as u64) << 32
}

fn read(file: &mut File, at: u64, n: usize) -> Option<Vec<u8>> {
    let mut out = vec![0; n];
    file.seek(SeekFrom::Start(at)).ok()?;
    file.read_exact(&mut out).ok()?;
    Some(out)
}

fn widen(extra: &[u8], fields: &mut [&mut u64]) -> Option<()> {
    let mut p = 0;
    while p + 4 <= extra.len() {
        let n = n16(extra, p + 2) as usize;
        let body = extra.get(p + 4..p + 4 + n)?;
        if n16(extra, p) == 1 {
            let mut q = 0;
            for f in fields.iter_mut().filter(|f| ***f == WIDE) {
                **f = n64(body.get(q..q + 8)?, 0);
                q += 8;
            }
            return Some(());
        }
        p += 4 + n;
    }
    fields.iter().all(|f| **f != WIDE).then_some(())
}

fn local(file: &mut File, at: u64, len: u64) -> Option<Entry> {
    if at + 30 > len {
        return None;
    }
    let h = read(file, at, 30)?;
    if !h.starts_with(LOCAL) {
        return None;
    }
    let (n, m) = (n16(&h, 26) as usize, n16(&h, 28) as usize);
    let rest = read(file, at + 30, n + m)?;
    let mut e = Entry {
        name: rest[..n].to_vec(),
        flags: n16(&h, 6),
        method: n16(&h, 8),
        time: n32(&h, 10),
        crc: n32(&h, 14),
        packed: n32(&h, 18) as u64,
        size: n32(&h, 22) as u64,
        at,
        data: at + 30 + (n + m) as u64,
        ..Entry::default()
    };
    widen(&rest[n..], &mut [&mut e.size, &mut e.packed])?;
    (n > 0).then_some(e)
}

fn agree(a: &Entry, b: &Entry) -> bool {
    let facts = |e: &Entry| (e.crc, e.packed, e.size);
    a.name == b.name && a.method == b.method && (facts(a) == facts(b) || a.flags & 8 != 0)
}

fn listed(file: &mut File, len: u64) -> Option<Vec<Entry>> {
    let n = len.min(66_000) as usize;
    let tail = read(file, len - n as u64, n)?;
    let k = tail.windows(4).rposition(|w| w == b"PK\x05\x06").filter(|&k| k + 22 <= n)?;
    let end = len - n as u64 + k as u64;
    let (mut count, mut size, mut from, mut stop) = (n16(&tail, k + 10) as u64, n32(&tail, k + 12) as u64, n32(&tail, k + 16) as u64, end);
    if k >= 20 && tail[k - 20..].starts_with(b"PK\x06\x07") {
        let at = n64(&tail, k - 12);
        let w = read(file, at, 56).filter(|w| w.starts_with(b"PK\x06\x06"))?;
        (count, size, from, stop) = (n64(&w, 32), n64(&w, 40), n64(&w, 48), at);
    }
    let start = stop.checked_sub(size)?;
    let shift = start.checked_sub(from)?;
    if size > 256 << 20 {
        return None;
    }
    let d = read(file, start, size as usize)?;
    let (mut p, mut out) = (0, Vec::new());
    while out.len() as u64 != count {
        let h = d.get(p..p + 46)?;
        if !h.starts_with(CENTRAL) {
            return None;
        }
        let (n, m, c) = (n16(h, 28) as usize, n16(h, 30) as usize, n16(h, 32) as usize);
        let mut e = Entry {
            name: d.get(p + 46..p + 46 + n)?.to_vec(),
            flags: n16(h, 8),
            method: n16(h, 10),
            time: n32(h, 12),
            crc: n32(h, 16),
            packed: n32(h, 20) as u64,
            size: n32(h, 24) as u64,
            at: n32(h, 42) as u64,
            data: 0,
            host: n16(h, 4),
            mode: n32(h, 38),
        };
        widen(d.get(p + 46 + n..p + 46 + n + m)?, &mut [&mut e.size, &mut e.packed, &mut e.at])?;
        e.at += shift;
        e.data = match local(file, e.at, len) {
            Some(l) => l.data,
            None => e.at + 30 + n as u64,
        };
        p += 46 + n + m + c;
        out.push(e);
    }
    Some(out)
}

fn judge(file: &mut File, e: &Entry, len: u64) -> Result<Option<State>> {
    if e.flags & 1 != 0 || !matches!(e.method, 0 | 8) {
        return Ok(None);
    }
    let stop = e.data.saturating_add(e.packed);
    let end = stop.min(len);
    if e.data >= end && e.packed > 0 {
        return Ok(Some(State::Gone));
    }
    let cut = stop > len;
    if e.method == 0 {
        let good = !cut && flow::copy(file, e.data, e.packed, None, &[])? == e.crc;
        if !good && !cut && e.packed <= FIXABLE {
            if let Some(fixes) = mended(file, e)? {
                return Ok(Some(State::Fixed(fixes)));
            }
        }
        return Ok(Some(if good { State::Good } else { State::Torn { keep: end - e.data, cut, all: !cut } }));
    }
    let f = flow::inflate(file, e.data, end, None)?;
    if f.done && f.whole.crc == e.crc && f.whole.size == e.size {
        return Ok(Some(State::Good));
    }
    if !cut && e.packed <= FIXABLE && e.size <= sums::LIMIT as u64 {
        if let Some(fixes) = mended(file, e)? {
            return Ok(Some(State::Fixed(fixes)));
        }
    }
    Ok(Some(if f.whole.size == 0 { State::Gone } else { State::Torn { keep: f.whole.size, cut, all: !(cut && f.ran_out) } }))
}

fn mended(file: &mut File, e: &Entry) -> Result<Option<Vec<(u64, u8)>>> {
    let mut d = vec![0; e.packed as usize];
    file.seek(SeekFrom::Start(e.data))?;
    file.read_exact(&mut d)?;
    let old = d.clone();
    if !sums::one_entry(e.method as usize, &mut d, e.size as usize, e.crc) {
        return Ok(None);
    }
    Ok(Some(d.iter().zip(&old).enumerate().filter(|(_, (a, b))| a != b).map(|(i, (a, _))| (e.data + i as u64, *a)).collect()))
}

fn walked(file: &mut File, len: u64) -> Result<Vec<(Entry, State)>> {
    let (mut out, mut at) = (Vec::new(), 0);
    while let Some(mut e) = local(file, at, len) {
        if e.flags & 1 != 0 || !matches!(e.method, 0 | 8) || e.flags & 8 != 0 && e.method == 0 {
            break;
        }
        if e.flags & 8 == 0 {
            let state = judge(file, &e, len)?.unwrap_or(State::Gone);
            at = e.data.saturating_add(e.packed);
            out.push((e, state));
            continue;
        }
        let f = flow::inflate(file, e.data, len, None)?;
        if !f.done {
            e.size = 0;
            out.push((e, if f.whole.size == 0 { State::Gone } else { State::Torn { keep: f.whole.size, cut: f.ran_out, all: !f.ran_out } }));
            break;
        }
        let end = e.data + f.used;
        let tail = read(file, end, (len - end).min(24) as usize).unwrap_or_default();
        let skip = if tail.starts_with(b"PK\x07\x08") { 4 } else { 0 };
        let small = tail.len() >= skip + 12 && n32(&tail, skip + 4) as u64 == f.used & WIDE && n32(&tail, skip + 8) as u64 == f.whole.size & WIDE;
        let wide = tail.len() >= skip + 20 && n64(&tail, skip + 4) == f.used && n64(&tail, skip + 12) == f.whole.size;
        (e.packed, e.size, e.crc) = (f.used, f.whole.size, f.whole.crc);
        let sure = (small || wide) && n32(&tail, skip) == f.whole.crc;
        at = end + (skip + if wide { 20 } else { 12 }) as u64;
        out.push((e, if sure { State::Good } else { State::Torn { keep: f.whole.size, cut: false, all: true } }));
        if !small && !wide {
            break;
        }
    }
    Ok(out)
}

fn head(e: &Entry, wide: bool) -> Vec<u8> {
    let mut h = LOCAL.to_vec();
    h.extend((if wide { 45u16 } else { 20 }).to_le_bytes());
    h.extend((e.flags & !8).to_le_bytes());
    h.extend(e.method.to_le_bytes());
    h.extend(e.time.to_le_bytes());
    h.extend(e.crc.to_le_bytes());
    for v in [e.packed, e.size] {
        h.extend((if wide { WIDE } else { v } as u32).to_le_bytes());
    }
    h.extend((e.name.len() as u16).to_le_bytes());
    h.extend((if wide { 20u16 } else { 0 }).to_le_bytes());
    h.extend(&e.name);
    if wide {
        h.extend([1, 0, 16, 0]);
        h.extend(e.size.to_le_bytes());
        h.extend(e.packed.to_le_bytes());
    }
    h
}

fn write(file: &mut File, out: &mut File, list: &[(Entry, State)], pieces: &mut Vec<(String, String)>) -> Result<()> {
    let mut central = Vec::new();
    let mut count = 0u64;
    for (e, state) in list {
        let mut e = e.clone();
        let from = e.data;
        let at = out.stream_position()?;
        let label = String::from_utf8_lossy(&e.name).into_owned();
        match state {
            State::Gone => continue,
            State::Good | State::Fixed(_) => {
                let wide = e.size >= WIDE || e.packed >= WIDE;
                out.write_all(&head(&e, wide))?;
                let none = Vec::new();
                let fixes = if let State::Fixed(f) = state { f } else { &none };
                flow::copy(file, from, e.packed, Some(out), fixes)?;
            }
            State::Torn { keep, all, .. } => {
                let what = match (all, e.size) {
                    (true, _) => "damaged".into(),
                    (_, 0) => "first part".into(),
                    (_, n) => format!("first {}", percent((*keep as f64 / n as f64).min(0.999))),
                };
                e.name = sums::part_name(&label, &what).into_bytes();
                out.write_all(&head(&Entry { size: WIDE, ..e.clone() }, true))?;
                let body = out.stream_position()?;
                let mark = if e.method == 0 {
                    flow::Mark { size: *keep, crc: flow::copy(file, from, *keep, Some(out), &[])? }
                } else {
                    let len = file.metadata()?.len();
                    let f = flow::inflate(file, from, if e.flags & 8 != 0 && e.packed == 0 { len } else { from.saturating_add(e.packed).min(len) }, Some(out))?;
                    f.whole
                };
                (e.method, e.crc, e.size, e.packed) = (0, mark.crc, mark.size, mark.size);
                out.seek(SeekFrom::Start(at))?;
                out.write_all(&head(&e, true))?;
                out.seek(SeekFrom::Start(body + mark.size))?;
                pieces.push((label, what));
            }
        }
        let wide = e.size >= WIDE || e.packed >= WIDE || at >= WIDE;
        central.extend(CENTRAL);
        central.extend(e.host.to_le_bytes());
        central.extend((if wide { 45u16 } else { 20 }).to_le_bytes());
        central.extend((e.flags & !8).to_le_bytes());
        central.extend(e.method.to_le_bytes());
        central.extend(e.time.to_le_bytes());
        central.extend(e.crc.to_le_bytes());
        for v in [e.packed, e.size] {
            central.extend((if wide { WIDE } else { v } as u32).to_le_bytes());
        }
        central.extend((e.name.len() as u16).to_le_bytes());
        central.extend((if wide { 28u16 } else { 0 }).to_le_bytes());
        central.extend([0; 6]);
        central.extend(e.mode.to_le_bytes());
        central.extend((if wide { WIDE } else { at } as u32).to_le_bytes());
        central.extend(&e.name);
        if wide {
            central.extend([1, 0, 24, 0]);
            for v in [e.size, e.packed, at] {
                central.extend(v.to_le_bytes());
            }
        }
        count += 1;
    }
    let start = out.stream_position()?;
    out.write_all(&central)?;
    let end = start + central.len() as u64;
    if start >= WIDE || count >= 65535 {
        let mut w = b"PK\x06\x06".to_vec();
        w.extend(44u64.to_le_bytes());
        w.extend([45, 0, 45, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        for v in [count, count, central.len() as u64, start] {
            w.extend(v.to_le_bytes());
        }
        w.extend(b"PK\x06\x07\0\0\0\0");
        w.extend(end.to_le_bytes());
        w.extend(1u32.to_le_bytes());
        out.write_all(&w)?;
    }
    let mut w = b"PK\x05\x06\0\0\0\0".to_vec();
    for _ in 0..2 {
        w.extend((count.min(65535) as u16).to_le_bytes());
    }
    w.extend((central.len() as u32).to_le_bytes());
    w.extend((start.min(WIDE) as u32).to_le_bytes());
    w.extend([0, 0]);
    out.write_all(&w)
}

pub(crate) fn zip(path: &Path) -> bool {
    let mut start = [0; 4];
    File::open(path).and_then(|mut f| f.read_exact(&mut start)).is_ok() && start == LOCAL
}

pub(crate) fn mend(path: &Path, part: Option<&Path>) -> Result<Mended> {
    let mut file = File::open(path)?;
    let len = file.metadata()?.len();
    let make = |verdict, note: &str, detail| Mended { kind: "zip", verdict, output: None, note: note.into(), detail };
    let (mut unchecked, mut relabel) = (0, false);
    let (mut list, mut whole) = (Vec::new(), true);
    match listed(&mut file, len) {
        Some(entries) => {
            for e in entries {
                let twin = local(&mut file, e.at, len).filter(|t| t.data <= len);
                let same = twin.as_ref().is_some_and(|t| agree(t, &e));
                relabel |= !same;
                let mut state = judge(&mut file, &e, len)?;
                if !same && !matches!(state, Some(State::Good)) {
                    if let Some(t) = twin.filter(|t| t.flags & 8 == 0) {
                        if let good @ Some(State::Good) = judge(&mut file, &t, len)? {
                            list.push((Entry { host: e.host, mode: e.mode, ..t }, good.unwrap_or(State::Gone)));
                            continue;
                        }
                    }
                }
                match state.take() {
                    Some(state) => list.push((e, state)),
                    None => unchecked += 1,
                }
            }
        }
        None => {
            whole = false;
            list = walked(&mut file, len)?;
        }
    }
    if unchecked > 0 {
        return Ok(make(Verdict::CannotRead, "it has a password or a kind of packing this cannot check in a file this big", Detail::default()));
    }
    let good = list.iter().filter(|e| matches!(e.1, State::Good)).count();
    if whole && !relabel && good == list.len() {
        return Ok(make(Verdict::Healthy, "its checksums are right", Detail::default()));
    }
    if list.iter().all(|e| matches!(e.1, State::Gone)) {
        let why = "no file inside it could be read";
        return Ok(make(Verdict::Broken, why, Detail { why: why.into(), ..Detail::default() }));
    }
    let named = |e: &Entry| String::from_utf8_lossy(&e.name).into_owned();
    let mut pieces = Vec::new();
    let exact = whole && !relabel && list.iter().all(|e| matches!(e.1, State::Good | State::Fixed(_)));
    if let Some(part) = part {
        let mut out = File::options().read(true).write(true).create(true).truncate(true).open(part)?;
        if exact {
            let fixes: Vec<_> = list.iter().filter_map(|e| if let State::Fixed(f) = &e.1 { Some(f.clone()) } else { None }).flatten().collect();
            flow::copy(&mut file, 0, len, Some(&mut out), &fixes)?;
        } else {
            write(&mut file, &mut out, &list, &mut pieces)?;
        }
        out.sync_all()?;
    }
    if exact {
        let fixed = list.iter().filter(|e| matches!(e.1, State::Fixed(_))).map(|e| named(&e.0)).collect();
        let sure = list.iter().all(|e| !matches!(e.1, State::Fixed(_)) || e.0.packed < 54_000);
        return Ok(make(if sure { Verdict::Proven } else { Verdict::Likely }, "its checksums are right again", Detail { fixed, ..Detail::default() }));
    }
    if whole && list.iter().all(|e| matches!(e.1, State::Good | State::Fixed(_))) {
        let fixed = vec!["the labels inside the ZIP, and every file in it passes its checksum".into()];
        return Ok(make(Verdict::Likely, "every file inside passes its checksum again", Detail { fixed, ..Detail::default() }));
    }
    let mut detail = Detail::default();
    for (e, state) in &list {
        let name = named(e);
        match state {
            State::Good | State::Fixed(_) => detail.fixed.push(name),
            State::Gone => detail.lost.push((name, "nothing in it can be read".into())),
            State::Torn { all: true, .. } => detail.fixed.push(format!("{name} with damage in it")),
            State::Torn { keep, cut, .. } => {
                let what = if e.size > 0 { format!("the first {} of {name}", percent((*keep as f64 / e.size as f64).min(0.999))) } else { format!("the first part of {name}") };
                detail.fixed.push(what);
                let why = if *cut { "the file stops too early" } else { "its data is broken from there on" };
                detail.lost.push((format!("the rest of {name}"), why.into()));
            }
        }
    }
    if !whole {
        detail.lost.push(("anything after that".into(), "the list of files at the end is gone".into()));
    }
    Ok(make(Verdict::Rebuilt, &format!("{} of {} files inside saved whole", detail.fixed.len() - pieces.len().min(detail.fixed.len()), list.len()), detail))
}

pub(crate) fn free() -> u64 {
    #[cfg(target_os = "linux")]
    {
        let text = std::fs::read_to_string("/proc/meminfo").unwrap_or_default();
        let line = text.lines().find(|l| l.starts_with("MemAvailable:")).and_then(|l| l.split_whitespace().nth(1)?.parse::<u64>().ok());
        line.map_or(0, |k| k << 10)
    }
    #[cfg(windows)]
    {
        #[repr(C)]
        struct Memory {
            length: u32,
            load: u32,
            sizes: [u64; 7],
        }
        #[link(name = "kernel32")]
        extern "system" {
            fn GlobalMemoryStatusEx(memory: *mut Memory) -> i32;
        }
        let mut m = Memory { length: 64, load: 0, sizes: [0; 7] };
        if unsafe { GlobalMemoryStatusEx(&mut m) } != 0 { m.sizes[1] } else { 0 }
    }
    #[cfg(target_os = "macos")]
    {
        extern "C" {
            fn sysctlbyname(name: *const u8, old: *mut u64, size: *mut usize, new: *const u8, len: usize) -> i32;
        }
        let (mut total, mut size) = (0u64, 8usize);
        if unsafe { sysctlbyname(b"hw.memsize\0".as_ptr(), &mut total, &mut size, std::ptr::null(), 0) } == 0 { total / 2 } else { 0 }
    }
    #[cfg(not(any(target_os = "linux", windows, target_os = "macos")))]
    0
}
