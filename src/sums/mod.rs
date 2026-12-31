pub(crate) mod progress;
mod bzip2;
mod crc;
pub(crate) mod deflate;
mod flac;
pub(crate) mod gzip;
mod lzma;
pub(crate) mod md5;
pub(crate) mod mkv;
mod ogg;
mod rar;
mod seven;
mod sha256;
mod pdf;
mod subframe;
mod tar;
mod xz;
mod zip;
use crate::disk::thread;
use std::sync::{
    atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed},
    Mutex,
};
use std::{cell::Cell, ops::Range};
use crate::util::json_str;

pub(crate) const LIMIT: usize = 512 << 20;
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Kind {
    Zip,
    Gzip,
    Flac,
    Ogg,
    Rar,
    Seven,
    Xz,
    Bzip2,
    Tar,
    Pdf,
}
use Kind::*;

fn close(d: &[u8], magic: &[u8]) -> bool {
    d.len() >= magic.len()
        && (d.iter().zip(magic).filter(|(a, b)| a != b).count() <= 1
            || d.iter()
                .zip(magic)
                .map(|(&a, &b)| (a ^ b).count_ones())
                .sum::<u32>()
                <= 2)
}
pub(crate) fn detect(d: &[u8]) -> Option<Kind> {
    if d.starts_with(b"BZh") {
        Some(Bzip2)
    } else if close(d, xz::MAGIC) {
        Some(Xz)
    } else if close(d, seven::MAGIC) {
        Some(Seven)
    } else if d.starts_with(rar::MAGIC) {
        Some(Rar)
    } else if d.starts_with(b"\x1f\x8b\x08") {
        Some(Gzip)
    } else if tar::detect(d) {
        Some(Tar)
    } else if close(d, b"PK\x03\x04") || close(d, b"PK\x05\x06") {
        Some(Zip)
    } else if close(d, b"fLaC") {
        Some(Flac)
    } else if close(d, b"OggS") {
        Some(Ogg)
    } else if close(d, b"\x1f\x8b\x08") {
        Some(Gzip)
    } else if !d.starts_with(&[255, 216])
        && !d.starts_with(&crate::png::SIGNATURE)
        && (d.starts_with(b"%PDF") || d.windows(5).take(1024).any(|s| s == b"%PDF-"))
    {
        Some(Pdf)
    } else {
        None
    }
}

static TURN: Mutex<()> = Mutex::new(());

thread_local! {
    static QUICK: Cell<bool> = const { Cell::new(false) };
    static MORE: Cell<bool> = const { Cell::new(false) };
    static SWEPT: Cell<bool> = const { Cell::new(false) };
}

pub(crate) fn quickly(on: bool) {
    QUICK.set(on);
    MORE.set(false);
}

pub(crate) fn in_haste<T>(work: impl FnOnce() -> T) -> T {
    let (quick, more) = (QUICK.replace(true), MORE.get());
    let out = work();
    QUICK.set(quick);
    MORE.set(more);
    out
}

pub(crate) fn stopped() -> bool {
    MORE.get()
}

pub(crate) fn more_to_try() -> bool {
    MORE.replace(false)
}

pub(crate) fn fresh_start() {
    SWEPT.set(false);
}

pub(crate) fn swept() -> bool {
    SWEPT.get()
}

fn patient() -> bool {
    !QUICK.get()
}

fn cut_short() {
    MORE.set(true)
}

fn gain(base: &[u8], good: &[u8]) -> f64 {
    let front = base.iter().zip(good).take_while(|(a, b)| a == b).count();
    let most = base.len().min(good.len()) - front;
    let back = base.iter().rev().zip(good.iter().rev()).take(most).take_while(|(a, b)| a == b).count();
    if front + back < 4096 {
        return 0.;
    }
    let mut pairs = vec![1u32; 1 << 16];
    let mut firsts = vec![256u32; 256];
    for part in [&good[..front], &good[good.len() - back..]] {
        for w in part.windows(2) {
            pairs[(w[0] as usize) << 8 | w[1] as usize] += 1;
            firsts[w[0] as usize] += 1;
        }
    }
    let price: Vec<f64> = pairs.iter().enumerate().map(|(i, &n)| -(n as f64 / firsts[i >> 8] as f64).ln()).collect();
    let read = |d: &[u8]| {
        let part = &d[front.saturating_sub(1)..(d.len() - back + 1).min(d.len())];
        let (mut sum, mut square) = (0., 0.);
        for w in part.windows(2) {
            let p = price[(w[0] as usize) << 8 | w[1] as usize];
            sum += p;
            square += p * p;
        }
        let n = part.len().saturating_sub(1).max(1) as f64;
        (sum / n, (square / n - (sum / n).powi(2)).max(0.04), n)
    };
    let ((a, va, na), (b, vb, nb)) = (read(base), read(good));
    (a - b) / (va / na + vb / nb).sqrt()
}

fn onset(out: &[u8]) -> usize {
    const PART: usize = 1024;
    if out.len() < 16 * PART {
        return 0;
    }
    let mut pairs = vec![1u32; 1 << 16];
    let mut firsts = vec![256u32; 256];
    for w in out.windows(2) {
        pairs[(w[0] as usize) << 8 | w[1] as usize] += 1;
        firsts[w[0] as usize] += 1;
    }
    let price: Vec<f32> = pairs.iter().enumerate().map(|(i, &n)| -(n as f32 / firsts[i >> 8] as f32).ln()).collect();
    let cost: Vec<f64> = out
        .chunks(PART)
        .map(|c| c.windows(2).map(|w| price[(w[0] as usize) << 8 | w[1] as usize] as f64).sum::<f64>() / c.len() as f64)
        .collect();
    let mean = cost.iter().sum::<f64>() / cost.len() as f64;
    let (mut sum, mut low, mut at) = (0., 0., 0);
    for (i, c) in cost.iter().enumerate() {
        sum += c - mean;
        if sum < low {
            (low, at) = (sum, i + 1);
        }
    }
    at * PART
}

const PAUSE: usize = 200_000_000;

fn hunt<T>(
    tag: u32,
    range: Range<usize>,
    (before, whole): (usize, usize),
    step: usize,
    cores: usize,
    stop: bool,
    budget: &mut Budget,
    ready: impl Fn() -> T + Sync,
    attempt: impl Fn(&mut T, usize, &mut Budget) -> Option<Option<(usize, u8)>> + Sync,
) -> Option<Option<(usize, u8)>> {
    let _turn = TURN.lock().unwrap_or_else(|e| e.into_inner());
    let free = patient() && budget.left > 500_000_000;
    let team = progress::Team::join(free, tag, &range);
    if let Some(known) = team.known() {
        return known;
    }
    let (next, spent) = (AtomicUsize::new(0), AtomicUsize::new(0));
    let (tired, over, busy) = (AtomicBool::new(false), AtomicBool::new(false), AtomicUsize::new(cores));
    let found = Mutex::new(Vec::new());
    let most = budget.left;
    thread::scope(|s| {
        for _ in 0..cores {
            s.spawn(|| {
                let mut mine = ready();
                loop {
                    let done = next.fetch_add(step, Relaxed);
                    let top = range.end.saturating_sub(done);
                    if top <= range.start || tired.load(Relaxed) {
                        break;
                    }
                    if !team.mine(done / step) {
                        continue;
                    }
                    let left = if free { usize::MAX / 2 } else { most.saturating_sub(spent.load(Relaxed) / cores) };
                    let mut part = Budget { left, ..budget.fresh() };
                    let mut look = left;
                    for at in (range.start.max(top.saturating_sub(step))..top).rev() {
                        if free && look - part.left > PAUSE {
                            look = part.left;
                            if tired.load(Relaxed) || !progress::go_on(before + done, whole) {
                                tired.store(true, Relaxed);
                                break;
                            }
                        }
                        match attempt(&mut mine, at, &mut part) {
                            Some(None) => {}
                            Some(Some(hit)) => {
                                team.tell(hit, stop);
                                found.lock().unwrap_or_else(|e| e.into_inner()).push(hit);
                                if stop {
                                    tired.store(true, Relaxed);
                                }
                            }
                            None => {
                                tired.store(true, Relaxed);
                                break;
                            }
                        }
                    }
                    spent.fetch_add(left - part.left, Relaxed);
                    if free && !progress::go_on(before + done + step, whole) {
                        tired.store(true, Relaxed);
                    }
                }
                if busy.fetch_sub(1, Relaxed) == 1 {
                    over.store(true, Relaxed);
                }
            });
        }
        if free {
            progress::watch(&next, before, whole, &over);
        }
    });
    budget.left -= (spent.into_inner() / cores).min(budget.left / 2);
    team.swept();
    let found = found.into_inner().unwrap_or_else(|e| e.into_inner());
    if tired.into_inner() && found.is_empty() {
        cut_short();
        return budget.stop();
    }
    match found[..] {
        [] => {
            SWEPT.set(true);
            Some(None)
        }
        [one] => Some(Some(one)),
        _ => None,
    }
}

pub(crate) fn shared<T: Send>(n: usize, work: impl Fn(Range<usize>) -> Vec<T> + Sync) -> Vec<T> {
    let cores = if cfg!(target_arch = "wasm32") { 1 } else { cores() };
    let each = n.div_ceil(cores).max(1);
    if cores == 1 || n < 256 {
        return work(0..n);
    }
    thread::scope(|s| {
        let jobs: Vec<_> = (0..n).step_by(each).map(|a| { let work = &work; s.spawn(move || work(a..(a + each).min(n))) }).collect();
        jobs.into_iter().flat_map(|j| j.join().unwrap_or_default()).collect()
    })
}

pub(crate) fn shared_over<A: Sync, B: Send>(list: &[A], work: impl Fn(&A) -> B + Sync) -> Vec<B> {
    let cores = if cfg!(target_arch = "wasm32") { 1 } else { cores().min(list.len()) };
    if cores < 2 {
        return list.iter().map(work).collect();
    }
    let next = AtomicUsize::new(0);
    let mut all: Vec<(usize, B)> = thread::scope(|s| {
        let jobs: Vec<_> = (0..cores)
            .map(|_| {
                s.spawn(|| {
                    let mut mine = Vec::new();
                    loop {
                        let k = next.fetch_add(1, Relaxed);
                        let Some(a) = list.get(k) else { return mine };
                        mine.push((k, work(a)));
                    }
                })
            })
            .collect();
        jobs.into_iter().flat_map(|j| j.join().unwrap_or_default()).collect()
    });
    all.sort_by_key(|a| a.0);
    all.into_iter().map(|a| a.1).collect()
}

fn cores() -> usize {
    thread::available_parallelism().map_or(1, |n| n.get().saturating_sub(2).clamp(1, 8))
}

pub(crate) fn opened(d: &[u8], most: usize) -> (Vec<u8>, bool) {
    let mut budget = Budget::world();
    match deflate::zlib(d, &mut budget) {
        Some(out) => (out, true),
        None => (deflate::beginning(d.get(2..).unwrap_or(&[]), most, &mut budget).0, false),
    }
}

pub(crate) fn piece(d: &[u8]) -> Option<(usize, usize)> {
    deflate::piece(d, &mut Budget::world())
}

pub(crate) fn whole_zlib(d: &[u8]) -> Option<Vec<u8>> {
    deflate::zlib(d, &mut Budget::world())
}

pub(crate) fn adler_ties(d: &[u8]) -> Result<(usize, u8), Vec<(usize, u8)>> {
    let mut ties = Vec::new();
    deflate::adler_edits(d, &mut Budget { left: 2_000_000_000, ..Budget::world() }, &mut ties).map_err(|_| ties)
}

pub(crate) fn unseal(d: &[u8]) -> Option<(usize, u8)> {
    deflate::adler_edit(d, &mut Budget::world()).ok()
}

fn erased(d: &[u8]) -> bool {
    let mut n = 0;
    for &b in d {
        if b == 0 {
            n += 1;
            if n >= 512 {
                return true;
            }
        } else {
            n = 0
        }
    }
    false
}
fn le16(d: &[u8], p: usize) -> usize {
    u16::from_le_bytes([d[p], d[p + 1]]) as usize
}
fn le32(d: &[u8], p: usize) -> u32 {
    u32::from_le_bytes([d[p], d[p + 1], d[p + 2], d[p + 3]])
}

pub(crate) struct Budget {
    left: usize,
    pub(crate) limited: bool,
    window_limit: bool,
    pair_limit: bool,
    doubt: bool,
    deep: bool,
}
impl Budget {
    fn stop<T>(&mut self) -> Option<T> {
        self.limited = true;
        None
    }
    pub(crate) fn world() -> Self {
        Self { left: 250_000_000, limited: false, window_limit: false, pair_limit: false, doubt: false, deep: true }
    }
    fn fresh(&self) -> Self {
        Self { left: self.left, limited: false, window_limit: false, pair_limit: false, doubt: false, deep: self.deep }
    }
    pub(crate) fn spend(&mut self, cost: usize) -> Option<()> {
        if cost > self.left {
            return self.stop();
        }
        self.left -= cost;
        Some(())
    }
}

#[derive(Default)]
struct Parts {
    pdf: Option<pdf::Summary>,
    intact: Vec<String>,
    damaged: Vec<String>,
    rebuilt: bool,
    replaced: usize,
    unconfirmed: bool,
    lucky: bool,
    foreign: bool,
    headers_only: bool,
    suggestion: Option<(usize, u8)>,
    locked: bool,
    torn: Vec<zip::Torn>,
    pieces: Vec<(String, String)>,
}

pub(crate) struct Report {
    pub output: Option<Vec<u8>>,
    pub valid: bool,
    kind: Kind,
    parts: Parts,
    limit: Option<&'static str>,
}
impl Report {
    pub fn name(&self) -> &'static str {
        match self.kind {
            Zip => "zip",
            Gzip => "gzip",
            Flac => "flac",
            Ogg => "ogg",
            Rar => "rar",
            Seven => "7z",
            Xz => "xz",
            Bzip2 => "bzip2",
            Tar => "tar",
            Pdf => "pdf",
        }
    }
    pub fn suggestion(&self) -> Option<(usize, u8)> {
        self.parts.suggestion
    }
    pub fn headers_only(&self)->bool{self.parts.headers_only}
    pub fn foreign(&self) -> bool {
        self.parts.foreign
    }
    pub fn locked(&self) -> bool {
        self.parts.locked
    }
    pub fn rebuilt(&self) -> bool {
        self.parts.rebuilt && self.output.is_some()
    }
    pub fn pdf_note(&self) -> Option<String> {
        self.parts.pdf.as_ref().map(pdf::Summary::note)
    }
    pub fn diagnostics(&self) -> Option<String> {
        self.parts.pdf.as_ref().map(pdf::Summary::details).filter(|s| !s.is_empty())
    }
    pub fn pieces(&self) -> &[(String, String)] {
        &self.parts.pieces
    }
    pub fn proven(&self) -> bool {
        (self.valid || self.parts.pdf.as_ref().is_some_and(pdf::Summary::partial))
            && !self.rebuilt()
            && !self.parts.unconfirmed
            && !self.parts.lucky
            && (self.kind != Zip || !self.parts.intact.is_empty())
    }
    pub fn lucky(&self) -> bool {
        self.parts.lucky
    }
    pub fn saved_names(&self) -> &[String] {
        &self.parts.intact
    }
    pub fn kept(&self) -> usize {
        self.parts.intact.len()
    }
    pub fn lost(&self) -> &[String] {
        &self.parts.damaged
    }
    pub fn describe(&self, src: &[u8], json: bool) -> String {
        let fmt = self.name();
        let valid = self.valid;
        let changed = self.output.is_some();
        let rebuilt = self.rebuilt();
        let proven = self.proven();
        let mut fixes = Vec::new();
        if let Some(out) = &self.output {
            if rebuilt && self.kind == Pdf {
                fixes.push(format!(
                    r#"{{"kind":"append cross-reference table","lost_objects":{}}}"#,
                    self.lost().len()
                ))
            } else if rebuilt {
                fixes.push(format!(
                    r#"{{"kind":"{}","replaced_bytes":{}}}"#,
                    if self.kind == Zip {
                        "rebuild central directory"
                    } else {
                        "rebuild archive"
                    },
                    self.parts.replaced
                ))
            } else {
                for (i, (a, b)) in src.iter().zip(out).enumerate() {
                    if a != b {
                        fixes.push(format!(r#"{{"offset":{i},"from":{a},"to":{b}}}"#))
                    }
                }
            }
        }
        let names = |list: &Vec<String>| {
            list.iter()
                .map(|s| json_str(s))
                .collect::<Vec<_>>()
                .join(",")
        };
        let intact = names(&self.parts.intact);
        let damaged = names(&self.parts.damaged);
        let fixes = fixes.join(",");
        let note = self.pdf_note();
        let reason = note.as_deref().unwrap_or_else(|| self.limit.unwrap_or(if self.kind == Tar {
            "TAR checks only headers, contents have no checksum"
        } else if self.parts.headers_only {
            "header checksums restored, contents cannot be checked"
        } else if self.kind == Rar && self.parts.unconfirmed {
            "header checks passed, compressed contents cannot be checked"
        } else if self.kind == Pdf && rebuilt {
            "rebuilt from surviving PDF objects"
        } else if self.kind == Pdf && self.foreign() {
            "this PDF cannot be checked safely"
        } else if rebuilt {
            "archive rebuilt from verified entries"
        } else if valid {
            "checks passed"
        } else if self.parts.locked {
            "locked with a password"
        } else if self.parts.foreign {
            "packed in a way that cannot be checked"
        } else {
            "invalid, unsupported or no unique repair"
        }));
        if json {
            let extra = self.parts.pdf.as_ref().map(|p|format!(r#","confirmed":{},"unknown":{},"damaged_streams":{},"repaired_streams":{}"#,p.confirmed,p.unknown,p.damaged,p.repaired)).unwrap_or_default();
            format!(
                r#"{{"format":"{fmt}","changed":{changed},"valid":{valid},"proven":{proven},"rebuilt":{rebuilt},"fixes":[{fixes}],"intact":[{intact}],"damaged":[{damaged}],"limited":{},"reason":{}{extra}}}"#,
                self.limit.is_some(),
                json_str(reason)
            )
        } else {
            let mut text = format!(
                "{fmt} {} — {reason}",
                if changed { "changed" } else { "unchanged" }
            );
            if self.kind == Pdf && rebuilt {
                text += &format!(" ({} objects lost)", self.lost().len())
            }
            if self.kind == Zip {
                text += &format!("\nintact [{intact}]\ndamaged [{damaged}]")
            }
            text
        }
    }
}
pub(crate) use zip::lock::Opened;

pub(crate) fn unlock(src: &[u8], password: &str) -> (Opened, Vec<u8>, Vec<String>) {
    let plain: Option<Vec<u8>> = password
        .chars()
        .map(|c| u8::try_from(c as u32).ok())
        .collect();
    let mut tries = vec![password.as_bytes().to_vec()];
    tries.extend(plain.filter(|p| p != password.as_bytes()));
    let mut last = Opened::Refused;
    for password in tries {
        let mut budget = Budget {
            left: 2_000_000_000,
            limited: false,
            window_limit: false,
            pair_limit: false,
            doubt: false,
            deep: true,
        };
        let mut parts = Parts::default();
        let mut d = src.to_vec();
        last = zip::lock::open(&mut d, &password, &mut budget, &mut parts);
        if last == Opened::Fixed && budget.doubt {
            last = Opened::Lucky;
        }
        if last != Opened::Refused {
            return (last, d, parts.damaged);
        }
    }
    (last, Vec::new(), Vec::new())
}

pub(crate) fn one_entry(method: usize, d: &mut [u8], size: usize, crc: u32) -> bool {
    let mut budget = Budget { left: 2_000_000_000, ..Budget::world() };
    zip::fix_data(method, d, size, crc, &mut budget).is_some()
}

pub(crate) use zip::part_name;

pub(crate) fn examine(kind: Kind, src: &[u8], deep: bool) -> Report {
    let mut budget = Budget {
        left: if deep { 2_000_000_000 } else { 950_000_000 },
        limited: false,
        window_limit: false,
        pair_limit: false,
        doubt: false,
        deep,
    };
    let mut parts = Parts::default();
    let mut d = if src.len() <= LIMIT {
        src.to_vec()
    } else {
        Vec::new()
    };
    let valid = if src.len() > LIMIT {
        budget.limited = true;
        false
    } else {
        match kind {
            Zip => zip::repair(&mut d, src, &mut budget, &mut parts),
            Gzip => gzip::repair(&mut d, &mut budget),
            Flac => flac::repair(&mut d, &mut budget),
            Tar => tar::repair(&mut d, &mut budget, &mut parts),
            Bzip2 => bzip2::repair(&mut d, &mut budget, &mut parts),
            Xz => xz::repair(&mut d, &mut budget, &mut parts),
            Seven => seven::repair(&mut d, &mut budget, &mut parts),
            Rar => rar::repair(&mut d, &mut budget, &mut parts),
            Pdf => pdf::repair(&mut d, &mut budget, &mut parts),
            Ogg => ogg::repair(&mut d, &mut budget),
        }
        .is_some()
    };
    let valid = if valid
        && !parts.rebuilt
        && d.iter().zip(src).filter(|(a, b)| a != b).take(4097).count() > 4096
    {
        budget.limited = true;
        false
    } else {
        valid
    };
    let limit = if budget.limited {
        Some("search or size limit reached")
    } else if budget.window_limit {
        Some("DEFLATE search window limit reached")
    } else if budget.pair_limit {
        Some("two-bit search size limit reached")
    } else {
        None
    };
    parts.lucky = budget.doubt;
    let partial = parts.pdf.as_ref().is_some_and(pdf::Summary::partial);
    Report {
        kind,
        parts,
        valid,
        limit,
        output: ((valid || partial) && d != src).then_some(d),
    }
}
