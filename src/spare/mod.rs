mod field;
mod layout;
mod sha;

use std::collections::HashMap;
use crate::disk::{fs, fs::File, thread, turn};
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::time::UNIX_EPOCH;

use field::Field;
use layout::{blocks, head, seal, sealed, sections, unseal, Entry, Index, Plate, Shape, HEAD, LAYOUT, MARK};
use sha::{sum, Sum};

pub(crate) const ENDING: &str = "bitflip";
const FOLDER_NAME: &str = "spare parts.bitflip";
const SECTION_BYTES: usize = 1 << 30;

pub(crate) fn home_of(path: &Path) -> PathBuf {
    if path.is_dir() {
        path.join(FOLDER_NAME)
    } else {
        let mut name = path.as_os_str().to_owned();
        name.push(".");
        name.push(ENDING);
        name.into()
    }
}

fn saved(info: &fs::Metadata) -> i64 {
    match info.modified().map(|t| t.duration_since(UNIX_EPOCH)) {
        Ok(Ok(d)) => d.as_secs() as i64,
        Ok(Err(e)) => -(e.duration().as_secs() as i64),
        Err(_) => 0,
    }
}

fn weak(d: &[u8]) -> u32 {
    let (mut a, mut b) = (0u32, 0u32);
    for &v in d {
        a = a.wrapping_add(v as u32);
        b = b.wrapping_add(a);
    }
    (a & 0xffff) | (b << 16)
}

fn one_bit(d: &mut [u8], want: &(u32, Sum)) -> Option<(usize, u8)> {
    let now = weak(d);
    let low = (want.0 as u16).wrapping_sub(now as u16);
    let high = ((want.0 >> 16) as u16).wrapping_sub((now >> 16) as u16);
    for k in 0..8 {
        let mask = 1u8 << k;
        let up = 1u16 << k;
        let clear = if low == up {
            true
        } else if low == up.wrapping_neg() {
            false
        } else {
            continue;
        };
        let steps = if clear { high } else { high.wrapping_neg() };
        if steps % up != 0 {
            continue;
        }
        let every = 1usize << (16 - k);
        let mut from_end = (steps >> k) as usize;
        while from_end <= d.len() {
            if from_end > 0 {
                let at = d.len() - from_end;
                if (d[at] & mask == 0) == clear {
                    d[at] ^= mask;
                    if sum(d) == want.1 {
                        return Some((at, mask));
                    }
                    d[at] ^= mask;
                }
            }
            from_end += every;
        }
    }
    None
}

fn two_bits(d: &mut [u8], want: &(u32, Sum)) -> Option<Vec<(usize, u8)>> {
    let now = weak(d);
    let low = (want.0 as u16).wrapping_sub(now as u16);
    let high = ((want.0 >> 16) as u16).wrapping_sub((now >> 16) as u16);
    let mut left = (64usize << 20) / d.len().max(1);
    let steps = |k: usize, up: bool| if up { 1u16 << k } else { (1u16 << k).wrapping_neg() };
    for one in 0..16 {
        for two in one..16 {
            let (j, k) = (one / 2, two / 2);
            let (x, y) = (steps(j, one % 2 == 0), steps(k, two % 2 == 0));
            if x.wrapping_add(y) != low {
                continue;
            }
            for p in 1..=d.len() {
                let first = d.len() - p;
                if (d[first] & (1 << j) == 0) != (one % 2 == 0) {
                    continue;
                }
                let rest = high.wrapping_sub(x.wrapping_mul(p as u16));
                let rest = if two % 2 == 0 { rest } else { rest.wrapping_neg() };
                if rest % (1 << k) != 0 {
                    continue;
                }
                let mut q = (rest >> k) as usize;
                while q <= d.len() {
                    if q > 0 && (q, k) != (p, j) {
                        let second = d.len() - q;
                        if (d[second] & (1 << k) == 0) == (two % 2 == 0) {
                            if left == 0 {
                                return None;
                            }
                            left -= 1;
                            d[first] ^= 1 << j;
                            d[second] ^= 1 << k;
                            if sum(d) == want.1 {
                                return Some(vec![(first, 1 << j), (second, 1 << k)]);
                            }
                            d[first] ^= 1 << j;
                            d[second] ^= 1 << k;
                        }
                    }
                    q += 1 << (16 - k);
                }
            }
        }
    }
    None
}

fn few_bits(d: &mut [u8], want: &(u32, Sum)) -> Option<Vec<(usize, u8)>> {
    one_bit(d, want).map(|b| vec![b]).or_else(|| two_bits(d, want))
}

fn fill(f: &mut impl Read, buffer: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buffer.len() {
        match f.read(&mut buffer[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

fn threads() -> usize {
    thread::available_parallelism().map_or(2, |n| n.get().saturating_sub(1).clamp(1, 8))
}

struct Tape<'a> {
    base: &'a Path,
    files: &'a [Entry],
    at: usize,
    left: u64,
    open: Option<File>,
    block: usize,
}

impl<'a> Tape<'a> {
    fn new(base: &'a Path, files: &'a [Entry], block: usize) -> Self {
        Tape {
            base,
            files,
            at: 0,
            left: 0,
            open: None,
            block,
        }
    }
    fn next(&mut self, buffer: &mut [u8]) -> Result<(), String> {
        while self.left == 0 {
            if let Some(mut f) = self.open.take() {
                if fill(&mut f, &mut [0; 1]).unwrap_or(1) != 0 {
                    return Err(format!("{} changed while it was being read, so nothing was saved", self.files[self.at - 1].path));
                }
            }
            let f = &self.files[self.at];
            self.at += 1;
            self.left = f.size;
            if f.size > 0 {
                self.open = Some(File::open(self.base.join(&f.path)).map_err(|e| format!("{} could not be read: {e}", f.path))?);
            }
        }
        let n = self.left.min(self.block as u64) as usize;
        buffer.fill(0);
        let got = fill(self.open.as_mut().unwrap(), &mut buffer[..n]);
        if got.ok() != Some(n) {
            return Err(format!("{} could not be read to its end, so nothing was saved", self.files[self.at - 1].path));
        }
        self.left -= n as u64;
        Ok(())
    }
}

pub(crate) fn protect(base: &Path, names: &[PathBuf], target: &Path, percent: usize) -> Result<(usize, u64, u64), String> {
    let mut files = Vec::new();
    for path in names {
        let name = path.strip_prefix(base).unwrap_or(path);
        let parts: Option<Vec<&str>> = name.components().map(|c| c.as_os_str().to_str()).collect();
        let name = parts.map(|p| p.join("/")).ok_or(format!("{} has a name that cannot be written down", path.display()))?;
        let info = fs::metadata(path).map_err(|e| format!("{} could not be read: {e}", path.display()))?;
        files.push(Entry {
            path: name,
            size: info.len(),
            saved: saved(&info),
        });
    }
    let bytes: u64 = files.iter().map(|f| f.size).sum();
    if bytes == 0 {
        return Err("there is nothing to protect there".into());
    }
    let block = (bytes / 16384).next_power_of_two().clamp(1024, 1 << 20) as usize;
    let wide = (25600 / (100 + percent)).min(200);
    let spares = (wide * percent).div_ceil(100).min(256 - wide);
    let total = blocks(&files, block);
    let section = (SECTION_BYTES / block).max(wide);
    let shapes = sections(total, section, wide, spares);
    let count: usize = shapes.iter().map(|s| s.groups * s.spares).sum();
    let mut index = Index {
        block,
        section,
        wide,
        spares,
        files,
        data: vec![(0, [0; 16]); total],
        parity: vec![[0; 16]; count],
    };
    let length = index.write().len() as u64;
    let mut part = target.as_os_str().to_owned();
    part.push(format!(".{}.part", turn()));
    let part = PathBuf::from(part);
    let result = (|| {
        let say = |e: std::io::Error| format!("could not save {}: {e}", target.display());
        let mut out = File::create(&part).map_err(say)?;
        out.seek(SeekFrom::Start(HEAD as u64 + sealed(length))).map_err(say)?;
        let math = Field::new();
        let (mut data, mut sums) = (Vec::new(), Vec::new());
        {
            let mut tape = Tape::new(base, &index.files, block);
            for shape in &shapes {
                let mut parity = vec![0u8; shape.groups * spares * block];
                let mut done = 0;
                while done < shape.count {
                    let rows = (64usize << 20).div_ceil(shape.groups * block).max(1);
                    let n = (rows * shape.groups).min(shape.count - done);
                    let mut buffer = vec![0u8; n * block];
                    for b in buffer.chunks_exact_mut(block) {
                        tape.next(b)?;
                    }
                    let each = n.div_ceil(threads());
                    let found: Vec<Vec<(u32, Sum)>> = thread::scope(|s| {
                        let jobs: Vec<_> = buffer
                            .chunks(each * block)
                            .map(|c| s.spawn(move || c.chunks_exact(block).map(|b| (weak(b), sum(b))).collect()))
                            .collect();
                        jobs.into_iter().map(|j| j.join().unwrap()).collect()
                    });
                    data.extend(found.into_iter().flatten());
                    let each = shape.groups.div_ceil(threads());
                    let (math, buffer) = (&math, &buffer);
                    thread::scope(|s| {
                        for (t, mine) in parity.chunks_mut((each * spares * block).max(1)).enumerate() {
                            s.spawn(move || {
                                for (g, lines) in mine.chunks_mut(spares * block).enumerate() {
                                    let g = t * each + g;
                                    for i in (g..n).step_by(shape.groups) {
                                        let row = (done + i) / shape.groups;
                                        for (k, line) in lines.chunks_mut(block).enumerate() {
                                            math.add(line, &buffer[i * block..(i + 1) * block], math.weight(k, row));
                                        }
                                    }
                                }
                            });
                        }
                    });
                    done += n;
                }
                for k in 0..spares {
                    for g in 0..shape.groups {
                        let line = &parity[(g * spares + k) * block..][..block];
                        sums.push(sum(line));
                        out.write_all(line).map_err(say)?;
                    }
                }
            }
        }
        index.data = data;
        index.parity = sums;
        let text = index.write();
        let mut maker = [0; 16];
        let version = crate::VERSION.as_bytes();
        maker[..version.len().min(16)].copy_from_slice(&version[..version.len().min(16)]);
        let plate = Plate {
            layout: LAYOUT,
            index: length,
            parity: (count * block) as u64,
            sum: sum(&text),
            maker,
        };
        let text = seal(&text);
        out.write_all(&text).map_err(say)?;
        out.write_all(&head(&plate)).map_err(say)?;
        out.seek(SeekFrom::Start(0)).map_err(say)?;
        out.write_all(&head(&plate)).map_err(say)?;
        out.write_all(&text).map_err(say)?;
        out.sync_all().map_err(say)?;
        fs::rename(&part, target).map_err(say)
    })();
    if result.is_err() {
        let _ = fs::remove_file(&part);
    }
    result?;
    Ok((index.files.len(), bytes, fs::metadata(target).map_or(0, |m| m.len())))
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum State {
    Fine,
    Edited,
    Broken,
    Gone,
}

pub(crate) struct Spare {
    file: std::sync::Mutex<File>,
    start: u64,
    index: Index,
    base: PathBuf,
}

pub(crate) struct Seen {
    pub path: PathBuf,
    pub state: State,
    places: Vec<Option<u64>>,
    bits: HashMap<usize, Vec<(usize, u8)>>,
    first: usize,
}

impl Spare {
    pub fn open(path: &Path) -> Result<Self, String> {
        let bad = |why: &str| format!("{}: {why}", path.display());
        let mut file = File::open(path).map_err(|e| bad(&format!("could not be read: {e}")))?;
        let size = file.metadata().map_err(|e| bad(&e.to_string()))?.len();
        let mut plates = Vec::new();
        for (from, front) in [(0, true), (size.saturating_sub(HEAD as u64), false)] {
            let mut near = vec![0; HEAD];
            file.seek(SeekFrom::Start(from)).map_err(|e| bad(&e.to_string()))?;
            let n = fill(&mut file, &mut near).unwrap_or(0);
            let at = near[..n].windows(MARK.len()).position(|w| w == MARK);
            if let Some(p) = at.and_then(|a| Plate::read(&near[a..n])) {
                plates.push((p, front));
            }
        }
        let Some(&(plate, front)) = plates.first() else {
            return Err(bad("this spare file is too damaged to use"));
        };
        if plate.layout > LAYOUT {
            return Err(bad(&format!(
                "this spare file was made by bitmend {}, and this version is too old to read it\nget a newer one: https://github.com/1five1/bitmend",
                plate.version()
            )));
        }
        let long = sealed(plate.index);
        let whole = 2 * HEAD as u64 + 2 * long + plate.parity;
        if plate.index > 1 << 30 || plate.parity > 1 << 50 {
            return Err(bad("this spare file is too damaged to use"));
        }
        let start = if front { 0 } else { size as i64 - whole as i64 };
        let mut copies = Vec::new();
        for at in [start + HEAD as i64, start + (HEAD as u64 + long + plate.parity) as i64, size as i64 - (HEAD as u64 + long) as i64] {
            let mut copy = vec![0; long as usize];
            if at >= 0 && file.seek(SeekFrom::Start(at as u64)).is_ok() {
                let _ = fill(&mut file, &mut copy);
            }
            copies.push(copy);
        }
        let views: Vec<&[u8]> = copies.iter().map(|c| c.as_slice()).collect();
        let index = unseal(&views, &plate)
            .and_then(|d| Index::read(&d))
            .ok_or_else(|| bad("this spare file is too damaged to use"))?;
        Ok(Spare {
            file: std::sync::Mutex::new(file),
            start: (start + (HEAD as u64 + long) as i64).max(0) as u64,
            index,
            base: path.parent().unwrap_or(Path::new("")).to_path_buf(),
        })
    }

    pub fn inspect(&self) -> Vec<Seen> {
        let mut first = 0;
        let list: Vec<(usize, &Entry)> = self
            .index
            .files
            .iter()
            .map(|f| {
                let at = first;
                first += f.size.div_ceil(self.index.block as u64) as usize;
                (at, f)
            })
            .collect();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let found = std::sync::Mutex::new(Vec::new());
        thread::scope(|s| {
            for _ in 0..threads().min(list.len()) {
                s.spawn(|| {
                    loop {
                        let place = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        let Some(&(first, f)) = list.get(place) else { break };
                        let seen = self.look(first, f);
                        found.lock().unwrap_or_else(|e| e.into_inner()).push((place, seen));
                    }
                });
            }
        });
        let mut found = found.into_inner().unwrap_or_else(|e| e.into_inner());
        found.sort_by_key(|(place, _)| *place);
        found.into_iter().map(|(_, seen)| seen).collect()
    }

    fn look(&self, first: usize, f: &Entry) -> Seen {
        let block = self.index.block;
        let path = self.base.join(&f.path);
        let want = &self.index.data[first..first + f.size.div_ceil(block as u64) as usize];
        let mut places = vec![None; want.len()];
        let gone = |places| Seen {
            path: path.clone(),
            state: State::Gone,
            places,
            bits: HashMap::new(),
            first,
        };
        let Ok(mut file) = File::open(&path) else { return gone(places) };
        let Ok(info) = file.metadata() else { return gone(places) };
        let mut buffer = vec![0; block];
        let mut bits = HashMap::new();
        for (i, (w, place)) in want.iter().zip(&mut places).enumerate() {
            buffer.fill(0);
            let n = fill(&mut file, &mut buffer).unwrap_or(0);
            if n > 0 && sum(&buffer) == w.1 {
                *place = Some((i * block) as u64);
            } else if let Some(bit) = few_bits(&mut buffer, w).filter(|_| n > 0) {
                *place = Some((i * block) as u64);
                bits.insert(i, bit);
            }
            if n < block && i + 1 < want.len() {
                break;
            }
        }
        let same = info.len() == f.size;
        let state = if same && bits.is_empty() && places.iter().all(Option::is_some) {
            State::Fine
        } else if saved(&info) != f.saved {
            State::Edited
        } else {
            State::Broken
        };
        if state != State::Fine && !same && info.len() <= 1 << 30 {
            self.shifted(&path, want, &mut places);
        }
        Seen {
            path,
            state,
            places,
            bits,
            first,
        }
    }

    fn shifted(&self, path: &Path, want: &[(u32, Sum)], places: &mut [Option<u64>]) {
        let block = self.index.block;
        let Ok(mut d) = fs::read(path) else { return };
        let real = d.len();
        d.resize(real + block, 0);
        let mut wanted: HashMap<u32, Vec<usize>> = HashMap::new();
        for (i, w) in want.iter().enumerate().filter(|(i, _)| places[*i].is_none()) {
            wanted.entry(w.0).or_default().push(i);
        }
        let (mut a, mut b) = (0u32, 0u32);
        for &v in &d[..block] {
            a = a.wrapping_add(v as u32);
            b = b.wrapping_add(a);
        }
        let mut tests = 0;
        for at in 0..real {
            if let Some(list) = wanted.get(&((a & 0xffff) | (b << 16))) {
                if list.iter().any(|&i| places[i].is_none()) && tests < 1 << 20 {
                    tests += 1;
                    let strong = sum(&d[at..at + block]);
                    for &i in list {
                        if want[i].1 == strong {
                            places[i] = Some(at as u64);
                        }
                    }
                }
            }
            if at + 1 < real {
                let (out, into) = (d[at] as u32, d[at + block] as u32);
                a = a.wrapping_sub(out).wrapping_add(into);
                b = b.wrapping_sub(out.wrapping_mul(block as u32)).wrapping_add(a);
            }
        }
    }

    fn data(&self, seen: &[Seen], i: usize) -> Option<Vec<u8>> {
        let s = &seen[seen.partition_point(|s| s.first <= i).checked_sub(1)?..];
        let s = s.first()?;
        let at = (*s.places.get(i - s.first)?)?;
        let mut file = File::open(&s.path).ok()?;
        let mut b = vec![0; self.index.block];
        file.seek(SeekFrom::Start(at)).ok()?;
        fill(&mut file, &mut b).ok()?;
        for &(at, mask) in s.bits.get(&(i - s.first)).into_iter().flatten() {
            b[at] ^= mask;
        }
        (sum(&b) == self.index.data[i].1).then_some(b)
    }

    fn parity(&self, i: usize) -> Option<Vec<u8>> {
        let mut b = vec![0; self.index.block];
        {
            let mut file = self.file.lock().unwrap_or_else(|e| e.into_inner());
            file.seek(SeekFrom::Start(self.start + (i * self.index.block) as u64)).ok()?;
            fill(&mut *file, &mut b).ok()?;
        }
        (sum(&b) == self.index.parity[i]).then_some(b)
    }

    fn group(&self, shape: &Shape, g: usize, seen: &[Seen], math: &Field, wide: usize) -> HashMap<usize, Vec<u8>> {
        let mut lost = Vec::new();
        let mut have = Vec::new();
        for row in 0..wide {
            let i = row * shape.groups + g;
            if i >= shape.count {
                break;
            }
            match self.data(seen, shape.first + i) {
                Some(b) => have.push((row, b)),
                None => lost.push(row),
            }
        }
        let mut rows = Vec::new();
        let mut right = Vec::new();
        for k in 0..shape.spares {
            if right.len() == lost.len() {
                break;
            }
            if let Some(line) = self.parity(shape.parity + k * shape.groups + g) {
                rows.push(k);
                right.push(line);
            }
        }
        if right.len() < lost.len() {
            return HashMap::new();
        }
        for (line, &k) in right.iter_mut().zip(&rows) {
            have.iter().for_each(|(row, b)| math.add(line, b, math.weight(k, *row)));
        }
        if math.solve(&rows, &lost, &mut right).is_none() {
            return HashMap::new();
        }
        lost.into_iter()
            .map(|row| shape.first + row * shape.groups + g)
            .zip(right)
            .filter(|(i, b)| sum(b) == self.index.data[*i].1)
            .collect()
    }

    pub fn restore(&self, seen: &[Seen], which: usize, target: &Path) -> Result<(), String> {
        let math = Field::new();
        let (block, wide) = (self.index.block, self.index.wide);
        let shapes = sections(self.index.data.len(), self.index.section, wide, self.index.spares);
        let s = &seen[which];
        let size = self.index.files[which].size;
        let mine = s.first..s.first + s.places.len();
        let missing: Vec<usize> = mine.clone().filter(|i| s.places[i - s.first].is_none()).collect();
        let mut jobs: Vec<(usize, usize)> = missing
            .iter()
            .map(|i| {
                let at = i / self.index.section;
                (at, (i - shapes[at].first) % shapes[at].groups)
            })
            .collect();
        jobs.sort_unstable();
        jobs.dedup();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let made = std::sync::Mutex::new(HashMap::new());
        let failed = std::sync::atomic::AtomicBool::new(false);
        thread::scope(|scope| {
            for _ in 0..threads().min(jobs.len()) {
                scope.spawn(|| {
                    while let Some(&(at, g)) = jobs.get(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)) {
                        if failed.load(std::sync::atomic::Ordering::Relaxed) {
                            return;
                        }
                        let mut found = self.group(&shapes[at], g, seen, &math, wide);
                        found.retain(|i, _| mine.contains(i));
                        if found.is_empty() {
                            failed.store(true, std::sync::atomic::Ordering::Relaxed);
                        }
                        made.lock().unwrap_or_else(|e| e.into_inner()).extend(found);
                    }
                });
            }
        });
        let mut made = made.into_inner().unwrap_or_else(|e| e.into_inner());
        if missing.iter().any(|i| !made.contains_key(i)) {
            return Err("more is broken than the spare file can replace".into());
        }
        let mut part = target.as_os_str().to_owned();
        part.push(format!(".{}.part", turn()));
        let part = PathBuf::from(part);
        let result = (|| {
            let say = |e: std::io::Error| format!("could not save {}: {e}", target.display());
            if let Some(folder) = target.parent().filter(|p| !p.as_os_str().is_empty()) {
                fs::create_dir_all(folder).map_err(say)?;
            }
            let mut out = File::create(&part).map_err(say)?;
            for i in 0..s.places.len() {
                let b = made
                    .remove(&(s.first + i))
                    .or_else(|| self.data(seen, s.first + i))
                    .ok_or("the file changed while it was being repaired")?;
                let n = (size - (i * block) as u64).min(block as u64) as usize;
                out.write_all(&b[..n]).map_err(say)?;
            }
            out.sync_all().map_err(say)?;
            fs::rename(&part, target).map_err(say)
        })();
        if result.is_err() {
            let _ = fs::remove_file(&part);
        }
        result
    }
}
