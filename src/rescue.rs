use crate::disk::{fs, fs::File};
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use crate::mend::{mend_named, Verdict};

const SECTOR: usize = 512;
const WINDOW: usize = 8 << 20;
const HEAD: usize = 4096;
const MOST_PICTURE: u64 = 96 << 20;
const MOST_FILM: u64 = 64 << 30;
const MOST_MEND: u64 = 512 << 20;

pub(crate) struct Card {
    file: File,
    pub size: u64,
}

pub(crate) struct Found {
    pub ending: &'static str,
    pub len: u64,
    pub whole: bool,
}

#[derive(Default)]
pub(crate) struct Tally {
    pub whole: usize,
    pub repaired: usize,
    pub damaged: usize,
}

impl Card {
    pub fn open(path: &Path) -> Result<Self, String> {
        let mut file = File::open(path).map_err(|e| format!("{} could not be read: {e}", path.display()))?;
        let size = file.seek(SeekFrom::End(0)).map_err(|e| format!("{} could not be read: {e}", path.display()))?;
        Ok(Card { file, size })
    }

    fn read(&mut self, at: u64, most: usize) -> Vec<u8> {
        let mut data = vec![0; most.min(self.size.saturating_sub(at) as usize)];
        let mut n = 0;
        while n < data.len() {
            let there = at + n as u64;
            let step = (data.len() - n).min(1 << 20);
            let got = self.file.seek(SeekFrom::Start(there)).and_then(|_| self.file.read(&mut data[n..n + step]));
            match got {
                Ok(0) => break,
                Ok(k) => n += k,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(_) => n += SECTOR.min(data.len() - n),
            }
        }
        data.truncate(n);
        data
    }

    fn jpeg(&mut self, at: u64) -> Option<Found> {
        let mut size = 4 << 20;
        loop {
            let d = self.read(at, size);
            let more = (d.len() as u64) < MOST_PICTURE.min(self.size - at);
            match jpeg_end(&d) {
                End::At(len) => {
                    return Some(Found {
                        ending: "jpg",
                        len: len as u64,
                        whole: true,
                    })
                }
                End::Broken(len) => {
                    return (len > 2048).then_some(Found {
                        ending: "jpg",
                        len: len as u64,
                        whole: false,
                    })
                }
                End::NotOne => return None,
                End::More if more => size *= 2,
                End::More => {
                    return Some(Found {
                        ending: "jpg",
                        len: d.len() as u64,
                        whole: false,
                    })
                }
            }
        }
    }

    fn png(&mut self, at: u64) -> Found {
        let mut p = at + 8;
        loop {
            let h = self.read(p, 8);
            let len = h.get(..4).map(|b| u32::from_be_bytes(b.try_into().unwrap()) as u64);
            let good = h.len() == 8 && h[4..].iter().all(u8::is_ascii_alphabetic);
            let Some(len) = len.filter(|&l| good && p + 12 + l <= self.size && p + 12 + l - at <= MOST_PICTURE) else {
                return Found {
                    ending: "png",
                    len: (p - at).max(SECTOR as u64),
                    whole: false,
                };
            };
            p += 12 + len;
            if &h[4..] == b"IEND" {
                return Found {
                    ending: "png",
                    len: p - at,
                    whole: true,
                };
            }
        }
    }

    fn boxes(&mut self, at: u64, brand: &[u8]) -> Found {
        let ending = match brand {
            b"qt  " => "mov",
            b"heic" | b"heix" | b"mif1" | b"msf1" => "heic",
            b"avif" | b"avis" => "avif",
            b"M4A " => "m4a",
            _ => "mp4",
        };
        let most = if ending == "heic" || ending == "avif" { MOST_PICTURE } else { MOST_FILM };
        let (mut p, mut index, mut media) = (at, false, false);
        loop {
            let h = self.read(p, 16);
            let known = h.len() >= 8 && KNOWN.contains(&&h[4..8]);
            if !known {
                break;
            }
            let short = u32::from_be_bytes(h[..4].try_into().unwrap()) as u64;
            let len = match short {
                1 if h.len() == 16 => u64::from_be_bytes(h[8..].try_into().unwrap()),
                0 => self.size - p,
                n => n,
            };
            if len < 8 || p + len > self.size || p + len - at > most {
                p = self.size.min(at + most.min(p + len.max(8) - at));
                break;
            }
            index |= matches!(&h[4..8], b"moov" | b"meta");
            media |= &h[4..8] == b"mdat";
            p += len;
        }
        Found {
            ending,
            len: p - at,
            whole: index && media,
        }
    }

    fn look(&mut self, at: u64, head: &[u8]) -> Option<Found> {
        if head.starts_with(&[0xff, 0xd8, 0xff]) {
            return self.jpeg(at);
        }
        if head.starts_with(b"\x89PNG\r\n\x1a\n") {
            return Some(self.png(at));
        }
        if head.get(4..8) == Some(b"ftyp") && head[..2] == [0, 0] {
            let brand = head[8..12].to_vec();
            return Some(self.boxes(at, &brand)).filter(|f| f.len > 1024);
        }
        None
    }

    fn copy(&mut self, at: u64, len: u64, to: &Path) -> std::io::Result<()> {
        let mut out = File::create(to)?;
        let mut done = 0;
        while done < len {
            let part = self.read(at + done, WINDOW.min((len - done) as usize));
            if part.is_empty() {
                break;
            }
            out.write_all(&part)?;
            done += part.len() as u64;
        }
        out.sync_all()
    }

    pub fn rescue(&mut self, folder: &Path, mut tell: impl FnMut(&Path, &str, &str)) -> Result<Tally, String> {
        fs::create_dir_all(folder).map_err(|e| format!("{} could not be made: {e}", folder.display()))?;
        let mut tally = Tally::default();
        let mut number = 0;
        self.find(|card, start, found| {
            number += 1;
            card.keep(folder, number, start, found, &mut tally, &mut tell)
        })?;
        Ok(tally)
    }

    pub fn find(&mut self, mut each: impl FnMut(&mut Self, u64, &Found) -> Result<(), String>) -> Result<(), String> {
        let mut at = 0u64;
        while at < self.size {
            let window = self.read(at, WINDOW + HEAD);
            let mut next = at + WINDOW as u64;
            let mut p = 0;
            while p < WINDOW.min(window.len()) {
                let head = &window[p..(p + 16).min(window.len())];
                let start = at + p as u64;
                if head.len() == 16 {
                    if let Some(found) = self.look(start, head) {
                        each(self, start, &found)?;
                        let end = start + found.len.max(1).div_ceil(SECTOR as u64) * SECTOR as u64;
                        if end >= next {
                            next = end;
                            break;
                        }
                        p = (end - at) as usize;
                        continue;
                    }
                }
                p += SECTOR;
            }
            at = next;
        }
        Ok(())
    }

    fn keep(&mut self, folder: &Path, number: usize, at: u64, found: &Found, tally: &mut Tally, tell: &mut impl FnMut(&Path, &str, &str)) -> Result<(), String> {
        let name = |mark: &str| -> PathBuf { folder.join(format!("{number:05}{mark}.{}", found.ending)) };
        let say = |e: std::io::Error| format!("could not save into {}: {e}", folder.display());
        if found.len > MOST_MEND {
            let (path, word) = if found.whole { (name(""), "whole") } else { (name("_damaged"), "damaged") };
            self.copy(at, found.len, &path).map_err(say)?;
            *if found.whole { &mut tally.whole } else { &mut tally.damaged } += 1;
            tell(&path, word, "too large to repair here, saved as it was found");
            return Ok(());
        }
        let data = self.read(at, found.len as usize);
        let result = std::panic::catch_unwind(|| mend_named(&data, found.ending)).ok();
        let (path, bytes, word, note) = match result {
            Some(r) if matches!(r.verdict, Verdict::Proven | Verdict::Likely | Verdict::Rebuilt) && r.output.is_some() => {
                tally.repaired += 1;
                (name("_repaired"), r.output.unwrap_or_default(), "repaired", r.note)
            }
            Some(r) if found.whole && r.verdict != Verdict::Broken => {
                tally.whole += 1;
                (name(""), data, "whole", r.note)
            }
            _ => {
                tally.damaged += 1;
                (name("_damaged"), data, "damaged", "saved as it was found".into())
            }
        };
        fs::write(&path, bytes).map_err(say)?;
        tell(&path, word, &note);
        Ok(())
    }
}

const KNOWN: &[&[u8]] = &[
    b"ftyp", b"moov", b"mdat", b"free", b"skip", b"wide", b"meta", b"moof", b"mfra", b"uuid", b"sidx", b"styp", b"udta", b"pnot", b"PICT", b"junk",
];

enum End {
    At(usize),
    Broken(usize),
    More,
    NotOne,
}

fn jpeg_end(d: &[u8]) -> End {
    let mut p = 2;
    let mut pictured = false;
    loop {
        let Some(&[a, m]) = d.get(p..p + 2).and_then(|b| <&[u8; 2]>::try_from(b).ok()) else { return End::More };
        if a != 0xff {
            return if pictured { End::Broken(p) } else { End::NotOne };
        }
        match m {
            0xff => {
                p += 1;
                continue;
            }
            0xd9 => return End::At(p + 2),
            0xc0..=0xcf | 0xda..=0xfe => {}
            _ => return if pictured { End::Broken(p) } else { End::NotOne },
        }
        let Some(len) = d.get(p + 2..p + 4).map(|b| u16::from_be_bytes([b[0], b[1]]) as usize) else { return End::More };
        if len < 2 {
            return if pictured { End::Broken(p) } else { End::NotOne };
        }
        p += 2 + len;
        if m != 0xda {
            continue;
        }
        pictured = true;
        loop {
            let Some(step) = d.get(p..).and_then(|r| r.iter().position(|&b| b == 0xff)) else { return End::More };
            p += step;
            match d.get(p + 1) {
                None => return End::More,
                Some(0 | 0xd0..=0xd7) => p += 2,
                Some(0xff) => p += 1,
                Some(0xd8) if p % SECTOR == 0 => return End::Broken(p),
                Some(0xd9 | 0xc4 | 0xda | 0xdb | 0xdd | 0xfe) => break,
                Some(_) => p += 2,
            }
        }
    }
}
