use crate::png::crc_update;
use crate::png::inflate::{dynamic_tables, Bits, Huff, DBASE, DEXT, LBASE, LEXT};
use crate::sums::deflate::{fixed, position};
use std::fs::File;
use std::io::{Read, Result, Seek, SeekFrom, Write};

const PART: usize = 1 << 20;
const PAST: usize = 32 << 10;

#[derive(Clone, Copy, Default)]
pub(super) struct Mark {
    pub size: u64,
    pub crc: u32,
}

pub(super) struct Flowed {
    pub used: u64,
    pub whole: Mark,
    pub done: bool,
    pub ran_out: bool,
}

struct Tap<'a> {
    file: &'a mut File,
    next: u64,
    end: u64,
    base: u64,
    buf: Vec<u8>,
    bit: usize,
}

impl Tap<'_> {
    fn fill(&mut self) -> Result<()> {
        let done = self.bit / 8;
        if self.next >= self.end || self.buf.len() - done > PART / 2 {
            return Ok(());
        }
        self.buf.drain(..done);
        self.base += done as u64;
        self.bit %= 8;
        let old = self.buf.len();
        let n = ((self.end - self.next) as usize).min(PART);
        self.buf.resize(old + n, 0);
        self.file.seek(SeekFrom::Start(self.next))?;
        self.file.read_exact(&mut self.buf[old..])?;
        self.next += n as u64;
        Ok(())
    }

    fn last(&self) -> bool {
        self.next >= self.end
    }
}

struct Sink<'a> {
    out: Option<&'a mut File>,
    held: Vec<u8>,
    summed: usize,
    total: u64,
    crc: u32,
}

impl Sink<'_> {
    fn mark(&mut self) -> Mark {
        self.crc = crc_update(self.crc, &self.held[self.summed..]);
        self.total += (self.held.len() - self.summed) as u64;
        self.summed = self.held.len();
        Mark { size: self.total, crc: !self.crc }
    }

    fn flush(&mut self, all: bool) -> Result<()> {
        self.mark();
        let n = if all { self.held.len() } else { self.held.len().saturating_sub(PAST) };
        if let Some(out) = &mut self.out {
            out.write_all(&self.held[..n])?;
        }
        self.held.drain(..n);
        self.summed = self.held.len();
        Ok(())
    }
}

pub(super) fn copy(file: &mut File, start: u64, len: u64, mut out: Option<&mut File>, fixes: &[(u64, u8)]) -> Result<u32> {
    let mut buf = vec![0; PART];
    let (mut at, end, mut crc) = (start, start + len, !0);
    while at < end {
        let n = ((end - at) as usize).min(PART);
        file.seek(SeekFrom::Start(at))?;
        file.read_exact(&mut buf[..n])?;
        for &(p, v) in fixes.iter().filter(|f| (at..at + n as u64).contains(&f.0)) {
            buf[(p - at) as usize] = v;
        }
        crc = crc_update(crc, &buf[..n]);
        if let Some(out) = &mut out {
            out.write_all(&buf[..n])?;
        }
        at += n as u64;
    }
    Ok(!crc)
}

pub(super) fn inflate(file: &mut File, start: u64, end: u64, out: Option<&mut File>) -> Result<Flowed> {
    let mut tap = Tap { file, next: start, end, base: start, buf: Vec::new(), bit: 0 };
    let mut sink = Sink { out, held: Vec::new(), summed: 0, total: 0, crc: !0 };
    let mut codes: Option<(Huff, Huff)> = None;
    let mut last = false;
    let mut left = 0usize;
    let (mut done, mut ran_out) = (false, false);
    'all: loop {
        if sink.held.len() > PART {
            sink.flush(false)?;
        }
        tap.fill()?;
        if left > 0 {
            let at = tap.bit / 8;
            let n = left.min(tap.buf.len() - at);
            sink.held.extend_from_slice(&tap.buf[at..at + n]);
            tap.bit += n * 8;
            left -= n;
            if left > 0 && tap.last() && tap.bit / 8 == tap.buf.len() {
                ran_out = true;
                break;
            }
            continue;
        }
        let mut br = Bits::new(&tap.buf, tap.bit / 8);
        br.bits((tap.bit % 8) as u32);
        let Some(pair) = &codes else {
            if last {
                done = true;
                break;
            }
            last = br.bits(1) == 1;
            match br.bits(2) {
                0 => {
                    let at = position(&br).div_ceil(8);
                    let Some(&[a, b, c, d]) = tap.buf.get(at..).and_then(|s| s.first_chunk::<4>()) else {
                        ran_out = true;
                        break;
                    };
                    let n = u16::from_le_bytes([a, b]);
                    if n != !u16::from_le_bytes([c, d]) {
                        break;
                    }
                    left = n as usize;
                    tap.bit = (at + 4) * 8;
                }
                1 => {
                    codes = fixed();
                    tap.bit = position(&br);
                }
                2 => {
                    let tables = dynamic_tables(&mut br);
                    if br.overrun() {
                        ran_out = true;
                        break;
                    }
                    let Ok(tables) = tables else { break };
                    codes = Some(tables);
                    tap.bit = position(&br);
                }
                _ => {
                    ran_out = br.overrun();
                    break;
                }
            }
            continue;
        };
        let stop = if tap.last() { usize::MAX } else { (tap.buf.len() - 64) * 8 };
        let near = tap.buf.len().saturating_sub(16) * 8;
        let mut finished = false;
        while sink.held.len() <= PART + PAST {
            let pos = position(&br);
            if pos >= stop {
                break;
            }
            let Ok(symbol) = pair.0.decode(&mut br) else {
                ran_out = br.overrun();
                break 'all;
            };
            if pos >= near && br.overrun() {
                ran_out = true;
                break 'all;
            }
            match symbol as usize {
                s @ 0..=255 => sink.held.push(s as u8),
                256 => {
                    finished = true;
                    break;
                }
                s @ 257..=285 => {
                    let len = LBASE[s - 257] as usize + br.bits(LEXT[s - 257] as u32) as usize;
                    let Some(j) = pair.1.decode(&mut br).ok().map(usize::from).filter(|&j| j < DBASE.len()) else {
                        ran_out = br.overrun();
                        break 'all;
                    };
                    let far = DBASE[j] as usize + br.bits(DEXT[j] as u32) as usize;
                    if br.overrun() {
                        ran_out = true;
                        break 'all;
                    }
                    let Some(from) = sink.held.len().checked_sub(far) else { break 'all };
                    let end = sink.held.len() + len;
                    while sink.held.len() < end {
                        let n = (end - sink.held.len()).min(sink.held.len() - from);
                        sink.held.extend_from_within(from..from + n);
                    }
                }
                _ => break 'all,
            }
        }
        tap.bit = position(&br);
        if finished {
            codes = None;
        }
    }
    let used = tap.base + (tap.bit as u64).div_ceil(8) - start;
    sink.flush(true)?;
    let whole = Mark { size: sink.total, crc: !sink.crc };
    Ok(Flowed { used, whole, done, ran_out })
}
