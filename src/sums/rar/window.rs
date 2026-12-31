use super::Mistake;
use std::{
    collections::VecDeque,
    io::{self, Write},
};

const FIRST: usize = 1 << 17;
const SLACK: usize = 1 << 13;
const STEP: u64 = 1 << 18;
const LONGEST: usize = 1 << 22;
const WAITING: usize = 8192;

pub(super) struct Change<F> {
    pub from: u64,
    pub len: usize,
    pub what: F,
}

pub(super) struct Changes<F>(VecDeque<Change<F>>);

impl<F> Changes<F> {
    pub fn new() -> Self {
        Changes(VecDeque::new())
    }

    pub fn forget(&mut self) {
        self.0.clear();
    }
}

pub(super) struct Window {
    bytes: Vec<u8>,
    ring: usize,
    at: usize,
    limit: usize,
    lapped: bool,
    farthest: u64,
    base: u64,
    given: u64,
    start: u64,
    size: u64,
    waiting: u64,
}

impl Window {
    pub fn new() -> Self {
        Window { bytes: vec![0; FIRST + SLACK], ring: FIRST, at: 0, limit: 0, lapped: false, farthest: 0, base: 0, given: 0, start: 0, size: 0, waiting: u64::MAX }
    }

    fn wanted(&self) -> usize {
        usize::try_from(self.farthest).unwrap_or(usize::MAX / 2).max(LONGEST) + 2 * SLACK
    }

    fn grow(&mut self) -> io::Result<()> {
        let ring = self.wanted().min(2 * self.ring);
        let more = ring + SLACK - self.bytes.len();
        self.bytes.try_reserve_exact(more).map_err(|_| io::Error::from(io::ErrorKind::OutOfMemory))?;
        self.bytes.resize(ring + SLACK, 0);
        self.ring = ring;
        Ok(())
    }

    fn set_limit(&mut self) {
        let kept = if self.lapped || self.ring == self.wanted() { self.given + (self.ring - SLACK) as u64 } else { u64::MAX };
        let end = (self.place() + STEP).min(self.base + self.ring as u64).min(kept);
        self.limit = end.min(self.start.saturating_add(self.size)).saturating_sub(self.base) as usize;
    }

    pub fn start(&mut self, farthest: u64, size: u64) {
        self.waiting = u64::MAX;
        (self.farthest, self.size) = (farthest, size);
        (self.given, self.start) = (self.place(), self.place());
        if self.lapped && self.wanted() > self.ring {
            self.bytes.truncate(self.ring);
            self.bytes.rotate_left(self.at);
            self.bytes.resize(self.ring + SLACK, 0);
            self.base = self.place() - self.ring as u64;
            (self.at, self.lapped) = (self.ring, false);
        }
        self.set_limit();
    }

    #[inline(always)]
    pub fn place(&self) -> u64 {
        self.base + self.at as u64
    }

    pub fn is_whole(&self) -> bool {
        self.place() - self.start >= self.size
    }

    #[inline(always)]
    pub fn has_room(&self) -> bool {
        self.at < self.limit
    }

    pub fn make_room<F>(&mut self, changes: &mut Changes<F>, out: &mut dyn Write, apply: impl FnMut(&F, &mut Vec<u8>, u64) -> io::Result<()>) -> io::Result<bool> {
        if self.is_whole() {
            return Ok(false);
        }
        self.hand_on(changes, out, apply)?;
        if self.at >= self.ring {
            if !self.lapped && self.ring < self.wanted() {
                self.grow()?;
            } else {
                self.bytes.copy_within(self.ring..self.at, 0);
                self.at -= self.ring;
                self.base += self.ring as u64;
                self.lapped = true;
            }
        }
        self.set_limit();
        if self.has_room() {
            return Ok(true);
        }
        Err(Mistake::Data.into())
    }

    pub fn change<F>(&mut self, changes: &mut Changes<F>, change: Change<F>, out: &mut dyn Write, apply: impl FnMut(&F, &mut Vec<u8>, u64) -> io::Result<()>) -> io::Result<()> {
        if change.len == 0 {
            return Ok(());
        }
        if changes.0.len() >= WAITING {
            self.hand_on(changes, out, apply)?;
        }
        if change.len > LONGEST || changes.0.len() >= WAITING {
            return Err(Mistake::Data.into());
        }
        self.waiting = self.waiting.min(change.from);
        changes.0.push_back(change);
        Ok(())
    }

    #[inline(always)]
    pub fn put(&mut self, byte: u8) {
        self.bytes[self.at] = byte;
        self.at += 1;
    }

    #[inline(always)]
    pub fn repeat(&mut self, far: u64, len: usize) {
        let to = self.at;
        if far < 16 || far > self.farthest.min(to as u64) {
            return self.repeat_slowly(far, len);
        }
        let from = to - far as usize;
        for n in (0..len).step_by(16) {
            let sixteen: [u8; 16] = *self.bytes[from + n..].first_chunk().unwrap();
            *self.bytes[to + n..].first_chunk_mut().unwrap() = sixteen;
        }
        self.at += len;
    }

    #[inline(never)]
    fn repeat_slowly(&mut self, far: u64, mut len: usize) {
        if far == 0 || far > self.farthest || far > self.at as u64 && !self.lapped {
            self.bytes[self.at..self.at + len].fill(0);
            self.at += len;
            return;
        }
        let far = far as usize;
        if far > self.at {
            let from = self.at + self.ring - far;
            let first = len.min(self.ring - from);
            self.bytes.copy_within(from..from + first, self.at);
            self.at += first;
            len -= first;
        }
        while len > 0 {
            let from = self.at - far;
            let part = len.min(far);
            self.bytes.copy_within(from..from + part, self.at);
            self.at += part;
            len -= part;
        }
    }

    fn index(&self, place: u64) -> (usize, usize) {
        if place >= self.base {
            ((place - self.base) as usize, self.at)
        } else {
            ((place + self.ring as u64 - self.base) as usize, self.ring)
        }
    }

    fn give(&mut self, to: u64, out: &mut dyn Write) -> io::Result<()> {
        while self.given < to {
            let (at, end) = self.index(self.given);
            let end = end.min(at + (to - self.given) as usize);
            out.write_all(&self.bytes[at..end])?;
            self.given += (end - at) as u64;
        }
        Ok(())
    }

    fn hand_on<F>(&mut self, changes: &mut Changes<F>, out: &mut dyn Write, mut apply: impl FnMut(&F, &mut Vec<u8>, u64) -> io::Result<()>) -> io::Result<()> {
        let end = self.place().min(self.start.saturating_add(self.size));
        while let Some(change) = changes.0.front() {
            let (from, len) = (change.from, change.len);
            if from < self.given {
                changes.0.pop_front();
                continue;
            }
            if from >= end {
                break;
            }
            self.give(from, out)?;
            self.waiting = from;
            if self.place() - from < len as u64 {
                return Ok(());
            }
            let mut block = Vec::with_capacity(len);
            while block.len() < len {
                let (at, end) = self.index(from + block.len() as u64);
                block.extend_from_slice(&self.bytes[at..end.min(at + len - block.len())]);
            }
            while let Some(next) = changes.0.front().filter(|next| next.from == from && next.len == len) {
                apply(&next.what, &mut block, from - self.start)?;
                changes.0.pop_front();
            }
            block.truncate(usize::try_from(end - from).unwrap_or(usize::MAX));
            out.write_all(&block)?;
            self.given = from + block.len() as u64;
        }
        self.waiting = changes.0.front().map_or(u64::MAX, |c| c.from);
        self.give(end, out)
    }

    pub fn rest(&mut self, out: &mut dyn Write) -> io::Result<()> {
        self.give(self.place().min(self.start.saturating_add(self.size)).min(self.waiting), out)
    }

    pub fn finish<F>(&mut self, mut changes: Changes<F>, out: &mut dyn Write, apply: impl FnMut(&F, &mut Vec<u8>, u64) -> io::Result<()>) -> io::Result<()> {
        self.hand_on(&mut changes, out, apply)?;
        if self.size != u64::MAX && self.given - self.start < self.size {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        Ok(())
    }
}
