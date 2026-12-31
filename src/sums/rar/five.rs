use super::{
    bits::{length, sizes, sizes_of_sizes, Bits, Codes},
    changes::{apply, Filter},
    window::{Change, Changes, Window},
};
use super::Mistake;
use std::io::{self, Read, Write};

const LETTERS: usize = 306;
const FARS: usize = 80;
const LOWS: usize = 16;
const LENGTHS: usize = 44;

pub(super) struct Five {
    window: Window,
    letters: Codes,
    fars: Codes,
    lows: Codes,
    lengths: Codes,
    known: bool,
    far: [u64; 4],
    len: usize,
}

impl Five {
    pub fn new() -> Self {
        Five {
            window: Window::new(),
            letters: Codes::empty(),
            fars: Codes::empty(),
            lows: Codes::empty(),
            lengths: Codes::empty(),
            known: false,
            far: [0; 4],
            len: 0,
        }
    }

    fn block<R: Read>(&mut self, bits: &mut Bits<R>, fars: usize) -> io::Result<(u64, bool)> {
        bits.align();
        let flags = bits.byte()?;
        let check = bits.byte()?;
        let count = usize::from(flags >> 3 & 3) + 1;
        if count == 4 {
            return Err(Mistake::Data.into());
        }
        let mut len = [0; 4];
        for byte in &mut len[..count] {
            *byte = bits.byte()?;
        }
        if len.iter().fold(0x5a ^ flags, |sum, byte| sum ^ byte) != check {
            return Err(Mistake::Data.into());
        }
        let len = u64::from(u32::from_le_bytes(len));
        let end = bits.place() + (8 * len + u64::from(flags & 7) + 1).saturating_sub(8);
        if flags & 0x80 != 0 {
            let codes = sizes_of_sizes(bits)?;
            let mut table = [0; LETTERS + FARS + LOWS + LENGTHS];
            let table = &mut table[..LETTERS + fars + LOWS + LENGTHS];
            sizes(bits, &codes, table)?;
            let (letters, rest) = table.split_at(LETTERS);
            let (fars, rest) = rest.split_at(fars);
            let (lows, lengths) = rest.split_at(LOWS);
            self.letters.set(letters);
            self.fars.set(fars);
            self.lows.set(lows);
            self.lengths.set(lengths);
            self.known = true;
        }
        if !self.known {
            return Err(Mistake::Data.into());
        }
        Ok((end, flags & 0x40 != 0))
    }

    fn change<R: Read>(&self, bits: &mut Bits<R>) -> io::Result<Change<Filter>> {
        let mut number = || {
            let count = bits.take(2)? + 1;
            (0..count).try_fold(0u32, |sum, n| Ok::<_, io::Error>(sum | bits.take(8)? << (8 * n)))
        };
        let (from, len) = (number()?, number()? as usize);
        let what = match bits.take(3)? {
            0 => Filter::Delta { channels: bits.take(5)? as usize + 1 },
            1 => Filter::Calls { jumps: false, wraps: true },
            2 => Filter::Calls { jumps: true, wraps: true },
            3 => Filter::Arm,
            _ => return Err(Mistake::Data.into()),
        };
        Ok(Change { from: self.window.place() + u64::from(from), len, what })
    }

    pub fn rest(&mut self, out: &mut dyn Write) -> io::Result<()> {
        self.window.rest(out)
    }

    pub fn unpack(&mut self, packed: &mut dyn Read, farthest: u64, version: u8, size: u64, out: &mut dyn Write) -> io::Result<()> {
        let mut bits = Bits::new(packed);
        let mut changes = Changes::new();
        self.window.start(farthest, size);
        let fars = if version == 0 { 64 } else { FARS };
        let (mut end, mut last) = (0, false);
        while self.window.has_room() || self.window.make_room(&mut changes, out, apply)? {
            if bits.place() >= end {
                if last {
                    break;
                }
                (end, last) = self.block(&mut bits, fars)?;
                continue;
            }
            let code = self.letters.read(&mut bits)?;
            match code {
                0..256 => self.window.put(code as u8),
                256 => {
                    let change = self.change(&mut bits)?;
                    self.window.change(&mut changes, change, out, apply)?;
                }
                257 => self.window.repeat(self.far[0], self.len),
                258..262 => {
                    self.far[..=code - 258].rotate_right(1);
                    let slot = self.lengths.read(&mut bits)?;
                    self.len = 2 + length(&mut bits, slot)?;
                    self.window.repeat(self.far[0], self.len);
                }
                _ => {
                    let len = 2 + length(&mut bits, code - 262)?;
                    let slot = self.fars.read(&mut bits)? as u32;
                    let mut far = 1 + u64::from(slot);
                    if slot >= 4 {
                        let more = slot / 2 - 1;
                        far = 1 + (u64::from(2 | slot & 1) << more);
                        if more < 4 {
                            far += u64::from(bits.take_held(more));
                        } else {
                            far += (bits.take_long(more - 4)? << 4) + self.lows.read(&mut bits)? as u64;
                        }
                    }
                    self.len = len + usize::from(far > 0x100) + usize::from(far > 0x2000) + usize::from(far > 0x4_0000);
                    self.far.rotate_right(1);
                    self.far[0] = far;
                    self.window.repeat(far, self.len);
                }
            }
        }
        self.window.finish(changes, out, apply)
    }
}
