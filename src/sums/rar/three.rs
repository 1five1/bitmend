use super::{
    bits::{length, near, sizes, sizes_of_sizes, slots, Bits, Codes, LENGTHS},
    changes::{apply, Filter},
    window::{Change, Changes, Window},
};
use super::{
    ppmd::{Coder, Letter, Model},
    Mistake,
};
use std::io::{self, Read, Write};

const FARTHEST: u64 = 0x40_0000;
const LETTERS: usize = 299;
const FARS: usize = 60;
const LOWS: usize = 17;
const MOST_PROGRAMS: usize = 8192;
const LONGEST_PROGRAM: u32 = 0x1_0000;
const TOP: u32 = 1 << 24;
const BOTTOM: u32 = 1 << 15;
static SLOTS: [(u32, u8); FARS] = slots();

struct Carried<'a, R> {
    bits: &'a mut Bits<R>,
    range: u32,
    code: u32,
    low: u32,
}

impl<R: Read> Coder for Carried<'_, R> {
    #[inline(always)]
    fn part(&mut self, all: u32) -> u32 {
        self.range /= all;
        self.code.wrapping_sub(self.low) / self.range.max(1)
    }

    #[inline(always)]
    fn take(&mut self, start: u32, size: u32) {
        self.low = self.low.wrapping_add(start.wrapping_mul(self.range));
        self.range = self.range.wrapping_mul(size);
    }

    #[inline(always)]
    fn more(&mut self) -> io::Result<()> {
        loop {
            if self.low ^ self.low.wrapping_add(self.range) >= TOP {
                if self.range >= BOTTOM {
                    return Ok(());
                }
                self.range = self.low.wrapping_neg() & (BOTTOM - 1);
            }
            self.code = self.code << 8 | self.bits.take(8)?;
            self.range <<= 8;
            self.low <<= 8;
        }
    }

    #[inline(always)]
    fn is_likely(&mut self, chance: u32) -> io::Result<bool> {
        let bound = (self.range >> 14) * chance;
        if self.code.wrapping_sub(self.low) >= bound {
            self.low = self.low.wrapping_add(bound);
            self.range = (self.range & !0x3fff).wrapping_sub(bound);
            return Ok(false);
        }
        self.range = bound;
        self.more()?;
        Ok(true)
    }
}

#[derive(Clone, Copy)]
enum Program {
    Calls { jumps: bool },
    Itanium,
    Delta,
    Colours,
    Sound,
}

fn program(code: &[u8]) -> io::Result<Program> {
    match (code.len(), crate::png::crc32(code)) {
        (53, 0xad57_6887) => Ok(Program::Calls { jumps: false }),
        (57, 0x3cd7_e57e) => Ok(Program::Calls { jumps: true }),
        (120, 0x3769_893f) => Ok(Program::Itanium),
        (29, 0x0e06_077d) => Ok(Program::Delta),
        (149, 0x1c2c_5dc8) => Ok(Program::Colours),
        (216, 0xbc85_e701) => Ok(Program::Sound),
        _ => Err(io::ErrorKind::Unsupported.into()),
    }
}

pub(super) struct Three {
    window: Window,
    table: [u8; LETTERS + FARS + LOWS + LENGTHS],
    letters: Codes,
    fars: Codes,
    lows: Codes,
    lengths: Codes,
    known: bool,
    far: [u64; 4],
    last: (u64, usize),
    low: u32,
    low_again: u32,
    model: Option<Model>,
    escape: u8,
    guesses: bool,
    programs: Vec<(Program, u32)>,
    last_program: usize,
}

impl Three {
    pub fn new() -> Self {
        Three {
            window: Window::new(),
            table: [0; LETTERS + FARS + LOWS + LENGTHS],
            letters: Codes::empty(),
            fars: Codes::empty(),
            lows: Codes::empty(),
            lengths: Codes::empty(),
            known: false,
            far: [0; 4],
            last: (0, 0),
            low: 0,
            low_again: 0,
            model: None,
            escape: 2,
            guesses: false,
            programs: Vec::new(),
            last_program: 0,
        }
    }

    fn tables<R: Read>(&mut self, bits: &mut Bits<R>) -> io::Result<()> {
        self.known = false;
        bits.align();
        self.guesses = bits.take(1)? == 1;
        if self.guesses {
            return Ok(());
        }
        (self.low, self.low_again) = (0, 0);
        if bits.take(1)? == 0 {
            self.table.fill(0);
        }
        let codes = sizes_of_sizes(bits)?;
        sizes(bits, &codes, &mut self.table)?;
        let (letters, rest) = self.table.split_at(LETTERS);
        let (fars, rest) = rest.split_at(FARS);
        let (lows, lengths) = rest.split_at(LOWS);
        self.letters.set(letters);
        self.fars.set(fars);
        self.lows.set(lows);
        self.lengths.set(lengths);
        self.known = true;
        Ok(())
    }

    pub fn rest(&mut self, out: &mut dyn Write) -> io::Result<()> {
        self.window.rest(out)
    }

    pub fn unpack(&mut self, packed: &mut dyn Read, len: u64, size: u64, out: &mut dyn Write) -> io::Result<()> {
        let mut bits = Bits::new(packed);
        let mut changes = Changes::new();
        self.window.start(FARTHEST, size);
        if !self.known && len > 0 {
            self.tables(&mut bits)?;
        }
        let mut more = size > 0;
        while more {
            more = if self.guesses { self.by_guess(&mut bits, &mut changes, out)? } else { self.by_code(&mut bits, &mut changes, out)? };
        }
        if len > 0 && self.window.is_whole() && self.pass_end(&mut bits).is_err() {
            self.known = false;
        }
        self.window.finish(changes, out, apply)
    }

    fn pass_end<R: Read>(&mut self, bits: &mut Bits<R>) -> io::Result<()> {
        while self.known && !self.guesses {
            if self.letters.read(bits)? != 256 {
                return Err(Mistake::Data.into());
            }
            if !self.end_of_block(bits)? {
                return Ok(());
            }
        }
        Ok(())
    }

    fn end_of_block<R: Read>(&mut self, bits: &mut Bits<R>) -> io::Result<bool> {
        if bits.take(1)? == 1 {
            self.tables(bits)?;
            return Ok(true);
        }
        self.known = bits.take(1)? == 0;
        Ok(false)
    }

    fn by_code<R: Read>(&mut self, bits: &mut Bits<R>, changes: &mut Changes<Filter>, out: &mut dyn Write) -> io::Result<bool> {
        while self.window.has_room() || self.window.make_room(changes, out, apply)? {
            let code = self.letters.read(bits)?;
            let (far, len) = match code {
                0..256 => {
                    self.window.put(code as u8);
                    continue;
                }
                256 => return self.end_of_block(bits),
                257 => {
                    let first = bits.take(8)?;
                    self.program(first, &mut || Ok(bits.take(8)? as u8), changes, out)?;
                    continue;
                }
                258 => self.last,
                259..263 => {
                    self.far[..=code - 259].rotate_right(1);
                    let slot = self.lengths.read(bits)?;
                    (self.far[0], 2 + length(bits, slot)?)
                }
                263..271 => {
                    self.far.rotate_right(1);
                    self.far[0] = near(bits, code - 263)?;
                    (self.far[0], 2)
                }
                _ => {
                    let len = 3 + length(bits, code - 271)?;
                    let slot = self.fars.read(bits)?;
                    let (from, more) = SLOTS[slot];
                    let mut far = from;
                    if slot < 10 {
                        far += bits.take(more.into())?;
                    } else {
                        far += bits.take(u32::from(more) - 4)? << 4;
                        if self.low_again > 0 {
                            self.low_again -= 1;
                        } else {
                            match self.lows.read(bits)? {
                                16 => self.low_again = 15,
                                low => self.low = low as u32,
                            }
                        }
                        far += self.low;
                    }
                    let far = u64::from(far);
                    self.far.rotate_right(1);
                    self.far[0] = far;
                    (far, len + usize::from(far >= 0x2000) + usize::from(far >= 0x4_0000))
                }
            };
            self.last = (far, len);
            self.window.repeat(far, len);
        }
        Ok(false)
    }

    fn by_guess<R: Read>(&mut self, bits: &mut Bits<R>, changes: &mut Changes<Filter>, out: &mut dyn Write) -> io::Result<bool> {
        let flags = bits.take(7)?;
        let size = if flags & 0x20 != 0 { bits.take(8)? + 1 << 20 } else { 0 };
        if flags & 0x40 != 0 {
            self.escape = bits.take(8)? as u8;
        }
        let code = (0..4).try_fold(0, |code, _| Ok::<_, io::Error>(code << 8 | bits.take(8)?))?;
        let mut model = if size > 0 {
            let order = match (flags & 0x1f) + 1 {
                1 => return Err(Mistake::Data.into()),
                order @ 2..=16 => order,
                order => 16 + (order - 16) * 3,
            };
            match self.model.take() {
                Some(model) => model.anew(order, size),
                None => Model::new(order, size),
            }
        } else {
            self.model.take().ok_or(Mistake::Data)?
        };
        let mut coder = Carried { bits, range: u32::MAX, code, low: 0 };
        let mut letter = || match model.letter(&mut coder)? {
            Letter::Is(letter) => Ok(letter),
            _ => Err(io::Error::from(Mistake::Data)),
        };
        let mut again = false;
        loop {
            if !self.window.has_room() && !self.window.make_room(changes, out, apply)? {
                again = letter().is_ok_and(|byte| byte == self.escape) && letter().is_ok_and(|byte| byte == 0);
                break;
            }
            let byte = letter()?;
            if byte != self.escape {
                self.window.put(byte);
                continue;
            }
            match letter()? {
                0 => {
                    again = true;
                    break;
                }
                2 => break,
                3 => {
                    let first = letter()?.into();
                    self.program(first, &mut letter, changes, out)?;
                }
                4 => {
                    let far = (0..3).try_fold(0, |far, _| Ok::<_, io::Error>(far << 8 | u64::from(letter()?)))? + 2;
                    let len = usize::from(letter()?) + 32;
                    self.window.repeat(far, len);
                }
                5 => {
                    let len = usize::from(letter()?) + 4;
                    self.window.repeat(1, len);
                }
                _ => self.window.put(byte),
            }
        }
        self.model = Some(model);
        if again {
            match self.tables(bits) {
                Err(error) if !self.window.is_whole() => return Err(error),
                tables => again = tables.is_ok(),
            }
        }
        Ok(again)
    }

    fn program(&mut self, first: u32, byte: &mut dyn FnMut() -> io::Result<u8>, changes: &mut Changes<Filter>, out: &mut dyn Write) -> io::Result<()> {
        let count = match first & 7 {
            6 => u32::from(byte()?) + 7,
            7 => u32::from(byte()?) << 8 | u32::from(byte()?),
            few => few + 1,
        };
        let told = (0..count).map(|_| byte()).collect::<io::Result<Vec<u8>>>()?;
        let mut told = Bits::new(&told[..]);
        let number = |told: &mut Bits<_>| match told.take(2)? {
            0 => told.take(4),
            1 => match told.take(8)? {
                high @ 16.. => Ok(high),
                high => Ok(0xffff_ff00 | high << 4 | told.take(4)?),
            },
            2 => told.take(16),
            _ => Ok(told.take(16)? << 16 | told.take(16)?),
        };
        if first & 0x80 != 0 {
            self.last_program = number(&mut told)? as usize;
            if self.last_program == 0 {
                self.programs.clear();
                changes.forget();
            } else {
                self.last_program -= 1;
            }
        }
        let known = self.programs.get(self.last_program).copied();
        let from = u64::from(number(&mut told)?) + if first & 0x40 != 0 { 258 } else { 0 };
        let len = if first & 0x20 != 0 { number(&mut told)? } else { known.map_or(0, |(_, len)| len) };
        let mut numbers = [0; 7];
        if first & 0x10 != 0 {
            let mask = told.take(7)?;
            for (n, value) in numbers.iter_mut().enumerate() {
                if mask >> n & 1 == 1 {
                    *value = number(&mut told)?;
                }
            }
        }
        let what = match known {
            Some((what, _)) => {
                self.programs[self.last_program].1 = len;
                what
            }
            None if self.last_program > self.programs.len() || self.programs.len() >= MOST_PROGRAMS => return Err(Mistake::Data.into()),
            None => {
                let size = number(&mut told)?;
                if size > LONGEST_PROGRAM {
                    return Err(Mistake::Data.into());
                }
                let code = (0..size).map(|_| told.byte()).collect::<io::Result<Vec<u8>>>()?;
                let what = program(&code)?;
                self.programs.push((what, len));
                what
            }
        };
        let what = match what {
            Program::Calls { jumps } => Filter::Calls { jumps, wraps: false },
            Program::Itanium => Filter::Itanium,
            Program::Delta => Filter::Delta { channels: numbers[0] as usize },
            Program::Colours => Filter::Colours { width: numbers[0].wrapping_sub(3) as usize, red: numbers[1] as usize },
            Program::Sound => Filter::Sound { channels: numbers[0] as usize },
        };
        let change = Change { from: self.window.place() + from, len: len as usize, what };
        self.window.change(changes, change, out, apply)
    }
}
