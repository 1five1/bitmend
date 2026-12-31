use super::{
    bits::{length, near, slots, Bits, Codes, LENGTHS},
    changes::{learn, Filter},
    window::{Changes, Window},
};
use super::Mistake;
use std::io::{self, Read, Write};

const FARTHEST: u64 = 0x10_0000;
const LETTERS: usize = 298;
const FARS: usize = 48;
const SOUNDS: usize = 257;
static SLOTS: [(u32, u8); FARS] = slots();

#[derive(Default)]
struct Channel {
    k: [i32; 5],
    d: [i32; 4],
    step: i32,
    before: u8,
    count: u32,
    misses: [u32; 11],
}

pub(super) struct Two {
    window: Window,
    table: [u8; 4 * SOUNDS],
    letters: Codes,
    fars: Codes,
    lengths: Codes,
    sounds: [Codes; 4],
    is_sound: bool,
    known: bool,
    channels: usize,
    channel: usize,
    states: [Channel; 4],
    step: i32,
    far: [u64; 4],
    last: (u64, usize),
}

impl Two {
    pub fn new() -> Self {
        Two {
            window: Window::new(),
            table: [0; 4 * SOUNDS],
            letters: Codes::empty(),
            fars: Codes::empty(),
            lengths: Codes::empty(),
            sounds: std::array::from_fn(|_| Codes::empty()),
            is_sound: false,
            known: false,
            channels: 1,
            channel: 0,
            states: Default::default(),
            step: 0,
            far: [0; 4],
            last: (0, 0),
        }
    }

    fn tables<R: Read>(&mut self, bits: &mut Bits<R>) -> io::Result<()> {
        self.known = false;
        self.is_sound = bits.take(1)? == 1;
        if bits.take(1)? == 0 {
            self.table.fill(0);
        }
        let mut count = LETTERS + FARS + LENGTHS;
        if self.is_sound {
            self.channels = bits.take(2)? as usize + 1;
            self.channel %= self.channels;
            count = SOUNDS * self.channels;
        }
        let mut sizes = [0; 19];
        for size in &mut sizes {
            *size = bits.take(4)? as u8;
        }
        let mut codes = Codes::empty();
        codes.set(&sizes);
        let mut at = 0;
        while at < count {
            let code = codes.read(bits)?;
            let (value, count) = match code {
                0..16 => (code as u8 + self.table[at] & 15, 1),
                16 if at == 0 => return Err(Mistake::Data.into()),
                16 => (self.table[at - 1], 3 + bits.take(2)?),
                17 => (0, 3 + bits.take(3)?),
                _ => (0, 11 + bits.take(7)?),
            };
            let end = self.table.len().min(at + count as usize);
            self.table[at..end].fill(value);
            at = end;
        }
        self.table[count..].fill(0);
        if self.is_sound {
            for (codes, sizes) in self.sounds.iter_mut().zip(self.table.chunks_exact(SOUNDS)).take(self.channels) {
                codes.set(sizes);
            }
        } else {
            let (letters, rest) = self.table.split_at(LETTERS);
            let (fars, rest) = rest.split_at(FARS);
            self.letters.set(letters);
            self.fars.set(fars);
            self.lengths.set(&rest[..LENGTHS]);
        }
        self.known = true;
        Ok(())
    }

    pub fn rest(&mut self, out: &mut dyn Write) -> io::Result<()> {
        self.window.rest(out)
    }

    pub fn unpack(&mut self, packed: &mut dyn Read, len: u64, size: u64, out: &mut dyn Write) -> io::Result<()> {
        let mut bits = Bits::new(packed);
        let mut changes = Changes::<Filter>::new();
        self.window.start(FARTHEST, size);
        if !self.known && len > 0 {
            self.tables(&mut bits)?;
        }
        while self.window.has_room() || self.window.make_room(&mut changes, out, |_, _, _| Ok(()))? {
            if self.is_sound {
                let code = self.sounds[self.channel].read(&mut bits)?;
                if code == 256 {
                    self.tables(&mut bits)?;
                } else {
                    let byte = self.sound(code as u8);
                    self.window.put(byte);
                }
                continue;
            }
            let code = self.letters.read(&mut bits)?;
            let (far, len) = match code {
                0..256 => {
                    self.window.put(code as u8);
                    continue;
                }
                256 => self.last,
                257..261 => {
                    let far = self.far[code - 257];
                    let slot = self.lengths.read(&mut bits)?;
                    let len = 2 + length(&mut bits, slot)?;
                    (far, len + usize::from(far > 0x100) + usize::from(far >= 0x2000) + usize::from(far >= 0x4_0000))
                }
                261..269 => (near(&mut bits, code - 261)?, 2),
                269 => {
                    self.tables(&mut bits)?;
                    continue;
                }
                _ => {
                    let len = 3 + length(&mut bits, code - 270)?;
                    let (from, more) = SLOTS[self.fars.read(&mut bits)?];
                    let far = u64::from(from + bits.take(more.into())?);
                    (far, len + usize::from(far >= 0x2000) + usize::from(far >= 0x4_0000))
                }
            };
            if len > 0 {
                self.far.rotate_right(1);
                self.far[0] = far;
                self.last = (far, len);
                self.window.repeat(far, len);
            }
        }
        if len >= bits.place() / 8 + 5 {
            let (codes, end) = if self.is_sound { (&self.sounds[self.channel], 256) } else { (&self.letters, 269) };
            if codes.read(&mut bits).is_ok_and(|code| code == end) {
                let _ = self.tables(&mut bits);
            }
        }
        self.window.finish(changes, out, |_, _, _| Ok(()))
    }

    fn sound(&mut self, code: u8) -> u8 {
        let state = &mut self.states[self.channel];
        state.count = state.count.wrapping_add(1);
        state.d = [state.step, state.step - state.d[0], state.d[1], state.d[2]];
        let k = state.k.iter().zip(state.d.iter().chain([&self.step]));
        let guess = k.fold(8 * i32::from(state.before), |sum, (k, d)| sum + k * d) >> 3;
        let byte = (guess as u8).wrapping_sub(code);
        let miss = i32::from(code as i8) << 3;
        state.misses[0] = state.misses[0].wrapping_add(miss.unsigned_abs());
        let d = state.d.iter().chain([&self.step]);
        for (pair, d) in state.misses[1..].as_chunks_mut::<2>().0.iter_mut().zip(d) {
            pair[0] = pair[0].wrapping_add((miss - d).unsigned_abs());
            pair[1] = pair[1].wrapping_add((miss + d).unsigned_abs());
        }
        self.step = i32::from(byte.wrapping_sub(state.before) as i8);
        (state.step, state.before) = (self.step, byte);
        if state.count % 32 == 0 {
            learn(&state.misses, &mut state.k);
            state.misses = [0; 11];
        }
        self.channel = (self.channel + 1) % self.channels;
        byte
    }
}
