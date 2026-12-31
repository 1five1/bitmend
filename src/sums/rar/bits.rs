use super::{feed::Feed, Mistake};
use std::io::{self, Read};

const QUICK: u32 = 10;
const WIDEST: u32 = 15;
const PADDING: u32 = 256;

pub(super) struct Bits<R> {
    from: Feed<R>,
    hold: u64,
    held: u32,
    taken: u64,
    padded: u32,
}

impl<R: Read> Bits<R> {
    pub fn new(inner: R) -> Self {
        Bits { from: Feed::new(inner), hold: 0, held: 0, taken: 0, padded: 0 }
    }

    #[inline(always)]
    pub fn fill(&mut self) -> io::Result<()> {
        if self.held < 48 {
            let Some(eight) = self.from.eight() else {
                return self.fill_slowly();
            };
            self.hold |= u64::from_be_bytes(eight) >> self.held;
            let more = (63 - self.held) / 8;
            self.from.pass(more as usize);
            self.held += 8 * more;
        }
        Ok(())
    }

    #[cold]
    #[inline(never)]
    fn fill_slowly(&mut self) -> io::Result<()> {
        self.hold &= !(u64::MAX >> self.held);
        while self.held <= 56 {
            let byte = match self.from.next_byte()? {
                Some(byte) => byte,
                None if self.padded < PADDING => {
                    self.padded += 8;
                    0
                }
                None => return Err(io::ErrorKind::UnexpectedEof.into()),
            };
            self.hold |= u64::from(byte) << (56 - self.held);
            self.held += 8;
        }
        Ok(())
    }

    #[inline(always)]
    pub fn skip(&mut self, count: u32) {
        self.hold <<= count;
        self.held -= count;
        self.taken += u64::from(count);
    }

    #[inline(always)]
    pub fn peek16(&self) -> u32 {
        (self.hold >> 48) as u32
    }

    #[inline(always)]
    pub fn take_held(&mut self, count: u32) -> u32 {
        let bits = (self.hold >> 1 >> (63 - count)) as u32;
        self.skip(count);
        bits
    }

    #[inline(always)]
    pub fn take(&mut self, count: u32) -> io::Result<u32> {
        self.fill()?;
        Ok(self.take_held(count))
    }

    pub fn take_long(&mut self, count: u32) -> io::Result<u64> {
        let high = if count > 24 { u64::from(self.take(count - 24)?) << 24 } else { 0 };
        Ok(high | u64::from(self.take(count.min(24))?))
    }

    pub fn align(&mut self) {
        self.skip(self.held % 8);
    }

    pub fn place(&self) -> u64 {
        self.taken
    }

    pub fn byte(&mut self) -> io::Result<u8> {
        Ok(self.take(8)? as u8)
    }
}

pub(super) struct Codes {
    quick: Box<[u16; 1 << QUICK]>,
    ends: [u32; WIDEST as usize + 1],
    starts: [u32; WIDEST as usize + 1],
    order: Vec<u16>,
}

impl Codes {
    pub fn empty() -> Self {
        Codes { quick: vec![0; 1 << QUICK].try_into().unwrap(), ends: [0; WIDEST as usize + 1], starts: [0; WIDEST as usize + 1], order: Vec::new() }
    }

    pub fn set(&mut self, sizes: &[u8]) {
        let mut counts = [0u32; WIDEST as usize + 1];
        sizes.iter().filter(|size| **size > 0).for_each(|size| counts[usize::from(*size)] += 1);
        let (mut code, mut place) = (0u32, 0u32);
        let mut next = [(0, 0); WIDEST as usize + 1];
        for size in 1..=WIDEST as usize {
            next[size] = (code, place);
            self.starts[size] = place.wrapping_sub(code);
            code += counts[size];
            place += counts[size];
            self.ends[size] = code << (16 - size);
            code <<= 1;
        }
        self.quick.fill(0);
        self.order.clear();
        self.order.resize(place as usize, 0);
        for (letter, size) in sizes.iter().enumerate().filter(|(_, size)| **size > 0) {
            let (code, place) = &mut next[usize::from(*size)];
            self.order[*place as usize] = letter as u16;
            if u32::from(*size) <= QUICK {
                let shift = QUICK - u32::from(*size);
                if let Some(slots) = self.quick.get_mut((*code << shift) as usize..(*code + 1 << shift) as usize) {
                    slots.fill((letter as u16) << 4 | u16::from(*size));
                }
            }
            *code += 1;
            *place += 1;
        }
    }

    #[inline(always)]
    pub fn read<R: Read>(&self, bits: &mut Bits<R>) -> io::Result<usize> {
        bits.fill()?;
        let shown = bits.peek16();
        let entry = self.quick[(shown >> (16 - QUICK)) as usize];
        if entry != 0 {
            bits.skip(u32::from(entry & 15));
            return Ok(usize::from(entry >> 4));
        }
        self.read_long(bits, shown)
    }

    #[inline(never)]
    fn read_long<R: Read>(&self, bits: &mut Bits<R>, shown: u32) -> io::Result<usize> {
        let size = (1..=WIDEST).find(|size| shown < self.ends[*size as usize]).ok_or(Mistake::Data)?;
        let at = (shown >> (16 - size)).wrapping_add(self.starts[size as usize]);
        bits.skip(size);
        self.order.get(at as usize).map(|letter| usize::from(*letter)).ok_or_else(|| Mistake::Data.into())
    }
}

pub(super) fn sizes_of_sizes<R: Read>(bits: &mut Bits<R>) -> io::Result<Codes> {
    let mut sizes = [0; 20];
    let mut at = 0;
    while at < 20 {
        let size = bits.take(4)? as u8;
        if size == 15 {
            let zeros = bits.take(4)? as usize;
            if zeros > 0 {
                at += zeros + 2;
                continue;
            }
        }
        sizes[at] = size;
        at += 1;
    }
    let mut codes = Codes::empty();
    codes.set(&sizes);
    Ok(codes)
}

pub(super) fn sizes<R: Read>(bits: &mut Bits<R>, codes: &Codes, table: &mut [u8]) -> io::Result<()> {
    let mut at = 0;
    while at < table.len() {
        let code = codes.read(bits)?;
        let (value, count) = match code {
            0..16 => (code as u8 + table[at] & 15, 1),
            16 | 17 if at == 0 => return Err(Mistake::Data.into()),
            16 => (table[at - 1], 3 + bits.take(3)?),
            17 => (table[at - 1], 11 + bits.take(7)?),
            18 => (0, 3 + bits.take(3)?),
            _ => (0, 11 + bits.take(7)?),
        };
        let end = table.len().min(at + count as usize);
        table[at..end].fill(value);
        at = end;
    }
    Ok(())
}

pub(super) const LENGTHS: usize = 28;

pub(super) fn length<R: Read>(bits: &mut Bits<R>, slot: usize) -> io::Result<usize> {
    if slot < 8 {
        return Ok(slot);
    }
    let more = slot as u32 / 4 - 1;
    Ok(((4 | slot & 3) << more) + bits.take(more)? as usize)
}

pub(super) fn near<R: Read>(bits: &mut Bits<R>, slot: usize) -> io::Result<u64> {
    const NEAR: [(u16, u8); 8] = [(1, 2), (5, 2), (9, 3), (17, 4), (33, 5), (65, 6), (129, 6), (193, 6)];
    let (from, more) = NEAR[slot & 7];
    Ok(u64::from(from) + u64::from(bits.take(more.into())?))
}

pub(super) const fn slots<const N: usize>() -> [(u32, u8); N] {
    let mut slots = [(0, 0); N];
    let (mut slot, mut far) = (0, 1);
    while slot < N {
        let more = if slot < 4 { 0 } else if slot < 34 { slot as u8 / 2 - 1 } else if slot < 48 { 16 } else { 18 };
        slots[slot] = (far, more);
        far += 1 << more;
        slot += 1;
    }
    slots
}
