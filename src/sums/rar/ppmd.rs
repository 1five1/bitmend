use std::io;

const SIZES: usize = 38;
const UNIT: u32 = 12;
const SPARE: usize = 16;
const STATE: u32 = 6;
const MOST: u32 = 124;
const SCALE: u32 = 1 << 14;
const PERIOD: u32 = 7;
const ESCAPES: [u8; 16] = [25, 14, 9, 7, 5, 5, 4, 4, 4, 3, 3, 3, 2, 2, 2, 2];
const FIRST_ESCAPES: [u32; 8] = [0x3cdd, 0x1f3f, 0x59bf, 0x48f3, 0x64a1, 0x5abc, 0x6632, 0x6051];

const UNITS: [u8; SIZES] = {
    let mut units = [0; SIZES];
    let (mut n, mut sum) = (0, 0);
    while n < SIZES {
        sum += if n >= 12 { 4 } else { n as u8 / 4 + 1 };
        units[n] = sum;
        n += 1;
    }
    units
};

const SIZE_OF: [u8; 128] = {
    let mut sizes = [0; 128];
    let (mut n, mut size) = (0, 0);
    while n < 128 {
        if n == UNITS[size] as usize {
            size += 1;
        }
        sizes[n] = size as u8;
        n += 1;
    }
    sizes
};

const STEPS: [u8; 256] = {
    let mut steps = [0; 256];
    let (mut n, mut step, mut left) = (0, 0, 1);
    while n < 256 {
        steps[n] = step;
        left -= 1;
        if left == 0 {
            step += 1;
            left = if step < 3 { 1 } else { step - 2 };
        }
        n += 1;
    }
    steps
};

#[derive(Clone, Copy, Default)]
struct Guess {
    sum: u16,
    shift: u8,
    count: u8,
}

impl Guess {
    fn was_right(&mut self) {
        if u32::from(self.shift) < PERIOD {
            self.count = self.count.wrapping_sub(1);
            if self.count == 0 {
                self.sum = self.sum.wrapping_shl(1);
                self.count = (3u32 << self.shift) as u8;
                self.shift += 1;
            }
        }
    }
}

struct Memory(Box<[u8]>);

#[cold]
#[inline(never)]
fn outside() -> ! {
    panic!("a place outside the memory");
}

impl Memory {
    #[inline(always)]
    fn read<const N: usize>(&self, at: u32) -> [u8; N] {
        if at as usize > self.0.len() - SPARE {
            outside();
        }
        unsafe { self.0.as_ptr().add(at as usize).cast::<[u8; N]>().read_unaligned() }
    }

    #[inline(always)]
    fn write<const N: usize>(&mut self, at: u32, bytes: [u8; N]) {
        if at as usize > self.0.len() - SPARE {
            outside();
        }
        unsafe { self.0.as_mut_ptr().add(at as usize).cast::<[u8; N]>().write_unaligned(bytes) };
    }

    #[inline(always)]
    fn byte(&self, at: u32) -> u8 {
        self.read::<1>(at)[0]
    }

    #[inline(always)]
    fn two(&self, at: u32) -> u32 {
        u16::from_le_bytes(self.read(at)).into()
    }

    #[inline(always)]
    fn four(&self, at: u32) -> u32 {
        u32::from_le_bytes(self.read(at))
    }

    #[inline(always)]
    fn put_byte(&mut self, at: u32, value: u8) {
        self.write(at, [value]);
    }

    #[inline(always)]
    fn put_two(&mut self, at: u32, value: u32) {
        self.write(at, (value as u16).to_le_bytes());
    }

    #[inline(always)]
    fn put_four(&mut self, at: u32, value: u32) {
        self.write(at, value.to_le_bytes());
    }

    #[inline(always)]
    fn state(&self, at: u32) -> [u8; 6] {
        self.read(at)
    }

    #[inline(always)]
    fn put_state(&mut self, at: u32, state: [u8; 6]) {
        self.write(at, state);
    }

    fn copy(&mut self, from: u32, to: u32, units: u32) {
        self.0.copy_within(from as usize..(from + units * UNIT) as usize, to as usize);
    }

    #[inline(always)]
    fn count(&self, context: u32) -> u32 {
        self.two(context)
    }

    #[inline(always)]
    fn sum(&self, context: u32) -> u32 {
        self.two(context + 2)
    }

    #[inline(always)]
    fn states(&self, context: u32) -> u32 {
        self.four(context + 4)
    }

    #[inline(always)]
    fn shorter(&self, context: u32) -> u32 {
        self.four(context + 8)
    }

    #[inline(always)]
    fn often(&self, state: u32) -> u32 {
        self.byte(state + 1).into()
    }

    #[inline(always)]
    fn next(&self, state: u32) -> u32 {
        self.four(state + 2)
    }

    #[inline(always)]
    fn put_next(&mut self, state: u32, next: u32) {
        self.put_four(state + 2, next);
    }

    fn find(&self, context: u32, letter: u8) -> u32 {
        let mut state = self.states(context);
        while self.byte(state) != letter {
            state += STATE;
        }
        state
    }

    fn swap_down(&mut self, state: u32) {
        let (a, b) = (self.state(state), self.state(state - STATE));
        self.put_state(state, b);
        self.put_state(state - STATE, a);
    }
}

pub(super) struct Model {
    memory: Memory,
    start: u32,
    size: u32,
    now: u32,
    longest: u32,
    found: u32,
    fall: u32,
    order: u32,
    escape: u32,
    lucky: u32,
    high: u32,
    run: i32,
    first_run: i32,
    glue: u32,
    low_unit: u32,
    high_unit: u32,
    text: u32,
    units: u32,
    free: [u32; SIZES],
    guesses: [[Guess; 16]; 25],
    dummy: Guess,
    single: Box<[[u16; 64]; 128]>,
}

impl Model {
    pub fn new(order: u32, size: u32) -> Self {
        let start = 4u32.wrapping_sub(size) & 3;
        let mut model = Model {
            memory: Memory(vec![0; (start + size) as usize + SPARE].into()),
            start,
            size,
            now: 0,
            longest: 0,
            found: 0,
            fall: 0,
            order,
            escape: 0,
            lucky: 0,
            high: 0,
            run: 0,
            first_run: -(order.min(12) as i32) - 1,
            glue: 0,
            low_unit: 0,
            high_unit: 0,
            text: 0,
            units: 0,
            free: [0; SIZES],
            guesses: [[Guess::default(); 16]; 25],
            dummy: Guess { sum: 0, shift: PERIOD as u8, count: 64 },
            single: vec![[0; 64]; 128].try_into().unwrap(),
        };
        model.start_anew();
        model
    }

    pub fn anew(self, order: u32, size: u32) -> Self {
        if self.size != size {
            return Model::new(order, size);
        }
        let mut model = Model { order, first_run: -(order.min(12) as i32) - 1, ..self };
        model.start_anew();
        model
    }

    #[inline(never)]
    fn start_anew(&mut self) {
        self.free = [0; SIZES];
        self.text = self.start;
        self.high_unit = self.text + self.size;
        self.units = self.high_unit - self.size / 8 / UNIT * 7 * UNIT;
        self.low_unit = self.units;
        self.glue = 0;
        self.fall = self.order;
        self.run = self.first_run;
        self.lucky = 0;
        self.high_unit -= UNIT;
        let (context, states) = (self.high_unit, self.low_unit);
        self.low_unit += 128 * UNIT;
        (self.now, self.longest, self.found) = (context, context, states);
        self.memory.put_two(context, 256);
        self.memory.put_two(context + 2, 257);
        self.memory.put_four(context + 4, states);
        self.memory.put_four(context + 8, 0);
        for letter in 0..=255u8 {
            self.memory.put_state(states + u32::from(letter) * STATE, [letter, 1, 0, 0, 0, 0]);
        }
        for (n, row) in self.single.iter_mut().enumerate() {
            for (k, chance) in row.iter_mut().enumerate() {
                *chance = (SCALE - FIRST_ESCAPES[k % 8] / (n as u32 + 2)) as u16;
            }
        }
        for (n, row) in self.guesses.iter_mut().enumerate() {
            row.fill(Guess { sum: (5 * n as u16 + 10) << (PERIOD - 4), shift: PERIOD as u8 - 4, count: 4 });
        }
    }

    fn give_back(&mut self, block: u32, size: usize) {
        self.memory.put_four(block, self.free[size]);
        self.free[size] = block;
    }

    fn take(&mut self, size: usize) -> u32 {
        let block = self.free[size];
        self.free[size] = self.memory.four(block);
        block
    }

    fn give_back_units(&mut self, block: u32, units: u32) {
        let mut size = usize::from(SIZE_OF[units as usize - 1]);
        if u32::from(UNITS[size]) != units {
            size -= 1;
            let most = u32::from(UNITS[size]);
            self.give_back(block + most * UNIT, (units - most - 1) as usize);
        }
        self.give_back(block, size);
    }

    fn split(&mut self, block: u32, old: usize, new: usize) {
        let kept = u32::from(UNITS[new]);
        self.give_back_units(block + kept * UNIT, u32::from(UNITS[old]) - kept);
    }

    fn join_free(&mut self) {
        self.glue = 255;
        if self.low_unit != self.high_unit {
            self.memory.put_two(self.low_unit, 1);
        }
        let mut head = 0;
        for size in 0..SIZES {
            let mut block = std::mem::take(&mut self.free[size]);
            while block != 0 {
                let next = self.memory.four(block);
                self.memory.put_two(block, 0);
                self.memory.put_two(block + 2, UNITS[size].into());
                self.memory.put_four(block + 4, head);
                (head, block) = (block, next);
            }
        }
        let (mut block, mut before) = (head, None);
        while block != 0 {
            let mut units = self.memory.two(block + 2);
            let next = self.memory.four(block + 4);
            if units == 0 {
                match before {
                    None => head = next,
                    Some(before) => self.memory.put_four(before + 4, next),
                }
            } else {
                before = Some(block);
                loop {
                    let other = block + units * UNIT;
                    units += self.memory.two(other + 2);
                    if self.memory.two(other) != 0 || units >= 0x10000 {
                        break;
                    }
                    self.memory.put_two(block + 2, units);
                    self.memory.put_two(other + 2, 0);
                }
            }
            block = next;
        }
        block = head;
        while block != 0 {
            let mut units = self.memory.two(block + 2);
            let next = self.memory.four(block + 4);
            if units != 0 {
                while units > 128 {
                    self.give_back(block, SIZES - 1);
                    units -= 128;
                    block += 128 * UNIT;
                }
                self.give_back_units(block, units);
            }
            block = next;
        }
    }

    #[inline(never)]
    fn find_room(&mut self, size: usize) -> Option<u32> {
        if self.glue == 0 {
            self.join_free();
            if self.free[size] != 0 {
                return Some(self.take(size));
            }
        }
        let Some(larger) = (size + 1..SIZES).find(|larger| self.free[*larger] != 0) else {
            let bytes = u32::from(UNITS[size]) * UNIT;
            self.glue = self.glue.wrapping_sub(1);
            if self.units - self.text <= bytes {
                return None;
            }
            self.units -= bytes;
            return Some(self.units);
        };
        let block = self.take(larger);
        self.split(block, larger, size);
        Some(block)
    }

    fn room(&mut self, size: usize) -> Option<u32> {
        if self.free[size] != 0 {
            return Some(self.take(size));
        }
        let bytes = u32::from(UNITS[size]) * UNIT;
        if self.high_unit - self.low_unit >= bytes {
            self.low_unit += bytes;
            return Some(self.low_unit - bytes);
        }
        self.find_room(size)
    }

    #[inline(always)]
    fn only(context: u32) -> u32 {
        context + 2
    }

    #[inline(never)]
    fn follow(&mut self) -> Option<u32> {
        let mut context = self.now;
        let branch = self.memory.next(self.found);
        let letter = self.memory.byte(self.found);
        let mut path = [0; 64];
        let mut count = 0;
        if self.fall != 0 {
            path[0] = self.found;
            count = 1;
        }
        while self.memory.shorter(context) != 0 {
            context = self.memory.shorter(context);
            let state = if self.memory.count(context) != 1 { self.memory.find(context, letter) } else { Self::only(context) };
            let next = self.memory.next(state);
            if next != branch {
                context = next;
                if count == 0 {
                    return Some(context);
                }
                break;
            }
            path[count] = state;
            count += 1;
        }
        let new = self.memory.byte(branch);
        let often = if self.memory.count(context) == 1 {
            self.memory.often(Self::only(context))
        } else {
            let here = self.memory.often(self.memory.find(context, new)) - 1;
            let others = self.memory.sum(context) - self.memory.count(context) - here;
            1 + if 2 * here <= others { u32::from(5 * here > others) } else { (2 * here + others - 1) / (2 * others) + 1 }
        };
        for state in path[..count].iter().rev() {
            let made = if self.high_unit != self.low_unit {
                self.high_unit -= UNIT;
                self.high_unit
            } else if self.free[0] != 0 {
                self.take(0)
            } else {
                self.find_room(0)?
            };
            self.memory.put_two(made, 1);
            let [a, b, c, d] = (branch + 1).to_le_bytes();
            self.memory.put_state(Self::only(made), [new, often as u8, a, b, c, d]);
            self.memory.put_four(made + 8, context);
            self.memory.put_next(*state, made);
            context = made;
        }
        Some(context)
    }

    #[inline(never)]
    fn learn(&mut self) {
        if self.try_to_learn().is_none() {
            self.start_anew();
        }
    }

    #[inline(always)]
    fn try_to_learn(&mut self) -> Option<()> {
        let [letter, often, ..] = self.memory.state(self.found);
        let often = u32::from(often);
        let shorter = self.memory.shorter(self.now);
        if often < MOST / 4 && shorter != 0 {
            if self.memory.count(shorter) == 1 {
                let state = Self::only(shorter);
                let count = self.memory.often(state);
                if count < 32 {
                    self.memory.put_byte(state + 1, count as u8 + 1);
                }
            } else {
                let mut state = self.memory.states(shorter);
                if self.memory.byte(state) != letter {
                    state = self.memory.find(shorter, letter);
                    if self.memory.often(state) >= self.memory.often(state - STATE) {
                        self.memory.swap_down(state);
                        state -= STATE;
                    }
                }
                let count = self.memory.often(state);
                if count < MOST - 9 {
                    self.memory.put_byte(state + 1, count as u8 + 2);
                    self.memory.put_two(shorter + 2, self.memory.sum(shorter) + 2);
                }
            }
        }
        if self.fall == 0 {
            let context = self.follow()?;
            (self.now, self.longest) = (context, context);
            self.memory.put_next(self.found, context);
            return Some(());
        }
        self.memory.put_byte(self.text, letter);
        self.text += 1;
        if self.text >= self.units {
            return None;
        }
        let mut most = self.text;
        let mut least = self.memory.next(self.found);
        if least == 0 {
            self.memory.put_next(self.found, most);
            least = self.now;
        } else {
            if least <= most {
                least = self.follow()?;
            }
            self.fall -= 1;
            if self.fall == 0 {
                most = least;
                self.text -= u32::from(self.longest != self.now);
            }
        }
        let now = self.now;
        let mut context = std::mem::replace(&mut self.longest, least);
        self.now = least;
        if context == now {
            return Some(());
        }
        let count = self.memory.count(now);
        let often = self.memory.often(self.found);
        let others = self.memory.sum(now) - count - (often - 1);
        while context != now {
            let here = self.memory.count(context);
            let mut sum;
            if here != 1 {
                if here % 2 == 0 {
                    let units = here / 2;
                    let size = SIZE_OF[units as usize - 1];
                    if size != SIZE_OF[units as usize] {
                        let block = self.room(usize::from(size) + 1)?;
                        let old = self.memory.states(context);
                        self.memory.copy(old, block, units);
                        self.give_back(old, size.into());
                        self.memory.put_four(context + 4, block);
                    }
                }
                sum = self.memory.sum(context);
                sum += u32::from(2 * here < count) + 2 * u32::from(4 * here <= count && sum <= 8 * here);
            } else {
                let block = self.room(0)?;
                let mut state = self.memory.state(Self::only(context));
                let many = u32::from(state[1]);
                let many = if many < MOST / 4 - 1 { 2 * many } else { MOST - 4 };
                state[1] = many as u8;
                self.memory.put_state(block, state);
                self.memory.put_four(context + 4, block);
                sum = many + self.escape + u32::from(count > 3);
            }
            let share = 2 * (sum + 6) * often;
            let all = others + sum;
            let new = if share < 6 * all {
                sum += 3;
                1 + u32::from(share > all) + u32::from(share >= 4 * all)
            } else {
                let new = 4 + u32::from(share >= 9 * all) + u32::from(share >= 12 * all) + u32::from(share >= 15 * all);
                sum += new;
                new
            };
            let [a, b, c, d] = most.to_le_bytes();
            self.memory.put_state(self.memory.states(context) + here * STATE, [letter, new as u8, a, b, c, d]);
            self.memory.put_two(context, here + 1);
            self.memory.put_two(context + 2, sum);
            context = self.memory.shorter(context);
        }
        Some(())
    }

    #[inline(never)]
    fn halve(&mut self) {
        let first = self.memory.states(self.now);
        let found = self.memory.state(self.found);
        self.memory.0.copy_within(first as usize..self.found as usize, (first + STATE) as usize);
        self.memory.put_state(first, found);
        let mut state = first;
        let mut sum = u32::from(found[1]);
        let mut rest = self.memory.sum(self.now) - sum;
        let more = u32::from(self.fall != 0);
        sum = (sum + 4 + more) / 2;
        self.memory.put_byte(state + 1, sum as u8);
        let count = self.memory.count(self.now);
        for _ in 1..count {
            state += STATE;
            let mut often = self.memory.often(state);
            rest -= often;
            often = (often + more) / 2;
            sum += often;
            self.memory.put_byte(state + 1, often as u8);
            if often > self.memory.often(state - STATE) {
                let moved = self.memory.state(state);
                let mut to = state;
                while to != first && often > self.memory.often(to - STATE) {
                    self.memory.put_state(to, self.memory.state(to - STATE));
                    to -= STATE;
                }
                self.memory.put_state(to, moved);
            }
        }
        if self.memory.often(state) == 0 {
            let mut gone = 0;
            while self.memory.often(state) == 0 {
                gone += 1;
                state -= STATE;
            }
            rest += gone;
            let left = count - gone;
            self.memory.put_two(self.now, left);
            let before = (count + 1) / 2;
            if left == 1 {
                let mut only = self.memory.state(first);
                let mut often = u32::from(only[1]);
                loop {
                    rest /= 2;
                    often = (often + 1) / 2;
                    if rest <= 1 {
                        break;
                    }
                }
                only[1] = often as u8;
                self.found = Self::only(self.now);
                self.memory.put_state(self.found, only);
                self.give_back(first, SIZE_OF[before as usize - 1].into());
                return;
            }
            let after = (left + 1) / 2;
            let (old, new) = (usize::from(SIZE_OF[before as usize - 1]), usize::from(SIZE_OF[after as usize - 1]));
            if old != new {
                if self.free[new] != 0 {
                    let block = self.take(new);
                    self.memory.put_four(self.now + 4, block);
                    self.memory.copy(first, block, after);
                    self.give_back(first, old);
                } else {
                    self.split(first, old, new);
                }
            }
        }
        self.memory.put_two(self.now + 2, sum + rest - rest / 2);
        self.found = self.memory.states(self.now);
    }

    #[inline(always)]
    fn go_on(&mut self) {
        let next = self.memory.next(self.found);
        if self.fall == 0 && next > self.text {
            (self.now, self.longest) = (next, next);
        } else {
            self.learn();
        }
    }

    #[inline(always)]
    fn more_often(&mut self) -> u32 {
        let often = self.memory.often(self.found) + 4;
        self.memory.put_two(self.now + 2, self.memory.sum(self.now) + 4);
        self.memory.put_byte(self.found + 1, often as u8);
        often
    }

    #[inline(always)]
    fn flag(letter: u8, bit: u32) -> u32 {
        (u32::from(letter) + 0xc0) >> (8 - bit) & 1 << bit
    }
}

pub(super) enum Letter {
    Is(u8),
    End,
    Wrong,
}

pub(super) trait Coder {
    fn part(&mut self, all: u32) -> u32;
    fn take(&mut self, start: u32, size: u32);
    fn more(&mut self) -> io::Result<()>;
    fn is_likely(&mut self, chance: u32) -> io::Result<bool>;
}

impl Model {
    #[inline(always)]
    pub fn letter(&mut self, coder: &mut impl Coder) -> io::Result<Letter> {
        let mut unmasked;
        let model = self;
        let mut masked = model.memory.count(model.now);
        if masked != 1 {
            let mut state = model.memory.states(model.now);
            let sum = model.memory.sum(model.now);
            let place = coder.part(sum);
            let mut before = model.memory.often(state);
            if place < before {
                coder.take(0, before);
                coder.more()?;
                model.found = state;
                let letter = model.memory.byte(state);
                model.lucky = u32::from(2 * before > sum);
                model.run += model.lucky as i32;
                if model.more_often() > MOST {
                    model.halve();
                }
                model.go_on();
                return Ok(Letter::Is(letter));
            }
            model.lucky = 0;
            for _ in 1..masked {
                state += STATE;
                let [letter, often, ..] = model.memory.state(state);
                let often = u32::from(often);
                before += often;
                if place < before {
                    coder.take(before - often, often);
                    coder.more()?;
                    model.found = state;
                    let often = model.more_often();
                    if often > model.memory.often(state - STATE) {
                        model.memory.swap_down(state);
                        model.found = state - STATE;
                        if often > MOST {
                            model.halve();
                        }
                    }
                    model.go_on();
                    return Ok(Letter::Is(letter));
                }
            }
            if place >= sum {
                return Ok(Letter::Wrong);
            }
            model.high = Model::flag(model.memory.byte(model.found), 3);
            let first = model.memory.states(model.now);
            unmasked = [0xffu8; 256];
            for n in 0..masked {
                unmasked[usize::from(model.memory.byte(first + n * STATE))] = 0;
            }
            coder.take(before, sum - before);
        } else {
            let state = Model::only(model.now);
            let [letter, often, ..] = model.memory.state(state);
            model.high = Model::flag(model.memory.byte(model.found), 3);
            let shorter = model.memory.count(model.memory.shorter(model.now));
            let kind = match shorter {
                1 => 0,
                2 => 2,
                3..12 => 4,
                _ => 6,
            };
            let set = model.lucky + (model.run as u32 >> 26 & 0x20) + kind + Model::flag(letter, 4) + model.high;
            let chance = &mut model.single[usize::from(often.wrapping_sub(1)) % 128][set as usize % 64];
            let now = u32::from(*chance);
            let less = now - (now + (1 << (PERIOD - 2)) >> PERIOD);
            if coder.is_likely(now)? {
                *chance = (less + (1 << PERIOD)) as u16;
                model.found = state;
                model.lucky = 1;
                model.run += 1;
                model.memory.put_byte(state + 1, often + u8::from(often < 128));
                model.go_on();
                return Ok(Letter::Is(letter));
            }
            *chance = less as u16;
            model.escape = ESCAPES[less as usize >> 10].into();
            unmasked = [0xffu8; 256];
            unmasked[usize::from(letter)] = 0;
            model.lucky = 0;
        }
        loop {
            coder.more()?;
            let mut context = model.now;
            loop {
                model.fall += 1;
                context = model.memory.shorter(context);
                if context == 0 {
                    return Ok(Letter::End);
                }
                if model.memory.count(context) != masked {
                    break;
                }
            }
            model.now = context;
            let (first, count) = (model.memory.states(context), model.memory.count(context));
            let mut here = 0;
            for n in 0..count {
                let state = model.memory.two(first + n * STATE);
                here += state >> 8 & u32::from(unmasked[state as usize & 255]);
            }
            let guess = if count != 256 {
                let open = count - masked;
                let shorter = model.memory.count(model.memory.shorter(context));
                let set = usize::from(open < shorter.wrapping_sub(count))
                    + 2 * usize::from(model.memory.sum(context) < 11 * count)
                    + 4 * usize::from(masked > open)
                    + model.high as usize;
                &mut model.guesses[usize::from(STEPS[open as usize - 1])][set]
            } else {
                &mut model.dummy
            };
            let escape = if count != 256 {
                let part = guess.sum >> guess.shift;
                guess.sum -= part;
                u32::from(part.max(1))
            } else {
                1
            };
            let all = escape + here;
            let place = coder.part(all);
            if place < here {
                guess.was_right();
                let (mut state, mut before) = (first, 0);
                let (letter, often) = loop {
                    let [letter, often, ..] = model.memory.state(state);
                    let often = u32::from(often & unmasked[usize::from(letter)]);
                    before += often;
                    if place < before {
                        break (letter, often);
                    }
                    state += STATE;
                };
                coder.take(before - often, often);
                coder.more()?;
                model.found = state;
                model.run = model.first_run;
                if model.more_often() > MOST {
                    model.halve();
                }
                model.learn();
                return Ok(Letter::Is(letter));
            }
            if place >= all {
                return Ok(Letter::Wrong);
            }
            guess.sum = guess.sum.wrapping_add(all as u16);
            for n in 0..count {
                unmasked[usize::from(model.memory.byte(first + n * STATE))] = 0;
            }
            masked = count;
            coder.take(here, escape);
        }
    }
}

