use super::Mistake;
use std::io;

const SIZE: u32 = 0x100_0000;
const MOST_CHANNELS: usize = 1024;

pub(super) enum Filter {
    Delta { channels: usize },
    Calls { jumps: bool, wraps: bool },
    Arm,
    Itanium,
    Colours { width: usize, red: usize },
    Sound { channels: usize },
}

pub(super) fn apply(filter: &Filter, block: &mut Vec<u8>, place: u64) -> io::Result<()> {
    let place = place as u32;
    match *filter {
        Filter::Delta { channels } => *block = undelta(block, channels)?,
        Filter::Calls { jumps, wraps } => uncall(block, place, jumps, wraps),
        Filter::Arm => {
            for (n, word) in block.as_chunks_mut::<4>().0.iter_mut().enumerate() {
                if word[3] == 0xeb {
                    let far = u32::from_le_bytes([word[0], word[1], word[2], 0]).wrapping_sub(place.wrapping_add(4 * n as u32) / 4);
                    word[..3].copy_from_slice(&far.to_le_bytes()[..3]);
                }
            }
        }
        Filter::Itanium => itanium(block, place),
        Filter::Colours { width, red } => *block = colours(block, width, red)?,
        Filter::Sound { channels } => *block = sound(block, channels)?,
    }
    Ok(())
}

fn undelta(block: &[u8], channels: usize) -> io::Result<Vec<u8>> {
    if !(1..=MOST_CHANNELS).contains(&channels) {
        return Err(Mistake::Data.into());
    }
    let mut to = vec![0; block.len()];
    let mut from = block.iter();
    for channel in 0..channels.min(block.len()) {
        let mut before = 0u8;
        for (to, from) in to[channel..].iter_mut().step_by(channels).zip(&mut from) {
            before = before.wrapping_sub(*from);
            *to = before;
        }
    }
    Ok(to)
}

fn uncall(block: &mut [u8], place: u32, jumps: bool, wraps: bool) {
    let last = if jumps { 0xe9 } else { 0xe8 };
    let most = block.len().saturating_sub(4);
    let mut at = 0;
    while let Some(next) = block.get(at..most).and_then(|rest| rest.iter().position(|byte| (0xe8..=last).contains(byte))) {
        at += next + 1;
        let here = place.wrapping_add(at as u32);
        let here = if wraps { here % SIZE } else { here };
        let Some(four) = block[at..].first_chunk_mut::<4>() else {
            return;
        };
        let far = u32::from_le_bytes(*four);
        if far < SIZE {
            *four = far.wrapping_sub(here).to_le_bytes();
        } else if far >> 31 == 1 && far.wrapping_add(here) >> 31 == 0 {
            *four = far.wrapping_add(SIZE).to_le_bytes();
        }
        at += 4;
    }
}

fn itanium(block: &mut [u8], place: u32) {
    const KINDS: u32 = 0x334b_0000;
    let count = block.len().saturating_sub(21).div_ceil(16);
    for n in 0..count {
        let bundle = &mut block[16 * n..];
        let kind = KINDS >> (bundle[0] & 0x1e) & 3;
        if kind == 0 {
            continue;
        }
        for shift in kind as usize + 1..=4 {
            let at = shift * 5 - 8;
            if bundle[at + 3] >> shift & 15 == 5 {
                let four: &mut [u8; 4] = bundle[at..].first_chunk_mut().unwrap();
                let word = u32::from_le_bytes(*four);
                let far = (word >> shift).wrapping_sub((place >> 4).wrapping_add(n as u32)) & 0xf_ffff;
                *four = (word & !(0xf_ffff << shift) | far << shift).to_le_bytes();
            }
        }
    }
}

fn colours(block: &[u8], width: usize, red: usize) -> io::Result<Vec<u8>> {
    if block.len() < 3 || width == 0 || width % 3 != 0 || width > block.len() || red > 2 {
        return Err(Mistake::Data.into());
    }
    let mut to = vec![0u8; block.len()];
    let mut from = block.iter();
    for channel in 0..3 {
        let mut before = 0u8;
        for at in (channel..block.len()).step_by(3) {
            if at >= width + 3 {
                let (upper, corner) = (to[at - width], to[at - width - 3]);
                let guess = i32::from(before) + i32::from(upper) - i32::from(corner);
                let away = |byte: u8| (guess - i32::from(byte)).abs();
                if away(before) > away(upper).min(away(corner)) {
                    before = if away(upper) <= away(corner) { upper } else { corner };
                }
            }
            before = before.wrapping_sub(*from.next().unwrap());
            to[at] = before;
        }
    }
    for at in (red..block.len() - 2).step_by(3) {
        let green = to[at + 1];
        to[at] = to[at].wrapping_add(green);
        to[at + 2] = to[at + 2].wrapping_add(green);
    }
    Ok(to)
}

fn sound(block: &[u8], channels: usize) -> io::Result<Vec<u8>> {
    if !(1..=MOST_CHANNELS).contains(&channels) {
        return Err(Mistake::Data.into());
    }
    let mut to = vec![0u8; block.len()];
    let mut from = block.iter();
    for channel in 0..channels.min(block.len()) {
        let (mut before, mut step) = (0u8, 0i32);
        let (mut d, mut k) = ([0i32; 3], [0i32; 3]);
        let mut misses = [0u32; 7];
        for (n, (to, from)) in to[channel..].iter_mut().step_by(channels).zip(&mut from).enumerate() {
            d = [step, step - d[0], d[1]];
            let guess = (8 * i32::from(before) + k[0] * d[0] + k[1] * d[1] + k[2] * d[2]) >> 3;
            let byte = (guess as u8).wrapping_sub(*from);
            *to = byte;
            step = i32::from(byte.wrapping_sub(before) as i8);
            before = byte;
            let miss = i32::from(*from as i8) << 3;
            misses[0] += miss.unsigned_abs();
            for (pair, d) in misses[1..].as_chunks_mut::<2>().0.iter_mut().zip(d) {
                pair[0] += (miss - d).unsigned_abs();
                pair[1] += (miss + d).unsigned_abs();
            }
            if n % 32 == 0 {
                learn(&misses, &mut k);
                misses = [0; 7];
            }
        }
    }
    Ok(to)
}

pub(super) fn learn(misses: &[u32], k: &mut [i32]) {
    let least = misses.iter().min().unwrap();
    let best = misses.iter().position(|miss| miss == least).unwrap();
    if best > 0 {
        let k = &mut k[(best - 1) / 2];
        if best % 2 == 1 && *k >= -16 {
            *k -= 1;
        } else if best % 2 == 0 && *k < 16 {
            *k += 1;
        }
    }
}
