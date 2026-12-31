use super::Budget;
use std::ops::Range;

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Crc {
    Zip,
    Ogg,
    Frame,
    Header,
}
use Crc::*;

impl Crc {
    fn params(self) -> (usize, u32) {
        match self {
            Zip | Ogg => (32, 0x04c11db7),
            Frame => (16, 0x8005),
            Header => (8, 7),
        }
    }

    pub fn sum(self, d: &[u8]) -> u32 {
        if self == Zip {
            return crate::png::crc32(d);
        }
        let (width, poly) = self.params();
        let mut c = 0u32;
        for (i, &b) in d.iter().enumerate() {
            if self != Ogg || !(22..26).contains(&i) {
                c ^= (b as u32) << (width - 8);
            }
            for _ in 0..8 {
                c = (c << 1) ^ if c & (1 << (width - 1)) != 0 { poly } else { 0 };
            }
        }
        c & (u32::MAX >> (32 - width))
    }

    pub fn solve(
        self,
        range: Range<usize>,
        stored: Option<usize>,
        delta: u32,
        budget: &mut Budget,
    ) -> Option<Vec<Edit>> {
        let n = range.len();
        if n > 32 << 20 {
            return budget.stop();
        }
        budget.spend(n * 8)?;
        let (width, poly) = self.params();
        let target = if self == Zip {
            delta.reverse_bits()
        } else {
            delta
        };
        let top = 1 << (width - 1);
        let mask = u32::MAX >> (32 - width);
        let bit = |i: usize| -> Option<(usize, u8)> {
            if i < width {
                let pos = stored?;
                return Some(match self {
                    Zip => (pos + 3 - i / 8, 128 >> (i % 8)),
                    Ogg => (pos + i / 8, 1 << (i % 8)),
                    _ => (pos + (width - 1 - i) / 8, 1 << (i % 8)),
                });
            }
            let j = i - width;
            if j >= n * 8 {
                return None;
            }
            let pos = range.end - 1 - j / 8;
            if self == Ogg && (22..26).contains(&pos) {
                return None;
            }
            Some((
                pos,
                if self == Zip {
                    128 >> (j % 8)
                } else {
                    1 << (j % 8)
                },
            ))
        };
        let count = n * 8 + width;
        let cap = 4096;
        let pairs = n <= cap && !(matches!(self, Frame | Header) && target.count_ones() % 2 == 1);
        if !pairs && n > cap {
            budget.pair_limit = true
        }
        let mut found = Vec::new();
        let bits = (n * 8) as f64;
        let mut emit = |edit: Edit| {
            if width == 32 {
                let near = edit.iter().all(|&(p, _)| p == edit[0].0);
                let (ways, most) = match edit.len() {
                    1 => (bits, 0.05),
                    _ if near => (bits * 128., 0.02),
                    _ => (bits * bits / 2., 0.01),
                };
                let luck = ways / 2f64.powi(32);
                if luck > most {
                    return Some(());
                }
                budget.doubt |= luck > 0.0001;
            }
            if found.len() >= 32768 {
                return budget.stop();
            }
            found.push(edit);
            Some(())
        };
        let mut residual = target;
        let mut effect = 1u32;
        let mut heads = vec![usize::MAX; if pairs { count.next_power_of_two() } else { 0 }];
        let mut links = Vec::new();
        for i in 0..count {
            if let Some(a) = bit(i) {
                if residual < 256 && residual & 1 != 0 {
                    let mut burst = Edit::new();
                    for k in 0..8 {
                        if residual & (1 << k) != 0 {
                            if k > 0
                                && i < width
                                && i + k >= width
                                && !matches!(self, Frame | Header)
                            {
                                burst.clear();
                                break;
                            }
                            if let Some(b) = bit(i + k) {
                                burst.push(b)
                            } else {
                                burst.clear();
                                break;
                            }
                        }
                    }
                    if !burst.is_empty() {
                        emit(burst)?
                    }
                }
                if pairs {
                    let need = effect ^ target;
                    let slot = |v: u32| v as usize & (heads.len() - 1);
                    let mut idx = heads[slot(need)];
                    while idx != usize::MAX {
                        let (v, j, next) = links[idx];
                        if v == need
                            && (i - j >= 8
                                || (i >= width && j < width && matches!(self, Zip | Ogg)))
                        {
                            emit(vec![a, bit(j)?])?;
                        }
                        idx = next;
                    }
                    let bucket = slot(effect);
                    links.push((effect, i, heads[bucket]));
                    heads[bucket] = links.len() - 1;
                }
            }
            residual = if residual & 1 != 0 {
                ((residual ^ poly) >> 1) | top
            } else {
                residual >> 1
            };
            effect = ((effect << 1) & mask) ^ if effect & top != 0 { poly } else { 0 };
        }
        Some(found)
    }
}
pub(super) type Edit = Vec<(usize, u8)>;
pub(super) fn flip(d: &mut [u8], edit: &Edit) {
    for &(p, mask) in edit {
        d[p] ^= mask
    }
}

pub(super) fn correct(
    d: &mut [u8],
    range: Range<usize>,
    pos: usize,
    budget: &mut Budget,
) -> Option<()> {
    let got = Crc::Zip.sum(d.get(range.clone())?);
    let delta = got ^ super::le32(d.get(pos..pos + 4)?, 0);
    if delta == 0 {
        return Some(());
    }
    let edits = Crc::Zip.solve(range.clone(), Some(pos), delta, budget)?;
    if edits.len() != 1 {
        return None;
    }
    flip(d, &edits[0]);
    (Crc::Zip.sum(&d[range]) == super::le32(d, pos)).then_some(())
}
