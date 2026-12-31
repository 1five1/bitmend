pub(super) struct Bits<'a> {
    pub src: &'a [u8],
    pub bit: usize,
}
impl Bits<'_> {
    fn peek(&self) -> u64 {
        let p = self.bit / 8;
        let mut bytes = [0; 8];
        let n = (self.src.len() - p).min(8);
        bytes[..n].copy_from_slice(&self.src[p..p + n]);
        u64::from_be_bytes(bytes) << (self.bit % 8)
    }

    pub fn read(&mut self, width: usize) -> Option<i64> {
        if width == 0 {
            return Some(0);
        }
        if width > 56 || self.bit + width > self.src.len() * 8 {
            return None;
        }
        let v = self.peek() >> (64 - width);
        self.bit += width;
        Some(v as i64)
    }

    fn signed(&mut self, width: usize) -> Option<i64> {
        if width == 0 {
            return Some(0);
        }
        let sign = 1 << (width - 1);
        Some((self.read(width)? ^ sign) - sign)
    }

    fn unary(&mut self) -> Option<i64> {
        let start = self.bit;
        while self.bit < self.src.len() * 8 {
            let n = self.peek().leading_zeros() as usize;
            if n < 56 {
                self.bit += n + 1;
                return Some((self.bit - start - 1) as i64);
            }
            self.bit += 56;
        }
        None
    }

    fn residual(&mut self, samples: &mut [i64], order: usize) -> Option<()> {
        let width = match self.read(2)? {
            0 => 4,
            1 => 5,
            _ => return None,
        };
        let parts = 1usize << self.read(4)?;
        let n = samples.len() / parts;
        if n < order || n * parts != samples.len() {
            return None;
        }
        for (i, chunk) in samples.chunks_exact_mut(n).enumerate() {
            let k = self.read(width)?;
            let values = if i == 0 { &mut chunk[order..] } else { chunk };
            if k == (1 << width) - 1 {
                let raw = self.read(5)? as usize;
                for v in values {
                    *v = self.signed(raw)?
                }
            } else {
                for v in values {
                    let q = self.unary()?;
                    if q > (u32::MAX as i64 >> k) {
                        return None;
                    }
                    let code = (q << k) | self.read(k as usize)?;
                    *v = (code >> 1) ^ -(code & 1);
                }
            }
        }
        Some(())
    }

    pub fn channel(&mut self, n: usize, width: usize) -> Option<Vec<i64>> {
        if self.read(1)? != 0 {
            return None;
        }
        let ty = self.read(6)? as usize;
        let wasted = if self.read(1)? != 0 {
            1 + self.unary()? as usize
        } else {
            0
        };
        if wasted >= width {
            return None;
        }
        let bits = width - wasted;
        let mut data = vec![0; n];
        match ty {
            0 => data.fill(self.signed(bits)?),
            1 => {
                for v in &mut data {
                    *v = self.signed(bits)?
                }
            }
            8..=12 | 32..=63 => {
                let order = if ty < 32 { ty - 8 } else { ty - 31 };
                for v in data.get_mut(..order)? {
                    *v = self.signed(bits)?
                }
                let mut coeff = [0; 32];
                let shift = if ty < 32 {
                    let fixed: &[i64] = match order {
                        0 => &[],
                        1 => &[1],
                        2 => &[2, -1],
                        3 => &[3, -3, 1],
                        _ => &[4, -6, 4, -1],
                    };
                    coeff[..order].copy_from_slice(fixed);
                    0
                } else {
                    let precision = self.read(4)? as usize + 1;
                    let shift = self.signed(5)?;
                    if precision == 16 || shift < 0 {
                        return None;
                    }
                    for c in &mut coeff[..order] {
                        *c = self.signed(precision)?
                    }
                    shift
                };
                self.residual(&mut data, order)?;
                let bound = 1i64 << (bits - 1);
                for i in order..n {
                    let mut sum = 0;
                    for j in 0..order {
                        sum += data[i - j - 1] * coeff[j]
                    }
                    data[i] += sum >> shift;
                    if !(-bound..bound).contains(&data[i]) {
                        return None;
                    }
                }
            }
            _ => return None,
        }
        if wasted != 0 {
            for v in &mut data {
                *v <<= wasted
            }
        }
        Some(data)
    }
}
