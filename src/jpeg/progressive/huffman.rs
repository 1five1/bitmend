pub struct Table {
    fast: Vec<u16>,
    maxcode: [i32; 17],
    offset: [i32; 17],
    vals: Vec<u8>,
    codes: Vec<(u16, u8)>,
}

const FAST: u32 = 9;

impl Table {
    pub fn build(bits: &[u8; 16], vals: &[u8]) -> Option<Table> {
        let total: usize = bits.iter().map(|&b| b as usize).sum();
        if total != vals.len() || total == 0 || total > 256 {
            return None;
        }
        let mut fast = vec![0u16; 1 << FAST];
        let mut maxcode = [-1i32; 17];
        let mut offset = [0i32; 17];
        let mut code = 0u32;
        let mut k = 0usize;
        let mut codes = vec![(0u16, 0u8); 256];
        for len in 1..=16u32 {
            let n = bits[len as usize - 1] as u32;
            if n > 0 {
                if code + n >= 1 << len {
                    return None;
                }
                offset[len as usize] = k as i32 - code as i32;
                for _ in 0..n {
                    if len <= FAST {
                        let lo = (code << (FAST - len)) as usize;
                        let hi = ((code + 1) << (FAST - len)) as usize;
                        for e in &mut fast[lo..hi] {
                            *e = ((len as u16) << 8) | vals[k] as u16;
                        }
                    }
                    if codes[vals[k] as usize].1 == 0 {
                        codes[vals[k] as usize] = (code as u16, len as u8);
                    }
                    code += 1;
                    k += 1;
                }
                if code >= 1 << len {
                    return None;
                }
                maxcode[len as usize] = code as i32 - 1;
            }
            code <<= 1;
        }
        Some(Table { fast, maxcode, offset, vals: vals.to_vec(), codes })
    }

    pub fn code(&self, sym: u8) -> Option<(u32, u32)> {
        let (c, l) = self.codes[sym as usize];
        (l > 0).then_some((c as u32, l as u32))
    }

    #[inline]
    pub fn decode(&self, window: u32) -> Option<(u8, u32)> {
        let e = self.fast[(window >> (16 - FAST)) as usize];
        if e != 0 {
            return Some(((e & 255) as u8, (e >> 8) as u32));
        }
        for len in FAST + 1..=16 {
            let c = (window >> (16 - len)) as i32;
            if c <= self.maxcode[len as usize] {
                let at = (self.offset[len as usize] + c) as usize;
                return self.vals.get(at).map(|&v| (v, len));
            }
        }
        None
    }
}

pub fn parse_dht(seg: &[u8], dc: &mut [Option<std::rc::Rc<Table>>; 4], ac: &mut [Option<std::rc::Rc<Table>>; 4]) -> bool {
    let mut j = 0;
    if seg.is_empty() {
        return false;
    }
    while j < seg.len() {
        let tc = seg[j] >> 4;
        let th = (seg[j] & 15) as usize;
        if tc > 1 || th > 3 || j + 17 > seg.len() {
            return false;
        }
        let mut bits = [0u8; 16];
        bits.copy_from_slice(&seg[j + 1..j + 17]);
        let n: usize = bits.iter().map(|&b| b as usize).sum();
        if j + 17 + n > seg.len() {
            return false;
        }
        let Some(t) = Table::build(&bits, &seg[j + 17..j + 17 + n]) else {
            return false;
        };
        let t = Some(std::rc::Rc::new(t));
        if tc == 0 {
            dc[th] = t;
        } else {
            ac[th] = t;
        }
        j += 17 + n;
    }
    true
}
