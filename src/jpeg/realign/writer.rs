use crate::jpeg::scan::{Geometry, Header, HuffTable};

struct Code {
    len: [u8; 256],
    code: [u16; 256],
}

fn canonical(t: &HuffTable) -> Code {
    let mut c = Code {
        len: [0; 256],
        code: [0; 256],
    };
    let mut code = 0u32;
    let mut k = 0;
    for l in 1..=16u32 {
        for _ in 0..t.bits[l as usize - 1] {
            if let Some(&v) = t.vals.get(k) {
                if c.len[v as usize] == 0 && code < 1 << l {
                    c.len[v as usize] = l as u8;
                    c.code[v as usize] = code as u16;
                }
            }
            k += 1;
            code += 1;
        }
        code <<= 1;
    }
    c
}

pub(super) fn optimal(freq: &[u32; 256]) -> HuffTable {
    let mut f = [0i64; 257];
    for (i, &x) in freq.iter().enumerate() {
        f[i] = x as i64;
    }
    f[256] = 1;
    let mut size = [0usize; 257];
    let mut others = [-1i32; 257];
    loop {
        let mut v1: i32 = -1;
        for i in 0..257 {
            if f[i] > 0 && (v1 < 0 || f[i] <= f[v1 as usize]) {
                v1 = i as i32;
            }
        }
        let mut v2: i32 = -1;
        for i in 0..257 {
            if f[i] > 0 && i as i32 != v1 && (v2 < 0 || f[i] <= f[v2 as usize]) {
                v2 = i as i32;
            }
        }
        if v2 < 0 {
            break;
        }
        let (mut a, mut b) = (v1 as usize, v2 as usize);
        f[a] += f[b];
        f[b] = 0;
        size[a] += 1;
        while others[a] >= 0 {
            a = others[a] as usize;
            size[a] += 1;
        }
        others[a] = v2;
        size[b] += 1;
        while others[b] >= 0 {
            b = others[b] as usize;
            size[b] += 1;
        }
    }
    let mut bits = [0usize; 33];
    for &s in &size {
        if s > 0 {
            bits[s.min(32)] += 1;
        }
    }
    let mut i = 32;
    while i > 16 {
        while bits[i] > 0 {
            let mut j = i - 2;
            while bits[j] == 0 {
                j -= 1;
            }
            bits[i] -= 2;
            bits[i - 1] += 1;
            bits[j + 1] += 2;
            bits[j] -= 1;
        }
        i -= 1;
    }
    while i > 0 && bits[i] == 0 {
        i -= 1;
    }
    if i > 0 {
        bits[i] -= 1;
    }
    let mut vals = Vec::new();
    for l in 1..=32 {
        for (j, &s) in size.iter().enumerate().take(256) {
            if s == l {
                vals.push(j as u8);
            }
        }
    }
    let mut out = [0u8; 16];
    for l in 1..=16 {
        out[l - 1] = bits[l] as u8;
    }
    HuffTable { bits: out, vals }
}

struct Bits {
    out: Vec<u8>,
    acc: u64,
    n: u32,
}

impl Bits {
    fn put(&mut self, code: u32, len: u32) {
        if len == 0 {
            return;
        }
        self.acc = (self.acc << len) | (code as u64 & ((1u64 << len) - 1));
        self.n += len;
        while self.n >= 8 {
            self.n -= 8;
            let b = (self.acc >> self.n) as u8;
            self.out.push(b);
            if b == 0xFF {
                self.out.push(0);
            }
        }
        self.acc &= (1u64 << self.n) - 1;
    }

    fn pad(&mut self) {
        let r = (8 - self.n % 8) % 8;
        if r > 0 {
            self.put((1 << r) - 1, r);
        }
    }
}

fn category(v: i32) -> u32 {
    32 - v.unsigned_abs().leading_zeros()
}

fn value_bits(v: i32, s: u32) -> u32 {
    if v >= 0 {
        v as u32
    } else {
        (v - 1) as u32 & ((1u32 << s) - 1)
    }
}

fn symbols(ac: &[i16; 64], mut f: impl FnMut(u8, i32)) {
    let mut run = 0;
    for &v in &ac[1..] {
        if v == 0 {
            run += 1;
            continue;
        }
        while run > 15 {
            f(0xF0, 0);
            run -= 16;
        }
        let s = category(v as i32);
        f(((run << 4) | s) as u8, v as i32);
        run = 0;
    }
    if run > 0 {
        f(0, 0);
    }
}

pub(super) struct Written {
    pub data: Vec<u8>,
    pub tables: bool,
}

pub(super) fn write(data: &[u8], hdr: &Header, geo: &Geometry, dc: &[i32], ac: &[[i16; 64]]) -> Option<Written> {
    let ns = geo.nslots;
    let n = geo.nmcu;
    let ri = hdr.ri;
    let td: Vec<usize> = geo.slot_comp.iter().map(|&c| hdr.scan[c].td as usize & 15).collect();
    let ta: Vec<usize> = geo.slot_comp.iter().map(|&c| hdr.scan[c].ta as usize & 15).collect();
    let mut fdc = vec![[0u32; 256]; 16];
    let mut fac = vec![[0u32; 256]; 16];
    let mut preds = [0i32; 4];
    for m in 0..n {
        if ri > 0 && m % ri == 0 {
            preds = [0; 4];
        }
        for s in 0..ns {
            let g = m * ns + s;
            let c = geo.slot_comp[s];
            let diff = dc[g] - preds[c];
            preds[c] = dc[g];
            let cat = category(diff);
            if cat > 11 {
                return None;
            }
            fdc[td[s]][cat as usize] += 1;
            let mut ok = true;
            symbols(&ac[g], |sym, v| {
                if category(v) > 10 {
                    ok = false;
                }
                fac[ta[s]][sym as usize] += 1;
            });
            if !ok {
                return None;
            }
        }
    }
    let mut dc_tables: Vec<Option<HuffTable>> = hdr.dc.to_vec();
    let mut ac_tables: Vec<Option<HuffTable>> = hdr.ac.to_vec();
    let mut fresh = Vec::new();
    for (class, tables, freq) in [(0u8, &mut dc_tables, &fdc), (1u8, &mut ac_tables, &fac)] {
        for id in 0..16 {
            if freq[id].iter().all(|&x| x == 0) {
                continue;
            }
            let fits = tables[id].as_ref().is_some_and(|t| {
                let c = canonical(t);
                (0..256).all(|v| freq[id][v] == 0 || c.len[v] > 0)
            });
            if !fits {
                let t = optimal(&freq[id]);
                fresh.push((class, id as u8, t.clone()));
                tables[id] = Some(t);
            }
        }
    }
    let sos = hdr.scan_start.checked_sub(8 + 2 * hdr.scan.len())?;
    if data.get(sos..sos + 2) != Some(&[0xFF, 0xDA][..]) {
        return None;
    }
    let mut out = Vec::with_capacity(data.len() + 1024);
    out.extend_from_slice(&data[..sos]);
    if !fresh.is_empty() {
        let body: usize = fresh.iter().map(|(_, _, t)| 17 + t.vals.len()).sum();
        out.extend_from_slice(&[0xFF, 0xC4]);
        out.extend_from_slice(&((body + 2) as u16).to_be_bytes());
        for (class, id, t) in &fresh {
            out.push(class << 4 | id);
            out.extend_from_slice(&t.bits);
            out.extend_from_slice(&t.vals);
        }
    }
    out.extend_from_slice(&data[sos..hdr.scan_start]);
    let dcc: Vec<Option<Code>> = dc_tables.iter().map(|t| t.as_ref().map(canonical)).collect();
    let acc: Vec<Option<Code>> = ac_tables.iter().map(|t| t.as_ref().map(canonical)).collect();
    let mut w = Bits { out, acc: 0, n: 0 };
    let mut preds = [0i32; 4];
    for m in 0..n {
        if ri > 0 && m % ri == 0 && m > 0 {
            w.pad();
            w.out.extend_from_slice(&[0xFF, 0xD0 + ((m / ri - 1) % 8) as u8]);
            preds = [0; 4];
        }
        for s in 0..ns {
            let g = m * ns + s;
            let c = geo.slot_comp[s];
            let diff = dc[g] - preds[c];
            preds[c] = dc[g];
            let cat = category(diff);
            let code = dcc[td[s]].as_ref()?;
            w.put(code.code[cat as usize] as u32, code.len[cat as usize] as u32);
            w.put(value_bits(diff, cat), cat);
            let code = acc[ta[s]].as_ref()?;
            symbols(&ac[g], |sym, v| {
                w.put(code.code[sym as usize] as u32, code.len[sym as usize] as u32);
                let s = (sym & 15) as u32;
                w.put(value_bits(v, s), s);
            });
        }
    }
    w.pad();
    w.out.extend_from_slice(&[0xFF, 0xD9]);
    Some(Written {
        data: w.out,
        tables: !fresh.is_empty(),
    })
}
