const P: [u64; 5] = [0x9e3779b185ebca87, 0xc2b2ae3d27d4eb4f, 0x165667b19e3779f9, 0x85ebca77c2b2ae63, 0x27d4eb2f165667c5];

fn word(d: &[u8]) -> u64 {
    u64::from_le_bytes([d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7]])
}

fn round(a: u64, v: u64) -> u64 {
    a.wrapping_add(v.wrapping_mul(P[1])).rotate_left(31).wrapping_mul(P[0])
}

#[derive(Clone, Copy)]
pub struct Hash {
    lanes: [u64; 4],
    pub done: usize,
    pub skip: usize,
}

impl Hash {
    pub fn new() -> Self {
        Hash { lanes: [P[0].wrapping_add(P[1]), P[1], 0, 0u64.wrapping_sub(P[0])], done: 0, skip: 0 }
    }

    pub fn eat(&mut self, d: &[u8]) {
        while self.done + 32 <= d.len() {
            let s = &d[self.done..self.done + 32];
            for (k, l) in self.lanes.iter_mut().enumerate() {
                *l = round(*l, word(&s[8 * k..]));
            }
            self.done += 32;
        }
    }

    pub fn end(mut self, d: &[u8]) -> u64 {
        self.eat(d);
        let l = self.lanes;
        let mut h = if self.skip + d.len() >= 32 {
            let mut h = l[0].rotate_left(1).wrapping_add(l[1].rotate_left(7)).wrapping_add(l[2].rotate_left(12)).wrapping_add(l[3].rotate_left(18));
            for v in l {
                h = (h ^ round(0, v)).wrapping_mul(P[0]).wrapping_add(P[3]);
            }
            h
        } else {
            P[4]
        };
        h = h.wrapping_add((self.skip + d.len()) as u64);
        let mut r = &d[self.done..];
        while r.len() >= 8 {
            h = (h ^ round(0, word(r))).rotate_left(27).wrapping_mul(P[0]).wrapping_add(P[3]);
            r = &r[8..];
        }
        if r.len() >= 4 {
            let v = u32::from_le_bytes([r[0], r[1], r[2], r[3]]) as u64;
            h = (h ^ v.wrapping_mul(P[0])).rotate_left(23).wrapping_mul(P[1]).wrapping_add(P[2]);
            r = &r[4..];
        }
        for &b in r {
            h = (h ^ (b as u64).wrapping_mul(P[4])).rotate_left(11).wrapping_mul(P[0]);
        }
        h = (h ^ h >> 33).wrapping_mul(P[1]);
        h = (h ^ h >> 29).wrapping_mul(P[2]);
        h ^ h >> 32
    }
}
