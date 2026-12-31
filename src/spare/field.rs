pub(super) struct Field {
    exp: [u8; 512],
    log: [u8; 256],
}

impl Field {
    pub fn new() -> Self {
        let (mut exp, mut log) = ([0u8; 512], [0u8; 256]);
        let mut v = 1u16;
        for i in 0..255 {
            exp[i] = v as u8;
            exp[i + 255] = v as u8;
            log[v as usize] = i as u8;
            v <<= 1;
            if v & 256 != 0 {
                v ^= 0x11d;
            }
        }
        Field { exp, log }
    }
    pub fn times(&self, a: u8, b: u8) -> u8 {
        if a == 0 || b == 0 {
            0
        } else {
            self.exp[self.log[a as usize] as usize + self.log[b as usize] as usize]
        }
    }
    pub fn inverse(&self, a: u8) -> u8 {
        self.exp[255 - self.log[a as usize] as usize]
    }
    pub fn weight(&self, spare: usize, data: usize) -> u8 {
        self.inverse((255 - spare) as u8 ^ data as u8)
    }
    pub fn add(&self, to: &mut [u8], from: &[u8], by: u8) {
        let mut table = [0u8; 256];
        for (i, v) in table.iter_mut().enumerate() {
            *v = self.times(i as u8, by);
        }
        to.iter_mut().zip(from).for_each(|(a, &b)| *a ^= table[b as usize]);
    }
    pub fn solve(&self, spares: &[usize], lost: &[usize], right: &mut [Vec<u8>]) -> Option<()> {
        let n = lost.len();
        let mut rows: Vec<Vec<u8>> = spares.iter().map(|&s| lost.iter().map(|&d| self.weight(s, d)).collect()).collect();
        for c in 0..n {
            let p = (c..n).find(|&r| rows[r][c] != 0)?;
            rows.swap(c, p);
            right.swap(c, p);
            let by = self.inverse(rows[c][c]);
            rows[c].iter_mut().for_each(|v| *v = self.times(*v, by));
            right[c].iter_mut().for_each(|v| *v = self.times(*v, by));
            for r in 0..n {
                let by = rows[r][c];
                if r == c || by == 0 {
                    continue;
                }
                let (row, line) = (rows[c].clone(), right[c].clone());
                self.add(&mut rows[r], &row, by);
                self.add(&mut right[r], &line, by);
            }
        }
        Some(())
    }
}
