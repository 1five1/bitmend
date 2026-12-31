const START: [u32; 8] = [0x6a09_e667, 0xbb67_ae85, 0x3c6e_f372, 0xa54f_f53a, 0x510e_527f, 0x9b05_688c, 0x1f83_d9ab, 0x5be0_cd19];
const ORDER: [[usize; 16]; 10] = [
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    [14, 10, 4, 8, 9, 15, 13, 6, 1, 12, 0, 2, 11, 7, 5, 3],
    [11, 8, 12, 0, 5, 2, 15, 13, 10, 14, 3, 6, 7, 1, 9, 4],
    [7, 9, 3, 1, 13, 12, 11, 14, 2, 6, 5, 10, 4, 0, 15, 8],
    [9, 0, 5, 7, 2, 4, 10, 15, 14, 1, 11, 12, 6, 8, 3, 13],
    [2, 12, 6, 10, 0, 11, 8, 3, 4, 13, 7, 5, 15, 14, 1, 9],
    [12, 5, 1, 15, 14, 13, 4, 10, 0, 7, 6, 3, 9, 2, 8, 11],
    [13, 11, 7, 14, 12, 1, 3, 9, 5, 0, 15, 4, 8, 6, 2, 10],
    [6, 15, 14, 9, 11, 3, 0, 8, 12, 2, 13, 7, 1, 4, 10, 5],
    [10, 2, 8, 4, 7, 6, 1, 5, 15, 11, 9, 14, 3, 12, 13, 0],
];
const MIXES: [[usize; 4]; 8] =
    [[0, 4, 8, 12], [1, 5, 9, 13], [2, 6, 10, 14], [3, 7, 11, 15], [0, 5, 10, 15], [1, 6, 11, 12], [2, 7, 8, 13], [3, 4, 9, 14]];
const LEAVES: usize = 8;
const BLOCK: usize = 64;
const GROUP: usize = LEAVES * BLOCK;
const HELD: usize = 2 * GROUP - BLOCK;

type State<const N: usize> = [[u32; N]; 8];

#[inline(always)]
fn mix<const N: usize>(state: &mut State<N>, words: &[[u32; N]; 16], count: u64, last: [u32; 2]) {
    let more = [count as u32, (count >> 32) as u32, last[0], last[1]];
    let mut v: [[u32; N]; 16] = std::array::from_fn(|n| match n {
        0..8 => state[n],
        8..12 => [START[n - 8]; N],
        _ => [START[n - 8] ^ more[n - 12]; N],
    });
    for order in &ORDER {
        for ([a, b, c, d], words_at) in MIXES.iter().map(|mix| *mix).zip(order.as_chunks::<2>().0) {
            for (word, turns) in words_at.iter().zip([[16, 12], [8, 7]]) {
                for n in 0..N {
                    v[a][n] = v[a][n].wrapping_add(v[b][n]).wrapping_add(words[*word][n]);
                    v[d][n] = (v[d][n] ^ v[a][n]).rotate_right(turns[0]);
                }
                for n in 0..N {
                    v[c][n] = v[c][n].wrapping_add(v[d][n]);
                    v[b][n] = (v[b][n] ^ v[c][n]).rotate_right(turns[1]);
                }
            }
        }
    }
    for (n, state) in state.iter_mut().enumerate() {
        for lane in 0..N {
            state[lane] ^= v[n][lane] ^ v[n + 8][lane];
        }
    }
}

#[inline(always)]
fn groups(state: &mut State<LEAVES>, bytes: &[u8], mut count: u64) {
    for group in bytes.as_chunks::<GROUP>().0 {
        let words: [[u32; LEAVES]; 16] = std::array::from_fn(|n| std::array::from_fn(|leaf| word(&group[leaf * BLOCK..], n)));
        count += BLOCK as u64;
        mix(state, &words, count, [0; 2]);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn groups_wide(state: &mut State<LEAVES>, bytes: &[u8], count: u64) {
    groups(state, bytes, count);
}

fn word(bytes: &[u8], n: usize) -> u32 {
    u32::from_le_bytes([bytes[4 * n], bytes[4 * n + 1], bytes[4 * n + 2], bytes[4 * n + 3]])
}

fn new_state(node: u32, depth: u32) -> [u32; 8] {
    let mut state = START;
    state[0] ^= 32 | (LEAVES as u32) << 16 | 2 << 24;
    state[2] ^= node;
    state[3] ^= depth << 16 | 32 << 24;
    state
}

fn end(state: [u32; 8], mut count: u64, mut bytes: &[u8], last_node: bool) -> [u8; 32] {
    let mut state = state.map(|word| [word]);
    loop {
        let len = bytes.len().min(BLOCK);
        let last = bytes.len() <= BLOCK;
        let mut block = [0; BLOCK];
        block[..len].copy_from_slice(&bytes[..len]);
        bytes = &bytes[len..];
        count += len as u64;
        let marks = [last, last && last_node].map(|mark| if mark { u32::MAX } else { 0 });
        mix(&mut state, &std::array::from_fn(|n| [word(&block, n)]), count, marks);
        if last {
            break;
        }
    }
    let mut sum = [0; 32];
    for (bytes, [word]) in sum.as_chunks_mut::<4>().0.iter_mut().zip(state) {
        *bytes = word.to_le_bytes();
    }
    sum
}

pub(super) struct Blake {
    state: State<LEAVES>,
    count: u64,
    held: Vec<u8>,
}

impl Blake {
    pub fn new() -> Self {
        let leaves: [[u32; 8]; LEAVES] = std::array::from_fn(|leaf| new_state(leaf as u32, 0));
        Blake { state: std::array::from_fn(|n| leaves.map(|leaf| leaf[n])), count: 0, held: Vec::with_capacity(2 * GROUP) }
    }

    fn take_in(&mut self, bytes: &[u8]) {
        #[cfg(target_arch = "x86_64")]
        if is_x86_feature_detected!("avx2") {
            unsafe { groups_wide(&mut self.state, bytes, self.count) };
            self.count += (bytes.len() / LEAVES) as u64;
            return;
        }
        groups(&mut self.state, bytes, self.count);
        self.count += (bytes.len() / LEAVES) as u64;
    }

    pub fn update(&mut self, mut bytes: &[u8]) {
        while !self.held.is_empty() && self.held.len() + bytes.len() > HELD {
            let more = GROUP.saturating_sub(self.held.len());
            self.held.extend_from_slice(&bytes[..more]);
            bytes = &bytes[more..];
            let group: [u8; GROUP] = *self.held.first_chunk().unwrap();
            self.held.drain(..GROUP);
            self.take_in(&group);
        }
        if self.held.is_empty() {
            let (whole, rest) = bytes.split_at(bytes.len().saturating_sub(HELD).div_ceil(GROUP) * GROUP);
            self.take_in(whole);
            bytes = rest;
        }
        self.held.extend_from_slice(bytes);
    }

    pub fn finish(self) -> [u8; 32] {
        let mut leaves = Vec::with_capacity(LEAVES * 32);
        for leaf in 0..LEAVES {
            let bytes: Vec<u8> = self.held.chunks(BLOCK).skip(leaf).step_by(LEAVES).flatten().copied().collect();
            let state = std::array::from_fn(|n| self.state[n][leaf]);
            leaves.extend_from_slice(&end(state, self.count, &bytes, leaf == LEAVES - 1));
        }
        end(new_state(0, 1), 0, &leaves, true)
    }
}
