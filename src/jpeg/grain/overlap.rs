use super::*;
use crate::jpeg::scan::{decode_span, toggle_bit, Kind, Rec, FAR, ZIGZAG};

type Costs = [f64; 4];
type Positions = [usize; 2];

struct Noise {
    bands: [f64; 64],
    grain: [f64; 64],
    variance: f64,
}

fn band(k: usize) -> usize {
    k / 8 + k % 8
}

impl Noise {
    fn learn(q: &Block, b: &[Block], skip: usize, side: usize) -> Option<Self> {
        let mut power = [0.; 64];
        let mut n = 0;
        for block in b
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != skip)
            .skip(side)
            .step_by(2)
            .map(|(_, b)| b)
        {
            n += 1;
            for k in 1..64 {
                power[k] += f64::from(block[k] * q[k]).powi(2);
            }
        }
        if n < 24 {
            return None;
        }
        let scale = q.map(|x| f64::from(x).powi(2));
        let mut noise = Vec::with_capacity(54);
        let mut rings = [0.; 15];
        let mut counts = [0.; 15];
        for k in 1..64 {
            power[k] /= n as f64;
            let energy = power[k] - scale[k] / 12.;
            let i = band(k);
            rings[i] += energy;
            counts[i] += 1.;
            if i >= 4 {
                noise.push(energy);
            }
        }
        noise.sort_unstable_by(f64::total_cmp);
        let variance = (noise[26] + noise[27]) * 0.5;
        if variance < 16. || noise[13] < variance * 0.2 || noise[40] > variance * 3. {
            return None;
        }
        let grain = std::array::from_fn(|k| {
            let var = if band(k) >= 4 {
                variance + scale[k] / 12.
            } else {
                power[k].max(variance)
            };
            scale[k] / var
        });
        let bands = std::array::from_fn(|k| {
            let d = band(k);
            if d == 0 {
                return 0.;
            }
            let signal = (rings[d] / counts[d]).max(0.5 * variance);
            scale[k] / (signal + scale[k] / 12.)
        });
        Some(Self {
            grain,
            bands,
            variance,
        })
    }
    fn anomalies(&self, block: &Block) -> Vec<usize> {
        (1..64)
            .filter(|&k| band(k) >= 4 && f64::from(block[k]).powi(2) * self.grain[k] >= 25.)
            .collect()
    }
}

struct Ranking {
    winner: Option<(Positions, Block)>,
    best: Costs,
    rival: Costs,
    single: Costs,
}
impl Ranking {
    fn new() -> Self {
        Self {
            winner: None,
            best: [f64::INFINITY; 4],
            rival: [f64::INFINITY; 4],
            single: [f64::INFINITY; 4],
        }
    }
    fn add(&mut self, p: Positions, b: Block, cost: Costs) {
        if p[0] == p[1] {
            for i in 0..4 {
                self.single[i] = self.single[i].min(cost[i]);
            }
            return;
        }
        if cost[0] < self.best[0] {
            self.winner = Some((p, b));
            for i in 0..4 {
                self.rival[i] = self.rival[i].min(self.best[i]);
            }
            self.best = cost;
        } else {
            for i in 0..4 {
                self.rival[i] = self.rival[i].min(cost[i]);
            }
        }
    }
    fn finish(self) -> Option<(Positions, Block)> {
        for i in 0..4 {
            if !self.best[i].is_finite()
                || self.best[i] > 80.
                || self.best[i] + 1. >= self.rival[i]
                || self.best[i] + 16. >= self.single[i]
            {
                return None;
            }
        }
        self.winner
    }
}

fn search(
    r: &Repairer,
    g: usize,
    models: &[Noise; 2],
    tries: &mut i64,
) -> Option<(Positions, Block)> {
    let left = r.dc_amplitude(g).0;
    let right = usize::try_from(r.ac_block_stop(g)).ok()?;
    let length = right.checked_sub(left)?;
    if !(8..=192).contains(&length)
        || tries.checked_add((length * (length + 1) / 2) as i64)? > r.max_tries
    {
        return None;
    }
    let mut ranking = Ranking::new();
    let mut rec = Rec::default();
    let mut words = r.d.w.clone();
    let mut budget = 1usize << 20;
    let data = &r.d.buf;
    let dc = r.d.dc[g];
    let pred = if g % r.d.hdr().ri == 0 {
        0
    } else {
        r.d.dc[g - 1]
    };
    for a in left..right {
        if data[a / 8] == 255 {
            continue;
        }
        toggle_bit(&mut words, a);
        for b in a..right {
            if data[b / 8] == 255 {
                continue;
            }
            let x = data[a / 8] ^ (128 >> (a % 8));
            if a / 8 != b / 8 && x == 255 {
                continue;
            }
            let y = if a == b {
                x
            } else if a / 8 == b / 8 {
                x ^ (128 >> (b % 8))
            } else {
                data[b / 8] ^ (128 >> (b % 8))
            };
            if y == 255 {
                continue;
            }
            *tries += 1;
            if b != a {
                toggle_bit(&mut words, b);
            }
            rec.ra.clear();
            rec.rd.clear();
            rec.rp.clear();
            let end = decode_span(
                &words,
                r.d.blk_pos[g],
                g as i64,
                0,
                &mut [pred],
                (g + 1) as i64,
                (g + 1) as i64,
                right as i64,
                &r.sh.ctx,
                &mut rec,
                0,
                None,
                FAR,
                None,
            );
            if b != a {
                toggle_bit(&mut words, b);
            }
            budget = budget.checked_sub(1 + rec.ra.len())?;
            if !matches!(end.kind, Kind::End) || end.pos != right as i64 || rec.rd != [dc] {
                continue;
            }
            let mut block = [0.; 64];
            block[0] = dc as f32;
            let mut scores = [0.; 4];
            for &v in &rec.ra {
                let k = ZIGZAG[((v >> 11) & 63) as usize];
                block[k] = ((v & 2047) - 1024) as f32;
                let power = f64::from(block[k]).powi(2);
                for (i, f) in models.iter().enumerate() {
                    scores[2 * i] += power * f.grain[k];
                    scores[2 * i + 1] += power * f.bands[k];
                }
            }
            ranking.add([a, b], block, scores);
        }
        toggle_bit(&mut words, a);
    }
    ranking.finish()
}

pub(super) struct Evidence {
    fits: [Noise; 2],
    suspect: [usize; 2],
}

pub(super) fn identify(r: &Repairer, blocks: &[Block], g: usize) -> Option<Evidence> {
    let q = &r.qt[0];
    let block = &blocks[g];
    if !(1..64).any(|i| (block[i].abs() - 0.5) * q[i] > 1025.)
        || !r.impossible_blocks(&[g], &r.pix[g..=g])
    {
        return None;
    }
    let fits = [
        Noise::learn(q, blocks, g, 0)?,
        Noise::learn(q, blocks, g, 1)?,
    ];
    if (fits[0].variance - fits[1].variance).abs() > 0.35 * fits[0].variance.min(fits[1].variance) {
        return None;
    }
    let suspect = fits[0].anomalies(block);
    if suspect.len() != 2 || fits[1].anomalies(block) != suspect {
        return None;
    }
    Some(Evidence {
        fits,
        suspect: suspect.try_into().ok()?,
    })
}

pub(super) fn resolve(
    r: &Repairer,
    blocks: &[Block],
    g: usize,
    Evidence { fits, suspect }: Evidence,
    tries: &mut i64,
) -> Option<Verified> {
    let block = &blocks[g];
    let old = edges(r, g, &r.pix[g])?;
    let (positions, b) = search(r, g, &fits, tries)?;
    if (1..64).any(|k| band(k) < 4 && b[k] != block[k])
        || suspect.iter().any(|&k| b[k] == block[k])
        || fits.iter().any(|f| !f.anomalies(&b).is_empty())
    {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    let mut flips = Vec::new();
    for pos in positions {
        let at = r.d.start + *r.raw_index().get(pos / 8)?;
        let bit = (pos % 8) as u8;
        bytes[at] ^= 128 >> bit;
        flips.push((at, bit));
    }
    if flips[0].0 == flips[1].0 {
        return None;
    }
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    let mut expected = blocks.to_vec();
    expected[g] = b;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.coef_array() != expected
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) != Some(true)
        || edit_vote::contradiction(&fixed)
        || motifs::encode(&fixed, &expected)? != bytes
    {
        return None;
    }
    for &(at, bit) in &flips {
        if bit_consensus::amplitudes(&fixed, at)? & (128 >> bit) != 0 {
            return None;
        }
    }
    let new = edges(r, g, &fixed.pix[g])?;
    if (0..3).any(|i| new[i] * 4. >= old[i]) {
        return None;
    }
    Some(Verified {
        bytes,
        flips,
        why: "two code changes remove an impossible spectral peak and restore the local grain",
    })
}
