use crate::jpeg::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair,
    edge_extension::containing_block,
    edit_vote, feasible, motifs,
    scan::{idct_block, Block},
    surface, Repairer,
};
mod axial;
mod crest;
mod radial;
mod sign;

type Vector = [f64; 6];
type Flip = (usize, u8);

fn observe(values: &[f32], i: usize, stride: usize) -> (Vector, f64) {
    let pair = |d| f64::from(values[i - d]) + f64::from(values[i + d]);
    (
        [
            1.,
            pair(1),
            pair(stride),
            pair(2),
            pair(2 * stride),
            pair(stride - 1) + pair(stride + 1),
        ],
        values[i] as f64,
    )
}
fn dot(a: Vector, b: Vector) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

#[derive(Default)]
struct Fit {
    gram: [Vector; 6],
    rhs: Vector,
    sum: f64,
    n: usize,
}

impl Fit {
    fn add(&mut self, (v, y): (Vector, f64)) {
        for k in 0..6 {
            self.rhs[k] += v[k] * y;
            for i in 0..6 {
                self.gram[k][i] += v[k] * v[i];
            }
        }
        self.n += 1;
        self.sum += y * y;
    }
    fn model(self) -> Option<Model> {
        let n = self.n as f64;
        if self.n < 256 || self.sum - self.rhs[0].powi(2) / n < 16. * 16. * n {
            return None;
        }
        let inv = surface::inverse(self.gram)?;
        let coef = inv.map(|row| dot(row, self.rhs));
        let variance = (self.sum - dot(coef, self.rhs)) / n;
        if !(0.05..=6.25).contains(&variance)
            || coef[1..].iter().any(|w| !w.is_finite() || w.abs() > 1.)
        {
            return None;
        }
        Some(Model { coef, variance })
    }
}

struct Model {
    coef: Vector,
    variance: f64,
}
impl Model {
    fn residual(&self, v: (Vector, f64)) -> f64 {
        (dot(self.coef, v.0) - v.1).powi(2) / self.variance
    }
}

fn train(r: &Repairer, s: usize, skip: &[usize], side: Option<usize>) -> Option<Model> {
    let geo = r.geo();
    let mut fit = Fit::default();
    for m in 0..r.d.n {
        let iv = m / r.d.hdr().ri;
        if m % geo.mcux >= geo.x / 8
            || m / geo.mcux >= geo.y / 8
            || skip.contains(&iv)
            || side.is_some_and(|v| v != iv % 2)
        {
            continue;
        }
        let b = &r.pix[3 * m + s];
        for y in 2..6 {
            for x in 2..6 {
                fit.add(observe(b, y * 8 + x, 8));
            }
        }
    }
    fit.model()
}

struct Patch {
    values: [f32; 256],
    x: std::ops::Range<usize>,
    y: std::ops::Range<usize>,
}
impl Patch {
    fn new(r: &Repairer, s: usize, m: usize, held: Option<usize>) -> Option<Self> {
        Self::excluding(r, s, m, held.as_slice())
    }

    fn excluding(r: &Repairer, s: usize, m: usize, held: &[usize]) -> Option<Self> {
        let geo = r.geo();
        let (x, y) = (m % geo.mcux * 8, m / geo.mcux * 8);
        if x + 8 > geo.x || y + 8 > geo.y {
            return None;
        }
        let mut values = [0.; 256];
        for j in 4usize.saturating_sub(y)..16.min(geo.y - y + 4) {
            for i in 4usize.saturating_sub(x)..16.min(geo.x - x + 4) {
                let (u, v) = (x + i - 4, y + j - 4);
                let tile = v / 8 * geo.mcux + u / 8;
                if held.contains(&(tile / r.d.hdr().ri)) {
                    return None;
                }
                values[j * 16 + i] = r.pix[3 * tile + s][v % 8 * 8 + u % 8];
            }
        }
        let range = |start: usize, size: usize| {
            2.max(6usize.saturating_sub(start))..14.min(size - start + 2)
        };
        Some(Self {
            values,
            x: range(x, geo.x),
            y: range(y, geo.y),
        })
    }
    fn fill(&mut self, b: &Block) {
        for j in 0..8 {
            self.values[68 + 16 * j..76 + 16 * j].copy_from_slice(&b[j * 8..j * 8 + 8]);
        }
    }
    fn loss(&self, f: &Model, inside: bool) -> f64 {
        let mut total = 0.;
        let mut n = 0;
        for y in self.y.clone() {
            for x in self.x.clone() {
                if inside && (!(4..12).contains(&x) || !(4..12).contains(&y)) {
                    continue;
                }
                total += f.residual(observe(&self.values, 16 * y + x, 16));
                n += 1;
            }
        }
        total / n as f64
    }
}

fn locate(r: &Repairer, s: usize, prior: Option<usize>) -> Option<usize> {
    let pilot = train(r, s, prior.as_slice(), None)?;
    let mut peak = 0.;
    let mut next = 0.;
    let mut pick = None;
    for m in 0..r.d.n {
        let Some(patch) = Patch::new(r, s, m, prior) else {
            continue;
        };
        let loss = patch.loss(&pilot, true);
        if loss > peak {
            next = peak;
            peak = loss;
            pick = Some(m);
        } else if loss > next {
            next = loss;
        }
    }
    (peak >= 12. && peak > 1.25 * next).then_some(pick?)
}

struct Budget<'a> {
    tries: &'a mut i64,
    limit: i64,
    incomplete: bool,
}

impl Budget<'_> {
    fn require(&mut self, possible: bool) -> Option<()> {
        self.incomplete |= !possible;
        (!self.incomplete).then_some(())
    }

    fn fits(&mut self, amount: i64) -> Option<()> {
        self.require(
            amount > 0
                && self
                    .tries
                    .checked_add(amount)
                    .is_some_and(|v| v <= self.limit),
        )
    }

    fn options(&mut self, r: &mut Repairer, g: usize) -> Option<(Vec<Flip>, Vec<Block>)> {
        let span = r.ac_block_stop(g) - r.d.blk_pos[g];
        self.require((1..=512).contains(&span))?;
        self.fits(span)?;
        r.blkpos_init();
        let (bits, blocks, used) = r.aligned_ac_options(g, r.raw_index());
        *self.tries += used;
        self.require(
            *self.tries <= self.limit && blocks.len() <= 256 && bits.len() == blocks.len(),
        )?;
        Some((bits, blocks))
    }
}

fn propose(
    r: &mut Repairer,
    s: usize,
    m: usize,
    prior: Option<usize>,
    budget: &mut Budget,
) -> Option<Correction> {
    let mut omit = vec![m / r.d.hdr().ri];
    omit.extend(prior);
    let fits = [train(r, s, &omit, Some(0))?, train(r, s, &omit, Some(1))?];
    if (1..6).any(|k| (fits[0].coef[k] - fits[1].coef[k]).abs() > 0.12) {
        return None;
    }
    let mut patch = Patch::new(r, s, m, prior)?;
    let before = fits.each_ref().map(|fit| patch.loss(fit, false));
    let g = m * 3 + s;
    let (bits, blocks) = budget.options(r, g)?;
    let mut best = None;
    let mut costs = [f64::INFINITY; 2];
    let mut rivals = [f64::INFINITY; 2];
    for ((at, bit), block) in bits.into_iter().zip(blocks) {
        if r.data[at] == 255 || r.data[at] ^ (128 >> bit) == 255 {
            continue;
        }
        patch.fill(&idct_block(&block, &r.qt[s]));
        let score = fits.each_ref().map(|fit| patch.loss(fit, false));
        if score[0] < costs[0] {
            for i in 0..2 {
                rivals[i] = rivals[i].min(costs[i]);
            }
            best = Some((at, bit, block));
            costs = score;
        } else {
            for i in 0..2 {
                rivals[i] = rivals[i].min(score[i]);
            }
        }
    }
    let (offset, bit, block) = best?;
    if (0..2).any(|i| costs[i] > 4. || 4. * costs[i] > before[i] || 1.25 * costs[i] > rivals[i])
        || bit_consensus::amplitudes(r, offset)? & (128 >> bit) != 0
    {
        return None;
    }
    let mut expected = r.d.coef_array();
    if (1..64).filter(|&k| expected[g][k] != block[k]).count() < 4
        || motifs::encode(r, &expected)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    expected[g] = block;
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    let check = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !byte_repair::complete(&check)
        || check.d.blk_pos != r.d.blk_pos
        || check.d.dc != r.d.dc
        || check.d.coef_array() != expected
        || check.first_conflict().is_some()
        || feasible::conflicts(&check, m)
        || edit_vote::consistency(&check) == Some(false)
        || edit_vote::contradiction(&check)
        || motifs::encode(&check, &expected)? != bytes
        || byte_evidence::score_range(&check, m, m + 1)? >= byte_evidence::score_range(r, m, m + 1)?
    {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}

pub(in crate::jpeg) fn repair(
    r: &mut Repairer,
    prior: Option<Flip>,
    broken: bool,
    tries: &mut i64,
) -> Result<Option<Correction>, ()> {
    let hdr = r.d.hdr();
    if !byte_repair::complete(r)
        || *tries >= r.max_tries
        || r.ns != 3
        || r.geo().hv != [(1, 1); 3]
        || !(64..=224).contains(&r.d.n)
        || r.d.iv.len() < 8
        || !(1..=16).contains(&hdr.ri)
        || r.data.len() > 1 << 20
        || r.d.buf.len() > 32768
        || !hdr.allow_ycbcr
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !hdr.scan.iter().map(|c| c.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|c| c.id).eq([1, 2, 3])
        || r.d.ac.len() < 8 * r.d.n
    {
        return Ok(None);
    }
    let touched = match prior {
        Some((at, k)) => Some(containing_block(r, at, k).ok_or(())?),
        None => None,
    };
    let held = touched.map(|g| g / 3 / hdr.ri);
    let mut budget = Budget {
        tries,
        limit: r.max_tries,
        incomplete: false,
    };
    let mut answer = None;
    for s in 1..=2 {
        if r.qt[s][0] > 8. || r.qt[s][63] > 32. {
            continue;
        }
        let code = locate(r, s, held).and_then(|m| propose(r, s, m, held, &mut budget));
        let sign = held.and_then(|h| sign::second(r, s, h, &mut budget));
        let axial = touched
            .filter(|_| broken)
            .and_then(|g| axial::second(r, s, g, &mut budget));
        if budget.incomplete {
            return Err(());
        }
        for fix in [code, sign, axial].into_iter().flatten() {
            if answer.replace(fix).is_some() {
                return Err(());
            }
        }
    }
    if prior.is_none() && !broken {
        let envelope = crest::repair(r, &mut budget);
        let rings = radial::repair(r, &mut budget);
        for fix in [envelope, rings].into_iter().flatten() {
            if answer.replace(fix).is_some() {
                return Err(());
            }
        }
    }
    if budget.incomplete {
        return Err(());
    }
    Ok(answer)
}
