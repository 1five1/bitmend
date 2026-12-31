use crate::jpeg::{
    ac_repeat::Correction,
    bit_consensus, byte_evidence, byte_repair,
    edge_extension::containing_block,
    edit_vote, feasible, motifs,
    scan::{dct_basis, idct_block, Block},
    surface, Repairer,
};

mod axial;
pub(in crate::jpeg) mod cosine_guard;
pub(in crate::jpeg) mod displaced;
mod edge;
pub(in crate::jpeg) mod field;
pub(in crate::jpeg) mod mixed;
mod shift;

type Triple = [f64; 3];
type Flip = (usize, u8);
const RGB: [Triple; 3] = [[1., 0., 1.402], [1., -0.344136, -0.714136], [1., 1.772, 0.]];

fn dot(a: Triple, b: Triple) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn rgb(p: Triple) -> Triple {
    RGB.map(|row| dot(row, p))
}

fn sample(blocks: &[Block], i: usize) -> Triple {
    std::array::from_fn(|c| f64::from(blocks[c][i]))
}

fn outside(v: f64) -> f64 {
    ((v + 0.5).abs() - 127.5).max(0.)
}

#[derive(Clone, Copy)]
struct Site {
    m: usize,
    interval: usize,
    x: f64,
    y: f64,
    weight: f64,
}

pub(super) fn unclipped(tile: &[Block]) -> bool {
    (0..64).all(|i| rgb(sample(tile, i)).iter().all(|&v| outside(v) == 0.))
}

fn sites(r: &Repairer) -> Vec<Site> {
    let geo = r.geo();
    let mut out = Vec::new();
    for m in 0..r.d.n {
        let (x, y) = (m % geo.mcux, m / geo.mcux);
        if x >= geo.x / 8 || y >= geo.y / 8 {
            continue;
        }
        let pixels = &r.pix[m * 3..][..3];
        let clipped = (0..64)
            .map(|i| {
                rgb(sample(pixels, i))
                    .iter()
                    .filter(|&&v| outside(v) > 0.)
                    .count()
            })
            .sum::<usize>();
        out.push(Site {
            m,
            interval: m / r.d.hdr().ri,
            x: 8. * x as f64 + 4. - 0.5 * geo.x as f64,
            y: 8. * y as f64 + 4. - 0.5 * geo.y as f64,
            weight: 1. / (1. + clipped as f64),
        });
    }
    out
}

struct Noise {
    freq: [Triple; 64],
    spatial: [Triple; 64],
    slope: [f64; 8],
}
impl Noise {
    fn new(q: &[Block]) -> Self {
        let freq: [Triple; 64] = std::array::from_fn(|k| {
            std::array::from_fn(|c| (f64::from(q[c][k]).powi(2) + 1.) / 12.)
        });
        let d = dct_basis();
        let mut spatial = [[0.; 3]; 64];
        for (i, sample) in spatial.iter_mut().enumerate() {
            for (k, band) in freq.iter().enumerate() {
                let w = (f64::from(d[i / 8 * 8 + k / 8]) * f64::from(d[i % 8 * 8 + k % 8])).powi(2);
                for c in 0..3 {
                    sample[c] += w * band[c];
                }
            }
        }
        let slope = std::array::from_fn(|u| {
            (0..8)
                .map(|i| (i as f64 - 3.5) * f64::from(d[i * 8 + u]) * 8f64.sqrt())
                .sum()
        });
        Self {
            freq,
            spatial,
            slope,
        }
    }

    fn coord(&self, tile: Site, k: usize) -> Triple {
        if k == 0 {
            [8. * tile.x, 8. * tile.y, 8.]
        } else if k < 8 {
            [self.slope[k], 0., 0.]
        } else if k % 8 == 0 {
            [0., self.slope[k / 8], 0.]
        } else {
            [0.; 3]
        }
    }
}

#[derive(Clone, Copy)]
struct Plane {
    normal: Triple,
    tilt: Triple,
}

impl Plane {
    fn fit(
        noise: &Noise,
        blocks: &[Block],
        cells: &[Site],
        side: usize,
        omit: Option<usize>,
    ) -> Option<Self> {
        let train: Vec<_> = cells
            .iter()
            .copied()
            .filter(|s| s.interval % 2 == side && Some(s.interval) != omit)
            .collect();
        Self::learn(noise, blocks, train)
    }

    fn learn(noise: &Noise, blocks: &[Block], train: Vec<Site>) -> Option<Self> {
        if train.len() < 20 || train.iter().filter(|s| s.weight == 1.).count() < 4 {
            return None;
        }
        let mut plane = Self {
            normal: [1., 0., 0.],
            tilt: [0.; 3],
        };
        let mut weights: Vec<_> = train.iter().map(|s| s.weight).collect();
        for pass in 0..4 {
            let w = noise.freq.map(|v| 1. / dot(v, plane.normal.map(|x| x * x)));
            let mut a = [[0.; 6]; 6];
            let mut b = [0.; 5];
            for (&s, &weight) in train.iter().zip(&weights) {
                let tile = &blocks[3 * s.m..];
                for k in 0..64 {
                    let [x, y, one] = noise.coord(s, k);
                    let [l, cb, cr] = sample(tile, k);
                    let row = [cb, cr, x, y, one];
                    let n = if k == 0 {
                        5
                    } else if k < 8 {
                        3
                    } else if k % 8 == 0 {
                        4
                    } else {
                        2
                    };
                    for i in 0..n {
                        let u = weight * w[k] * row[i];
                        b[i] += u * l;
                        for j in 0..=i {
                            a[i][j] += u * row[j];
                        }
                    }
                }
            }
            let scale: [f64; 5] = std::array::from_fn(|i| a[i][i].sqrt());
            if scale.iter().any(|&x| !x.is_finite() || x < 1e-6) {
                return None;
            }
            for i in 0..5 {
                for j in 0..=i {
                    a[i][j] /= scale[i] * scale[j];
                    a[j][i] = a[i][j];
                }
            }
            a[5][5] = 1.;
            let inv = surface::inverse(a)?;
            if (0..5).any(|i| !(0.99..=256.).contains(&inv[i][i])) {
                return None;
            }
            let beta: [f64; 5] = std::array::from_fn(|i| {
                (0..5).map(|j| inv[i][j] * b[j] / scale[j]).sum::<f64>() / scale[i]
            });
            if !beta.iter().all(|v| v.is_finite()) {
                return None;
            }
            plane.normal = [1., -beta[0], -beta[1]];
            plane.tilt = [beta[2], beta[3], beta[4]];
            if pass < 3 {
                for (j, &s) in train.iter().enumerate() {
                    let tile = &blocks[3 * s.m..];
                    let loss: f64 = (0..64)
                        .map(|k| {
                            let residual = dot(plane.normal, sample(tile, k))
                                - dot(plane.tilt, noise.coord(s, k));
                            w[k] * residual * residual
                        })
                        .sum();
                    weights[j] = s.weight * (64. / loss.max(64.));
                }
            }
        }
        if plane.normal[1..]
            .iter()
            .any(|v| !(0.01..=2.).contains(&v.abs()))
        {
            return None;
        }
        Some(plane)
    }

    fn agrees(self, other: Self, cells: &[Site]) -> bool {
        (1..3).all(|i| {
            let (a, b) = (self.normal[i], other.normal[i]);
            (a - b).abs() <= 0.2 * a.abs().min(b.abs())
        }) && cells.iter().all(|s| {
            let p = [s.x, s.y, 1.];
            (dot(self.tilt, p) - dot(other.tilt, p)).abs() < 2.
        })
    }

    fn signs(self) -> Option<Triple> {
        let [_, u, v] = self.normal;
        let g = (1. - u / 1.772 - v / 1.402) / (1. + 0.344136 / 1.772 + 0.714136 / 1.402);
        let weights = [(v + 0.714136 * g) / 1.402, g, (u + 0.344136 * g) / 1.772];
        weights
            .iter()
            .all(|x| x.abs() > 0.01)
            .then(|| weights.map(f64::signum))
    }
}

#[derive(Clone, Copy, Default)]
struct Face {
    inv_rgb: f64,
    rgb_slope: f64,
    plane_slope: f64,
    inv_rgb_cond: f64,
    inv_plane_cond: f64,
    sign: f64,
}
#[derive(Clone, Copy, Default)]
struct Metric {
    inv_plane: f64,
    faces: [Face; 3],
}

impl Metric {
    fn new(normal: Triple, signs: Triple, v: Triple) -> Option<Self> {
        let pv = dot(normal.map(|x| x * x), v);
        let mut metric = Self {
            inv_plane: pv.recip(),
            ..Self::default()
        };
        for j in 0..3 {
            let channel = RGB[j];
            let cv = dot(channel.map(|x| x * x), v);
            let cov = dot(std::array::from_fn(|k| channel[k] * normal[k]), v);
            let fraction = 1. - cov * cov / (pv * cv);
            if !fraction.is_finite() || fraction < 1e-4 {
                return None;
            }
            metric.faces[j] = Face {
                inv_rgb: cv.recip(),
                rgb_slope: cov / pv,
                plane_slope: cov / cv,
                inv_rgb_cond: (cv * fraction).recip(),
                inv_plane_cond: (pv * fraction).recip(),
                sign: signs[j],
            };
        }
        Some(metric)
    }

    fn pixel(&self, rgb: Triple, z: f64) -> (f64, f64) {
        let mut clipped = f64::INFINITY;
        let mut unbounded = 0f64;
        let mut excess = 0f64;
        for (v, f) in rgb.into_iter().zip(self.faces.iter()) {
            excess = excess.max(outside(v).powi(2) * f.inv_rgb);
            unbounded = unbounded.max(outside(v - z * f.rgb_slope).powi(2) * f.inv_rgb_cond);
            for s in [-1., 1.] {
                let gap = v + 0.5 - s * 127.5;
                let violation = (s * f.sign * (z - gap * f.plane_slope)).max(0.);
                clipped =
                    clipped.min(gap * gap * f.inv_rgb + violation * violation * f.inv_plane_cond);
            }
        }
        let ordinary = z * z * self.inv_plane + unbounded;
        (ordinary.min(clipped).max(excess), excess)
    }
}

#[derive(Clone, Copy, Default)]
struct Cost {
    joint: f64,
    peak: f64,
    overflow: f64,
}

struct Model {
    plane: Plane,
    metric: [Metric; 64],
}
impl Model {
    fn new(noise: &Noise, plane: Plane) -> Option<Self> {
        let signs = plane.signs()?;
        let mut metric = [Metric::default(); 64];
        for (i, m) in metric.iter_mut().enumerate() {
            *m = Metric::new(plane.normal, signs, noise.spatial[i])?;
        }
        Some(Self { plane, metric })
    }

    fn score(&self, s: Site, tile: &[Block]) -> Cost {
        self.score_on(s, tile, |_| true)
    }

    fn score_on(&self, s: Site, tile: &[Block], visible: impl Fn(usize) -> bool) -> Cost {
        let mut cost = Cost::default();
        let center = dot(self.plane.tilt, [s.x, s.y, 1.]);
        for i in 0..64 {
            if !visible(i) {
                continue;
            }
            let yuv = sample(tile, i);
            let trend = center
                + self.plane.tilt[0] * ((i % 8) as f64 - 3.5)
                + self.plane.tilt[1] * ((i / 8) as f64 - 3.5);
            let (joint, excess) =
                self.metric[i].pixel(rgb(yuv), dot(self.plane.normal, yuv) - trend);
            cost.joint += joint;
            cost.peak = cost.peak.max(joint);
            cost.overflow += excess;
        }
        cost
    }
}

fn models(
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    omit: Option<usize>,
) -> Option<[Model; 2]> {
    let a = Plane::fit(noise, coef, cells, 0, omit)?;
    let b = Plane::fit(noise, coef, cells, 1, omit)?;
    if !a.agrees(b, cells) || a.signs()? != b.signs()? {
        return None;
    }
    Some([Model::new(noise, a)?, Model::new(noise, b)?])
}

fn locate(r: &Repairer, cells: &[Site], fits: &[Model; 2]) -> Option<Site> {
    let mut top = 0.;
    let mut next = 0.;
    let mut answer = None;
    for &s in cells {
        let value = fits[1 - s.interval % 2].score(s, &r.pix[s.m * 3..]).joint;
        if value > top {
            next = top;
            top = value;
            answer = Some(s);
        } else {
            next = f64::max(next, value);
        }
    }
    (top > 96. && top > 2. * next).then_some(answer?)
}

#[derive(Clone, Copy)]
struct Control {
    typical: f64,
    upper: f64,
    peak: f64,
}
impl Control {
    fn learn(mut values: Vec<Cost>) -> Option<Self> {
        if values.len() < 20 {
            return None;
        }
        values.sort_unstable_by(|a, b| a.joint.total_cmp(&b.joint));
        let typical = values[values.len() / 2].joint;
        let upper = values.last()?.joint;
        let peak = values.iter().map(|s| s.peak).fold(0., f64::max);
        if !(2.0..=40.).contains(&typical) || upper > 96. || peak > 16. {
            return None;
        }
        Some(Self {
            typical,
            upper,
            peak,
        })
    }

    fn outlier(self, value: Cost) -> bool {
        value.joint > 96.
            && value.joint > 4. * self.typical
            && value.joint > 2. * self.upper
            && value.peak > self.peak.max(9.)
    }

    fn restored(self, before: Cost, after: Cost) -> bool {
        after.joint <= self.upper
            && after.joint < 2. * self.typical
            && after.peak <= self.peak
            && after.peak < 0.5 * before.peak
            && after.overflow < 0.5 * before.overflow
    }
}

struct Ranking {
    flip: Option<Flip>,
    best: Cost,
    next: f64,
}
impl Ranking {
    fn new(before: Cost) -> Self {
        Self {
            flip: None,
            best: before,
            next: f64::INFINITY,
        }
    }
    fn offer(&mut self, p: Flip, cost: Cost) {
        if cost.joint < self.best.joint {
            self.next = self.best.joint;
            self.best = cost;
            self.flip = Some(p);
        } else {
            self.next = self.next.min(cost.joint);
        }
    }
    fn pick(&self, before: Cost, control: Control) -> Option<Flip> {
        (self.next > 2. * self.best.joint && control.restored(before, self.best))
            .then_some(self.flip?)
    }
}

fn refit(
    noise: &Noise,
    coef: &[Block],
    cells: &[Site],
    fits: &mut [Model; 2],
    interval: usize,
) -> Option<()> {
    let side = interval % 2;
    let replacement = Plane::fit(noise, coef, cells, side, Some(interval))?;
    let other = fits[1 - side].plane;
    if !replacement.agrees(other, cells) || replacement.signs()? != other.signs()? {
        return None;
    }
    fits[side] = Model::new(noise, replacement)?;
    Some(())
}

fn layout(r: &Repairer, tries: i64) -> bool {
    let hdr = r.d.hdr();
    byte_repair::complete(r)
        && tries < r.max_tries
        && r.ns == 3
        && r.geo().hv == [(1, 1); 3]
        && hdr.allow_ycbcr
        && hdr.comps.iter().map(|c| c.id).eq([1, 2, 3])
        && hdr.scan.iter().map(|c| c.id).eq([1, 2, 3])
        && r.data.get(2..4) == Some(&[255, 224])
        && r.data.get(6..11) == Some(b"JFIF\0")
        && (48..=256).contains(&r.d.n)
        && r.d.iv.len() >= 8
        && (1..=24).contains(&hdr.ri)
        && r.data.len() <= 512 << 10
        && r.d.buf.len() <= 32 << 10
        && r.d.ac.len() >= 18 * r.d.n
        && r.qt.iter().flatten().all(|x| (1.0..=255.).contains(x))
}

fn eligible(r: &Repairer, tries: i64) -> bool {
    layout(r, tries) && edit_vote::consistency(r) == Some(true)
}

pub(in crate::jpeg) fn repair(r: &mut Repairer, tries: &mut i64) -> Option<Correction> {
    if !eligible(r, *tries) {
        return None;
    }
    let cells = sites(r);
    if cells.len() < 48 {
        return None;
    }
    let noise = Noise::new(&r.qt);
    let mut expected = r.d.coef_array();
    let coef: Vec<Block> = expected
        .iter()
        .enumerate()
        .map(|(g, b)| std::array::from_fn(|k| b[k] * r.qt[g % 3][k]))
        .collect();
    let mut fits = models(&noise, &coef, &cells, None)?;
    let Some(target) = locate(r, &cells, &fits) else {
        if let Some(iv) = shift::suspect(r, &noise, &coef, &cells, &fits) {
            if edge::detected(r, &noise, &coef, &cells, &fits)
                || axial::detected(r, &noise, &coef, &cells, &fits)
            {
                return None;
            }
            refit(&noise, &coef, &cells, &mut fits, iv)?;
            return shift::repair(r, &noise, &coef, &cells, &fits, iv, tries);
        }
        if axial::detected(r, &noise, &coef, &cells, &fits) {
            if edge::detected(r, &noise, &coef, &cells, &fits) {
                return None;
            }
            return axial::repair(r, &noise, &coef, &cells, fits, expected, tries);
        }
        return edge::repair(r, &noise, &coef, &cells, fits, expected, tries);
    };
    refit(&noise, &coef, &cells, &mut fits, target.interval)?;
    let start = 3 * target.m;
    let before = fits.each_ref().map(|f| f.score(target, &r.pix[start..]));
    let mut controls = Vec::new();
    for (side, f) in fits.iter().enumerate() {
        let mut population = Vec::new();
        for &s in &cells {
            if s.m == target.m {
                continue;
            }
            let cost = f.score(s, &r.pix[3 * s.m..]);
            if 2. * cost.joint >= before[side].joint {
                return None;
            }
            if s.interval != target.interval && s.interval % 2 != side {
                population.push(cost);
            }
        }
        let control = Control::learn(population)?;
        if !control.outlier(before[side]) {
            return None;
        }
        controls.push(control);
    }
    r.blkpos_init();
    let mut ranks = before.map(Ranking::new);
    let mut selected = None;
    let mut work = 2048i64;
    for component in 0..3 {
        let g = start + component;
        let length = r.ac_block_stop(g).checked_sub(r.d.blk_pos[g])?;
        work = work.checked_sub(length)?;
        if !(1..=1024).contains(&length) || work < 0 || tries.checked_add(length)? > r.max_tries {
            return None;
        }
        let (bits, options, n) = r.aligned_ac_options(g, r.raw_index());
        *tries += n;
        if *tries > r.max_tries || bits.len() != options.len() {
            return None;
        }
        let mut tile = [r.pix[start], r.pix[start + 1], r.pix[start + 2]];
        for ((at, bit), block) in bits.into_iter().zip(options) {
            if r.data[at] == 255 || r.data[at] ^ (128 >> bit) == 255 || block[0] != expected[g][0] {
                continue;
            }
            tile[component] = idct_block(&block, &r.qt[component]);
            for (i, fit) in fits.iter().enumerate() {
                let score = fit.score(target, &tile);
                if i == 0 && score.joint < ranks[0].best.joint {
                    selected = Some((g, block));
                }
                ranks[i].offer((at, bit), score);
            }
        }
    }
    let (offset, bit) = ranks[0].pick(before[0], controls[0])?;
    let (g, block) = selected?;
    if ranks[1].pick(before[1], controls[1])? != (offset, bit)
        || *tries >= r.max_tries
        || containing_block(r, offset, bit) != Some(g)
        || bit_consensus::amplitudes(r, offset)? & (128 >> bit) != 0
        || (1..64).filter(|&k| block[k] != expected[g][k]).count() < 4
        || motifs::encode(r, &expected)?.as_slice() != r.data.as_slice()
    {
        return None;
    }
    *tries += 1;
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> bit;
    expected[g] = block;
    let fixed = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&fixed)
        || fixed.d.blk_pos != r.d.blk_pos
        || fixed.d.dc != r.d.dc
        || fixed.d.coef_array() != expected
        || fixed.first_conflict().is_some()
        || edit_vote::consistency(&fixed) != Some(true)
        || edit_vote::contradiction(&fixed)
        || (0..fixed.d.n).any(|m| feasible::conflicts(&fixed, m))
        || motifs::encode(&fixed, &expected)? != bytes
        || !byte_evidence::score(&fixed)?.is_finite()
    {
        return None;
    }
    Some(Correction { bytes, offset, bit })
}
