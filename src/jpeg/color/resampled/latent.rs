use super::{unsupported, Field};
use crate::jpeg::{
    ac_repeat::Correction, bit_consensus, byte_repair, edge_extension::containing_block, edit_vote,
    factor::Factor, feasible, motifs, normal, scan::Block, Repairer,
};
use std::sync::OnceLock;

mod fit;
mod grid;
mod pilot;
pub(in crate::jpeg) mod predictor;
mod rank;
mod screen;

type Row = [f64; 64];

const YCC: [[f64; 3]; 3] = [
    [0.2989999443476179, 0.5870001259919122, 0.11399992966046991],
    [
        -0.16873586024131937,
        -0.3312641794536751,
        0.5000000396949944,
    ],
    [
        0.5000000396949944,
        -0.41868767902418846,
        -0.08131236067080594,
    ],
];

struct Input {
    w: usize,
    h: usize,
    stride: usize,
    prior: Option<usize>,
    raw: Vec<[f64; 384]>,
    q: [f64; 384],
    y: Vec<Row>,
    var: Vec<Row>,
}
impl Input {
    fn new(r: &Repairer, blocks: &[Block], prior: Option<usize>) -> Self {
        let f = Field::new(r, blocks);
        let q = std::array::from_fn(|j| f64::from(r.qt[(j / 64).saturating_sub(3)][j % 64]));
        let raw = blocks
            .chunks_exact(6)
            .map(|b| std::array::from_fn(|j| q[j] * f64::from(b[j / 64][j % 64])))
            .collect();
        Self {
            w: r.geo().x,
            h: r.geo().y,
            stride: r.geo().mcux,
            prior,
            raw,
            q,
            y: f.tiles
                .iter()
                .map(|tile| tile.data[0].map(f64::from))
                .collect(),
            var: f
                .tiles
                .iter()
                .map(|tile| f.maps[tile.map].var.map(f64::from))
                .collect(),
        }
    }
}

struct Grid {
    x: Vec<Vec<f64>>,
    y: Vec<Vec<f64>>,
    beta: [f64; 6],
    tilt: [f64; 2],
    gr: f64,
    obs: Vec<Row>,
    sd: Row,
}

struct Tile {
    ids: Vec<usize>,
    cols: Vec<[f64; 256]>,
    coords: [[f64; 3]; 256],
    slope: [f64; 256],
}
struct Pilot {
    theta: Vec<f64>,
    center: f64,
    knots: [f64; 9],
    width: f64,
    load: [f64; 3],
    scales: [f64; 2],
}
struct Stats {
    gradient: Row,
    precision: Vec<Row>,
}

use crate::jpeg::factor::dot;

fn basis() -> &'static Row {
    static BASIS: OnceLock<Row> = OnceLock::new();
    BASIS.get_or_init(|| {
        std::array::from_fn(|j| {
            let t = j % 8;
            if t == 0 {
                1. / 8f64.sqrt()
            } else {
                0.5 * ((2 * (j / 8) + 1) as f64 * t as f64 * std::f64::consts::PI / 16.).cos()
            }
        })
    })
}

fn dct(i: usize, k: usize) -> f64 {
    basis()[8 * i + k]
}

fn forward(data: &[f64]) -> Row {
    let d = basis();
    let mut temp = [0.; 64];
    for i in 0..8 {
        for t in 0..8 {
            let v = data[i * 8 + t];
            for j in 0..8 {
                temp[8 * i + j] += v * d[8 * t + j];
            }
        }
    }
    std::array::from_fn(|k| (0..8).map(|t| temp[t * 8 + k % 8] * d[8 * t + k / 8]).sum())
}
fn transform(data: &[f64; 256]) -> [f64; 256] {
    let mut result = [0.; 256];
    for (a, b) in result.chunks_exact_mut(64).zip(data.chunks_exact(64)) {
        a.copy_from_slice(&forward(b));
    }
    result
}

fn pixel(x: usize, y: usize) -> usize {
    (2 * (y / 8) + x / 8) * 64 + 8 * (y % 8) + x % 8
}
fn project(data: &[f64; 256]) -> Row {
    let mut down = [0.; 64];
    for y in 0..16 {
        for x in 0..16 {
            down[8 * (y / 2) + x / 2] += 0.25 * data[pixel(x, y)];
        }
    }
    forward(&down)
}

fn response(x: f64, knots: &[f64; 9], width: f64) -> ([f64; 11], [f64; 11]) {
    let mut basis = [0.; 11];
    let mut delta = [0.; 11];
    basis[0] = 1.;
    basis[1] = x / width;
    delta[1] = 1. / width;
    for j in 0..9 {
        let z = (x - knots[j]) / width;
        let v = (-0.5 * z * z).exp();
        basis[j + 2] = v;
        delta[j + 2] = -z * v / width;
    }
    (basis, delta)
}

fn mean_clip(x: f64, sd: f64) -> (f64, f64) {
    if sd < 1e-3 {
        return (
            x.clamp(-128., 127.),
            if x > -128. && x < 127. { 1. } else { 0. },
        );
    }
    let positive = |t: f64| {
        let z = t / sd;
        let p = normal::log_tail(-z).exp();
        (
            t * p + sd * (-0.5 * z * z).exp() / (2. * std::f64::consts::PI).sqrt(),
            p,
        )
    };
    let (a, p) = positive(x + 128.);
    let (b, q) = positive(x - 127.);
    (-128. + a - b, p - q)
}

fn tiles(input: &Input, grid: &Grid) -> Option<Vec<Tile>> {
    let nx = grid.x.first()?.len();
    let ny = grid.y.first()?.len();
    let mut out = Vec::new();
    let center = |length: usize| {
        let n = length.div_ceil(16) * 16;
        (0..n).map(|t| t.min(length - 1) as f64 * 0.5).sum::<f64>() / n as f64
    };
    let (cx, cy) = (center(input.w), center(input.h));
    for m in 0..input.raw.len() {
        let (x, y) = (16 * (m % input.stride), 16 * (m / input.stride));
        let xs = grid.x.get(x..x + 16)?;
        let ys = grid.y.get(y..y + 16)?;
        let mut coords = [[0.; 3]; 256];
        let mut slope = [0.; 256];
        for j in 0..16 {
            for i in 0..16 {
                let p = pixel(i, j);
                let u = (x + i).min(input.w - 1) as f64 * 0.5;
                let v = (y + j).min(input.h - 1) as f64 * 0.5;
                coords[p] = [u, v, 1.];
                slope[p] = (u - cx) * grid.tilt[0] + (v - cy) * grid.tilt[1];
            }
        }
        let mut ids = Vec::new();
        let mut cols = Vec::new();
        for v in 0..ny {
            if ys.iter().all(|b| b[v] == 0.) {
                continue;
            }
            for u in 0..nx {
                if xs.iter().all(|a| a[u] == 0.) {
                    continue;
                }
                if ids.len() >= 64 {
                    return None;
                }
                ids.push(nx * v + u);
                let mut col = [0.; 256];
                for j in 0..16 {
                    for i in 0..16 {
                        col[pixel(i, j)] = ys[j][v] * xs[i][u];
                    }
                }
                cols.push(col);
            }
        }
        out.push(Tile {
            ids,
            cols,
            coords,
            slope,
        });
    }
    Some(out)
}

fn select(
    r: &mut Repairer,
    blocks: &[Block],
    prior: usize,
    prior_mode: usize,
    tries: &mut i64,
) -> Option<rank::Choice> {
    let choices = rank::options(r, blocks, prior, tries)?;
    if !choices.iter().any(|v| v.permutation && v.changes >= 4) {
        return None;
    }
    let mut input = Input::new(r, blocks, Some(prior));
    let grid = grid::infer(&input)?;
    if prior_mode / 8 < 3 || prior_mode % 8 < 3 {
        input.raw[prior][320 + prior_mode] *= -1.;
        let original = grid::infer(&input)?;
        if grid.x[0].len() != original.x[0].len() || grid.y[0].len() != original.y[0].len() {
            return None;
        }
        input.raw[prior][320 + prior_mode] *= -1.;
    }
    let tiles = tiles(&input, &grid)?;
    let pilot = pilot::learn(&input, &grid, &tiles)?;
    let mut chosen = None;
    let [mut low, mut high] = std::array::from_fn(|_| pilot.theta.clone());
    for _ in 0..2 {
        let a = fit::compute(&input, &grid, &tiles, &pilot, pilot.scales[0], &mut low)?;
        let b = fit::compute(&input, &grid, &tiles, &pilot, pilot.scales[1], &mut high)?;
        let vote = rank::order(r, blocks, &choices, [&a, &b])?;
        let option = &choices[vote.best];
        if !vote.gain.is_finite()
            || !vote.next.is_finite()
            || vote.gain < 100f64.ln()
            || vote.gain - vote.next < 3f64.ln()
            || !option.permutation
            || option.changes < 4
            || chosen.replace(vote.best).is_some_and(|v| v != vote.best)
        {
            return None;
        }
    }
    choices.into_iter().nth(chosen?)
}

pub(in crate::jpeg) fn second(
    r: &mut Repairer,
    original: &[u8],
    prior: (usize, u8),
    tries: &mut i64,
) -> Option<Correction> {
    let (at, bit) = prior;
    if bit >= 8
        || r.ns != 6
        || unsupported(r, *tries)
        || r.d.n > 64
        || r.d.buf.len() > 8192
        || original.len() != r.data.len()
        || tries.checked_add(4)? > r.max_tries
        || r.geo().mcux.max(r.geo().mcuy) > 8
        || (1..=8).contains(&(r.geo().x % 16))
        || (1..=8).contains(&(r.geo().y % 16))
        || at >= original.len()
        || r.data.get(at) == Some(&255)
        || original.get(at) == Some(&255)
        || bit_consensus::amplitudes(r, at)? & (128 >> bit) == 0
    {
        return None;
    }
    let g = containing_block(r, at, bit)?;
    if g % 6 != 5 {
        return None;
    }
    let mut old = r.data.as_ref().clone();
    old[at] ^= 128 >> bit;
    if old != original {
        return None;
    }
    *tries += 1;
    let source = Repairer::from_shared(old, r.sh.clone(), false);
    if !byte_repair::complete(&source) || source.d.blk_pos != r.d.blk_pos || source.d.dc != r.d.dc {
        return None;
    }
    let mut old = source.d.coef_array();
    let mut blocks = r.d.coef_array();
    if old[..g] != blocks[..g] || old[g + 1..] != blocks[g + 1..] {
        return None;
    }
    let mut changed = (1..64).filter(|&k| old[g][k] != blocks[g][k]);
    let k = changed.next()?;
    if changed.next().is_some()
        || k % 8 == 0
        || k < 8
        || old[g][k].abs() != 1.
        || old[g][k] != -blocks[g][k]
        || motifs::encode(&source, &old)? != original
        || motifs::encode(r, &blocks)? != *r.data
    {
        return None;
    }
    let pick = select(r, &blocks, g / 6, k, tries)?;
    let (offset, shift) = pick.flip;
    let (m, step) = (pick.g / 6, r.d.hdr().ri);
    if !pick.permutation
        || offset == at
        || pick.g % 6 >= 4
        || m / step == g / 6 / step
        || bit_consensus::amplitudes(r, offset)? & (128 >> shift) != 0
        || tries.checked_add(2)? > r.max_tries
    {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[offset] ^= 128 >> shift;
    blocks[pick.g] = pick.block;
    old[pick.g] = pick.block;
    let mut alone = original.to_vec();
    alone[offset] ^= 128 >> shift;
    if motifs::encode(&source, &old)? != alone || motifs::encode(r, &blocks)? != bytes {
        return None;
    }
    *tries += 2;
    let mut separate = Repairer::from_shared(alone, r.sh.clone(), false);
    separate.max_tries = r.max_tries;
    let fixed = Repairer::from_shared(bytes.clone(), r.sh.clone(), false);
    if !byte_repair::complete(&fixed)
        || !byte_repair::complete(&separate)
        || fixed.d.dc != r.d.dc
        || separate.d.dc != r.d.dc
        || fixed.d.blk_pos != r.d.blk_pos
        || separate.d.blk_pos != source.d.blk_pos
        || fixed.d.coef_array() != blocks
        || separate.d.coef_array() != old
        || fixed.first_conflict().is_some()
        || edit_vote::contradiction(&fixed)
        || edit_vote::consistency(&fixed) == Some(false)
        || feasible::conflicts(&separate, m)
        || (0..r.d.n).any(|j| feasible::conflicts(&fixed, j))
    {
        return None;
    }
    let reverse = super::across::repair(&mut separate, tries)?;
    if reverse.bytes != bytes || (reverse.offset, reverse.bit) != prior {
        return None;
    }
    Some(Correction {
        bytes,
        offset,
        bit: shift,
    })
}
