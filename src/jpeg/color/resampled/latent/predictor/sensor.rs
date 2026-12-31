use super::super::*;
use crate::jpeg::factor::add;

pub(in crate::jpeg::color::resampled::latent) struct Moments {
    pub mean: [f64; 384],
    pub var: [f64; 384],
    pub cells: Vec<[[f64; 6]; 6]>,
}

const FDCT_VAR: f64 = 0.09 * 0.09;
const NODES: usize = 32;
const DRAWS: usize = NODES * 16;

const LEVEL: [f64; NODES] = [
    0.01977997004625436,
    0.059370291078376165,
    0.09905208261638626,
    0.1388874264958745,
    0.1789400895226927,
    0.21927626472902734,
    0.2599653843145825,
    0.3010810315104344,
    0.3427019845156102,
    0.384913433965465,
    0.4278084269790397,
    0.4714896070170946,
    0.516071341546593,
    0.5616823618771327,
    0.608469086206083,
    0.6565998653136463,
    0.7062704925124437,
    0.7577114753296081,
    0.8111978100207191,
    0.8670623913084118,
    0.9257148380177153,
    0.9876686281965608,
    1.0535814281442637,
    1.124317236966745,
    1.201046397691991,
    1.285415357509796,
    1.3798548298994193,
    1.4881903635209532,
    1.6170058321314094,
    1.7792728985967818,
    2.007286127160291,
    2.4417150978095874,
];
const LANES: [[usize; 4]; NODES] = [
    [18, 13, 17, 4],
    [1, 16, 8, 24],
    [30, 31, 12, 26],
    [5, 7, 23, 3],
    [7, 18, 19, 5],
    [29, 12, 11, 9],
    [28, 26, 26, 15],
    [2, 24, 15, 6],
    [21, 25, 13, 17],
    [9, 22, 10, 21],
    [23, 17, 7, 7],
    [19, 5, 25, 16],
    [22, 20, 0, 27],
    [26, 2, 21, 1],
    [6, 30, 22, 18],
    [20, 19, 20, 20],
    [14, 15, 29, 29],
    [12, 4, 1, 8],
    [10, 27, 6, 22],
    [31, 0, 2, 23],
    [4, 23, 16, 12],
    [8, 11, 28, 31],
    [17, 21, 3, 11],
    [0, 3, 9, 10],
    [16, 14, 24, 2],
    [3, 8, 27, 0],
    [13, 10, 4, 13],
    [27, 29, 31, 14],
    [11, 1, 18, 28],
    [25, 28, 5, 30],
    [24, 6, 14, 19],
    [15, 9, 30, 25],
];

fn convert([r, g, b]: [f64; 3], gr: f64, z: f64) -> [i32; 3] {
    let round = |v: f64| v.clamp(-128., 127.).round_ties_even() as i32;
    let (r, g, b) = (round(r + z), round(g + gr * z), round(b));
    [
        (19595 * r + 38470 * g + 7471 * b + 32768) >> 16,
        (-11059 * r - 21709 * g + 32768 * b + 32767) >> 16,
        (32768 * r - 27439 * g - 5329 * b + 32767) >> 16,
    ]
}

fn colors(tile: &Tile, pilot: &Pilot) -> Option<([[f64; 3]; 256], f64)> {
    let n = pilot.theta.len().checked_sub(16)?;
    if !(1..=256).contains(&n)
        || tile.ids.len() != tile.cols.len()
        || tile.ids.iter().any(|&j| j >= n)
    {
        return None;
    }
    let t = &pilot.theta[n..];
    let field = pilot::field(tile, &pilot.theta[..n]);
    let rgb: [[f64; 3]; 256] = std::array::from_fn(|i| {
        let r = dot(&response(field[i], &pilot.knots, pilot.width).0, &t[..11]);
        let b = field[i] + (tile.slope[i] + pilot.center);
        let g = dot(&tile.coords[i], &t[11..14]) + t[14] * r + t[15] * b;
        [r, g, b]
    });
    rgb.iter()
        .flatten()
        .all(|v| v.is_finite())
        .then_some((rgb, t[14]))
}

fn extent(input: &Input, m: usize) -> Option<(usize, usize)> {
    if m >= input.raw.len() || input.stride == 0 {
        return None;
    }
    let w = input.w.checked_sub(16 * (m % input.stride))?.min(16);
    let h = input.h.checked_sub(16 * (m / input.stride))?.min(16);
    (w != 0 && h != 0).then_some((w, h))
}

pub(in crate::jpeg::color::resampled::latent) fn columns(cell: usize) -> [usize; 6] {
    let (x, y) = (2 * (cell % 8), 2 * (cell / 8));
    [
        pixel(x, y),
        pixel(x + 1, y),
        pixel(x, y + 1),
        pixel(x + 1, y + 1),
        256 + cell,
        320 + cell,
    ]
}

pub(in crate::jpeg::color::resampled::latent) fn pairs(w: usize, h: usize) -> Vec<(usize, usize)> {
    let mut out: Vec<_> = (0..64).map(|i| (i, i)).collect();
    if w < 16 || h < 16 {
        let owner = |i: usize| (i % 8).min((w - 1) / 2) + 8 * (i / 8).min((h - 1) / 2);
        for i in 0..64 {
            for j in i + 1..64 {
                if owner(i) == owner(j) {
                    out.push((i, j));
                }
            }
        }
    }
    out
}

type Readings = [[i32; DRAWS]; 6];

fn sample_cell(
    rgb: &[[f64; 3]; 256],
    gr: f64,
    tau: f64,
    extent: (usize, usize),
    cell: usize,
    out: &mut Readings,
) {
    let mut lane = [0; 4];
    let mut input = [[0.; 3]; 4];
    for i in 0..4 {
        let x = (2 * (cell % 8) + i % 2).min(extent.0 - 1);
        let y = (2 * (cell / 8) + i / 2).min(extent.1 - 1);
        input[i] = rgb[pixel(x, y)];
        lane[i] = 2 * (y % 2) + x % 2;
    }
    let bias = 1 + (cell % 2) as i32;
    for (node, quantiles) in LANES.iter().enumerate() {
        let values: [[[i32; 3]; 2]; 4] = std::array::from_fn(|i| {
            let z = tau * LEVEL[quantiles[lane[i]]];
            [convert(input[i], gr, z), convert(input[i], gr, -z)]
        });
        for sign in 0..16 {
            let j = node * 16 + sign;
            let mut cb = bias;
            let mut cr = bias;
            for i in 0..4 {
                let v = values[i][(sign >> lane[i]) & 1];
                out[i][j] = v[0];
                cb += v[1];
                cr += v[2];
            }
            out[4][j] = cb >> 2;
            out[5][j] = cr >> 2;
        }
    }
}

fn average(row: &[i32; DRAWS]) -> f64 {
    row.iter().sum::<i32>() as f64 / DRAWS as f64
}

fn covariance(
    lhs: &Readings,
    rhs: &Readings,
    left: &[f64; 6],
    right: &[f64; 6],
    symmetric: bool,
) -> [[f64; 6]; 6] {
    let mut cov = [[0.; 6]; 6];
    for i in 0..6 {
        let count = if symmetric { i + 1 } else { 6 };
        for j in 0..count {
            let sum: i32 = lhs[i].iter().zip(&rhs[j]).map(|(a, b)| a * b).sum();
            cov[i][j] = sum as f64 / DRAWS as f64 - left[i] * right[j];
            if symmetric {
                cov[j][i] = cov[i][j];
            }
        }
    }
    cov
}

pub(in crate::jpeg::color::resampled::latent) fn dct_columns() -> &'static [Row] {
    static ROWS: OnceLock<Vec<Row>> = OnceLock::new();
    ROWS.get_or_init(|| {
        let d = basis();
        (0..64)
            .map(|p| std::array::from_fn(|k| d[p / 8 * 8 + k / 8] * d[p % 8 * 8 + k % 8]))
            .collect()
    })
}

fn project_diagonal(var: &mut [f64; 384], i: usize, j: usize, cov: &[[f64; 6]; 6]) {
    let d = dct_columns();
    let a = columns(i);
    let b = columns(j);
    for (u, &p) in a.iter().enumerate() {
        for (v, &q) in b.iter().enumerate() {
            if p / 64 != q / 64 || (i == j && u < v) {
                continue;
            }
            let scale = if i == j && u == v { 1. } else { 2. };
            let weight = scale * cov[u][v];
            let first = p / 64 * 64;
            for (k, value) in var[first..first + 64].iter_mut().enumerate() {
                *value += weight * d[p % 64][k] * d[q % 64][k];
            }
        }
    }
}

pub(in crate::jpeg::color::resampled::latent) fn moments(
    input: &Input,
    tile: &Tile,
    pilot: &Pilot,
    m: usize,
    tau: f64,
) -> Option<Moments> {
    let (w, h) = extent(input, m)?;
    if !tau.is_finite() || tau <= 0. {
        return None;
    }
    let (rgb, gr) = colors(tile, pilot)?;
    let mut raw = vec![[[0; DRAWS]; 6]; 64];
    let mut avg = [[0.; 6]; 64];
    let mut spatial = [0.; 384];
    for i in 0..64 {
        sample_cell(&rgb, gr, tau, (w, h), i, &mut raw[i]);
        for (j, p) in columns(i).into_iter().enumerate() {
            avg[i][j] = average(&raw[i][j]);
            spatial[p] = avg[i][j];
        }
    }
    let mut mean = [0.; 384];
    for (row, src) in mean.chunks_exact_mut(64).zip(spatial.chunks_exact(64)) {
        row.copy_from_slice(&forward(src));
    }
    let mut var = [FDCT_VAR; 384];
    let owners = pairs(w, h);
    let mut cells = Vec::with_capacity(owners.len());
    for (i, j) in owners {
        let block = covariance(&raw[i], &raw[j], &avg[i], &avg[j], i == j);
        project_diagonal(&mut var, i, j, &block);
        cells.push(block);
    }
    if var.iter().any(|v| !v.is_finite() || *v <= 0.) {
        return None;
    }
    Some(Moments { mean, var, cells })
}

pub(in crate::jpeg::color::resampled::latent) const JOINT: usize = 192;

pub(in crate::jpeg::color::resampled::latent) fn compressed(j: usize) -> Option<usize> {
    if j >= 256 {
        return (j < 384).then_some(j - 192);
    }
    let k = j % 64;
    (k / 8 < 4 && k % 8 < 4).then_some(j / 64 * 16 + k / 8 * 4 + k % 8)
}

pub(in crate::jpeg::color::resampled::latent) fn mode(i: usize) -> usize {
    debug_assert!(i < JOINT);
    if i < 64 {
        i / 16 * 64 + i % 16 / 4 * 8 + i % 4
    } else {
        i + 192
    }
}

fn joint_column(p: usize) -> (usize, &'static [f64]) {
    static LOW: OnceLock<[[f64; 16]; 64]> = OnceLock::new();
    if p < 256 {
        let low = LOW.get_or_init(|| {
            let full = dct_columns();
            std::array::from_fn(|x| std::array::from_fn(|i| full[x][mode(i)]))
        });
        (p / 64 * 16, &low[p % 64])
    } else {
        (p / 64 * 64 - 192, &dct_columns()[p % 64])
    }
}

pub(in crate::jpeg::color::resampled::latent) fn joint(
    moments: &Moments,
    input: &Input,
    m: usize,
) -> Option<Vec<f64>> {
    let (w, h) = extent(input, m)?;
    let owners = pairs(w, h);
    if moments.cells.len() != owners.len() {
        return None;
    }
    let columns_at: [_; 384] = std::array::from_fn(joint_column);
    let mut left = vec![[0.; JOINT]; 384];
    for ((i, j), block) in owners.into_iter().zip(&moments.cells) {
        let a = columns(i);
        let b = columns(j);
        for (u, &p) in a.iter().enumerate() {
            let (x, px) = columns_at[p];
            for (v, &q) in b.iter().enumerate() {
                let weight = block[u][v];
                if weight == 0. {
                    continue;
                }
                let (y, py) = columns_at[q];
                add(&mut left[p][y..y + py.len()], py, weight);
                if i != j {
                    add(&mut left[q][x..x + px.len()], px, weight);
                }
            }
        }
    }

    let d = basis();
    let mut temp = vec![[0.; JOINT]; 64];
    let mut result = vec![0.; JOINT * JOINT];
    for slot in 0..6 {
        let n = if slot < 4 { 4 } else { 8 };
        let start = compressed(slot * 64)?;
        let end = start + n * n;
        for y in 0..8 {
            for u in 0..n {
                let row = &mut temp[y * n + u][..end];
                row.fill(0.);
                for x in 0..8 {
                    add(row, &left[64 * slot + 8 * y + x][..end], d[8 * x + u]);
                }
            }
        }
        for v in 0..n {
            for u in 0..n {
                let i = start + v * n + u;
                let row = &mut result[i * JOINT..=i * JOINT + i];
                for y in 0..8 {
                    add(row, &temp[y * n + u][..=i], d[8 * y + v]);
                }
                row[i] += FDCT_VAR;
                if row[i] <= 0. || row.iter().any(|v| !v.is_finite()) {
                    return None;
                }
            }
        }
    }
    for i in 0..JOINT {
        for j in 0..i {
            result[j * JOINT + i] = result[i * JOINT + j];
        }
    }
    Some(result)
}
