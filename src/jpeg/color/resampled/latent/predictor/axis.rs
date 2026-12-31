use super::*;
use crate::jpeg::color::resampled::Map;

type TileCoords = [[f64; 3]; 64];

#[derive(Clone, Copy)]
struct Axis {
    stride: usize,
    lane: usize,
    pitch: usize,
}
impl Axis {
    fn at(input: &Input, m: usize, j: usize) -> Option<Self> {
        let (x, y) = (m % input.stride, m / input.stride);
        let (w, h) = (input.w / 16, input.h / 16);
        if j >= 256 || x >= w || y >= h {
            return None;
        }
        match j % 64 {
            1..=3 if x > 0 && x + 1 < w => Some(Self {
                stride: 1,
                lane: 1,
                pitch: 1,
            }),
            8 | 16 | 24 if y > 0 && y + 1 < h => Some(Self {
                stride: input.stride,
                lane: 2,
                pitch: 8,
            }),
            _ => None,
        }
    }

    fn supports(self, input: &Input, m: usize, j: usize, delta: f64) -> bool {
        let slot = j / 64;
        let frequency = j % 64 / self.pitch;
        let sample = |tile: usize, block: usize, t: usize| -> f64 {
            (0..8)
                .map(|k| dct(t, k) * input.raw[tile][64 * block + k * self.pitch])
                .sum()
        };
        for (end, next) in [(0, 1), (7, 6)] {
            let adj = match (end, slot & self.lane != 0) {
                (0, false) => m - self.stride,
                (7, true) => m + self.stride,
                _ => m,
            };
            let diff = |t| sample(m, slot, t) - sample(adj, slot ^ self.lane, 7 - t);
            let shift = |t| delta * dct(t, frequency);
            let (e, d) = (diff(end), shift(end));
            if !closer(e, d) || !closer(1.5 * e - 0.5 * diff(next), 1.5 * d - 0.5 * shift(next)) {
                return false;
            }
        }
        true
    }
}

fn closer(before: f64, step: f64) -> bool {
    (before + step).abs() < before.abs()
}

fn overlap(
    map: &Map,
    residual: &[Row],
    variance: &Row,
    m: usize,
    j: usize,
    delta: f64,
    axis: Axis,
) -> bool {
    let (vert, horiz) = &map.kernels[j / 64];
    let (mut global, mut local) = (0., 0.);
    for k in 0..64 {
        let shift = delta
            * f64::from(vert[(k / 8) * 8 + j % 64 / 8])
            * f64::from(horiz[(k % 8) * 8 + j % 8]);
        let a = residual[m][k] + 0.5 * shift;
        let b = 0.5 * (residual[m - axis.stride][k] + residual[m + axis.stride][k]);
        global -= shift * a / variance[k];
        local -= shift * (a - b) / (1.5 * variance[k]);
    }
    global.is_finite() && local.is_finite() && global > 1. && local > 0.
}

pub(super) fn candidates(
    r: &Repairer,
    input: &Input,
    b: &[f64; 6],
    coords: &[TileCoords],
) -> Vec<(usize, usize, f64)> {
    let mut hits = Vec::new();
    let map = Map::new(&r.qt[0], 2, 2, 16, 16);
    let var: Row = std::array::from_fn(|k| {
        (f64::from(map.var[k])
            + (b[3] * input.q[256 + k]).powi(2)
            + (b[4] * input.q[320 + k]).powi(2))
            / 12.
            + 0.35
    });
    let residual: Vec<Row> = coords
        .iter()
        .enumerate()
        .map(|(m, xy)| {
            std::array::from_fn(|k| {
                dot(&xy[k], &b[..3])
                    + b[3] * input.raw[m][256 + k]
                    + b[4] * input.raw[m][320 + k]
                    + input.y[m][k]
            })
        })
        .collect();
    for m in 0..input.raw.len() {
        for (j, old, new) in fit::low_y(input, m) {
            let Some(axis) = Axis::at(input, m, j) else {
                continue;
            };
            let shift = input.q[j] * (new - old);
            if axis.supports(input, m, j, shift)
                && overlap(&map, &residual, &var, m, j, shift, axis)
            {
                hits.push((m, j, new));
            }
        }
    }
    hits
}
