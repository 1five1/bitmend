use super::ColorScan;
use crate::jpeg::{
    ac_repeat::Correction, byte_evidence, byte_repair, edit_vote, feasible, scan::ext, Repairer,
};

type Vector = [f64; 3];

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

struct Cell {
    basis: Vector,
    mean: Vector,
}

struct Field {
    cells: Vec<Option<Cell>>,
    product: [Vector; 3],
    count: f64,
    variance: Vector,
}

impl Field {
    fn new(scan: &ColorScan<'_>) -> Option<Self> {
        let geo = scan.geo();
        let w = geo.x / (8 * scan.h);
        let h = geo.y / (8 * scan.v);
        if w.min(h) < 4 || w * h < 24 {
            return None;
        }
        let count = (w * h) as f64;
        let basis = |i: usize, n: usize| {
            (2. * i as f64 - n as f64 + 1.) * (3. / (count * (n * n - 1) as f64)).sqrt()
        };
        let mut plane = [[0.; 3]; 3];
        let mut cells = Vec::with_capacity(scan.d.n);
        let n = scan.h * scan.v;
        for (m, dc) in scan.d.dc.chunks_exact(scan.ns).enumerate() {
            let (x, y) = (m % geo.mcux, m / geo.mcux);
            if x >= w || y >= h {
                cells.push(None);
                continue;
            }
            let z = [1. / count.sqrt(), basis(x, w), basis(y, h)];
            let mean = [
                dc[..n].iter().sum::<i64>() as f64 * f64::from(scan.qdc[0]) / n as f64,
                dc[n] as f64 * f64::from(scan.qdc[1]),
                dc[n + 1] as f64 * f64::from(scan.qdc[2]),
            ];
            for i in 0..3 {
                for j in 0..3 {
                    plane[i][j] += z[j] * mean[i];
                }
            }
            cells.push(Some(Cell { basis: z, mean }));
        }
        let mut product = [[0.; 3]; 3];
        for cell in cells.iter_mut().flatten() {
            for (value, model) in cell.mean.iter_mut().zip(plane) {
                *value -= dot(model, cell.basis);
            }
            for i in 0..3 {
                for j in 0..3 {
                    product[i][j] += cell.mean[i] * cell.mean[j];
                }
            }
        }
        let variance = std::array::from_fn(|i| {
            let blocks = if i == 0 { n } else { 1 };
            f64::from(scan.qdc[i]).powi(2) / (12. * blocks as f64) + 0.125f64.powi(2)
        });
        Some(Self {
            cells,
            product,
            count,
            variance,
        })
    }

    fn improvement(&self, i: usize, j: usize, tail: &Tail, shift: f64) -> Option<f64> {
        let xx = self.product[j][j];
        if xx < 16. * self.count * self.variance[j] {
            return None;
        }
        let xy = self.product[i][j];
        let yy = self.product[i][i];
        let before = yy - xy * xy / xx;
        let xy2 = xy + shift * tail.means[j];
        let yy2 = yy
            + 2. * shift * tail.means[i]
            + shift * shift * (tail.power - dot(tail.plane, tail.plane));
        let after = (yy2 - xy2 * xy2 / xx).max(0.);
        let var = self.variance[i] + (xy2 / xx).powi(2) * self.variance[j];
        if yy2 < 12. * self.count * self.variance[i]
            || after > 2. * var * self.count
            || after > 0.07 * yy2
            || before < 1.5 * after
        {
            return None;
        }
        Some((before - after) / var)
    }
}

#[derive(Default)]
struct Tail {
    means: Vector,
    plane: Vector,
    power: f64,
    total: f64,
    last: f64,
}

impl Tail {
    fn extend(&mut self, cell: &Cell, weight: f64) {
        self.total += weight;
        self.power += weight * (2. * self.last + weight);
        self.last += weight;
        for k in 0..3 {
            self.means[k] += cell.mean[k] * weight;
            self.plane[k] += cell.basis[k] * weight;
        }
    }
}

#[derive(Copy, Clone)]
struct Step {
    offset: usize,
    bit: u8,
    component: usize,
    first: usize,
    end: usize,
    delta: i64,
    support: f64,
    votes: usize,
}

fn search(scan: &ColorScan<'_>, field: &Field) -> Option<Step> {
    let mut best: Option<Step> = None;
    let mut rival: f64 = 0.;
    let raw = scan.raw_index();
    for &(begin, end) in &scan.d.iv_mcus {
        let mut tails: [Tail; 3] = std::array::from_fn(|_| Tail::default());
        for m in (begin as usize..end as usize).rev() {
            let Some(cell) = field.cells[m].as_ref() else {
                continue;
            };
            for t in &mut tails {
                t.last = 0.;
            }
            for g in (m * scan.ns..(m + 1) * scan.ns).rev() {
                let si = scan.geo().blk_comp[g];
                let tail = &mut tails[si];
                tail.extend(
                    cell,
                    if si == 0 {
                        1. / (scan.h * scan.v) as f64
                    } else {
                        1.
                    },
                );
                if tail.total < 3. || field.count - tail.total < 3. {
                    continue;
                }
                let (stop, n) = scan.dc_amplitude(g);
                if n == 0 || n > 11 {
                    continue;
                }
                let start = stop - n;
                let value = (start..stop).fold(0i64, |v, p| {
                    (v << 1) | i64::from((scan.d.buf[p / 8] >> (7 - p % 8)) & 1)
                });
                for pos in start..stop {
                    let delta =
                        ext(value ^ (1 << (stop - pos - 1)), n as u32) - ext(value, n as u32);
                    let shift = delta as f64 * f64::from(scan.qdc[si]);
                    let offset = scan.d.start + *raw.get(pos / 8)?;
                    let bit = (pos % 8) as u8;
                    if scan.data[offset] == 255 || scan.data[offset] ^ (128 >> bit) == 255 {
                        continue;
                    }
                    let mut support: f64 = 0.;
                    let mut votes = 0;
                    for other in 0..3 {
                        if si == other {
                            continue;
                        }
                        if let Some(gain) = field.improvement(si, other, tail, shift) {
                            support = support.max(gain);
                            votes += usize::from(gain >= 25.);
                        }
                    }
                    if support < 9. {
                        continue;
                    }
                    if best.is_none_or(|b| support > b.support) {
                        rival = best.map_or(0., |b| b.support);
                        best = Some(Step {
                            offset,
                            bit,
                            component: si,
                            first: g,
                            end: end as usize * scan.ns,
                            delta,
                            support,
                            votes,
                        });
                    } else {
                        rival = rival.max(support);
                    }
                }
            }
        }
    }
    let pick = best?;
    (pick.support >= 36. && pick.support - rival >= 16. && pick.support >= 1.25 * rival)
        .then_some(pick)
}

pub(in crate::jpeg) fn repair(r: &Repairer, prior: Option<usize>) -> Option<Correction> {
    if !byte_repair::complete(r) || r.d.n > 512 || r.data.len() > 2 << 20 || r.max_tries <= 0 {
        return None;
    }
    let scan = r.color_scan()?;
    let pick = search(&scan, &Field::new(&scan)?)?;
    if prior == Some(pick.offset) || (prior.is_none() && pick.votes < 2) {
        return None;
    }
    let first = pick.first / r.ns;
    let end = pick.end / r.ns;
    if first % r.geo().mcux == 0 && end % r.geo().mcux == 0 && !edit_vote::contradiction(r) {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    bytes[pick.offset] ^= 128 >> pick.bit;
    let check = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&check)
        || check.d.blk_pos != r.d.blk_pos
        || check.d.ac != r.d.ac
        || check.first_conflict().is_some()
        || edit_vote::consistency(&check) == Some(false)
        || (0..check.d.n).any(|m| feasible::conflicts(&check, m))
    {
        return None;
    }
    for (g, (&a, &b)) in r.d.dc.iter().zip(&check.d.dc).enumerate() {
        let moved = (pick.first..pick.end).contains(&g) && r.geo().blk_comp[g] == pick.component;
        if b - a != if moved { pick.delta } else { 0 } {
            return None;
        }
    }
    let after = byte_evidence::score(&check)?;
    let margin = byte_evidence::MIN_MARGIN;
    if r.first_conflict().is_none() && byte_evidence::score(r)? - after < margin {
        return None;
    }
    Some(Correction {
        bytes,
        offset: pick.offset,
        bit: pick.bit,
    })
}
