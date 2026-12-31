use super::{
    repair::{Cand, KindTag, Status},
    scan::Block,
    Repairer,
};

#[derive(Default)]
struct Evidence {
    count: usize,
    votes: usize,
    columns: u64,
    gain: [f64; 2],
}

impl Evidence {
    fn add(&mut self, a: &Block, b: &Block, above: bool, column: usize, shift: f64) {
        let mut gains = [0.; 2];
        for x in 0..8 {
            let (p, q, u, v) = if above {
                (x, x + 8, x + 56, x + 48)
            } else {
                (x + 56, x + 48, x, x + 8)
            };
            let jump = f64::from(a[p] - b[u]);
            let slope = 0.5 * f64::from(a[q] - a[p] + b[u] - b[v]);
            for (sum, d) in gains.iter_mut().zip([jump, jump - slope]) {
                *sum += d.abs() - (d + shift).abs();
            }
        }
        let scale = 8. * shift.abs();
        self.count += 1;
        if gains.iter().all(|&v| v > 0.35 * scale) {
            self.votes += 1;
            self.columns |= 1 << column;
        }
        for (total, v) in self.gain.iter_mut().zip(gains) {
            *total += v / scale;
        }
    }

    fn supports(&self) -> bool {
        self.columns.count_ones() >= 3
            && 2 * self.votes >= self.count
            && self.gain.iter().all(|&v| v > 0.3 * self.count as f64)
    }
}

fn ac(codes: &[i64], g: usize) -> &[i64] {
    let first = codes.partition_point(|&v| (v >> 17) < g as i64);
    let tail = &codes[first..];
    &tail[..tail.partition_point(|&v| (v >> 17) == g as i64)]
}

pub(super) fn suffix(r: &Repairer, g: usize, slip: &Cand) -> bool {
    let (Some(first), Some(sync), Some(delta)) = (
        slip.g0.and_then(|v| usize::try_from(v).ok()),
        slip.g_sync.and_then(|v| usize::try_from(v).ok()),
        slip.delta.as_deref(),
    ) else {
        return false;
    };
    let geo = r.geo();
    if slip.status != Status::Valid
        || slip.kind != Some(KindTag::Sync)
        || slip.shift != 0
        || !(first..sync).contains(&g)
        || sync > r.pix.len()
        || sync - first != slip.nrec()
        || geo.mcux < 3
        || geo.mcux > 64
        || !matches!(
            geo.hv.as_slice(),
            [(1, 1)] | [(1, 1) | (2, 1) | (2, 2), (1, 1), (1, 1)]
        )
        || delta.len() != geo.ncomp
        || !slip.any_delta()
        || ac(&r.d.ac, g) == ac(&slip.rec.ra, g)
    {
        return false;
    }
    let begin = sync.div_ceil(r.ns);
    let end = r.iv_end_block(first) / r.ns;
    if begin >= end || end - begin < 3 {
        return false;
    }
    let (hm, vm) = geo.hv[0];
    let mut planes = [
        Evidence::default(),
        Evidence::default(),
        Evidence::default(),
    ];
    let mut offset = 0;
    for (si, &(h, v)) in geo.hv.iter().enumerate() {
        let start = offset;
        offset += h * v;
        let shift = delta[si] as f64 * f64::from(r.qdc[si]);
        if shift.abs() < 4. {
            continue;
        }
        for above in [true, false] {
            let range = if above {
                begin..end.min(begin + geo.mcux)
            } else {
                begin.max(end.saturating_sub(geo.mcux))..end
            };
            for m in range {
                let (other, face, opposite) = if above {
                    let Some(j) = m.checked_sub(geo.mcux) else {
                        continue;
                    };
                    (j, 0, (v - 1) * h)
                } else {
                    (m + geo.mcux, (v - 1) * h, 0)
                };
                if other >= r.d.n || (first / r.ns..end).contains(&other) {
                    continue;
                }
                let column = m % geo.mcux;
                for x in 0..h {
                    let i = m * r.ns + start + face + x;
                    let j = other * r.ns + start + opposite + x;
                    if (geo.blk_bx[i] + 1) * 8 * hm > geo.x * h
                        || (geo.blk_by[i].max(geo.blk_by[j]) + 1) * 8 * vm > geo.y * v
                    {
                        continue;
                    }
                    planes[si].add(&r.pix[i], &r.pix[j], above, column, shift);
                }
            }
        }
    }
    planes.iter().any(Evidence::supports)
        && planes
            .iter()
            .all(|p| p.count < 3 || p.gain.iter().all(|&v| v >= -0.25 * p.count as f64))
}
