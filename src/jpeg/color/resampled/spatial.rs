use super::{
    broken::{Boundary, Power},
    *,
};
use crate::jpeg::scan::idct_block;

struct Evidence {
    edge: Boundary,
    gradient: f64,
    power: [f64; 2],
}

fn roughness(block: &Block) -> f64 {
    let mut cost = 0.;
    for i in 0..64 {
        for step in [1, 8] {
            if (i / step) % 8 != 0 {
                cost += f64::from(block[i] - block[i - step]).powi(2);
            }
        }
    }
    cost
}

impl Evidence {
    fn leads(&self, other: &Self) -> bool {
        self.edge.total * 1.05 < other.edge.total
            && self.edge.peak < other.edge.peak
            && self.edge.slope < other.edge.slope
            && self.gradient * 1.125 < other.gradient
            && (0..2).all(|i| self.power[i] < other.power[i])
            && self.power.iter().sum::<f64>() + 4. < other.power.iter().sum()
    }
}

pub(super) fn resolve(
    r: &Repairer,
    site: usize,
    options: &[Choice],
    tries: &mut i64,
) -> Option<(usize, u8)> {
    let n = options.len();
    if !(2..=8).contains(&n)
        || r.ns != 6
        || r.d.n > 96
        || r.d.buf.len() > 8192
        || tries.checked_add(n as i64)? > r.max_tries
    {
        return None;
    }
    let i = (0..n).min_by(|&x, &y| options[x].square[0].total_cmp(&options[y].square[0]))?;
    let win = &options[i];
    for j in 0..2 {
        if win.residual[j] > 4.
            || options.iter().enumerate().any(|(k, other)| {
                k != i
                    && (!other.square[j].is_finite()
                        || win.square[j] >= other.square[j]
                        || win.residual[j] > other.residual[j])
            })
        {
            return None;
        }
    }
    let mut readings = Vec::with_capacity(n);
    for opt in options {
        let (p, b) = opt.flip;
        let mut bytes = r.data.as_ref().clone();
        bytes[p] ^= 128 >> b;
        *tries += 1;
        let alt = Repairer::from_shared(bytes, r.sh.clone(), false);
        if !byte_repair::complete(&alt) || alt.d.blk_pos == r.d.blk_pos {
            return None;
        }
        readings.push(alt.d.coef_array());
    }
    let first = &readings[i];
    let mut disagreement = (0..first.len()).filter(|&g| readings.iter().any(|b| b[g] != first[g]));
    let g = disagreement.next()?;
    let geo = r.geo();
    let span = &r.d.iv[site];
    let (a, z) = (span.m0 as usize, span.m1 as usize);
    let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
    if disagreement.next().is_some()
        || geo.blk_comp[g] != 0
        || !(a..z).contains(&(g / r.ns))
        || x == 0
        || y == 0
        || x + 2 > geo.x / 8
        || y + 2 > geo.y / 8
        || readings.iter().any(|b| b[g][0] != first[g][0])
        || (a * r.ns..z * r.ns)
            .filter(|&k| first[k] != r.d.coef_block(k))
            .count()
            < r.ns
    {
        return None;
    }
    let (w, _, grid) = r.comp_grid(0);
    let u = y * w + x;
    let sides = [u - 1, u + 1, u - w, u + w].map(|j| grid[j]);
    if sides
        .iter()
        .filter(|&&j| r.d.coef_block(j) == first[j])
        .count()
        < 2
    {
        return None;
    }
    let neighbors = sides.map(|j| idct_block(&first[j], &r.qt[0]));
    let mut models = [Power::default(), Power::default()];
    for (k, block) in first.iter().enumerate() {
        let m = k / r.ns;
        if geo.blk_comp[k] == 0
            && !(a..z).contains(&m)
            && geo.blk_bx[k] < geo.x / 8
            && geo.blk_by[k] < geo.y / 8
        {
            models[m % 2].add(block);
        }
    }
    if models.iter().any(|m| m.n < 16) {
        return None;
    }
    let evidence = |blocks: &[Block]| {
        let b = &blocks[g];
        let p = idct_block(b, &r.qt[0]);
        Evidence {
            edge: Boundary::measure(&p, &neighbors),
            gradient: roughness(&p),
            power: models.each_ref().map(|m| m.measure(b, false).0),
        }
    };
    let winner = evidence(first);
    readings
        .iter()
        .enumerate()
        .all(|(k, b)| k == i || winner.leads(&evidence(b)))
        .then_some(win.flip)
}
