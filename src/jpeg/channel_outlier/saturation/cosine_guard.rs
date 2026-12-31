use super::*;

fn disagrees(
    fits: &[Model; 2],
    cells: &[Site],
    pixels: &[Block],
    site: Site,
    proposed: &[Block; 3],
) -> bool {
    fits.iter().enumerate().all(|(side, f)| {
        let before = f.score(site, &pixels[3 * site.m..]).joint;
        let after = f.score(site, proposed).joint;
        if !before.is_finite() || !after.is_finite() || after <= 2. * before {
            return false;
        }
        let mut controls: Vec<_> = cells
            .iter()
            .filter(|s| s.interval != site.interval && s.interval % 2 != side)
            .map(|&s| f.score(s, &pixels[3 * s.m..]).joint)
            .collect();
        let n = controls.len();
        if n < 20 || controls.iter().any(|v| !v.is_finite()) {
            return false;
        }
        controls.sort_unstable_by(f64::total_cmp);
        let median = controls[n / 2];
        let upper = controls[n - 1 - n / 20];
        (2.0..=40.).contains(&median) && before <= upper.min(2. * median) && after > upper
    })
}

pub(in crate::jpeg) fn veto(r: &Repairer, g: usize, proposed: &Block) -> bool {
    if !eligible(r, 0) {
        return false;
    }
    let cells = sites(r);
    let Some(&site) = cells.iter().find(|s| s.m == g / 3) else {
        return false;
    };
    let noise = Noise::new(&r.qt);
    let mut coef = r.d.coef_array();
    for (i, block) in coef.iter_mut().enumerate() {
        for (v, q) in block.iter_mut().zip(&r.qt[i % 3]) {
            *v *= *q;
        }
    }
    let Some(fits) = models(&noise, &coef, &cells, Some(site.interval)) else {
        return false;
    };
    let mut tile = std::array::from_fn(|c| r.pix[3 * site.m + c]);
    tile[g % 3] = *proposed;
    disagrees(&fits, &cells, &r.pix, site, &tile)
}
