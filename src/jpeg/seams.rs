use super::byte_repair;

pub(crate) fn inspect(data: &[u8]) -> Option<(bool, f64, f64)> {
    let r = byte_repair::decode(data).ok()??;
    let geo = r.geo();
    let all = r.d.n.max(1) as f64;
    let reached: i64 = r
        .d
        .iv
        .iter()
        .map(|iv| if iv.valid { iv.m1 - iv.m0 } else { iv.err_mcu.map_or(0, |m| (m - iv.m0).clamp(0, iv.m1 - iv.m0)) })
        .sum();
    let mut rough = 0f64;
    for si in 0..geo.ncomp {
        let (w, h, grid) = r.comp_grid(si);
        let floor = f64::from(r.noise_base(si));
        let mut pair = |a: &[f32; 64], b: &[f32; 64], step: usize, over: usize| {
            for i in 0..8 {
                rough += (f64::from(a[7 * over + step * i] - b[step * i]).abs() / floor).ln_1p();
            }
        };
        for y in 0..h {
            for x in 0..w {
                let own = &r.pix[grid[y * w + x]];
                if x + 1 < w {
                    pair(own, &r.pix[grid[y * w + x + 1]], 8, 1);
                }
                if y + 1 < h {
                    pair(own, &r.pix[grid[(y + 1) * w + x]], 1, 8);
                }
            }
        }
    }
    rough += 0.5 * r.d.ac.iter().map(|&a| (((a & 2047) - 1024).abs() as f64).ln_1p() + 1.).sum::<f64>();
    Some((r.d.valid, reached as f64 / all, rough))
}
