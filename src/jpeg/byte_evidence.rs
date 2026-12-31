use super::color::rgb_overflow;
use super::repair::Repairer;
use super::scan::{outside8, sample_conflicts, Block};

pub(super) const MIN_MARGIN: f64 = 24.;

#[inline]
fn loss(delta: f32, scale: f32) -> f64 {
    f64::from((delta.abs() / scale).ln_1p())
}

fn seam(a: &Block, b: &Block, stride: usize, len: usize, two: bool, scale: f32) -> f64 {
    let mut sum = 0.;
    for k in 0..len {
        let i = k * (8 / stride);
        let left = a[i + 7 * stride];
        let step = b[i] - left;
        let direct = loss(step, scale);
        sum += if two {
            let slope = 0.5 * ((left - a[i + 6 * stride]) + (b[i + stride] - b[i]));
            0.5 * (direct + loss(step - slope, scale))
        } else {
            direct
        };
    }
    sum
}

fn interior(p: &Block, width: usize, height: usize, scale: f32) -> f64 {
    let mut variation = 0.;
    let mut clipping = 0.;
    for y in 0..height {
        for x in 0..width {
            let k = y * 8 + x;
            if x > 0 {
                variation += loss(p[k] - p[k - 1], scale);
            }
            if y > 0 {
                variation += loss(p[k] - p[k - 8], scale);
            }
            if !(-128.0..=127.0).contains(&p[k]) {
                clipping += loss(p[k] - p[k].clamp(-128., 127.), scale);
            }
        }
    }
    variation / 12. + clipping / 4.
}

pub(super) fn score(input: &Repairer) -> Option<f64> {
    score_range(input, 0, input.d.n)
}

pub(super) fn score_range(input: &Repairer, start_mcu: usize, end_mcu: usize) -> Option<f64> {
    if !input.d.valid || start_mcu >= end_mcu || end_mcu > input.d.n {
        return None;
    }
    let range = start_mcu * input.ns..end_mcu * input.ns;
    score_patch(
        input,
        start_mcu,
        &input.d.dc[range.clone()],
        &input.pix[range],
    )
}

#[derive(Clone, Default)]
struct Terms {
    inside: Option<Option<f64>>,
    left: Option<f64>,
    above: Option<f64>,
    right: Option<f64>,
    below: Option<f64>,
    rgb: Option<f64>,
}

pub(super) struct PatchCosts<'a> {
    image: &'a Repairer,
    start: usize,
    terms: Vec<Terms>,
    previous: Vec<Block>,
}

impl<'a> PatchCosts<'a> {
    pub(super) fn new(image: &'a Repairer, mcu: usize, blocks: usize) -> Self {
        let n = if blocks <= 8192 { blocks } else { 0 };
        Self {
            image,
            start: mcu,
            terms: vec![Terms::default(); n],
            previous: vec![[f32::NAN; 64]; n],
        }
    }
    pub(super) fn score(&mut self, dc: &[i64], px: &[Block]) -> Option<f64> {
        if self.terms.is_empty() {
            return score_patch(self.image, self.start, dc, px);
        }
        if px.len() != self.terms.len() {
            return None;
        }
        let input = self.image;
        let geo = input.geo();
        let start = self.start.checked_mul(input.ns)?;
        if start.checked_add(px.len())? > input.pix.len() || dc.len() != px.len() {
            return None;
        }
        for (i, b) in px.iter().enumerate() {
            if self.previous[i] == *b {
                continue;
            }
            self.previous[i] = *b;
            self.terms[i] = Terms::default();
            self.terms[i - i % input.ns].rgb = None;
            let g = start + i;
            let si = geo.blk_comp[g];
            let (h, v) = geo.hv[si];
            let x = geo.blk_bx[g];
            let y = geo.blk_by[g];
            if x + 1 < geo.bw[si] {
                let across = if (x + 1) % h == 0 {
                    input.ns - h + 1
                } else {
                    1
                };
                if let Some(right) = self.terms.get_mut(i + across) {
                    right.left = None;
                }
            }
            if y + 1 < geo.bh[si] {
                let down = if (y + 1) % v == 0 {
                    geo.mcux * input.ns - (v - 1) * h
                } else {
                    h
                };
                if let Some(below) = self.terms.get_mut(i + down) {
                    below.above = None;
                }
            }
        }
        accumulate(input, self.start, dc, px, &mut self.terms)
    }
}

pub(super) fn score_patch(
    input: &Repairer,
    start_mcu: usize,
    dc: &[i64],
    pixels: &[Block],
) -> Option<f64> {
    accumulate(input, start_mcu, dc, pixels, &mut [])
}

fn accumulate(
    input: &Repairer,
    start_mcu: usize,
    dc: &[i64],
    pixels: &[Block],
    terms: &mut [Terms],
) -> Option<f64> {
    let geo = input.geo();
    let start = start_mcu.checked_mul(input.ns)?;
    let stop = start.checked_add(pixels.len())?;
    if stop > input.pix.len()
        || pixels.len() != dc.len()
        || pixels.is_empty()
        || stop % input.ns != 0
    {
        return None;
    }
    let end_mcu = stop / input.ns;
    let sample = |g: usize| {
        if (start..stop).contains(&g) {
            &pixels[g - start]
        } else {
            &input.pix[g]
        }
    };

    for g in start..stop {
        let q = f64::from(input.qdc[geo.blk_comp[g]]);
        if (dc[g - start] as f64 * q + 0.5).abs() > 127.5 + 0.5 * q + 0.25 / 8. {
            return None;
        }
    }

    let (hs, vs) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let mut total = 0.;
    let mut first = 0;
    for (si, &(h, v)) in geo.hv.iter().enumerate() {
        let width = (geo.x * h).div_ceil(hs);
        let height = (geo.y * v).div_ceil(vs);
        let scale = input.noise_base(si);
        let across = input.ns - h + 1;
        let down = geo.mcux * input.ns - (v - 1) * h;
        for m in start_mcu..end_mcu {
            for slot in first..first + h * v {
                let g = m * input.ns + slot;
                let p = sample(g);
                let (x, y) = (geo.blk_bx[g], geo.blk_by[g]);
                let w = width.saturating_sub(x * 8);
                let t = height.saturating_sub(y * 8);
                if w == 0 || t == 0 {
                    continue;
                }
                let mut scratch = Terms::default();
                let saved = terms.get_mut(g - start).unwrap_or(&mut scratch);
                total += (*saved.inside.get_or_insert_with(|| {
                    if outside8(p) && sample_conflicts(std::slice::from_ref(p), &input.qt[si])[0] {
                        None
                    } else {
                        Some(interior(p, w.min(8), t.min(8), scale))
                    }
                }))?;
                if x > 0 {
                    let left = g - if x % h == 0 { across } else { 1 };
                    total += *saved
                        .left
                        .get_or_insert_with(|| seam(sample(left), p, 1, t.min(8), w > 1, scale));
                }
                if y > 0 {
                    let above = g - if y % v == 0 { down } else { h };
                    total += *saved
                        .above
                        .get_or_insert_with(|| seam(sample(above), p, 8, w.min(8), t > 1, scale));
                }
                if w > 8 && (x + 1) % h == 0 && g + across >= stop {
                    total += *saved.right.get_or_insert_with(|| {
                        seam(p, sample(g + across), 1, t.min(8), w > 9, scale)
                    });
                }
                if t > 8 && (y + 1) % v == 0 && g + down >= stop {
                    total += *saved.below.get_or_insert_with(|| {
                        seam(p, sample(g + down), 8, w.min(8), t > 9, scale)
                    });
                }
            }
        }
        first += h * v;
    }

    if geo.ncomp == 3
        && input.d.hdr().allow_ycbcr
        && geo.hv[1..] == [(1, 1), (1, 1)]
        && input.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
    {
        let (h, v) = geo.hv[0];
        if matches!((h, v), (1, 1) | (2, 1) | (2, 2)) {
            let floor = input.noise_base(0);
            for m in start_mcu..end_mcu {
                if (m % geo.mcux + 1) * 8 * h <= geo.x && (m / geo.mcux + 1) * 8 * v <= geo.y {
                    let frame = &pixels[m * input.ns - start..(m + 1) * input.ns - start];
                    let mut scratch = None;
                    let saved = terms
                        .get_mut(m * input.ns - start)
                        .map_or(&mut scratch, |s| &mut s.rgb);
                    total += *saved
                        .get_or_insert_with(|| f64::from(rgb_overflow(frame, h, v) / floor) / 8.);
                }
            }
        }
    }
    total.is_finite().then_some(total)
}
