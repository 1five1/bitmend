use super::scan::{
    decode_span, idct_block, padding_ok, parse_headers, qtables, Block, Header, Kind, Rec, Shared,
    Words, FAR, ZIGZAG,
};
use crate::salvage::Raster;

const MAX_SLOTS: usize = 10;
const MAX_PIXELS: usize = 1 << 24;
const MAX_BLOCKS: usize = 3 * MAX_PIXELS / 64;

enum Color {
    Gray,
    YCbCr,
    Rgb,
    AdobeCmyk,
    AdobeYcck,
}

fn adobe(data: &[u8]) -> Option<u8> {
    let mut p = 2;
    while *data.get(p)? == 0xff {
        while *data.get(p)? == 0xff {
            p += 1;
        }
        let tag = *data.get(p)?;
        p += 1;
        let n = u16::from_be_bytes(data.get(p..p + 2)?.try_into().ok()?) as usize;
        if n < 2 {
            return None;
        }
        let payload = data.get(p + 2..p + n)?;
        if tag == 0xee && payload.starts_with(b"Adobe") {
            return payload.get(11).copied();
        }
        if tag == 0xda {
            break;
        }
        p += n;
    }
    None
}

fn setup(data: &[u8], h: &Header) -> Option<(Color, [usize; 4])> {
    let count = h.comps.len();
    if !matches!(count, 1 | 3 | 4)
        || count != h.scan.len()
        || h.x.checked_mul(h.y)? > MAX_PIXELS
        || h.scan_start >= data.len()
        || data.get(h.scan_start.checked_sub(3)?..h.scan_start)? != [0, 63, 0]
    {
        return None;
    }
    let (mut mx, mut my, mut slots) = (1, 1, 0);
    let mut order = [0; 4];
    for (i, c) in h.comps.iter().enumerate() {
        if !(1..=4).contains(&c.h)
            || !(1..=4).contains(&c.v)
            || h.comps[..i].iter().any(|prior| prior.id == c.id)
        {
            return None;
        }
        mx = mx.max(c.h);
        my = my.max(c.v);
        slots += c.h * c.v;
        order[i] = h.scan.iter().position(|s| s.id == c.id)?;
    }
    if count == 1 {
        mx = 1;
        my = 1;
        slots = 1;
    }
    let mcus = h.x.div_ceil(8 * mx).checked_mul(h.y.div_ceil(8 * my))?;
    if slots > MAX_SLOTS || mcus.checked_mul(slots)? > MAX_BLOCKS {
        return None;
    }
    let color = match (count, adobe(data)) {
        (1, _) => Color::Gray,
        (3, Some(0)) => Color::Rgb,
        (3, None) if h.comps.iter().map(|c| c.id).eq(*b"RGB") => Color::Rgb,
        (3, Some(1) | None) if h.allow_ycbcr => Color::YCbCr,
        (4, Some(0)) => Color::AdobeCmyk,
        (4, Some(2)) => Color::AdobeYcck,
        _ => return None,
    };
    Some((color, order))
}

impl Color {
    fn rgb(&self, [a, b, c, k]: [f32; 4]) -> [u8; 3] {
        let ycc = || {
            [
                a + 1.402 * c,
                a - 0.344136 * b - 0.714136 * c,
                a + 1.772 * b,
            ]
        };
        let byte = |v: f32| (v + 128.).round().clamp(0., 255.) as u8;
        let black = |v: u8| ((u32::from(v) * u32::from(byte(k)) + 127) / 255) as u8;
        match self {
            Self::Gray => [byte(a); 3],
            Self::Rgb => [a, b, c].map(byte),
            Self::YCbCr => ycc().map(byte),
            Self::AdobeCmyk => [a, b, c].map(|v| black(byte(v))),
            Self::AdobeYcck => ycc().map(|v| black(255 - byte(v))),
        }
    }
}

struct Run<'a> {
    raw: &'a [u8],
    restart: Option<u8>,
}

fn runs(scan: &[u8], expected: usize) -> (Vec<Run<'_>>, bool) {
    let mut runs = Vec::new();
    let (mut start, mut i, mut restart) = (0, 0, None);
    let mut cut = None;
    while i < scan.len() {
        if scan[i] != 0xff {
            i += 1;
            continue;
        }
        let first = i;
        while scan.get(i) == Some(&0xff) {
            i += 1;
        }
        let Some(&tag) = scan.get(i) else {
            cut.get_or_insert(first);
            break;
        };
        i += 1;
        match tag {
            0 if i == first + 2 => continue,
            0xd0..=0xd7 | 0xd9 => {
                runs.push(Run {
                    raw: &scan[start..cut.unwrap_or(first)],
                    restart,
                });
                if tag == 0xd9 || expected == 1 {
                    return (runs, tag == 0xd9);
                }
                if runs.len() > expected + 32 {
                    runs.truncate(1);
                    return (runs, false);
                }
                start = i;
                restart = Some(tag - 0xd0);
                cut = None;
            }
            _ => {
                cut.get_or_insert(first);
            }
        }
    }
    runs.push(Run {
        raw: &scan[start..cut.unwrap_or(scan.len())],
        restart,
    });
    (runs, false)
}

fn placement(runs: &[Run<'_>], expected: usize, eoi: bool) -> Vec<Option<usize>> {
    let mut at = vec![None; expected];
    at[0] = Some(0);
    let mut prefix = 1;
    while prefix < runs.len()
        && prefix < expected
        && runs[prefix].restart == Some(((prefix - 1) % 8) as u8)
    {
        prefix += 1;
    }
    let mut suffix = runs.len();
    if eoi {
        while suffix > 1 && runs.len() - suffix + 1 < expected {
            let pos = expected - (runs.len() - suffix + 1);
            if runs[suffix - 1].restart != Some(((pos - 1) % 8) as u8) {
                break;
            }
            suffix -= 1;
        }
    }
    let mut last = 0;
    for (i, run) in runs.iter().enumerate().skip(1) {
        let Some(id) = run.restart else { continue };
        let proposed = match (i < prefix, i >= suffix) {
            (true, true) if runs.len() != expected => continue,
            (true, _) => i,
            (_, true) => expected - (runs.len() - i),
            _ if runs.len() <= expected && expected - runs.len() < 8 => {
                let skipped = (8 + usize::from(id) - (i - 1) % 8) % 8;
                if skipped > expected - runs.len() {
                    continue;
                }
                i + skipped
            }
            _ => continue,
        };
        if proposed <= last {
            at[proposed] = None;
        } else {
            at[proposed] = Some(i);
            last = proposed;
        }
    }
    at
}

#[derive(Default)]
struct Entropy(Vec<u8>);

impl Words for Entropy {
    fn word(&self, j: usize) -> u32 {
        self.0
            .get(j..j + 4)
            .map_or(0, |v| u32::from_be_bytes(v.try_into().unwrap()))
    }
}

impl Entropy {
    fn load(&mut self, raw: &[u8]) -> i64 {
        self.0.clear();
        let mut i = 0;
        while i < raw.len() {
            self.0.push(raw[i]);
            i += if raw[i] == 255 { 2 } else { 1 };
        }
        let bits = self.0.len() as i64 * 8;
        self.0.extend([0; 4]);
        bits
    }
}

struct Decoder<'a> {
    sh: &'a Shared,
    color: Color,
    order: [usize; 4],
    table: Vec<Block>,
    energy: Vec<f64>,
    entropy: Entropy,
    record: Rec,
}

impl Decoder<'_> {
    fn interval(&mut self, raw: &[u8], first: usize, end: usize, out: &mut Raster) {
        let mut bits = self.entropy.load(raw);
        if let Some(cut) = self.entropy.0[..bits as usize / 8]
            .windows(16)
            .position(|w| w == [0; 16])
        {
            let check = decode_span(
                &self.entropy,
                0,
                0,
                0,
                &mut [0; 4],
                0,
                (end - first) as i64,
                bits,
                &self.sh.ctx,
                &mut Rec::default(),
                0,
                None,
                FAR,
                None,
            );
            if check.kind != Kind::End || !padding_ok(&self.entropy.0, check.pos, bits) {
                bits = (cut * 8) as i64;
            }
        }
        let mut pred = [0; 4];
        let mut pos = 0;
        for mcu in first..end {
            if pos >= bits {
                break;
            }
            let rec = &mut self.record;
            rec.rp.clear();
            rec.rd.clear();
            rec.ra.clear();
            let last = decode_span(
                &self.entropy,
                pos,
                0,
                0,
                &mut pred,
                1,
                1,
                bits,
                &self.sh.ctx,
                rec,
                0,
                None,
                FAR,
                None,
            );
            let mut ready = if last.kind == Kind::End {
                self.sh.ctx.nslots
            } else {
                last.s
            };
            let mut pix = [[0f32; 64]; MAX_SLOTS];
            for &a in &rec.ra {
                let g = (a >> 17) as usize;
                if g < ready {
                    pix[g][ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
                }
            }
            for (i, b) in pix[..ready].iter_mut().enumerate() {
                let si = self.sh.ctx.slot_comp[i];
                let q = &self.table[si];
                let mean = rec.rd[i] as f64 * f64::from(q[0]) / 8.;
                if (mean + 0.5).abs() > 127.5 + 0.5 * f64::from(q[0]) / 8. + 0.25 / 8.
                    || b.iter()
                        .zip(q)
                        .map(|(&c, &k)| f64::from(c * k).powi(2))
                        .sum::<f64>()
                        > self.energy[si]
                {
                    ready = i;
                    break;
                }
                b[0] = rec.rd[i] as f32;
                *b = idct_block(b, q);
            }
            self.paint(out, mcu, &pix[..ready]);
            if ready < self.sh.ctx.nslots {
                break;
            }
            pos = last.pos;
        }
    }

    fn paint(&self, out: &mut Raster, mcu: usize, pix: &[Block]) {
        let geo = &self.sh.geo;
        let (mx, my) = if geo.ncomp == 1 {
            (1, 1)
        } else {
            (geo.hmax, geo.vmax)
        };
        let x0 = mcu % geo.mcux * 8 * mx;
        let y0 = mcu / geo.mcux * 8 * my;
        for dy in 0..(out.height - y0).min(8 * my) {
            for dx in 0..(out.width - x0).min(8 * mx) {
                let mut samples = [0.; 4];
                let mut offset = 0;
                for (si, &(h, v)) in geo.hv.iter().enumerate() {
                    let (x, y) = (dx * h / mx, dy * v / my);
                    let g = offset + (y / 8) * h + x / 8;
                    let Some(block) = pix.get(g) else { break };
                    samples[si] = block[y % 8 * 8 + x % 8];
                    offset += h * v;
                }
                if offset != geo.nslots {
                    continue;
                }
                let p = (dy + y0) * out.width + dx + x0;
                let rgb = self.color.rgb(self.order.map(|i| samples[i]));
                out.rgb[p * 3..p * 3 + 3].copy_from_slice(&rgb);
                out.known[p] = true;
            }
        }
    }
}

pub(crate) fn salvage(data: &[u8]) -> Option<Raster> {
    if data.len() > 64 << 20 {
        return None;
    }
    let header = parse_headers(data).ok()?;
    let (color, order) = setup(data, &header)?;
    let sh = Shared::new(data).ok()?;
    let pixels = header.x * header.y;
    let mut output = Raster {
        width: header.x,
        height: header.y,
        rgb: vec![128; 3 * pixels],
        known: vec![false; pixels],
    };
    let table = qtables(&sh);
    let energy = table
        .iter()
        .map(|qt| {
            let norm = qt.iter().map(|&x| f64::from(x).powi(2)).sum::<f64>().sqrt();
            (1024. + norm * 0.5 + 16.).powi(2)
        })
        .collect();
    let mut decoder = Decoder {
        sh: &sh,
        color,
        order,
        table,
        energy,
        entropy: Entropy::default(),
        record: Rec::default(),
    };
    let step = if header.ri == 0 {
        sh.geo.nmcu
    } else {
        header.ri
    };
    let count = sh.geo.nmcu.div_ceil(step);
    let (spans, eoi) = runs(&data[header.scan_start..], count);
    for (j, index) in placement(&spans, count, eoi).into_iter().enumerate() {
        if let Some(i) = index {
            let first = j * step;
            decoder.interval(
                spans[i].raw,
                first,
                (first + step).min(sh.geo.nmcu),
                &mut output,
            );
        }
    }
    output.known.iter().any(|&k| k).then_some(output)
}
