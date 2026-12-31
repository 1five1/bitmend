use super::{be32, crc32, inflate::zlib_prefix, parse_ihdr, type_ok, Ihdr, SIGNATURE};
use crate::salvage::Raster;

const MAX_PIXELS: u64 = 1 << 24;
const MAX_RAW: u64 = 128 << 20;
const MAX_INPUT: usize = 64 << 20;
const MAX_CHUNKS: usize = 131_072;

pub(super) const ADAM7: [(usize, usize, usize, usize); 7] = [
    (0, 0, 8, 8),
    (4, 0, 8, 8),
    (0, 4, 4, 8),
    (2, 0, 4, 4),
    (0, 2, 2, 4),
    (1, 0, 2, 2),
    (0, 1, 1, 2),
];

struct Color<'a> {
    header: Ihdr,
    palette: &'a [u8],
    transparency: &'a [u8],
}

impl Color<'_> {
    fn pixel(&self, row: &[u8], x: usize) -> Option<[u8; 3]> {
        let h = self.header;
        let depth = h.depth as usize;
        let max = (1u32 << depth) - 1;
        let sample = |c: usize| -> u32 {
            let i = x * h.channels() as usize + c;
            match depth {
                16 => u16::from_be_bytes([row[i * 2], row[i * 2 + 1]]) as u32,
                8 => row[i] as u32,
                _ => {
                    let bit = i * depth;
                    (row[bit / 8] as u32 >> (8 - depth - bit % 8)) & max
                }
            }
        };

        let key = |c: usize| {
            let i = 2 * c;
            u16::from_be_bytes([self.transparency[i], self.transparency[i + 1]]) as u32
        };
        let (rgb, alpha, scale) = match h.color {
            0 => {
                let gray = sample(0);
                let clear = self.transparency.len() == 2 && gray == key(0);
                ([gray; 3], if clear { 0 } else { max }, max)
            }
            2 => {
                let rgb = [sample(0), sample(1), sample(2)];
                let clear = self.transparency.len() == 6 && (0..3).all(|k| rgb[k] == key(k));
                (rgb, if clear { 0 } else { max }, max)
            }
            3 => {
                let i = sample(0) as usize;
                let p = self.palette.get(i * 3..i * 3 + 3)?;
                let a = self.transparency.get(i).copied().unwrap_or(255);
                ([p[0] as u32, p[1] as u32, p[2] as u32], a as u32, 255)
            }
            4 => ([sample(0); 3], sample(1), max),
            6 => ([sample(0), sample(1), sample(2)], sample(3), max),
            _ => return None,
        };
        let m = u64::from(scale);
        let a = u64::from(alpha);
        let divisor = m * m;
        Some(rgb.map(|v| {
            let white = u64::from(v) * a + m * (m - a);
            ((white * 255 + divisor / 2) / divisor) as u8
        }))
    }
}

fn read(data: &[u8]) -> Option<(Color<'_>, Vec<u8>)> {
    if data.len() > MAX_INPUT
        || data.len() < 33
        || !data.starts_with(&SIGNATURE)
        || be32(data, 8) != 13
        || &data[12..16] != b"IHDR"
        || crc32(&data[12..29]) != be32(data, 29)
    {
        return None;
    }
    let h = parse_ihdr(&data[16..29])?;
    if u64::from(h.width) * u64::from(h.height) > MAX_PIXELS || h.raw_size() > MAX_RAW {
        return None;
    }
    let mut color = Color {
        header: h,
        palette: &[],
        transparency: &[],
    };
    let mut bytes = Vec::new();
    let mut pos = 33;
    let mut started = false;
    for _ in 0..MAX_CHUNKS {
        if pos + 8 > data.len() {
            break;
        }
        let len = be32(data, pos) as usize;
        let tag = &data[pos + 4..pos + 8];
        if started && tag != b"IDAT" {
            break;
        }
        if len > 0x7fff_ffff || !type_ok(tag) {
            break;
        }
        let first = pos + 8;
        let end = first.checked_add(len)?;
        let after = end.checked_add(4)?;
        if tag == b"IDAT" {
            started = true;
            bytes.extend_from_slice(&data[first..end.min(data.len())]);
            if after > data.len() {
                break;
            }
        } else {
            if after > data.len() {
                return None;
            }
            let payload = &data[first..end];
            match tag {
                b"PLTE" if h.color == 3 => {
                    if !color.palette.is_empty()
                        || len == 0
                        || len % 3 != 0
                        || len / 3 > (1 << h.depth)
                        || crc32(&data[pos + 4..end]) != be32(data, end)
                    {
                        return None;
                    }
                    color.palette = payload;
                }
                b"PLTE" if matches!(h.color, 2 | 6) => (),
                b"tRNS" => {
                    let legal = match h.color {
                        0 => len == 2,
                        2 => len == 6,
                        3 => len > 0 && len <= (1 << h.depth),
                        _ => false,
                    };
                    if !legal
                        || !color.transparency.is_empty()
                        || crc32(&data[pos + 4..end]) != be32(data, end)
                    {
                        return None;
                    }
                    color.transparency = payload;
                }
                _ if tag[0].is_ascii_uppercase() => return None,
                _ => (),
            }
        }
        pos = after;
    }
    if bytes.is_empty()
        || (h.color == 3
            && (color.palette.is_empty() || color.transparency.len() > color.palette.len() / 3))
    {
        return None;
    }
    Some((color, bytes))
}

fn paeth(left: u8, above: u8, corner: u8) -> u8 {
    let dx = i16::from(left) - i16::from(corner);
    let dy = i16::from(above) - i16::from(corner);
    let (a, b, c) = (dy.abs(), dx.abs(), (dx + dy).abs());
    if a <= b && a <= c {
        left
    } else if b <= c {
        above
    } else {
        corner
    }
}

pub(super) fn predictor(code: u8, left: u8, above: u8, corner: u8) -> u8 {
    match code {
        0 => 0,
        1 => left,
        2 => above,
        3 => ((u16::from(left) + u16::from(above)) / 2) as u8,
        _ => paeth(left, above, corner),
    }
}

pub(super) fn unfilter(row: &mut [u8], prev: &[u8], stride: usize, code: u8) -> bool {
    if code == 0 {
        return true;
    }
    if code > 4 {
        return false;
    }
    for i in 0..row.len() {
        let left = if i < stride { 0 } else { row[i - stride] };
        let above = prev.get(i).copied().unwrap_or(0);
        let corner = if i < stride {
            0
        } else {
            prev.get(i - stride).copied().unwrap_or(0)
        };
        let prediction = predictor(code, left, above, corner);
        row[i] = row[i].wrapping_add(prediction);
    }
    true
}

pub(crate) fn salvage(data: &[u8]) -> Option<Raster> {
    let (color, z) = read(data)?;
    let h = color.header;
    let (width, height) = (h.width as usize, h.height as usize);
    let mut raw = zlib_prefix(&z, h.raw_size() as usize);
    drop(z);
    let bpp = h.bits_pp() as usize;
    let first_width = if h.interlace == 0 {
        width
    } else {
        width.div_ceil(8)
    };
    if raw.len() <= (first_width * bpp).div_ceil(8) || raw[0] > 4 {
        return None;
    }
    let mut raster = Raster {
        width,
        height,
        rgb: vec![128; width * height * 3],
        known: vec![false; width * height],
    };
    let passes: &[_] = if h.interlace == 0 {
        &[(0, 0, 1, 1)]
    } else {
        &ADAM7
    };
    let mut offset = 0;
    'passes: for &(x0, y0, dx, dy) in passes {
        if x0 >= width || y0 >= height {
            continue;
        }
        let bytes = ((width - x0).div_ceil(dx) * bpp).div_ceil(8);
        for y in (y0..height).step_by(dy) {
            if raw.len() - offset < bytes + 1 {
                break 'passes;
            }
            let (done, rest) = raw.split_at_mut(offset);
            let prev = if y == y0 {
                &[][..]
            } else {
                &done[offset - bytes..]
            };
            let row = &mut rest[..1 + bytes];
            let (code, row) = row.split_first_mut()?;
            if !unfilter(row, prev, bpp.div_ceil(8), *code) {
                break 'passes;
            }
            offset += bytes + 1;
            for (j, x) in (x0..width).step_by(dx).enumerate() {
                if let Some(rgb) = color.pixel(row, j) {
                    let i = y * width + x;
                    raster.rgb[3 * i..3 * i + 3].copy_from_slice(&rgb);
                    raster.known[i] = true;
                }
            }
        }
    }
    raster.known.iter().any(|&v| v).then_some(raster)
}
