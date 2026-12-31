use crate::util::json_str;
use crate::{deep, jpeg, png, Format};

pub(crate) struct Raster {
    pub width: usize,
    pub height: usize,
    pub rgb: Vec<u8>,
    pub known: Vec<bool>,
}

impl Raster {
    fn interpolate(&mut self, index: usize, a: Option<usize>, b: Option<usize>) {
        if let Some(left) = a.or(b) {
            let right = b.unwrap_or(left);
            for k in 0..3 {
                let lo = usize::from(self.rgb[3 * left + k]);
                let hi = usize::from(self.rgb[3 * right + k]);
                self.rgb[3 * index + k] = if left == right {
                    lo as u8
                } else {
                    ((lo * (right - index) + hi * (index - left) + (right - left) / 2)
                        / (right - left)) as u8
                };
            }
        }
    }

    fn fill(&mut self) {
        let w = self.width;
        let mut populated = vec![false; self.height];
        for (row, present) in populated.iter_mut().enumerate() {
            let mut previous = None;
            let mut x = row * w;
            let end = x + w;
            while x < end {
                if self.known[x] {
                    *present = true;
                    previous = Some(x);
                    x += 1;
                    continue;
                }
                let begin = x;
                while x < end && !self.known[x] {
                    x += 1;
                }
                for i in begin..x {
                    self.interpolate(i, previous, (x < end).then_some(x));
                }
            }
        }
        let mut previous = None;
        let mut y = 0;
        while y < self.height {
            if populated[y] {
                previous = Some(y);
                y += 1;
                continue;
            }
            let start = y;
            while y < self.height && !populated[y] {
                y += 1;
            }
            for row in start..y {
                for x in 0..w {
                    self.interpolate(
                        row * w + x,
                        previous.map(|r| r * w + x),
                        (y < self.height).then_some(y * w + x),
                    );
                }
            }
        }
    }
}

fn chunk(out: &mut Vec<u8>, name: &[u8; 4], bytes: &[u8]) {
    out.extend_from_slice(&(bytes.len() as u32).to_be_bytes());
    let start = out.len();
    out.extend_from_slice(name);
    out.extend_from_slice(bytes);
    out.extend_from_slice(&png::crc32(&out[start..]).to_be_bytes());
}

fn encode(width: usize, height: usize, channels: usize, samples: &[u8]) -> Vec<u8> {
    let mut out = png::SIGNATURE.to_vec();
    let mut hdr = [0u8; 13];
    hdr[..4].copy_from_slice(&(width as u32).to_be_bytes());
    hdr[4..8].copy_from_slice(&(height as u32).to_be_bytes());
    hdr[8] = 8;
    hdr[9] = if channels == 1 { 0 } else { 2 };
    chunk(&mut out, b"IHDR", &hdr);
    let mut raw = Vec::with_capacity(samples.len() + height);
    for row in samples.chunks_exact(width * channels) {
        raw.push(0);
        raw.extend_from_slice(row);
    }
    let mut deflate = Vec::with_capacity(raw.len() + raw.len().div_ceil(65535) * 5 + 6);
    deflate.extend([0x78, 1]);
    let mut parts = raw.chunks(65535).peekable();
    while let Some(part) = parts.next() {
        let len = part.len() as u16;
        deflate.push(u8::from(parts.peek().is_none()));
        deflate.extend(len.to_le_bytes());
        deflate.extend((!len).to_le_bytes());
        deflate.extend_from_slice(part);
    }
    deflate.extend_from_slice(&png::inflate::adler32(&raw).to_be_bytes());
    drop(raw);
    for part in deflate.chunks(65536) {
        chunk(&mut out, b"IDAT", part);
    }
    chunk(&mut out, b"IEND", &[]);
    out
}

pub(crate) struct Preview {
    pub image: Vec<u8>,
    pub mask: Option<Vec<u8>>,
    pub summary: String,
}

pub(crate) fn recover(data: &[u8], want_mask: bool, json: bool) -> Option<Preview> {
    if data.len() > 64 << 20 {
        return None;
    }
    let format = deep::identify(data)?;
    let decode = |d: &[u8]| match format {
        Format::Jpeg => jpeg::salvage::salvage(d),
        Format::Png => png::salvage::salvage(d),
    };
    let direct = decode(data).filter(|r| r.known.iter().any(|&v| v));
    let (mut raster, preparation) = if let Some(r) = direct {
        (r, "direct decode")
    } else {
        let (prepared, method) = match format {
            Format::Jpeg => jpeg::recovery::framing(data),
            Format::Png => png::structure::repair(data),
        }?;
        (decode(&prepared)?, method)
    };
    let total = raster.width.checked_mul(raster.height)?;
    if total == 0
        || total > 16_777_216
        || raster.known.len() != total
        || raster.rgb.len() != 3 * total
    {
        return None;
    }
    let decoded = raster.known.iter().filter(|&&v| v).count();
    if decoded == 0 {
        return None;
    }
    if decoded < total {
        raster.fill();
    }
    let name = match format {
        Format::Jpeg => "jpeg",
        Format::Png => "png",
    };
    let summary = if json {
        format!("{{\"format\":{},\"mode\":\"salvage\",\"preparation\":{},\"output_format\":\"png\",\"verified\":false,\"width\":{},\"height\":{},\"decoded_pixels\":{decoded},\"total_pixels\":{total},\"filled_pixels\":{},\"mask\":{want_mask}}}",
            json_str(name),json_str(preparation),raster.width,raster.height,total-decoded)
    } else {
        format!(
            "Unverified {name} preview ({preparation}), {}×{} pixels. Decoded {decoded}/{total}, filled {}.",
            raster.width,
            raster.height,
            total - decoded
        )
    };
    let mask = want_mask.then(|| {
        let pixels: Vec<_> = raster
            .known
            .iter()
            .map(|&b| if b { 255 } else { 0 })
            .collect();
        encode(raster.width, raster.height, 1, &pixels)
    });
    let image = encode(raster.width, raster.height, 3, &raster.rgb);
    Some(Preview {
        image,
        mask,
        summary,
    })
}
