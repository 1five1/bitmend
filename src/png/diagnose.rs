use super::{be32, crc_ok, parse_ihdr, type_ok, Chunk, SIGNATURE};

pub(crate) fn diagnose(data: &[u8]) -> String {
    if data.len() > 64 << 20 {
        return "PNG exceeds the 64 MiB deep search limit".into();
    }
    if let Some(i) = (0..8).find(|&i| data.get(i) != Some(&SIGNATURE[i])) {
        return format!("PNG signature is missing or differs at byte {i}");
    }
    let mut pos = 8;
    let mut header: Option<super::Ihdr> = None;
    let mut palette = false;
    let mut first_idat = None;
    let mut compressed = 0;
    let mut prefix = [0u8; 2];
    let mut ended = false;

    for _ in 0..131072 {
        let rest = &data[pos..];
        if rest.is_empty() {
            let expected = if header.is_none() {
                "IHDR"
            } else if first_idat.is_none() {
                "IDAT"
            } else {
                "IEND"
            };
            return format!("PNG ends at byte {pos} without an {expected} chunk");
        }
        if rest.len() < 8 {
            return format!("Incomplete PNG chunk header at byte {pos}");
        }
        let length = be32(rest, 0) as usize;
        if !type_ok(&rest[4..8]) {
            return format!("Invalid PNG chunk type at byte {}", pos + 4);
        }
        let c = Chunk {
            offset: pos,
            length,
            ctype: rest[4..8].try_into().unwrap(),
        };
        if length > 0x7fff_ffff {
            return format!("Invalid {} length at byte {pos}", c.name());
        }
        if length + 12 > rest.len() {
            return format!(
                "{} at byte {pos} declares {length} data bytes but the complete chunk does not fit",
                c.name()
            );
        }
        if !crc_ok(data, &c) {
            return format!("{} chunk at byte {pos} fails its CRC check", c.name());
        }
        if let Some(h) = header {
            if first_idat.is_some() && &c.ctype != b"IDAT" {
                ended = true;
            }
            match &c.ctype {
                b"IHDR" => return format!("Duplicate PNG IHDR chunk at byte {pos}"),
                b"PLTE" => {
                    if palette
                        || first_idat.is_some()
                        || matches!(h.color, 0 | 4)
                        || length == 0
                        || length % 3 != 0
                        || length > 768
                        || (h.color == 3 && length / 3 > 1 << h.depth)
                    {
                        return format!("Invalid or misplaced PNG palette at byte {pos}");
                    }
                    palette = true;
                }
                b"IDAT" => {
                    if ended {
                        return format!("IDAT at byte {pos} is separated from earlier image data");
                    }
                    if h.color == 3 && !palette {
                        return format!("Indexed PNG has no palette before IDAT at byte {pos}");
                    }
                    first_idat.get_or_insert(pos);
                    if compressed < 2 {
                        let count = length.min(2 - compressed);
                        prefix[compressed..compressed + count].copy_from_slice(&rest[8..8 + count]);
                    }
                    compressed += length;
                }
                b"IEND" => {
                    if length != 0 {
                        return format!("IEND at byte {pos} has a nonzero length");
                    }
                    let Some(start) = first_idat else {
                        return format!("No image data before IEND at byte {pos}");
                    };
                    if c.end() != data.len() {
                        return format!("Extra bytes follow PNG IEND at byte {}", c.end());
                    }
                    if compressed < 8 {
                        return format!("Image data from the IDAT chunk at byte {start} is too short to contain a zlib stream");
                    }
                    if prefix[0] & 15 != 8
                        || prefix[0] >> 4 > 7
                        || prefix[1] & 32 != 0
                        || u16::from_be_bytes(prefix) % 31 != 0
                    {
                        return format!(
                            "Invalid zlib header starting in the IDAT chunk at byte {start}"
                        );
                    }
                    return format!("PNG chunk checksums pass but the image stream from IDAT at byte {start} failed validation");
                }
                _ if c.ctype[0].is_ascii_uppercase() => {
                    return format!("Unsupported critical PNG chunk {} at byte {pos}", c.name())
                }
                _ => {}
            }
        } else {
            if &c.ctype != b"IHDR" {
                return format!("Expected PNG IHDR at byte {pos}, found {}", c.name());
            }
            let Some(h) = parse_ihdr(&data[c.data_range()]) else {
                return format!("Invalid PNG dimensions or format in IHDR at byte {pos}");
            };
            if u64::from(h.width) * u64::from(h.height) > 1 << 30 || h.raw_size() > 128 << 20 {
                return format!(
                    "PNG dimensions {}×{} in IHDR at byte {pos} exceed the image validation limit",
                    h.width, h.height
                );
            }
            header = Some(h);
        }
        pos = c.end();
    }
    format!("PNG chunk count exceeds the validation limit at byte {pos}")
}
