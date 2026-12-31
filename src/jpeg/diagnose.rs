use super::{byte_markers, byte_repair, scan::Why};

fn header_symptom(data: &[u8]) -> String {
    let Err(relative) = byte_markers::walk(&data[2..]) else {
        return "JPEG frame, component layout or coding tables failed validation".into();
    };
    let at = relative + 2;
    let tag = data
        .get(at..at + 2)
        .and_then(|pair| (pair[0] == 255).then_some(pair[1]));
    match tag {
        Some(0xc2) => "Progressive JPEG is outside the baseline decoder's scope".into(),
        Some(code @ (0xc3 | 0xc5..=0xc7 | 0xc9..=0xcb | 0xcd..=0xcf)) => {
            format!("Unsupported JPEG coding marker FF{code:02X} at byte offset {at}")
        }
        Some(0xd9) => "JPEG end marker occurs before the scan header".into(),
        Some(code) => {
            format!("Invalid or unsupported JPEG segment FF{code:02X} at byte offset {at}")
        }
        None if data.len() <= at + 1 => "JPEG header ends before a complete scan header".into(),
        None => format!("Expected a JPEG marker at byte offset {at}"),
    }
}

pub(crate) fn diagnose(data: &[u8]) -> String {
    if data.len() > 16 << 20 {
        return "JPEG exceeds the 16 MiB diagnostic limit".into();
    }
    if !data.starts_with(&[255, 216]) {
        return "JPEG start marker FF D8 is absent at byte zero".into();
    }
    let image = match byte_repair::decode(data) {
        Err(()) => return "JPEG geometry exceeds the decoder's block limit".into(),
        Ok(None) => return header_symptom(data),
        Ok(Some(r)) => r,
    };
    describe_scan(&image)
}

pub(super) fn describe_scan(image: &super::Repairer) -> String {
    let d = &image.d;
    if let Some(iv) = d.iv.iter().find(|iv| !iv.valid) {
        let mut mcu = iv.err_mcu.unwrap_or(iv.m0);
        let symptom = match iv.why {
            Some(Why::Code) => "an invalid Huffman code",
            Some(Why::Overflow) => "a coefficient run beyond its block",
            Some(Why::Eod) => "a block extending beyond the entropy data",
            Some(Why::Short) => "too few complete MCUs",
            Some(Why::BitsLeft(n)) if n < 8 => "invalid padding bits",
            Some(Why::BitsLeft(_)) => "excess entropy data",
            Some(Why::RstSequence) => "an unexpected restart number",
            Some(Why::MissingData) => "a missing restart interval",
            Some(Why::Bogus) => {
                if let Some(byte) = d
                    .bogus
                    .iter()
                    .map(|&at| d.u_of(at))
                    .find(|&offset| (iv.ub..iv.ue).contains(&offset))
                {
                    let i = iv
                        .starts
                        .partition_point(|&start| start <= byte * 8)
                        .saturating_sub(1);
                    mcu = iv.m0 + i as i64;
                }
                "an unexpected marker in entropy data"
            }
            None => "incomplete entropy data",
        };
        let m = mcu.clamp(iv.m0, iv.m1 - 1) as usize;
        let width = image.geo().mcux;
        let end = if d.eoi.is_none() {
            ". Missing JPEG end marker"
        } else {
            ""
        };
        return format!(
            "Detected {symptom} in JPEG interval {} near MCU column {}, row {} (one-based){end}",
            iv.k + 1,
            m % width + 1,
            m / width + 1
        );
    }
    if d.intervals.len() != d.iv_mcus.len() {
        return format!(
            "JPEG has {} restart intervals, expected {}",
            d.intervals.len(),
            d.iv_mcus.len()
        );
    }
    if d.eoi.is_none() {
        return "Missing JPEG end marker FF D9".into();
    }
    "JPEG scan decodes without an identified structural fault".into()
}
