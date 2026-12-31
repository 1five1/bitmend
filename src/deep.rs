use crate::util::json_str;
use crate::{byte_repair, jpeg, png, Format};

pub(crate) type Candidate = (Vec<u8>, &'static str);
pub(crate) fn identify(data: &[u8]) -> Option<Format> {
    if data.starts_with(&png::SIGNATURE) {
        return Some(Format::Png);
    }
    if data.starts_with(&[255, 216]) {
        return Some(Format::Jpeg);
    }
    if byte_repair::looks_like(data, &png::SIGNATURE)
        || png::structure::looks_like(data)
        || data.get(12..16) == Some(&b"IHDR"[..])
    {
        return Some(Format::Png);
    }
    if byte_repair::looks_like(data, &[255, 216, 255])
        || data
            .windows(2)
            .take(3)
            .any(|w| w[0] == 255 && matches!(w[1], 192 | 193 | 196 | 219 | 221 | 224..=239 | 254))
    {
        return Some(Format::Jpeg);
    }
    None
}

pub(crate) struct Report {
    format: Option<Format>,
    pub output: Option<Vec<u8>>,
    pub valid: bool,
    method: &'static str,
    symptom: Option<String>,
    pub guessed: Option<Vec<&'static str>>,
    scan: Option<Rebuild>,
    pub rebuilt: Option<jpeg::progressive::Dropped>,
}

struct Rebuild {
    lost: usize,
    total: usize,
    runs: Vec<(usize, usize)>,
    rect: [usize; 4],
    tables: bool,
    boxes: Vec<[usize; 4]>,
}

impl Rebuild {
    fn share(&self) -> f64 {
        self.lost as f64 / self.total.max(1) as f64
    }

    fn json(&self) -> String {
        let runs: Vec<String> = self.runs.iter().take(64).map(|(a, b)| format!("[{a},{b}]")).collect();
        let [x, y, w, h] = self.rect;
        format!(
            ",\"lost_mcus\":{},\"total_mcus\":{},\"lost_share\":{:.4},\"lost_rect\":{{\"x\":{x},\"y\":{y},\"w\":{w},\"h\":{h}}},\"lost_runs\":[{}],\"tables_rewritten\":{}",
            self.lost,
            self.total,
            self.share(),
            runs.join(","),
            self.tables
        )
    }

    fn text(&self) -> String {
        if self.lost == 0 {
            return "no part of the picture was lost; damaged data realigned".into();
        }
        let [x, y, w, h] = self.rect;
        format!(
            "{:.1}% of the picture was lost ({} of {} blocks, area {w}x{h} at {x},{y}) and filled with flat colour",
            100. * self.share(),
            self.lost,
            self.total
        )
    }
}

impl Report {
    fn restored(fmt: Format, c: Candidate) -> Self {
        Self {
            format: Some(fmt),
            output: Some(c.0),
            valid: true,
            method: c.1,
            symptom: None,
            guessed: None,
            scan: None,
            rebuilt: None,
        }
    }
    fn rebuilt(r: jpeg::header_rebuild::Rebuilt) -> Self {
        Self {
            format: Some(Format::Jpeg),
            output: Some(r.bytes),
            valid: true,
            method: "rebuilt the JPEG header around the surviving scan data",
            symptom: None,
            guessed: Some(r.guessed),
            scan: None,
            rebuilt: None,
        }
    }
    fn realigned(r: jpeg::realign::Rebuilt) -> Self {
        Self {
            format: Some(Format::Jpeg),
            output: Some(r.data),
            valid: true,
            method: "rebuilt the scan around lost data",
            symptom: None,
            guessed: None,
            scan: Some(Rebuild {
                lost: r.lost,
                total: r.total,
                runs: r.runs,
                rect: r.rect,
                tables: r.tables,
                boxes: r.boxes,
            }),
            rebuilt: None,
        }
    }

    pub fn filled(&self) -> Vec<[usize; 4]> {
        self.scan.as_ref().map(|s| s.boxes.clone()).unwrap_or_default()
    }

    pub fn lost_share(&self) -> Option<f64> {
        self.scan.as_ref().map(Rebuild::share)
    }

    fn rebuilt_fields(&self) -> String {
        let Some(d) = &self.rebuilt else {
            return format!(",\"rebuilt\":{}", self.guessed.is_some() || self.scan.is_some());
        };
        let scans: Vec<String> = d.scans.iter().map(|s| s.to_string()).collect();
        let skipped: Vec<String> = d.skipped.iter().map(|(a, b)| format!("[{a},{b}]")).collect();
        let ended: Vec<String> = d
            .ended
            .iter()
            .map(|(s, k, n, what)| format!("{{\"scan\":{s},\"blocks_kept\":{k},\"blocks\":{n},\"part\":{}}}", json_str(what)))
            .collect();
        format!(
            ",\"rebuilt\":true,\"dropped_scans\":[{}],\"ended_scans\":[{}],\"kept_scans\":{},\"scans_found\":{},\"skipped_bytes\":[{}],\"tolerant\":{},\"missing\":{}",
            scans.join(","),
            ended.join(","),
            d.kept,
            d.seen,
            skipped.join(","),
            d.tolerant,
            json_str(&d.note())
        )
    }
    pub fn describe(&self, json: bool) -> String {
        let fmt = match self.format {
            Some(Format::Png) => "png",
            Some(Format::Jpeg) => "jpeg",
            None => "unknown",
        };
        let symptom = self.symptom.as_deref().unwrap_or_default();
        if json {
            let cause = if symptom.is_empty() {
                "null".into()
            } else {
                json_str(symptom)
            };
            let guessed = match &self.guessed {
                Some(g) => format!(",\"guessed\":[{}]", g.iter().map(|x| json_str(x)).collect::<Vec<_>>().join(",")),
                None => String::new(),
            };
            let scan = self.scan.as_ref().map_or_else(String::new, Rebuild::json);
            format!("{{\"format\":{},\"mode\":\"deep\",\"valid\":{},\"changed\":{}{},\"method\":{},\"symptom\":{cause},\"exact_verified\":false{guessed}{scan}}}",json_str(fmt),self.valid,self.output.is_some(),self.rebuilt_fields(),json_str(self.method))
        } else {
            let action = if let Some(d) = &self.rebuilt {
                return format!(
                    "{fmt} REBUILT, not restored — {}; {} of {} scans kept; {}{}",
                    self.method,
                    d.kept,
                    d.seen,
                    d.note(),
                    if symptom.is_empty() { String::new() } else { format!(". {symptom}") }
                );
            } else if self.output.is_some() {
                "candidate"
            } else {
                "unchanged"
            };
            let suffix = if symptom.is_empty() {
                String::new()
            } else {
                format!(". {symptom}")
            };
            if let Some(r) = &self.scan {
                return format!("{fmt} REBUILT, not restored — {}; {}", self.method, r.text());
            }
            if let Some(g) = &self.guessed {
                let parts = if g.is_empty() {
                    "nothing was guessed".to_string()
                } else {
                    format!("guessed: {}", g.join("; "))
                };
                return format!("{fmt} REBUILT, not restored — the header was rebuilt and the picture data kept as found; {parts}");
            }
            format!("{fmt} {action} — {}{suffix}", self.method)
        }
    }
}

pub(crate) fn strict(data: &[u8]) -> Option<Format> {
    if data.starts_with(&png::SIGNATURE) && png::byte_repair::valid(data) {
        Some(Format::Png)
    } else if data.starts_with(&[255, 216, 255])
        && data.ends_with(&[255, 217])
        && jpeg::recovery::complete(data)
    {
        Some(Format::Jpeg)
    } else if data.starts_with(&[255, 216, 255])
        && jpeg::progressive::applies(data)
        && jpeg::progressive::valid(data)
    {
        Some(Format::Jpeg)
    } else {
        None
    }
}

fn magic(d: &[u8]) -> bool {
    d.starts_with(&png::SIGNATURE) || d.starts_with(&[255, 216, 255])
}

fn undo_crlf(data: &[u8]) -> Option<Vec<u8>> {
    if !data.contains(&10)
        || data
            .iter()
            .enumerate()
            .any(|(i, &b)| b == 10 && (i == 0 || data[i - 1] != 13))
    {
        return None;
    }
    Some(
        data.iter()
            .enumerate()
            .filter_map(|(i, &b)| (b != 13 || data.get(i + 1) != Some(&10)).then_some(b))
            .collect(),
    )
}

fn transport(data: &[u8]) -> Option<Report> {
    if data.len() < 12 {
        return None;
    }
    let mut result: Option<Report> = None;
    let mut offer = |d: Vec<u8>, method| {
        if d != data
            && result
                .as_ref()
                .is_none_or(|r| r.output.as_ref() != Some(&d))
        {
            if let Some(fmt) = strict(&d) {
                if result.is_some() {
                    return false;
                }
                result = Some(Report::restored(fmt, (d, method)));
            }
        }
        true
    };
    let mut probe = |index: &dyn Fn(usize) -> usize, map: fn(u8) -> u8, method| {
        let prefix: [u8; 8] = std::array::from_fn(|i| map(data[index(i)]));
        !magic(&prefix)
            || offer(
                (0..data.len()).map(|i| map(data[index(i)])).collect(),
                method,
            )
    };
    if !probe(&|i| data.len() - i - 1, |b| b, "reversed file order")
        || !probe(&|i| i, |b| !b, "inverted bits")
        || !probe(&|i| i, u8::reverse_bits, "reversed bit order within bytes")
        || !probe(&|i| i, |b| b.rotate_left(4), "swapped nibbles")
    {
        return None;
    }
    for word in [2, 4, 8] {
        let stop = data.len() / word * word;
        if !probe(
            &|i| if i < stop { i ^ (word - 1) } else { i },
            |b| b,
            "reversed bytes within words",
        ) {
            return None;
        }
    }
    if data.len() % 2 == 0
        && data.chunks_exact(2).all(|p| p[0] == p[1])
        && !offer(data.iter().step_by(2).copied().collect(), "doubled bytes")
    {
        return None;
    }
    if let Some(d) = undo_crlf(data) {
        if !offer(d, "reversed LF to CRLF expansion") {
            return None;
        }
    }
    let mut attempts = 0;
    for (i, &b) in data.iter().enumerate().skip(1) {
        if !matches!(b, 137 | 255) || !magic(&data[i..]) {
            continue;
        }
        let shifted = data[..i].ends_with(&[255, 217]) || data[..i].ends_with(b"IEND\xaeB\x60\x82");
        if !shifted && i > 65536 {
            continue;
        }
        attempts += 1;
        if attempts > 8 {
            return None;
        }
        if shifted {
            let mut d = data.to_vec();
            d.rotate_left(i);
            if !offer(d, "restored circular file order") {
                return None;
            }
        }
        if i <= 65536 && !offer(data[i..].to_vec(), "removed bytes before image signature") {
            return None;
        }
    }
    result
}

pub(crate) fn repair(data: &[u8]) -> Report {
    let fmt = identify(data);
    let skip = |method, diagnosis: Option<String>| Report {
        format: fmt,
        output: None,
        valid: false,
        method,
        guessed: None,
        scan: None,
        symptom: match fmt {
            Some(Format::Png) => Some(png::diagnose::diagnose(data)),
            Some(Format::Jpeg) => diagnosis,
            None => None,
        },
        rebuilt: None,
    };
    if data.len() > 64 << 20 {
        return skip("input exceeds deep search limit", None);
    }
    let has_magic = magic(data);
    if !has_magic {
        if let Some(r) = transport(data) {
            return r;
        }
    }
    let png_header = || {
        png::header_fill::repair(data).map(|d| {
            Report::restored(
                Format::Png,
                (d, "restored PNG signature and header fields confirmed by the header checksum"),
            )
        })
    };
    let rebuild = || {
        jpeg::header_rebuild::rebuild(data)
            .filter(|r| strict(&r.bytes) == Some(Format::Jpeg))
            .map(Report::rebuilt)
    };
    let Some(format) = fmt else {
        if let Some(r) = png_header().or_else(rebuild) {
            return r;
        }
        return skip("no supported image framing found", None);
    };
    let intact = || Report {
        format: fmt,
        output: None,
        valid: true,
        method: "input already validates",
        symptom: None,
        guessed: None,
        scan: None,
        rebuilt: None,
    };
    if format == Format::Jpeg && has_magic && jpeg::progressive::applies(data) {
        let r = jpeg::progressive::repair(data, true);
        if r.was_valid {
            return intact();
        }
        let method = if r.rebuilt.is_some() {
            "rebuilt from the intact progressive data; damaged scans were ended early with new end codes"
        } else if r.valid {
            "restored flipped bits found by strict progressive decoding"
        } else {
            "no exact repair or rebuild of the progressive scans validated"
        };
        return Report {
            format: fmt,
            output: r.valid.then_some(r.output),
            valid: r.valid,
            method,
            symptom: r.symptom,
            guessed: None,
            scan: None,
            rebuilt: r.rebuilt,
        };
    }
    let (candidate, diagnosis) = match format {
        Format::Png if png::byte_repair::valid(data) => return intact(),
        Format::Png => match png::deep::repair(data) {
            Ok(candidate) => (candidate, None),
            Err(why) => return png_header().unwrap_or_else(|| skip(why, None)),
        },
        Format::Jpeg => match jpeg::recovery::attempt(data) {
            jpeg::recovery::Attempt::Valid(Some((bytes, method))) if strict(&bytes) == fmt => {
                return Report::restored(format, (bytes, method))
            }
            jpeg::recovery::Attempt::Valid(_) => return intact(),
            jpeg::recovery::Attempt::Broken(attempt, symptom) => (attempt, Some(symptom)),
        },
    };
    if let Some((output, why)) = candidate {
        if output != data && strict(&output) == fmt {
            return Report::restored(format, (output, why));
        }
    }
    if let Some(d) = crate::repetition::repair(data, |candidate| strict(candidate) == fmt) {
        return Report::restored(format, (d, "restored repeated data in a zero or FF run"));
    }
    if has_magic {
        if let Some(d) = undo_crlf(data) {
            if strict(&d) == fmt {
                return Report::restored(format, (d, "reversed LF to CRLF expansion"));
            }
        }
    }
    if format == Format::Jpeg {
        if let Some(r) = jpeg::realign::rebuild(data) {
            return Report::realigned(r);
        }
    }
    let last = match format {
        Format::Jpeg => rebuild(),
        Format::Png => png_header(),
    };
    if let Some(r) = last {
        return r;
    }
    skip(
        "no supported repair validated within the search limits",
        diagnosis,
    )
}
