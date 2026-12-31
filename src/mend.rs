use crate::sums::mkv;
use crate::detail::{percent, Detail};
use crate::jpeg::realign::Drawing;
use crate::{twins, byte_repair, deep, film, jpeg, png, sums, Format};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Verdict {
    Healthy,
    Proven,
    Likely,
    Rebuilt,
    Unsure,
    Broken,
    CannotRead,
    Locked,
    Unknown,
}

pub(crate) struct Mended {
    pub kind: &'static str,
    pub verdict: Verdict,
    pub output: Option<Vec<u8>>,
    pub note: String,
    pub detail: Detail,
}

impl Mended {
    pub(crate) fn plain(kind: &'static str, verdict: Verdict, note: impl Into<String>) -> Self {
        Mended { detail: Default::default(),
            kind,
            verdict,
            output: None,
            note: note.into(),
        }
    }
}

fn one_byte(data: &[u8]) -> Option<Vec<u8>> {
    let report = if byte_repair::looks_like(data, &png::SIGNATURE) {
        png::byte_repair::repair(data)
    } else if byte_repair::looks_like(data, &[0xff, 0xd8, 0xff]) {
        jpeg::byte_repair::repair(data)
    } else {
        return None;
    };
    report.edit.filter(|_| report.valid).map(|e| e.apply(data))
}

fn blanked(scan: &[u8]) -> bool {
    scan.chunks_exact(32).any(|c| c.iter().all(|&b| b == 0))
}

fn flipped(data: &[u8]) -> bool {
    jpeg::Repairer::new(data.to_vec(), false).is_ok_and(|mut scan| {
        scan.max_tries = 4000;
        scan.repair(1).1.valid
    })
}

fn torn(data: &[u8]) -> Option<Mended> {
    let r = jpeg::realign::rebuild(data).filter(|r| r.torn)?;
    if let Some(output) = crate::repetition::repair(data, |whole| deep::strict(whole) == Some(Format::Jpeg)) {
        return Some(Mended { detail: Default::default(), kind: "jpeg", verdict: Verdict::Likely, output: Some(output), note: "it opens again".into() });
    }
    Some(realigned("jpeg", r.lost as f64 / r.total as f64, r.data, data, r.boxes))
}

fn harder(kind: &'static str, data: &[u8]) -> Mended {
    let report = deep::repair(data);
    if let (Some(guessed), Some(output)) = (&report.guessed, &report.output) {
        return started(kind, guessed, output.clone());
    }
    if let (Some(share), Some(output)) = (report.lost_share(), &report.output) {
        return realigned(kind, share, output.clone(), data, report.filled());
    }
    let found = report
        .output
        .filter(|o| report.valid && o != data)
        .or_else(|| one_byte(data));
    match found {
        Some(output) => Mended { detail: Default::default(),
            kind,
            verdict: Verdict::Likely,
            output: Some(output),
            note: "it opens again".into(),
        },
        None => {
            let mut m = Mended::plain(kind, Verdict::Broken, "no safe repair was found");
            let start: &[u8] = if kind == "png" { b"IDAT" } else { &[0xff, 0xda] };
            m.detail.why = if data.windows(start.len()).any(|w| w == start) {
                "too much of it is damaged to put the picture back together".into()
            } else {
                "nothing in it looks like picture data any more".into()
            };
            m
        }
    }
}

const STOPPED: &str = "the file stops before the picture is finished";

fn gone(data: &[u8]) -> &'static str {
    let whole = data.trim_ascii_end();
    let filled = whole.iter().rposition(|&b| b != 0).map_or(0, |i| i + 1);
    if data.len() - filled > 64 {
        "the end of the file is blank, so nothing can bring it back"
    } else if blanked(data) {
        "those bytes are blank in the file, so nothing can bring them back"
    } else if !whole[..filled].ends_with(&[0xff, 0xd9]) {
        STOPPED
    } else {
        "that piece is missing from the file, or too damaged to read"
    }
}

fn padded(d: &[u8]) -> usize {
    let mut p = if d.starts_with(b"fLaC") { 4 } else { return 0 };
    while let Some(&[kind, a, b, c]) = d.get(p..).and_then(|h| h.first_chunk::<4>()) {
        p += 4 + u32::from_be_bytes([0, a, b, c]) as usize;
        if kind & 128 != 0 {
            break;
        }
    }
    p.min(d.len())
}

fn unsolved(data: &[u8]) -> &'static str {
    if data.starts_with(b"PK\x03\x04") && !data[data.len().saturating_sub(66_000)..].windows(4).any(|w| w == b"PK\x05\x06") {
        "the file stops too early"
    } else if data[padded(data)..].windows(512).step_by(256).any(|w| w.iter().all(|&b| b == 0)) {
        "a whole piece of it is blank"
    } else if sums::stopped() {
        "the search was stopped before every bit was tried"
    } else if sums::swept() {
        "every single bit was tried and none fits, so there is more than one error"
    } else {
        "it has more damage than its checksum can solve"
    }
}

fn realigned(kind: &'static str, share: f64, output: Vec<u8>, data: &[u8], made: Vec<[usize; 4]>) -> Mended {
    let ended = gone(data) == STOPPED;
    let note = if share <= 0. {
        "the picture data was put back in place, and nothing was lost".to_string()
    } else {
        let percent = (share * 100.).max(0.1);
        let amount = if percent < 10. { format!("{percent:.1}%") } else { format!("{percent:.0}%") };
        let how = if jpeg::realign::drawing() != Drawing::Off { "was drawn in from what is around it (made up, not real)" } else { "was filled with plain colour" };
        format!("a missing piece, {amount} of the picture, {how}, and the rest was put back in place; the colours after it are a best guess")
    };
    Mended { detail: Detail {
            percent: Some(1. - share.max(0.)),
            fixed: vec![if share <= 0. { "the whole picture is back in place".into() } else { format!("{} of the picture is back in place", percent(1. - share)) }],
            lost: if share <= 0. { Vec::new() } else { vec![(format!("{} of the picture", percent(share)), gone(data).into())] },
            why: if share <= 0. || ended { String::new() } else { "the colours below the lost piece are a best guess".into() },
            sort: if share <= 0. { "full" } else if ended { "partly" } else { "patched" },
            made,
        },
        kind,
        verdict: Verdict::Rebuilt,
        output: Some(output),
        note,
    }
}

fn listed(names: &[String]) -> String {
    let mut text = names.iter().take(3).cloned().collect::<Vec<_>>().join(", ");
    if names.len() > 3 {
        text += &format!(" and {} more", names.len() - 3);
    }
    text
}

fn summed(kind: sums::Kind, data: &[u8]) -> Mended {
    let mut result = summed_up(kind, data);
    if result.verdict == Verdict::Broken && result.output.is_some() {
        result.verdict = Verdict::Rebuilt;
    }
    result
}

fn summed_up(kind: sums::Kind, data: &[u8]) -> Mended {
    sums::fresh_start();
    let report = sums::examine(kind, data, true);
    let mut detail = Detail::default();
    let name = report.name();
    let (verdict, note) = if report.locked() {
        (Verdict::Locked, "it needs its password".into())
    } else if kind == sums::Kind::Tar {
        if let Some((at, value)) = report.suggestion() {
            let verdict = if (data[at] ^ value).is_power_of_two() {
                Verdict::Likely
            } else {
                Verdict::Unsure
            };
            (verdict, format!("TAR header correction at offset {at}, file contents cannot be checked"))
        } else if report.valid {
            (Verdict::Healthy, "TAR header sums pass, file contents cannot be checked".into())
        } else {
            (Verdict::CannotRead, "cannot check all TAR headers or their contents".into())
        }
    } else if name == "rar" && report.foreign() {
        (Verdict::CannotRead, "it is locked, very old, or one part of a set, and this cannot check those".into())
    } else if name == "rar" && report.output.is_some() && !report.rebuilt() && !report.proven() {
        (Verdict::Likely, "its list of files is right again; the files themselves cannot be checked".into())
    } else if report.headers_only() {
        (Verdict::Proven, "7z header checksums restored, contents cannot be checked".into())
    } else if let Some(mut note) = report.pdf_note() {
        let verdict = if report.rebuilt() {
            note += &format!(", {} objects kept, {} lost", report.kept(), report.lost().len());
            Verdict::Rebuilt
        } else if report.foreign() {
            Verdict::CannotRead
        } else if !report.valid {
            Verdict::Broken
        } else if report.output.is_none() {
            Verdict::Healthy
        } else if report.proven() {
            Verdict::Proven
        } else {
            Verdict::Likely
        };
        (verdict, note)
    } else if report.foreign() {
        (Verdict::CannotRead, "it uses a kind of packing this cannot check yet".into())
    } else if report.rebuilt() {
        let kept = report.kept();
        let lost = match report.lost() {
            [] => "anything else is lost".into(),
            names => format!("lost: {}", listed(names)),
        };
        let files = match (kind, kept) {
            (sums::Kind::Bzip2 | sums::Kind::Xz, 1) => "block",
            (sums::Kind::Bzip2 | sums::Kind::Xz, _) => "blocks",
            (_, 1) => "file",
            _ => "files",
        };
        detail.fixed = match report.saved_names() {
            [] if kept == 0 => Vec::new(),
            [] => vec![format!("{kept} {files} inside")],
            names => names.to_vec(),
        };
        let why = unsolved(data);
        let pieces = report.pieces();
        detail.fixed.extend(pieces.iter().map(|(n, what)| if what == "damaged" { format!("{n} with damage in it") } else { format!("the {what} of {n}") }));
        detail.lost = report
            .lost()
            .iter()
            .filter(|n| !pieces.iter().any(|p| p.0 == **n && p.1 == "damaged"))
            .map(|n| if pieces.iter().any(|p| p.0 == *n) { (format!("the rest of {n}"), "the file is cut off or blank from there on".to_string()) } else { (n.clone(), why.to_string()) })
            .collect();
        let saved = if kept == 0 { "parts of the files inside saved".into() } else { format!("{kept} {files} inside saved") };
        (Verdict::Rebuilt, format!("{saved}, {lost}"))
    } else if report.output.is_some() {
        if report.proven() {
            (Verdict::Proven, "its checksums are right again".into())
        } else if report.lucky() {
            (Verdict::Likely, "its checksum fits again, but in a file this big that can also happen by luck".into())
        } else {
            (Verdict::Likely, "it opens again".into())
        }
    } else if report.valid {
        (Verdict::Healthy, "its checksums are right".into())
    } else if kind == sums::Kind::Seven {
        detail.why = unsolved(data).into();
        (Verdict::Broken, "damaged, no safe repair found".into())
    } else {
        detail.why = unsolved(data).into();
        (Verdict::Broken, "it does not pass its own checks, and no safe repair was found".into())
    };
    Mended { detail,
        kind: name,
        verdict,
        output: report.output,
        note,
    }
}

pub(crate) fn unlock(data: &[u8], password: &str) -> Mended {
    let (opened, output, lost) = sums::unlock(data, password);
    let (verdict, note) = match opened {
        sums::Opened::Fine => (Verdict::Healthy, "its checksums are right".into()),
        sums::Opened::Fixed => (Verdict::Proven, "its checksums are right again, and it keeps its password".into()),
        sums::Opened::Lucky => (Verdict::Likely, "its checksum fits again, but in a file this big that can also happen by luck".into()),
        sums::Opened::Refused => (Verdict::Locked, "the password is wrong, or the part that checks it is damaged".into()),
        sums::Opened::Damaged => (Verdict::Broken, format!("no safe repair was found for {}", listed(&lost))),
        sums::Opened::Unreadable => (Verdict::CannotRead, "it is locked in a way this cannot read yet".into()),
    };
    Mended { detail: Default::default(),
        kind: "zip",
        verdict,
        output: matches!(opened, sums::Opened::Fixed | sums::Opened::Lucky).then_some(output),
        note,
    }
}

fn filmed(data: &[u8], reference: Option<&[u8]>) -> Mended {
    let kind = film::kind(data);
    let (verdict, output, note) = match film::mend(data, reference) {
        film::Outcome::Healthy(n) => (Verdict::Healthy, None, n),
        film::Outcome::Unchecked(n) => (Verdict::CannotRead, None, n),
        film::Outcome::Likely(o, n) => (Verdict::Likely, Some(o), n),
        film::Outcome::Rebuilt(o, n) => (Verdict::Rebuilt, Some(o), n),
        film::Outcome::Broken(n) => (Verdict::Broken, None, n),
    };
    let mut detail = Detail::default();
    if verdict == Verdict::Broken {
        detail.why = note.split(", and it could").next().unwrap_or(&note).into();
    }
    if verdict == Verdict::Rebuilt {
        for part in note.split("; ") {
            if part.contains("no sound") {
                detail.lost.push(("the sound".into(), "none was found in the file".into()));
            } else if part.contains("missing pieces") {
                detail.lost.push((part.into(), String::new()));
            } else if ["saved", "pictures", "kept", "moved back"].iter().any(|w| part.contains(w)) {
                detail.fixed.push(part.into());
            } else if detail.why.is_empty() {
                detail.why = part.into();
            }
        }
        detail.sort = if detail.lost.is_empty() && detail.why.is_empty() { "full" } else { "partly" };
    }
    Mended { detail,
        kind,
        verdict,
        output,
        note,
    }
}

pub(crate) const MOST_FIXES: usize = 16;

fn started(kind: &'static str, guessed: &[&str], output: Vec<u8>) -> Mended {
    let has = |w: &str| guessed.iter().any(|g| g.contains(w));
    let guesses: Vec<&str> = [("quantization", "how bright and strong its colours are"), ("image size", "its exact size")].into_iter().filter(|g| has(g.0)).map(|g| g.1).collect();
    let fixed = "the whole picture, with a new start";
    Mended {
        kind,
        verdict: Verdict::Rebuilt,
        output: Some(output),
        note: "its start was lost and has been rebuilt".into(),
        detail: Detail {
            fixed: vec![fixed.into()],
            why: if guesses.is_empty() { String::new() } else { format!("the old start was gone, so {} {} a best guess", guesses.join(" and "), if guesses.len() > 1 { "are" } else { "is" }) },
            sort: "start",
            ..Detail::default()
        },
    }
}

fn mend_like(data: &[u8], ending: &str, lender: &[u8]) -> Mended {
    if film::looks(data) {
        return filmed(data, Some(lender));
    }
    let plain = mend_named(data, ending);
    if !matches!(plain.verdict, Verdict::Broken | Verdict::Unknown | Verdict::Rebuilt) || deep::strict(lender) != Some(Format::Jpeg) {
        return plain;
    }
    jpeg::header_rebuild::rebuild_like(data, lender)
        .filter(|r| deep::strict(&r.bytes) == Some(Format::Jpeg))
        .map_or(plain, |r| started("jpeg", &r.guessed, r.bytes))
}

fn describe(j: &twins::Joined) -> String {
    let close = match j.alike {
        0 => String::new(),
        1 => ", 1 of them looks the same either way".into(),
        n => format!(", {n} of them look the same either way"),
    };
    format!(
        "joined two copies that differ in {} {}{close}",
        j.spots,
        if j.spots == 1 { "place" } else { "places" }
    )
}

pub(crate) fn mend_two(data: &[u8], ending: &str, twin: &[u8]) -> Mended {
    if film::looks(data) {
        return filmed(data, Some(twin));
    }
    let joined = match twins::join(data, twin) {
        Ok(j) => j,
        Err(_) if deep::strict(data).is_none() && deep::strict(twin) == Some(Format::Jpeg) => return mend_like(data, ending, twin),
        Err(e) => return Mended::plain("unknown", Verdict::Unknown, e),
    };
    let note = describe(&joined);
    let mut result = mend_named(&joined.data, ending);
    if result.output.is_none() && result.verdict == Verdict::Healthy {
        result.verdict = if result.kind == "png" { Verdict::Proven } else { Verdict::Likely };
        result.output = Some(joined.data);
        result.note = note;
    } else {
        result.note = format!("{note}; {}", result.note);
    }
    result
}

fn alike(a: &[u8], b: &[u8]) -> bool {
    let n = a.len().min(b.len());
    n > 0 && 4 * a.iter().zip(b).filter(|(x, y)| x == y).count() >= 3 * n
}

fn blanks(d: &[u8]) -> Vec<bool> {
    let mut out = vec![false; d.len()];
    let mut start = 0;
    for i in 0..=d.len() {
        if d.get(i) == Some(&0) {
            continue;
        }
        if i - start >= 32 {
            out[start..i].fill(true);
        }
        start = i + 1;
    }
    out
}

fn vote(copies: &[&[u8]]) -> Option<(Vec<u8>, usize, usize, usize)> {
    const NEAR: usize = 128;
    let near: Vec<&[u8]> = copies.iter().filter(|c| 2 * copies.iter().filter(|d| alike(c, d)).count() > copies.len()).copied().collect();
    if near.len() < 3 {
        return None;
    }
    let size = near.iter().map(|c| c.len()).max_by_key(|&n| (near.iter().filter(|c| c.len() == n).count(), n))?;
    let blank: Vec<Vec<bool>> = near.iter().map(|c| blanks(c)).collect();
    let pick = |i: usize, trust: &dyn Fn(usize) -> f32| {
        let filled = (0..near.len()).any(|k| near[k].get(i).is_some_and(|&b| b != 0));
        let (mut sums, mut seen) = ([0f32; 256], [0u8; 4]);
        let mut kinds = 0;
        for k in 0..near.len() {
            let Some(&b) = near[k].get(i) else { continue };
            if sums[b as usize] == 0. && kinds < 4 {
                seen[kinds] = b;
                kinds += 1;
            }
            sums[b as usize] += if filled && blank[k][i] { 0.001 } else { trust(k) };
        }
        let mut order = seen[..kinds].to_vec();
        order.sort_by(|&a, &b| sums[b as usize].total_cmp(&sums[a as usize]));
        let top = order.first().copied().unwrap_or(0);
        (top, kinds > 1, sums[top as usize], order.get(1).map_or(0., |&b| sums[b as usize]))
    };
    let first: Vec<u8> = (0..size).map(|i| pick(i, &|_| 1.).0).collect();
    let wrong: Vec<Vec<u32>> = near
        .iter()
        .map(|c| {
            let mut total = 0;
            let mut out = vec![0];
            out.extend((0..size).map(|i| {
                total += c.get(i).is_some_and(|&b| b != first[i]) as u32;
                total
            }));
            out
        })
        .collect();
    let (mut settled, mut open) = (0, 0);
    let out = (0..size)
        .map(|i| {
            let (low, high) = (i.saturating_sub(NEAR), (i + NEAR + 1).min(size));
            let trust = |k: usize| {
                let own = near[k].get(i).is_some_and(|&b| b != first[i]) as u32;
                1. / (1 + wrong[k][high] - wrong[k][low] - own) as f32
            };
            let (top, split, most, next) = pick(i, &trust);
            if split && most > 1.4 * next {
                settled += 1;
            } else if split {
                open += 1;
            }
            top
        })
        .collect();
    Some((out, near.len(), settled, open))
}

fn rank(m: &Mended) -> u8 {
    match m.verdict {
        Verdict::Proven => 5,
        Verdict::Likely => 4,
        Verdict::Rebuilt => 3,
        Verdict::Unsure => 2,
        _ => 0,
    }
}

fn checked(kind: &str) -> bool {
    !matches!(kind, "jpeg" | "mp3" | "gif" | "webp" | "heic" | "avif" | "mp4" | "mov" | "m4a" | "webm" | "raw" | "wav" | "aiff" | "avi" | "ole" | "tiff" | "bmp" | "tar" | "pdf" | "sqlite" | "psd" | "svg" | "xml" | "json" | "jxl" | "zst" | "lz4" | "unknown")
}

pub(crate) fn mend_many(data: &[u8], ending: &str, others: &[Vec<u8>]) -> Mended {
    if let [one] = others {
        return mend_two(data, ending, one);
    }
    let mut copies: Vec<&[u8]> = vec![data];
    for other in others {
        if !copies.contains(&&other[..]) {
            copies.push(other);
        }
    }
    if let [_, one] = copies[..] {
        return mend_two(data, ending, one);
    }
    let mut best: Option<Mended> = None;
    let mut offer = |m: Mended| {
        if best.as_ref().is_none_or(|b| rank(&m) > rank(b)) {
            best = Some(m);
        }
    };
    if let Some((voted, near, settled, open)) = vote(&copies) {
        let places = |n: usize| if n == 1 { "1 byte".to_string() } else { format!("{n} bytes") };
        let mut note = format!("{near} copies voted: {} settled", places(settled));
        if open > 0 {
            note += &format!(", {} undecided", places(open));
        }
        let mut result = mend_named(&voted, ending);
        match result.verdict {
            Verdict::Healthy | Verdict::Unknown | Verdict::CannotRead if voted != data => {
                result.note = if result.verdict == Verdict::Healthy { note } else { format!("{note}; this kind of file cannot be checked") };
                result.verdict = match result.verdict {
                    Verdict::Healthy if checked(result.kind) => Verdict::Proven,
                    _ if open == 0 => Verdict::Likely,
                    _ => Verdict::Unsure,
                };
                result.output = Some(voted);
            }
            _ => result.note = format!("{note}; {}", result.note),
        }
        let done = result.verdict == Verdict::Proven || open == 0 && matches!(result.verdict, Verdict::Likely | Verdict::Healthy);
        if done {
            return result;
        }
        offer(result);
    }
    for (i, copy) in copies.iter().enumerate() {
        let whole = sums::in_haste(|| mend_named(copy, ending));
        if whole.verdict == Verdict::Healthy && checked(whole.kind) {
            return match i {
                0 => whole,
                _ => Mended { detail: Default::default(), verdict: Verdict::Proven, output: Some(copy.to_vec()), note: format!("copy {} of {} is whole, and its checksums confirm it", i + 1, copies.len()), ..whole },
            };
        }
    }
    let mut joined = data.to_vec();
    for other in others {
        let pair = sums::in_haste(|| mend_two(data, ending, other));
        if !film::looks(data) {
            if let Ok(j) = twins::join(&joined, other) {
                joined = j.data;
            }
        }
        offer(pair);
    }
    if joined != data {
        let mut all = mend_named(&joined, ending);
        if all.verdict == Verdict::Healthy {
            all.verdict = if checked(all.kind) { Verdict::Proven } else { Verdict::Likely };
            all.output = Some(joined);
            all.note = format!("the good parts of {} copies were joined", copies.len());
        }
        offer(all);
    }
    best.unwrap_or_else(|| mend_named(data, ending))
}

fn clearer(before: &[u8], after: &[u8]) -> bool {
    if before == after {
        return false;
    }
    match (jpeg::seams::inspect(before), jpeg::seams::inspect(after)) {
        (Some((_, reached, rough)), Some((_, further, smooth))) => further > reached + 0.01 || further >= reached && smooth < 0.97 * rough,
        _ => false,
    }
}

fn another_kind(data: &[u8]) -> bool {
    const STARTS: &[&[u8]] = &[
        b"RIFF", b"GIF8", b"BM", b"II*\0", b"MM\0*", b"%PDF", b"<", b"\0\0\x01\0", b"8BPS", b"\xff\x0a", b"\0\0\0\x0cJXL ", b"\0\0\0\x0cjP  ",
    ];
    data.get(4..8) == Some(b"ftyp") || STARTS.iter().any(|s| data.starts_with(s))
}

pub(crate) fn mend_any(data: &[u8], ending: &str) -> Mended {
    if let Some(back) = crate::sent::before(data, ending, checked) {
        return back;
    }
    let result = mend_named(data, ending);
    if result.verdict == Verdict::Broken && checked(result.kind) {
        if let Some(back) = crate::sent::after(data, ending, result.kind) {
            return back;
        }
    }
    result
}

pub(crate) fn mend_named(data: &[u8], ending: &str) -> Mended {
    if let Some(answer) = crate::rules::mend(data, ending) {
        return answer;
    }
    if crate::raw::ENDINGS.contains(&ending) {
        return crate::raw::mend(data, ending);
    }
    if crate::table::detect(data) {
        return crate::table::examine(data);
    }
    match ending {
        "mkv" | "webm" | "mka" if !mkv::looks(data) && mkv::inside(data) => return matroska(data),
        "db" | "sqlite" | "sqlite3" => return crate::table::examine(data),
        "mca" | "mcr" => return crate::world::region(data),
        "nbt" | "dat" | "schem" | "litematic" => return crate::world::standalone(data),
        _ => (),
    }
    let result = mend(data);
    let kind = match ending {
        "jpg" | "jpeg" | "jpe" | "jfif" => "jpeg",
        "png" => "png",
        _ => return result,
    };
    if result.verdict != Verdict::Unknown || another_kind(data) {
        return result;
    }
    harder(kind, data)
}

fn with_zero_endings(data: &[u8], ends: &[(usize, u8)]) -> Mended {
    let mut plain = data.to_vec();
    ends.iter().for_each(|&(at, mask)| plain[at] |= mask);
    let mut result = mend_once(&plain, false);
    if let Some(output) = &mut result.output {
        if output.len() == data.len() {
            for (at, _) in ends {
                if output[*at] == plain[*at] {
                    output[*at] = data[*at];
                }
            }
        }
    }
    result
}

fn progressive(data: &[u8]) -> Mended {
    let r = jpeg::progressive::repair(data, true);
    if r.was_valid && r.output != data {
        return Mended { detail: Default::default(), kind: "jpeg", verdict: Verdict::Unsure, output: Some(r.output), note: "it already opened, and part of it looks damaged".into() };
    }
    if r.was_valid {
        return Mended::plain("jpeg", Verdict::Healthy, "nothing wrong was found");
    }
    if let Some(d) = &r.rebuilt {
        return Mended { detail: Default::default(),
            kind: "jpeg",
            verdict: Verdict::Rebuilt,
            note: d.note(),
            output: Some(r.output),
        };
    }
    if r.valid && r.output != data {
        let n = r.flips.len();
        if !r.sure {
            let detail = Detail {
                fixed: vec!["the whole picture".into()],
                why: "a few different bits could have been the flipped one, and the best looking one was put back, so a small spot may still be a little off".into(),
                sort: "guess",
                ..Detail::default()
            };
            return Mended { detail, kind: "jpeg", verdict: Verdict::Rebuilt, output: Some(r.output), note: "it opens again, with the best looking of a few possible repairs".into() };
        }
        return Mended { detail: Default::default(),
            kind: "jpeg",
            verdict: Verdict::Likely,
            output: Some(r.output),
            note: format!("it opens again; {n} flipped bit{} put back", if n == 1 { " was" } else { "s were" }),
        };
    }
    let mut m = Mended::plain("jpeg", Verdict::Broken, "no safe repair was found");
    m.detail.why = "too much of it is damaged to put the picture back together".into();
    m
}

pub(crate) fn mend(data: &[u8]) -> Mended {
    mend_once(data, true)
}

fn matroska(data: &[u8]) -> Mended {
    let kind = if data.windows(4).take(64).any(|w| w == b"webm") { "webm" } else { "mkv" };
    let make = |verdict, output, note: &str, detail| Mended { kind, verdict, output, note: note.into(), detail };
    match mkv::mend(data) {
        mkv::Found::Healthy(true) => make(Verdict::Healthy, None, "its checksums are right", Detail::default()),
        mkv::Found::Healthy(false) => make(Verdict::Healthy, None, "nothing wrong was found; this kind has no checksums, so a wrong bit inside a picture cannot be seen", Detail::default()),
        mkv::Found::Exact(out, true) => make(Verdict::Proven, Some(out), "its checksums are right again", Detail::default()),
        mkv::Found::Exact(out, false) => make(Verdict::Likely, Some(out), "one flipped bit was put back, and every part fits together again", Detail::default()),
        mkv::Found::Broken(why) => make(Verdict::Broken, None, why, Detail { why: why.into(), ..Detail::default() }),
        mkv::Found::Rebuilt { out, kept, lost, share, cut } => {
            let all = kept + lost;
            let mut detail = Detail { percent: Some(share), fixed: vec![format!("{kept} of {all} pieces of the video, untouched")], sort: if lost == 0 && !cut { "full" } else { "partly" }, ..Detail::default() };
            if lost > 0 {
                let what = if lost == 1 { "1 piece in part".to_string() } else { format!("{lost} pieces in part") };
                detail.lost.push((what, if cut { "the file stops too early" } else { "they are damaged, and only their good pictures were kept" }.into()));
            } else if cut {
                detail.lost.push(("everything after that".into(), "the file stops too early".into()));
            }
            make(Verdict::Rebuilt, Some(out), &format!("{kept} of {all} pieces of the video were saved untouched, and it can be played and skipped through again"), detail)
        }
    }
}

fn mend_once(data: &[u8], first: bool) -> Mended {
    if mkv::looks(data) {
        return matroska(data);
    }
    if film::looks(data) {
        return filmed(data, None);
    }
    if crate::table::detect(data) {
        return crate::table::examine(data);
    }
    if data.starts_with(&[10]) && data.len() >= 4 {
        let nbt = crate::world::standalone(data);
        if matches!(nbt.verdict, Verdict::Healthy | Verdict::Unsure) {
            return nbt;
        }
    }
    if crate::world::resembles(data) {
        return crate::world::region(data);
    }
    if let Some(kind) = crate::heif::recognize(data) {
        return crate::heif::mend(data, kind);
    }
    if crate::lz4::looks(data) {
        return crate::lz4::mend(data);
    }
    if crate::psd::looks(data) {
        return crate::psd::mend(data);
    }
    if crate::text::looks(data) {
        return crate::text::mend(data);
    }
    if crate::jxl::looks(data) {
        return crate::jxl::mend(data);
    }
    if crate::git::looks(data) {
        return crate::git::pack(data);
    }
    if crate::zst::looks(data) {
        return crate::zst::mend(data);
    }
    if crate::tiff::looks(data) {
        return crate::tiff::mend(data);
    }
    if crate::bmp::looks(data) {
        return crate::bmp::mend(data);
    }
    if crate::ole::looks(data) {
        return crate::ole::mend(data);
    }
    if crate::riff::looks_wav(data) {
        return crate::riff::mend_wav(data);
    }
    if crate::riff::looks_avi(data) {
        return crate::riff::mend_avi(data);
    }
    if crate::webp::recognizes(data) {
        return crate::webp::mend(data);
    }
    if crate::gif::recognizes(data) {
        return crate::gif::mend(data);
    }
    if let Some(kind) = sums::detect(data) {
        return summed(kind, data);
    }
    if !data.starts_with(&[255, 216]) && !data.starts_with(&png::SIGNATURE) {
        if let Some(result) = crate::mp3::mend(data) {
            return result;
        }
    }
    match deep::identify(data) {
        Some(Format::Jpeg) if jpeg::progressive::applies(data) => progressive(data),
        Some(Format::Jpeg) => {
            let mut scan = match jpeg::Repairer::new(data.to_vec(), false) {
                Ok(scan) => scan,
                Err(e) if e.0.starts_with("unsupported SOF") => {
                    return Mended::plain("jpeg", Verdict::CannotRead, "this kind of JPEG cannot be checked yet");
                }
                Err(_) => return harder("jpeg", data),
            };
            if first && !scan.d.valid {
                let ends = jpeg::zero_endings(&scan);
                if !ends.is_empty() {
                    drop(scan);
                    return with_zero_endings(data, &ends);
                }
            }
            let before = scan.d.valid;
            if !before || blanked(&data[scan.d.sh.hdr.scan_start.min(data.len())..]) {
                let stops = !before && jpeg::stops(&scan);
                let hole = !before && data[scan.d.sh.hdr.scan_start.min(data.len())..].chunks_exact(256).any(|c| c.iter().all(|&b| b == 0));
                drop(scan);
                let result = torn(data);
                let small = |m: &Mended| m.detail.percent.is_some_and(|p| p > 0.97);
                if let Some(result) = result.filter(|m| before || stops || !small(m) || blanked(data) || !flipped(data)) {
                    let verdict = if before { Verdict::Unsure } else { result.verdict };
                    return Mended { verdict, ..result };
                }
                if stops || hole {
                    let result = harder("jpeg", data);
                    if result.output.is_some() || hole {
                        return result;
                    }
                }
                scan = match jpeg::Repairer::new(data.to_vec(), false) {
                    Ok(scan) => scan,
                    Err(_) => return harder("jpeg", data),
                };
            }
            let (output, info) = scan.repair(MOST_FIXES);
            if !info.valid {
                let result = harder("jpeg", data);
                let output = scan.partial.take().unwrap_or(output);
                if result.verdict == Verdict::Broken && clearer(data, &output) {
                    return Mended { detail: Default::default(),
                        kind: "jpeg",
                        verdict: Verdict::Rebuilt,
                        output: Some(output),
                        note: "part of the damage was repaired, and some is left".into(),
                    };
                }
                return result;
            }
            if output == data {
                return Mended::plain("jpeg", Verdict::Healthy, "nothing wrong was found");
            }
            Mended { detail: Default::default(),
                kind: "jpeg",
                verdict: if before { Verdict::Unsure } else { Verdict::Likely },
                output: Some(output),
                note: if before {
                    "it already opened, and part of it looks damaged"
                } else {
                    "it opens again"
                }
                .into(),
            }
        }
        Some(Format::Png) => {
            let (output, report) = png::repair_bytes(data, false);
            if !report.valid {
                if let Some((output, names)) = png::reseal(&output) {
                    return Mended { detail: Default::default(),
                        kind: "png",
                        verdict: Verdict::Likely,
                        output: Some(output),
                        note: format!("the picture itself is fine; a small note beside it ({names}) had a wrong checksum"),
                    };
                }
                return harder("png", data);
            }
            if output == data {
                return Mended::plain("png", Verdict::Healthy, "its checksums are right");
            }
            Mended { detail: Default::default(),
                kind: "png",
                verdict: Verdict::Proven,
                output: Some(output),
                note: "its checksums are right again".into(),
            }
        }
        None => Mended::plain("unknown", Verdict::Unknown, "not a kind of file this can repair"),
    }
}
