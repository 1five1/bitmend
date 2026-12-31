mod aac;
pub(crate) mod bits;
mod boxes;
mod check;
mod fix;
mod index;
pub(crate) mod nal;
mod salvage;
mod walk;
mod write;

use bits::be32;
use boxes::{distance, head, Atom};
use index::{fragments, parse_movie, Movie};

pub(crate) enum Outcome {
    Healthy(String),
    Unchecked(String),
    Likely(Vec<u8>, String),
    Rebuilt(Vec<u8>, String),
    Broken(String),
}

const TOPS: &[&[u8; 4]] = &[b"ftyp", b"moov", b"mdat", b"wide", b"free", b"skip", b"styp", b"moof", b"pnot", b"uuid"];

const PICTURES: &[&[u8; 4]] = &[b"heic", b"heix", b"heim", b"heis", b"hevc", b"hevx", b"mif1", b"msf1", b"avif", b"avis", b"jxl ", b"jp2 ", b"crx "];

fn is_picture(d: &[u8]) -> bool {
    d.get(8..12).is_some_and(|brand| PICTURES.iter().any(|p| p[..] == *brand))
}

pub(crate) fn looks(d: &[u8]) -> bool {
    if is_picture(d) {
        return false;
    }
    let Some(k) = d.get(4..8) else { return false };
    let k: [u8; 4] = [k[0], k[1], k[2], k[3]];
    if TOPS.contains(&&k) {
        return true;
    }
    distance(&k, b"ftyp") <= 2 && be32(d, 0).is_some_and(|s| (12..=4096).contains(&s)) && d.get(8..12).is_some_and(|b| b.iter().all(|c| c.is_ascii_graphic() || *c == b' '))
}

pub(crate) fn kind(d: &[u8]) -> &'static str {
    match d.get(8..12) {
        Some(b"qt  ") => "mov",
        Some(b"M4A ") | Some(b"M4B ") => "m4a",
        _ => "mp4",
    }
}

fn find_moov(d: &[u8]) -> Option<Atom> {
    let mut best = None;
    let mut i = 4;
    while i + 8 <= d.len() {
        let Some(p) = d[i..].windows(4).position(|w| w == b"moov") else { break };
        let at = i + p - 4;
        if d.get(at + 12..at + 16) == Some(b"mvhd") {
            if let Some(a) = head(d, at, d.len()) {
                best = Some(a);
            } else if best.is_none() {
                best = Some(Atom {
                    kind: *b"moov",
                    start: at,
                    body: at + 8,
                    end: d.len(),
                    size_at: at,
                    wide: false,
                    open: true,
                });
            }
        }
        i += p + 1;
    }
    best
}

struct Layout {
    area: Vec<(usize, usize)>,
    shifts: Vec<u64>,
    media: Option<(usize, usize)>,
    moov: Option<Atom>,
    ftyp: Option<Vec<u8>>,
}

fn layout(d: &[u8], top: &boxes::Top) -> Layout {
    let mut area = Vec::new();
    let mut shifts = Vec::new();
    let mut moov = top.boxes.iter().find(|a| &a.kind == b"moov").copied();
    for a in top.boxes.iter().filter(|a| &a.kind == b"mdat") {
        area.push((a.body, a.end));
    }
    let mut broken_mdat = None;
    if let Some(p) = top.broke {
        if d.get(p + 4..p + 8) == Some(b"mdat") {
            let wide = be32(d, p) == Some(1);
            let body = p + if wide { 16 } else { 8 };
            if let Some(claim) = boxes::claimed_end(d, p) {
                broken_mdat = Some((body.min(d.len()), claim));
            }
        }
    }
    if moov.is_none() {
        moov = find_moov(d);
    }
    if let Some((body, claim)) = broken_mdat {
        let mut end = d.len();
        if let Some(m) = moov.filter(|m| m.start > body) {
            end = m.start;
            if claim > m.start as u64 {
                shifts.push(claim - m.start as u64);
            }
        } else if claim > d.len() as u64 {
            shifts.push(claim - d.len() as u64);
        }
        area.push((body, end));
    }
    let mut media = area.iter().copied().max_by_key(|a| a.1 - a.0);
    if media.is_none() {
        let from = top.boxes.iter().filter(|a| &a.kind != b"moov").map(|a| a.end).max().unwrap_or(0);
        let from = if from == 0 { top.boxes.first().map_or(0, |a| a.end) } else { from };
        let to = moov.filter(|m| m.start >= from).map_or(d.len(), |m| m.start);
        if to > from {
            media = Some((from, to));
            area.push((from, to));
        }
    }
    let ftyp = top
        .boxes
        .first()
        .filter(|a| &a.kind == b"ftyp" && a.end - a.start <= 4096)
        .map(|a| d[a.start..a.end].to_vec());
    Layout {
        area,
        shifts,
        media,
        moov,
        ftyp,
    }
}

fn reference_profile(r: &[u8]) -> Option<walk::Profile> {
    let top = boxes::top(r);
    let l = layout(r, &top);
    let moov = l.moov.filter(|m| !m.open)?;
    let movie = parse_movie(r, &moov).ok()?;
    let p = walk::from_movie(r, &movie, l.ftyp);
    (p.picture.is_some() || p.sound.is_some()).then_some(p)
}

fn apply_moov(d: &[u8], moov: &Atom, m: &[u8]) -> Option<Vec<u8>> {
    if m.len() != moov.end - moov.start {
        return None;
    }
    let mut out = d.to_vec();
    out[moov.start..moov.end].copy_from_slice(m);
    Some(out)
}

fn changed_bytes(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

fn likely(d: &[u8], out: Vec<u8>, what: &str) -> Outcome {
    let n = changed_bytes(d, &out);
    Outcome::Likely(out, format!("{what}; {n} byte{} changed", if n == 1 { "" } else { "s" }))
}

fn fix_top(d: &[u8], top: &boxes::Top, runs: &[(usize, usize)]) -> Option<Outcome> {
    let p = top.broke?;
    let mut starts: Vec<usize> = top.boxes.iter().rev().take(2).map(|a| a.start).collect();
    starts.push(p);
    let mut found: Vec<Vec<u8>> = Vec::new();
    for s in starts {
        if s + 8 > d.len() || be32(d, s) == Some(1) {
            continue;
        }
        let kind = &d[s + 4..s + 8];
        if kind != b"moov" && kind != b"mdat" {
            continue;
        }
        for e in fix::top_ends(d, s) {
            if !fix::walk_from(d, e) {
                continue;
            }
            let mut out = d.to_vec();
            out[s..s + 4].copy_from_slice(&((e - s) as u32).to_be_bytes());
            let t2 = boxes::top(&out);
            if t2.broke.is_some() {
                continue;
            }
            let l2 = layout(&out, &t2);
            let Some(mv) = l2.moov.filter(|m| !m.open) else { continue };
            let m = &out[mv.start..mv.end];
            if fix::verified(&out, m, &l2.area, runs) {
                found.push(out);
                if found.len() > 1 {
                    return None;
                }
            }
        }
    }
    let out = found.pop()?;
    Some(likely(d, out, "a wrong size at the start of it was repaired"))
}

fn fix_names_top(d: &[u8], top: &boxes::Top, runs: &[(usize, usize)]) -> Option<Outcome> {
    let mut found = Vec::new();
    for a in &top.boxes {
        for want in [b"moov", b"mdat", b"ftyp"] {
            if a.kind == *want || distance(&a.kind, want) > 2 || top.boxes.iter().any(|b| &b.kind == want && want != b"mdat") {
                continue;
            }
            if want == b"ftyp" && a.start != 0 {
                continue;
            }
            let mut out = d.to_vec();
            out[a.start + 4..a.start + 8].copy_from_slice(want);
            let t2 = boxes::top(&out);
            let l2 = layout(&out, &t2);
            let Some(mv) = l2.moov.filter(|m| !m.open) else { continue };
            if fix::verified(&out, &out[mv.start..mv.end], &l2.area, runs) {
                found.push(out);
            }
        }
    }
    if found.len() != 1 {
        return None;
    }
    Some(likely(d, found.pop()?, "a damaged name at the start of it was repaired"))
}

fn rebuild(d: &[u8], lay: &Layout, own: Option<&walk::Profile>, reference: Option<&walk::Profile>, why: &str, refused: Option<&str>) -> Outcome {
    let Some((from, to)) = lay.media else {
        return Outcome::Broken(format!("{why}, and there is no picture or sound in it to save"));
    };
    let region = walk::Region { from, to };
    match walk::rebuild(d, &region, own, reference, lay.ftyp.clone()) {
        Some(s) => {
            let mut note = format!("{why}; {}", s.note);
            if let Some(r) = refused {
                note += "; ";
                note += r;
            }
            Outcome::Rebuilt(s.out, note)
        }
        None => Outcome::Broken(format!(
            "{why}, and it could not be put back together{}",
            if reference.is_none() { "; a working video from the same camera as a second file may help" } else { "" }
        )),
    }
}

fn healthy_note(unchecked: &[String], movie: &Movie) -> Outcome {
    let checkable = movie.tracks.iter().any(|t| (t.video().is_some() || t.aac().is_some()) && !t.external);
    let mut notes: Vec<String> = unchecked.to_vec();
    notes.dedup();
    if !checkable {
        return Outcome::Unchecked(format!(
            "its list of pictures and sound is right, but this kind cannot be checked further{}",
            if notes.is_empty() { String::new() } else { format!(": {}", notes.join("; ")) }
        ));
    }
    let mut note = "every picture and sound is where it should be".to_string();
    if !notes.is_empty() {
        note += "; not checked: ";
        note += &notes.join("; ");
    }
    note += "; a glitch inside a picture or sound cannot be seen yet";
    Outcome::Healthy(note)
}

pub(crate) fn mend(d: &[u8], reference: Option<&[u8]>) -> Outcome {
    let top = boxes::top(d);
    let lay = layout(d, &top);
    let runs = check::zero_runs(d, 0, d.len(), 16);
    let refp = reference.and_then(reference_profile);
    let ref_note = (reference.is_some() && refp.is_none()).then_some("the second video could not be used");
    let Some(moov) = lay.moov else {
        if let Some(o) = fix_names_top(d, &top, &runs) {
            return o;
        }
        return rebuild(d, &lay, None, refp.as_ref(), "the recording stopped before it was finished", ref_note);
    };
    let movie = if moov.open { Err(index::Broken::At(moov.start)) } else { parse_movie(d, &moov) };
    let m = d.get(moov.start..moov.end).unwrap_or(&[]);
    let mut movie = match movie {
        Ok(movie) => movie,
        Err(broken) => {
            if let Some(o) = fix_top(d, &top, &runs) {
                return o;
            }
            if !moov.open {
                let fixed = match broken {
                    index::Broken::At(_) => fix::sizes(d, m, &lay.area, &runs),
                    index::Broken::Missing(..) => fix::names(d, m, &lay.area, &runs),
                };
                if let Some(out) = fixed.and_then(|m2| apply_moov(d, &moov, &m2)) {
                    return likely(d, out, "its list of pictures was repaired");
                }
            }
            let own = walk::from_scraps(d, moov.start, moov.end);
            let own = (own.picture.is_some() || own.sound.is_some()).then_some(own);
            return rebuild(d, &lay, own.as_ref(), refp.as_ref(), "its list of pictures is badly damaged", ref_note);
        }
    };
    let mut frag_note = None;
    if movie.fragmented {
        let moofs: Vec<Atom> = top.boxes.iter().filter(|a| &a.kind == b"moof").copied().collect();
        if let Err(e) = fragments(d, &moofs, &mut movie) {
            frag_note = Some(e);
        }
    }
    let report = check::media(d, &movie, &lay.area, &runs);
    let tables_ok = movie.tracks.iter().all(|t| t.tables.is_ok());
    let ftyp_ok = top.boxes.first().is_none_or(|a| a.kind == *b"ftyp" || distance(&a.kind, b"ftyp") > 2);
    let odd_names = !fix::misnamed(m).is_empty();
    if top.broke.is_none() && tables_ok && report.clean() && frag_note.is_none() && ftyp_ok && !odd_names {
        return healthy_note(&report.unchecked, &movie);
    }
    if odd_names {
        if let Some(out) = fix::rename(d, m, &lay.area, &runs).and_then(|m2| apply_moov(d, &moov, &m2)) {
            return likely(d, out, "a name in its list of pictures was repaired");
        }
    }
    if !movie.fragmented {
        if let Some(o) = fix_top(d, &top, &runs) {
            return o;
        }
        if let Some(o) = fix_names_top(d, &top, &runs) {
            return o;
        }
        if let Some(out) = fix::entries(d, m, &lay.area, &runs).and_then(|m2| apply_moov(d, &moov, &m2)) {
            return likely(d, out, "one entry in its list of pictures was repaired");
        }
    }
    if top.broke.is_none() && tables_ok && report.hard.is_empty() && frag_note.is_none() {
        if !report.masked.is_empty() {
            let mut notes = report.unchecked.clone();
            notes.dedup();
            return Outcome::Unchecked(format!("parts of it could not be checked: {}", notes.join("; ")));
        }
        let mut notes = report.unchecked.clone();
        if !ftyp_ok {
            notes.push("its first letters look changed, but nothing depends on them".into());
        }
        if report.soft.iter().any(|s| s.2 == check::Bad::Sound) {
            notes.push("a few pieces of sound look odd".into());
        }
        if odd_names {
            notes.push("a name in its list looks damaged, and no sure repair was found".into());
        }
        if report.soft.iter().any(|s| s.2 == check::Bad::Loose) {
            notes.push("some pictures or sounds are stored in an unusual place".into());
        }
        if notes.is_empty() {
            return healthy_note(&report.unchecked, &movie);
        }
        return Outcome::Unchecked(format!("parts of it could not be checked: {}", notes.join("; ")));
    }
    if tables_ok && frag_note.is_none() {
        let probe = check::Probe {
            d,
            media: &lay.area,
            runs: &runs,
        };
        let ftyp = lay.ftyp.clone().unwrap_or_else(|| write::ftyp(false));
        if let Some(s) = salvage::salvage(d, &movie, &probe, &lay.shifts, &ftyp) {
            return Outcome::Rebuilt(
                s.out,
                format!("it is damaged or cut off; the whole parts were kept: {}", s.note),
            );
        }
    }
    let own = walk::from_movie(d, &movie, lay.ftyp.clone());
    let own = (own.picture.is_some() || own.sound.is_some()).then_some(own);
    let why = match (&frag_note, tables_ok) {
        (Some(e), _) => { let _ = e; "part of its list of pictures is damaged".to_string() },
        (None, false) => "its list of pictures is damaged".to_string(),
        _ => "its list of pictures no longer matches what is in it".into(),
    };
    rebuild(d, &lay, own.as_ref(), refp.as_ref(), &why, ref_note)
}
