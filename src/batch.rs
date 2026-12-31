use crate::detail::Detail;
use std::collections::BTreeSet;
use std::io::IsTerminal;
use crate::sums::progress;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use crate::ask;
use crate::big;
use crate::jpeg::realign::Drawing;
use crate::mend::{mend_many, mend_any, unlock, Mended, Verdict};
use crate::rescue::Card;
use crate::spare::{self, Spare, State};
use crate::util::json_str;

const MOST_FOLDERS: usize = 1000;
const MOST_BYTES: u64 = 512 << 20;
const LARGE: u64 = 64 << 20;
const KINDS: &[&str] = &[
    "jpg", "jpeg", "jpe", "jfif", "png", "zip", "docx", "xlsx", "pptx", "odt", "ods", "odp", "epub", "cbz", "jar", "gz", "tgz",
    "docm", "dotx", "dotm", "xlsm", "xltx", "xltm", "xlsb", "pptm", "potx", "ppsx", "ppsm", "vsdx", "ott", "ots", "otp", "odg", "odf", "odb", "pages", "numbers", "key", "apk",
    "aab", "ipa", "war", "ear", "xpi", "whl", "nupkg", "vsix", "3mf", "kmz", "usdz", "sb3", "mcpack", "mcworld", "mcaddon", "mctemplate", "kra", "ora", "cbr", "cb7", "svgz", "pk3", "ggb", "mscz", "mxl",
    "flac", "ogg", "oga", "opus", "rar", "7z", "xz", "txz", "bz2", "bzip2", "tbz", "tbz2", "tar",
    "mca", "mcr", "nbt", "dat", "schem", "litematic", "db", "sqlite", "sqlite3",
    "cr2", "cr3", "nef", "arw", "dng", "raf", "mkv", "webm", "mka", "mp4", "m4v", "mov", "m4a", "gif", "mp3", "webp", "heic", "heif", "avif", "pdf", "wav", "wave", "aif", "aiff", "aifc", "avi", "doc", "dot", "xls", "xlt", "ppt", "pps", "pot", "msg", "vsd", "pub", "tif", "tiff", "bmp", "dib", "procreate", "m4b", "m4r", "3gp", "3g2", "3gpp", "insv", "lrv", "360", "f4v", "zst", "tzst", "pack", "lz4", "psd", "psb", "jxl", "svg", "xml", "gpx", "kml", "tcx", "plist", "fb2", "drawio", "dae", "json", "geojson", "ipynb", "gltf", "har", "jsonl", "ndjson",
];
const FILMS: &[&str] = &["mp4", "m4v", "mov", "mkv", "webm", "m4a", "m4b", "3gp", "3g2", "3gpp", "insv", "lrv", "360", "f4v"];
const MARK: &str = "_repaired";
const DRAWN: &str = "_drawn";

#[derive(Clone, Default)]
struct Wish {
    paths: Vec<PathBuf>,
    check: bool,
    json: bool,
    all: bool,
    unsure: bool,
    again: bool,
    output: Option<PathBuf>,
    with: Vec<PathBuf>,
    rules: Vec<PathBuf>,
    ask: bool,
    piped: bool,
    protect: bool,
    percent: usize,
    draw: Drawing,
    rescue: bool,
    strip: bool,
    tool: bool,
    most: Option<std::time::Duration>,
}

#[derive(Default)]
struct Found {
    files: Vec<PathBuf>,
    spares: Vec<PathBuf>,
    folders: usize,
}

struct Answer {
    word: &'static str,
    group: usize,
    note: String,
    kind: &'static str,
    saved: Option<PathBuf>,
    detail: Detail,
}

const GROUPS: [&str; 7] = ["fine", "repaired", "already repaired", "to look at", "not fixed", "locked", "skipped"];
const FINE: usize = 0;
const REPAIRED: usize = 1;
const ALREADY: usize = 2;
const LOOK: usize = 3;
const BROKEN: usize = 4;
const LOCKED: usize = 5;
const SKIPPED: usize = 6;

pub(crate) fn help() -> String {
    let (go, folder, file) = if cfg!(windows) {
        ("cd $HOME\\Pictures", "$HOME\\Pictures", "photo.jpg")
    } else {
        ("cd ~/Pictures", "~/Pictures", "photo.jpg")
    };
    format!(
        "bitmend {}\nRepairs damaged files: JPEG, PNG, HEIC, WebP, AVIF, GIF, TIFF, BMP, Photoshop, SVG, JPEG XL, camera RAW (CR2, CR3, NEF, ARW, DNG, RAF), MP4, MOV, MKV, WebM, AVI, MP3, M4A, WAV, AIFF, FLAC, OGG, Opus, PDF, Word, Excel and PowerPoint (old and new), EPUB, ZIP, 7Z, RAR, TAR, GZIP, BZIP2, XZ, Zstandard, LZ4, Git files, JSON, XML, apps and projects that are ZIPs inside, SQLite and Minecraft worlds.\nOriginals are never changed.\n\n\
         Repair one file. The copy is saved beside it as photo{MARK}.jpg:\n    bitmend {file}\n\n\
         Repair everything in a folder, and in the folders inside it:\n    bitmend {folder}\n\n\
         Several at once, files and folders mixed, from anywhere:\n    bitmend {file} Downloads \"USB stick/music\"\n\n\
         Or go there first:\n    {go}\n    bitmend\n\n\
         Only look, save nothing:\n    bitmend check {file}\n\n\
         Make a spare file now, so any kind of file can be repaired exactly later:\n    bitmend protect {folder}\n\n\
         Pull photos and videos out of a copy of a broken memory card:\n    bitmend rescue card.img\n\n\
         Take the hidden details (place, camera, date) out of a picture:\n    bitmend strip {file}\n\n\
         Damaged copies of the same file, as many as you have:\n    bitmend {file} --with copy2.jpg copy3.jpg\n\n\
         A photo that lost its start, with a good photo from the same camera:\n    bitmend {file} --with good-photo.jpg\n\n\
         A video that stopped recording too early, with a working video from the same camera:\n    bitmend clip.mp4 --with working-clip.mp4\n\n\
         What the answers mean:\n    fine        nothing wrong was found\n    perfect     every byte is back, and the file itself proves it\n    \
         full        everything is back and nothing is made up, but a file like a photo can't prove it\n    patched     works again, but a missing piece is filled in and not real\n    \
         partly      what you see is real, the rest is gone\n    best guess  it already opened; you decide if the repair looks better\n    not fixed   damaged, and no safe repair was found\n\n\
         More choices:\n    -o FILE     where to save the repaired copy (one file only)\n    --unsure    also save suggested repairs marked for review\n    \
         --again     repair files that already have a repaired copy\n    --all       go ahead in a very large folder\n    \
         --ask       ask for the password of a locked ZIP, in a small window or here\n    \
         --small     when protecting: only fingerprints, for tiny damage\n    --strong    when protecting: keep 30 percent instead of 10\n    \
         --minutes N stop looking for a flipped bit in a big ZIP, GZIP, XZ or 7z after this long\n    \
         --with-tool when protecting: put a copy of this program beside the spare file\n    \
         --rule FILE repair a kind of file only you have, from a small text file that describes it\n    \
         --draw-in   draw missing parts of a photo from what is around them (made up, saved as {file} with _drawn)\n    \
         --draw-in-longer  the same, but slower, with cleaner edges\n    \
         --json      one line of JSON for each file\n\n\
         It ends with 0 when everything is fine or repaired, 1 when something still needs you, 2 for a mistake in the command.\n\n\
         If it got your files back, a star helps others find it: https://github.com/1five1/bitmend",
        crate::VERSION
    )
}

pub(crate) fn wanted(args: &[String]) -> bool {
    !args.iter().any(|a| {
        matches!(
            a.as_str(),
            "--deep" | "--byte-errors" | "--steps" | "-v" | "--verbose"
        )
    })
}

fn distance(a: &str, b: &str) -> usize {
    let b: Vec<char> = b.to_lowercase().chars().collect();
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, x) in a.to_lowercase().chars().enumerate() {
        let mut corner = row[0];
        row[0] = i + 1;
        for (j, &y) in b.iter().enumerate() {
            let next = (corner + usize::from(x != y)).min(row[j] + 1).min(row[j + 1] + 1);
            corner = row[j + 1];
            row[j + 1] = next;
        }
    }
    row[b.len()]
}

fn shown(path: &Path) -> String {
    path.strip_prefix(".").unwrap_or(path).display().to_string()
}

fn quoted(text: &str) -> String {
    if text.is_empty() || text.contains(|c: char| !c.is_alphanumeric() && !"-_./\\:~".contains(c)) {
        format!("\"{text}\"")
    } else {
        text.into()
    }
}

fn missing(path: &Path, args: &[String]) -> String {
    let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let folder = path.parent().filter(|p| !p.as_os_str().is_empty());
    let near = std::fs::read_dir(folder.unwrap_or(Path::new(".")))
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| !args.iter().any(|a| Path::new(a) == folder.unwrap_or(Path::new("")).join(n)))
        .map(|n| (distance(&n, &name), n))
        .min()
        .filter(|(d, _)| *d <= 2 + name.chars().count() / 4);
    let Some((_, near)) = near else {
        return format!("there is no {}, so nothing was done yet", path.display());
    };
    let near = folder.map_or(near.clone(), |f| f.join(&near).display().to_string());
    let line: Vec<String> = args
        .iter()
        .map(|a| quoted(if Path::new(a) == path { &near } else { a }))
        .collect();
    format!(
        "there is no {}, so nothing was done yet\ndid you mean this?\n    bitmend {}",
        path.display(),
        line.join(" ")
    )
}

fn home() -> Option<PathBuf> {
    std::env::var_os(if cfg!(windows) { "USERPROFILE" } else { "HOME" }).and_then(|h| PathBuf::from(h).canonicalize().ok())
}

fn handled(ending: &str) -> bool {
    KINDS.contains(&ending) || crate::rules::known(ending)
}

fn is_copy(path: &Path) -> bool {
    let Some(stem) = path.file_stem().map(|s| s.to_string_lossy().into_owned()) else {
        return false;
    };
    let Some(first) = stem.strip_suffix(MARK).or_else(|| stem.strip_suffix(DRAWN)) else {
        return false;
    };
    path.with_file_name(match path.extension() {
        Some(e) => format!("{first}.{}", e.to_string_lossy()),
        None => first.to_string(),
    })
    .exists()
}

fn copy_name(path: &Path, mark: &str) -> PathBuf {
    let stem = path.file_stem().unwrap_or_default().to_string_lossy();
    path.with_file_name(match path.extension() {
        Some(e) => format!("{stem}{mark}.{}", e.to_string_lossy()),
        None => format!("{stem}{mark}"),
    })
}

fn walk(folder: &Path, found: &mut Found, stop: bool, any: bool) {
    let mut left = vec![folder.to_path_buf()];
    while let Some(here) = left.pop() {
        found.folders += 1;
        if stop && found.folders > MOST_FOLDERS {
            return;
        }
        let mut names: Vec<_> = std::fs::read_dir(&here).into_iter().flatten().flatten().collect();
        names.sort_by_key(|e| e.file_name());
        for entry in names {
            if entry.file_name().to_string_lossy().starts_with('.') {
                continue;
            }
            let Ok(kind) = entry.file_type() else { continue };
            let path = entry.path();
            if kind.is_dir() {
                left.push(path);
            } else if kind.is_file() {
                let ending = path.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
                if ending == spare::ENDING {
                    found.spares.push(path);
                    continue;
                }
                if !any && (!handled(&ending) && crate::git::named(&path).is_none() || is_copy(&path)) {
                    continue;
                }
                found.files.push(path);
            }
        }
    }
}

fn save(path: &Path, data: &[u8]) -> Result<(), String> {
    let mut part = path.as_os_str().to_owned();
    part.push(format!(".{}.part", std::process::id()));
    let part = PathBuf::from(part);
    std::fs::write(&part, data)
        .and_then(|()| std::fs::rename(&part, path))
        .map_err(|e| {
            let _ = std::fs::remove_file(&part);
            format!("could not save {}: {e}", path.display())
        })
}

fn oversized(path: &Path, target: &Path, wish: &Wish) -> std::io::Result<Answer> {
    let mut part = target.as_os_str().to_owned();
    part.push(format!(".{}.part", std::process::id()));
    let part = PathBuf::from(part);
    let result = big::mend(path, (!wish.check).then_some(&part));
    if result.is_err() {
        let _ = std::fs::remove_file(&part);
    }
    let result = result?;
    let saved = part.exists();
    if saved {
        std::fs::rename(&part, target)?;
    }
    let (word, group) = standing(&result.verdict);
    Ok(Answer { detail: Detail::complete(&result), word, group, note: result.note, kind: result.kind, saved: saved.then(|| target.into()) })
}

fn named(answer: &Answer) -> &'static str {
    match (answer.word, answer.detail.sort) {
        ("proven", _) => "perfect",
        ("likely", _) => "full",
        ("rebuilt", "patched") => "patched",
        ("rebuilt", "start" | "full") => "full",
        ("rebuilt", "guess") => "best guess",
        ("rebuilt", _) => "partly",
        ("look at it", _) => "best guess",
        (word, _) => word,
    }
}

fn standing(verdict: &Verdict) -> (&'static str, usize) {
    match verdict {
        Verdict::Healthy => ("fine", FINE),
        Verdict::Proven => ("proven", REPAIRED),
        Verdict::Likely => ("likely", REPAIRED),
        Verdict::Rebuilt => ("rebuilt", REPAIRED),
        Verdict::Unsure => ("look at it", LOOK),
        Verdict::Broken => ("not fixed", BROKEN),
        Verdict::Locked => ("locked", LOCKED),
        Verdict::CannotRead | Verdict::Unknown => ("skipped", SKIPPED),
    }
}

fn treat(path: &Path, wish: &Wish, password: Option<&str>) -> Answer {
    let skipped = |note: String| Answer {
            detail: Detail::default(),
        word: "skipped",
        group: SKIPPED,
        note,
        kind: "unknown",
        saved: None,
    };
    let target = wish.output.clone().unwrap_or_else(|| copy_name(path, if wish.draw == Drawing::Off { MARK } else { DRAWN }));
    if !wish.check && !wish.again && wish.output.is_none() && target.exists() {
        return Answer {
            detail: Detail::default(),
            word: "already",
            group: ALREADY,
            note: format!("repaired before, see {}", shown(&target)),
            kind: "unknown",
            saved: Some(target),
        };
    }
    let size = match std::fs::metadata(path) {
        Ok(m) => m.len(),
        Err(e) => return skipped(format!("could not be read: {e}")),
    };
    let ending = path.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
    if size > LARGE && password.is_none() && wish.with.is_empty() && big::zip(path) {
        return oversized(path, &target, wish).unwrap_or_else(|e| skipped(format!("could not be read or saved: {e}")));
    }
    if size > MOST_BYTES {
        if !FILMS.contains(&ending.as_str()) {
            return skipped("it is larger than 512 MB, and only ZIPs and videos can be that big".into());
        }
        let needed = size * 7 / 2;
        if needed > big::free() {
            return skipped(format!("it needs about {} GB of free memory; close some programs and try again", needed.div_ceil(1 << 30)));
        }
    }
    static TURN: Mutex<()> = Mutex::new(());
    let _turn = (size > LARGE).then(|| TURN.lock().unwrap_or_else(|e| e.into_inner()));
    let data = match std::fs::read(path) {
        Ok(d) => d,
        Err(e) => return skipped(format!("could not be read: {e}")),
    };
    let mut twins = Vec::new();
    for other in &wish.with {
        match std::fs::read(other) {
            Ok(d) => twins.push(d),
            Err(e) => return skipped(format!("{} could not be read: {e}", shown(other))),
        }
    }
    crate::jpeg::realign::draw_in(wish.draw);
    let result = std::panic::catch_unwind(|| match (password, twins.is_empty()) {
        (Some(p), _) => unlock(&data, p),
        (None, false) => mend_many(&data, &ending, &twins),
        (None, true) => match crate::git::named(path) {
            Some(name) => crate::git::object(&data, Some(name)),
            None => mend_any(&data, &ending),
        },
    })
    .unwrap_or_else(|_| Mended { detail: Default::default(),
        kind: "unknown",
        verdict: Verdict::Broken,
        output: None,
        note: "the repair stopped unexpectedly".into(),
    });
    let (word, group) = standing(&result.verdict);
    let detail = Detail::complete(&result);
    let mut answer = Answer {
        detail,
        word,
        group,
        note: result.note,
        kind: result.kind,
        saved: None,
    };
    let other = match (result.output.as_deref(), result.kind) {
        (Some([255, 216, 255, ..]), "avif" | "heic" | "raw") if matches!(result.verdict, Verdict::Rebuilt | Verdict::Unsure) => Some("jpg"),
        (Some([b'P', b'K', 3, 4, ..]), "rar") => Some("zip"),
        _ => None,
    };
    let target = if let Some(other) = other.filter(|_| wish.output.is_none()) {
        let preview = target.with_extension(other);
        if preview.exists() && !wish.again && !wish.check {
            return Answer {
            detail: Detail::default(),
                word: "already",
                group: ALREADY,
                note: format!("already saved, see {}", shown(&preview)),
                kind: result.kind,
                saved: Some(preview),
            };
        }
        preview
    } else {
        target
    };
    let keep = group == REPAIRED || group == LOOK && (wish.unsure || wish.output.is_some());
    if let (false, true, Some(out)) = (wish.check, keep, result.output) {
        match save(&target, &out) {
            Ok(()) => answer.saved = Some(target),
            Err(e) => {
                answer.group = BROKEN;
                answer.word = "not fixed";
                answer.note = e;
            }
        }
    }
    answer
}

fn read(args: &[String]) -> Result<Wish, String> {
    let mut wish = Wish {
        percent: 10,
        ..Wish::default()
    };
    let mut args = args.iter();
    let mut first = true;
    while let Some(a) = args.next() {
        match a.as_str() {
            "repair" | "fix" if first && !Path::new(a).exists() => {}
            "check" if first && !Path::new(a).exists() => wish.check = true,
            "protect" if first && !Path::new(a).exists() => wish.protect = true,
            "--small" => wish.percent = 0,
            "--strong" => wish.percent = 30,
            "--with-tool" => wish.tool = true,
            "--minutes" => {
                let n = args.next().and_then(|n| n.parse::<f64>().ok()).filter(|n| (0. ..=1e5).contains(n));
                wish.most = Some(std::time::Duration::from_secs_f64(60. * n.ok_or("--minutes needs a number after it, like --minutes 5")?));
            }
            "rescue" if first && !Path::new(a).exists() => wish.rescue = true,
            "strip" if first && !Path::new(a).exists() => wish.strip = true,
            "--strip" => wish.strip = true,
            "--draw-in" => wish.draw = Drawing::Fast,
            "--draw-in-longer" => wish.draw = Drawing::Long,
            "--spare" => {
                let n = args.next().and_then(|n| n.trim_end_matches('%').parse().ok());
                wish.percent = n.filter(|n| (1..=100).contains(n)).ok_or("--spare needs a number from 1 to 100 after it, like --spare 20")?;
            }
            "-o" | "--output" => {
                wish.output = Some(args.next().ok_or("-o needs a file name after it")?.into());
            }
            "--with" => {
                while let Some(other) = args.as_slice().first().filter(|a| !a.starts_with('-') || Path::new(a).exists()) {
                    wish.with.push(other.into());
                    args.next();
                }
                if wish.with.is_empty() {
                    return Err("--with needs the other copies after it, like this:\n    bitmend photo.jpg --with copy2.jpg copy3.jpg".into());
                }
                if wish.paths.is_empty() {
                    return Err("name the file to repair first, like this:\n    bitmend photo.jpg --with copy2.jpg copy3.jpg".into());
                }
            }
            "--check" | "--dry-run" | "-n" => wish.check = true,
            "--rule" => {
                wish.rules.push(args.next().ok_or("--rule needs a file after it, like this:\n    bitmend game.sav --rule save.rule")?.into());
            }
            "--ask" => wish.ask = true,
            "--password-stdin" => wish.piped = true,
            "--json" => wish.json = true,
            "--all" | "-y" | "--yes" => wish.all = true,
            "--unsure" => wish.unsure = true,
            "--again" | "--force" | "-f" => wish.again = true,
            "-r" | "--recursive" => {}
            "--" => {
                wish.paths.extend(args.by_ref().map(PathBuf::from));
            }
            other if other.starts_with('-') && other.len() > 1 => {
                return Err(format!("{other} is not one of the choices\nthis shows them all:\n    bitmend --help"));
            }
            other => wish.paths.push(other.into()),
        }
        first = false;
    }
    Ok(wish)
}

pub(crate) fn run(args: &[String]) -> Result<ExitCode, String> {
    let mut wish = read(args)?;
    let mut rules = Vec::new();
    for path in &wish.rules {
        let text = std::fs::read_to_string(path).map_err(|e| format!("the rule {} could not be read: {e}", shown(path)))?;
        rules.push((shown(path), text));
    }
    crate::rules::learn(&rules)?;
    if wish.rescue {
        return rescue(&wish);
    }
    if wish.paths.is_empty() {
        wish.paths.push(".".into());
    }
    let mut found = Found::default();
    let mut single = wish.paths.len() == 1;
    for path in &wish.paths {
        let info = std::fs::metadata(path).map_err(|_| missing(path, args))?;
        if !info.is_dir() {
            found.files.push(path.clone());
            continue;
        }
        single = false;
        if wish.output.is_some() {
            return Err("-o works with one file, not with a folder".into());
        }
        let whole = path.canonicalize().unwrap_or_else(|_| path.clone());
        let place = if home().as_ref() == Some(&whole) {
            Some("your home folder")
        } else if whole.parent().is_none() {
            Some("a whole drive")
        } else {
            None
        };
        if !wish.all && place.is_some() {
            return Err(large(place.unwrap(), path, wish.check));
        }
        walk(path, &mut found, !wish.all, wish.protect);
        if !wish.all && found.folders > MOST_FOLDERS {
            return Err(large(&format!("a folder with more than {MOST_FOLDERS} folders inside"), path, wish.check));
        }
    }
    if wish.protect {
        return protect(&wish, found, args);
    }
    let mut known = BTreeSet::new();
    let mut files = found.files;
    let given = files.clone();
    files.retain(|f| f.extension().is_none_or(|e| e != spare::ENDING));
    files.retain(|f| known.insert(f.canonicalize().unwrap_or_else(|_| f.clone())));
    files.sort();
    for other in &wish.with {
        if files.len() != 1 {
            return Err("--with joins copies of one file, so name one file before it".into());
        }
        if !other.is_file() {
            return Err(missing(other, args));
        }
    }
    if wish.output.is_some() && files.len() != 1 {
        return Err("-o works with one file at a time".into());
    }
    if let (Some(out), Some(file)) = (&wish.output, files.first()) {
        if out.canonicalize().ok().is_some_and(|o| file.canonicalize().ok() == Some(o)) {
            return Err("the repaired copy needs a different name, so the original stays as it is".into());
        }
    }
    let next = AtomicUsize::new(0);
    let tally = Mutex::new([0usize; GROUPS.len()]);
    let workers = std::thread::available_parallelism().map_or(2, |n| n.get().saturating_sub(1).clamp(1, 8));
    let locked = Mutex::new(Vec::new());
    let asking = wish.ask || wish.piped || (single && !wish.json && ask::at_terminal());
    let tell = |path: &Path, answer: &Answer| {
        let mut tally = tally.lock().unwrap_or_else(|e| e.into_inner());
        tally[answer.group] += 1;
        let mut text = String::new();
        if wish.json {
            text = format!(
                "{{\"file\":{},\"kind\":{},\"result\":{},\"note\":{},{},\"saved\":{}}}\n",
                json_str(&shown(path)),
                json_str(answer.kind),
                json_str(answer.word),
                json_str(&answer.note),
                answer.detail.json(),
                answer.saved.as_ref().map_or("null".into(), |s| json_str(&shown(s)))
            );
        } else if single || !matches!(answer.group, FINE | ALREADY) {
            let lines = answer.detail.lines();
            text = if lines.is_empty() || !matches!(answer.group, REPAIRED | LOOK | BROKEN) {
                format!("{:<10}  {}  ({})\n", named(answer), shown(path), answer.note)
            } else {
                let mut all = format!("{:<10}  {}\n", named(answer), shown(path));
                for (name, line) in lines {
                    all += &format!("  {name:<8}  {line}\n");
                }
                if answer.group == BROKEN && wish.with.is_empty() {
                    let ending = path.extension().map(|e| format!(".{}", e.to_string_lossy())).unwrap_or_default();
                    let other = match answer.kind {
                        "mp4" | "mov" | "m4a" => format!("a working video from the same camera: --with working{ending}"),
                        _ => format!("another copy of it, if you have one: --with copy2{ending}"),
                    };
                    all += &format!("  {:<8}  {other}\n", "try");
                }
                all
            };
            if let Some(s) = answer.saved.as_ref().filter(|_| answer.group != ALREADY) {
                text += &format!("{:<10}  {}\n", "  saved", shown(s));
            }
        }
        if !text.is_empty() {
            progress::clear();
        }
        std::io::stdout().write_all(text.as_bytes()).is_ok()
    };
    if wish.strip {
        return strip(&wish, &files);
    }
    crate::sums::quickly(true);
    let mut spares: BTreeSet<PathBuf> = found.spares.into_iter().collect();
    for file in given.iter().filter(|_| wish.with.is_empty()) {
        if file.extension().is_some_and(|e| e == spare::ENDING) {
            spares.insert(file.clone());
        }
        spares.extend([spare::home_of(file)].into_iter().filter(|s| s.is_file()));
        let whole = file.canonicalize().unwrap_or_else(|_| file.clone());
        spares.extend(whole.ancestors().skip(1).map(spare::home_of).filter(|s| s.is_file()));
    }
    let asked: BTreeSet<PathBuf> = files.iter().filter_map(|f| f.canonicalize().ok()).collect();
    let mut done = BTreeSet::new();
    let mut edited = 0;
    for source in &spares {
        let spare = match Spare::open(source) {
            Ok(s) => s,
            Err(e) => {
                eprintln!("{e}");
                continue;
            }
        };
        let whole = given.is_empty() || given.contains(source) || wish.paths.iter().any(|p| p.is_dir() && source.starts_with(p));
        let seen = spare.inspect();
        for (i, s) in seen.iter().enumerate() {
            let real = s.path.canonicalize().unwrap_or_else(|_| s.path.clone());
            if done.contains(&real) || !(whole || asked.contains(&real)) {
                continue;
            }
            let mut answer = Answer {
            detail: Detail::default(),
                word: "fine",
                group: FINE,
                note: "it is exactly as it was when it was protected".into(),
                kind: "protected",
                saved: None,
            };
            let gone = s.state == State::Gone;
            if s.state != State::Fine {
                let changed = s.state == State::Edited && !broke(&s.path);
                edited += usize::from(changed);
                if changed && !wish.unsure {
                    continue;
                }
                let target = match &wish.output {
                    Some(o) => o.clone(),
                    None if gone => s.path.clone(),
                    None => copy_name(&s.path, MARK),
                };
                if !gone && !wish.check && !wish.again && wish.output.is_none() && target.exists() {
                    continue;
                }
                answer.word = "proven";
                answer.group = REPAIRED;
                answer.note = "exactly as it was when it was protected".into();
                if gone && !wish.unsure {
                    answer.word = "look at it";
                    answer.group = LOOK;
                    answer.note = "gone since it was protected; add --unsure to bring it back".into();
                } else if !wish.check {
                    match spare.restore(&seen, i, &target) {
                        Ok(()) => answer.saved = Some(target),
                        Err(_) if s.state == State::Edited => continue,
                        Err(e) => {
                            let ending = s.path.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
                            if handled(&ending) {
                                continue;
                            }
                            answer.word = "not fixed";
                            answer.group = BROKEN;
                            answer.note = e;
                        }
                    }
                }
            }
            tell(&s.path, &answer);
            done.insert(real);
        }
    }
    files.retain(|f| !f.canonicalize().is_ok_and(|f| done.contains(&f)));
    let hard = Mutex::new(Vec::new());
    let left = AtomicUsize::new(files.len());
    std::thread::scope(|scope| {
        for _ in 0..workers.min(files.len()) {
            scope.spawn(|| {
                while let Some(path) = files.get(next.fetch_add(1, Ordering::Relaxed)) {
                    crate::sums::quickly(true);
                    let answer = treat(path, &wish, None);
                    let more = crate::sums::more_to_try();
                    left.fetch_sub(1, Ordering::Relaxed);
                    if more && matches!(answer.word, "not fixed" | "rebuilt") {
                        hard.lock().unwrap_or_else(|e| e.into_inner()).push(path);
                    } else if answer.group == LOCKED {
                        locked.lock().unwrap_or_else(|e| e.into_inner()).push((path, answer));
                    } else if !tell(path, &answer) {
                        next.store(files.len(), Ordering::Relaxed);
                    }
                }
            });
        }
        if !single && std::io::stderr().is_terminal() {
            let start = std::time::Instant::now();
            while left.load(Ordering::Relaxed) > 0 && next.load(Ordering::Relaxed) < files.len() + workers {
                std::thread::park_timeout(std::time::Duration::from_millis(150));
                if start.elapsed().as_millis() > 1000 {
                    let done = files.len() - left.load(Ordering::Relaxed);
                    let _turn = tally.lock().unwrap_or_else(|e| e.into_inner());
                    let _ = write!(std::io::stderr(), "\r\x1b[K{}  {done} of {} files checked", progress::bar(done, files.len()), files.len());
                }
            }
            progress::clear();
        }
    });
    let mut hard = hard.into_inner().unwrap_or_else(|e| e.into_inner());
    hard.sort();
    if !hard.is_empty() && std::io::stderr().is_terminal() {
        let what = if hard.len() == 1 { shown(hard[0]) } else { format!("{} harder files, one by one", hard.len()) };
        eprintln!("Now trying every bit of {what}. Ctrl+C stops it, and what is finished stays saved.");
    }
    let patient = Wish { again: true, ..wish.clone() };
    crate::sums::quickly(false);
    for (i, path) in hard.iter().enumerate() {
        let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        let count = if hard.len() > 1 { format!("{} of {}: ", i + 1, hard.len()) } else { String::new() };
        progress::start(&format!("{count}{}", name.chars().take(28).collect::<String>()), wish.most);
        if !tell(path, &treat(path, &patient, None)) {
            break;
        }
    }
    let mut locked = locked.into_inner().unwrap_or_else(|e| e.into_inner());
    locked.sort_by_key(|(path, _)| *path);
    let mut wrong = false;
    for _ in 0..if wish.piped { 1 } else { 3 } {
        if !asking || locked.is_empty() {
            break;
        }
        let first = shown(locked[0].0);
        let answer = if wish.piped { ask::piped() } else { ask::password(&first, locked.len(), wrong) };
        let Some(password) = answer else { break };
        let mut left = Vec::new();
        for (path, _) in locked {
            let answer = treat(path, &wish, Some(&password));
            if answer.group == LOCKED {
                left.push((path, answer));
            } else {
                tell(path, &answer);
            }
        }
        locked = left;
        wrong = true;
    }
    for (path, answer) in &locked {
        tell(path, answer);
    }
    if !locked.is_empty() && !asking {
        let line: Vec<String> = args.iter().map(|a| quoted(a)).collect();
        eprintln!("to unlock with the password, run this and it will ask for it:\n    bitmend {} --ask", line.join(" "));
    }
    let tally = tally.into_inner().unwrap_or_else(|e| e.into_inner());
    if !single {
        let parts: Vec<String> = GROUPS
            .iter()
            .zip(tally)
            .filter(|(g, n)| *n > 0 || **g == "fine" || **g == "repaired")
            .map(|(g, n)| format!("{n} {}", if wish.check && *g == "repaired" { "can be repaired" } else { g }))
            .collect();
        let line = format!(
            "Checked {} {} in {} {}. {}.",
            tally.iter().sum::<usize>(),
            if tally.iter().sum::<usize>() == 1 { "file" } else { "files" },
            found.folders.max(1),
            if found.folders <= 1 { "folder" } else { "folders" },
            parts.join(", ")
        );
        if wish.json {
            eprintln!("{line}");
        } else {
            let _ = writeln!(std::io::stdout(), "{line}");
        }
    }
    if edited > 0 && !wish.unsure {
        let (files, them) = if edited == 1 { ("file has", "it") } else { ("files have", "them") };
        eprintln!("{edited} {files} changed since being protected. If that was you, protect {them} again with: bitmend protect\nIf it wasn't, add --unsure to get {them} back as before.");
    }
    let waiting = tally[LOOK] + tally[BROKEN] + tally[LOCKED] + if single { tally[SKIPPED] } else { 0 };
    let undone = wish.check && tally[REPAIRED] > 0;
    Ok(if waiting > 0 || undone { ExitCode::from(1) } else { ExitCode::SUCCESS })
}

fn broke(path: &Path) -> bool {
    let ending = path.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
    let look = Wish { check: true, again: true, ..Wish::default() };
    handled(&ending) && matches!(treat(path, &look, None).group, REPAIRED | BROKEN)
}

fn protect(wish: &Wish, found: Found, args: &[String]) -> Result<ExitCode, String> {
    let [path] = wish.paths.as_slice() else {
        return Err("protect works on one file or one folder at a time".into());
    };
    let target = wish.output.clone().unwrap_or_else(|| spare::home_of(path));
    let base = if path.is_dir() { path.as_path() } else { path.parent().unwrap_or(Path::new("")) };
    if target.exists() {
        let broken = Spare::open(&target).map_or(0, |s| s.inspect().iter().filter(|s| s.state == State::Broken).count());
        if broken > 0 && !wish.again {
            let line: Vec<String> = args.iter().skip(1).map(|a| quoted(a)).collect();
            return Err(format!(
                "{broken} {} since the last time, so the old spare file was kept\nrepair first:\n    bitmend {}",
                if broken == 1 { "file broke" } else { "files broke" },
                if line.is_empty() { quoted(&shown(path)) } else { line.join(" ") }
            ));
        }
    }
    let (files, bytes, size) = spare::protect(base, &found.files, &target, wish.percent)?;
    if wish.tool {
        let tool = std::env::current_exe().map_err(|e| e.to_string())?;
        let name = if cfg!(windows) { "bitmend.exe" } else { "bitmend" };
        let copy = target.parent().unwrap_or(Path::new("")).join(name);
        if copy.canonicalize().ok() != tool.canonicalize().ok() {
            std::fs::copy(&tool, &copy).map_err(|e| format!("could not copy the tool to {}: {e}", shown(&copy)))?;
        }
    }
    let mb = |n: u64| if n < 1_000_000 { format!("{} KB", n.div_ceil(1000)) } else { format!("{:.1} MB", n as f64 / 1e6) };
    if wish.json {
        println!("{{\"protected\":{files},\"bytes\":{bytes},\"spare\":{},\"spare_bytes\":{size}}}", json_str(&shown(&target)));
    } else {
        println!(
            "Protected {files} {}, {}.\nThe spare file is {}: {}\nKeep it with them, and keep a copy of bitmend with your backups.\nIf something breaks, run bitmend there.",
            if files == 1 { "file" } else { "files" },
            mb(bytes),
            mb(size),
            shown(&target)
        );
    }
    Ok(ExitCode::SUCCESS)
}

fn rescue(wish: &Wish) -> Result<ExitCode, String> {
    let [path] = wish.paths.as_slice() else {
        return Err("rescue works on one copy of a memory card, like this:\n    bitmend rescue card.img".into());
    };
    if path.is_dir() {
        return Err("rescue needs a copy of the whole card as one file, not a folder".into());
    }
    let mut card = Card::open(path)?;
    crate::sums::quickly(true);
    let folder = wish.output.clone().unwrap_or_else(|| {
        let stem = path.file_stem().unwrap_or_default().to_string_lossy().into_owned();
        path.with_file_name(format!("{stem} rescued"))
    });
    if folder.read_dir().is_ok_and(|mut d| d.next().is_some()) && !wish.again {
        return Err(format!("the folder {} already has files in it\nchoose another one with -o, or add --again", folder.display()));
    }
    let tally = card.rescue(&folder, |path, word, note| {
        let text = if wish.json {
            format!("{{\"file\":{},\"result\":{},\"note\":{}}}\n", json_str(&shown(path)), json_str(word), json_str(note))
        } else if word == "whole" {
            String::new()
        } else {
            format!("{word:<10}  {}  ({note})\n", shown(path))
        };
        let _ = std::io::stdout().write_all(text.as_bytes());
    })?;
    eprintln!(
        "Read {:.1} GB. Found {} files: {} whole, {} repaired, {} damaged. They are in {}\nThe card copy itself was not changed.",
        card.size as f64 / 1e9,
        tally.whole + tally.repaired + tally.damaged,
        tally.whole,
        tally.repaired,
        tally.damaged,
        folder.display()
    );
    Ok(ExitCode::SUCCESS)
}

fn strip(wish: &Wish, files: &[PathBuf]) -> Result<ExitCode, String> {
    let mut done = 0;
    for path in files {
        let Some(out) = std::fs::read(path).ok().and_then(|d| crate::strip::strip(&d)) else { continue };
        let target = wish.output.clone().unwrap_or_else(|| copy_name(path, "_clean"));
        save(&target, &out)?;
        done += 1;
        println!("{:<10}  {}", "cleaned", shown(&target));
    }
    println!("Took the hidden details out of {done} {}. The pictures themselves are the same.", if done == 1 { "picture" } else { "pictures" });
    Ok(ExitCode::SUCCESS)
}

fn large(place: &str, path: &Path, check: bool) -> String {
    let word = if check { "check " } else { "" };
    let shown = path.display().to_string();
    let target = if shown == "." { String::new() } else { format!("\"{shown}\" ") };
    let go = if cfg!(windows) { "cd $HOME\\Pictures" } else { "cd ~/Pictures" };
    format!(
        "this is {place}, so nothing was done yet\n\
         to go to a smaller folder first:\n    {go}\n    bitmend {word}\n\
         to go through all of it:\n    bitmend {word}{target}--all"
    )
}
