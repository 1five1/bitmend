pub(crate) const VERSION: &str = "0.9.2.4";

mod byte_repair;
mod deep;
mod detail;
mod disk;
mod film;
mod twins;
mod ask;
mod batch;
mod big;
mod mend;
mod world;
mod table;
mod gif;
mod mp3;
mod webp;
mod riff;
mod ole;
mod fit;
mod zst;
mod git;
mod jxl;
mod text;
mod psd;
mod lz4;
mod tiff;
mod bmp;
mod heif;
mod hevc;
mod salvage;
mod repetition;
mod jpeg;
mod numpy;
mod png;
mod pyrandom;
mod util;
mod raw;
mod rescue;
mod rules;
mod sent;
mod spare;
mod strip;
mod sums;

use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;
use util::{hex, json_str, parse_json, sha256};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    Jpeg,
    Png,
}

fn detect(data: &[u8]) -> Option<Format> {
    if data.len() >= 3 && data[0] == 0xFF && data[1] == 0xD8 {
        return Some(Format::Jpeg);
    }
    if png::signature_distance(data) <= 2 {
        return Some(Format::Png);
    }
    if data.len() >= 4 && ((data[0] ^ 0xFF).count_ones() + (data[1] ^ 0xD8).count_ones()) == 1 && data[2] == 0xFF {
        return Some(Format::Jpeg);
    }
    None
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = args.first() else { return finish(batch::run(&args)) };
    let rest = &args[1..];
    let result = match cmd.as_str() {
        "repair" | "fix" if !batch::wanted(rest) => cmd_repair(rest, false),
        "check" if !batch::wanted(rest) => cmd_repair(rest, true),
        "salvage" => cmd_salvage(rest),
        "trials" => cmd_trials(rest),
        "png-trials" => cmd_png_trials(rest),
        "-h" | "--help" | "help" => {
            println!("{}", batch::help());
            return ExitCode::SUCCESS;
        }
        "-V" | "--version" => {
            println!("bitmend {}", crate::VERSION);
            return ExitCode::SUCCESS;
        }
        _ if batch::wanted(&args) => batch::run(&args),
        _ => cmd_repair(&args, false),
    };
    finish(result)
}

fn finish(result: Result<ExitCode, String>) -> ExitCode {
    match result {
        Ok(code) => code,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(2)
        }
    }
}

struct Opts {
    pos: Vec<String>,
    flags: Vec<(String, Option<String>)>,
}

fn parse(args: &[String], with_value: &[&str]) -> Result<Opts, String> {
    let mut pos = Vec::new();
    let mut flags = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        if a.starts_with('-') && a.len() > 1 {
            if with_value.contains(&a.as_str()) {
                let v = args.get(i + 1).ok_or_else(|| format!("{a} needs a value"))?;
                flags.push((a.clone(), Some(v.clone())));
                i += 2;
                continue;
            }
            flags.push((a.clone(), None));
        } else {
            pos.push(a.clone());
        }
        i += 1;
    }
    Ok(Opts { pos, flags })
}

impl Opts {
    fn has(&self, names: &[&str]) -> bool {
        self.flags.iter().any(|(k, _)| names.contains(&k.as_str()))
    }
    fn val(&self, names: &[&str]) -> Option<&str> {
        self.flags.iter().rev().find(|(k, _)| names.contains(&k.as_str())).and_then(|(_, v)| v.as_deref())
    }
    fn num(&self, names: &[&str], default: u64) -> Result<u64, String> {
        match self.val(names) {
            Some(v) => v.parse().map_err(|_| format!("bad number {v}")),
            None => Ok(default),
        }
    }
}

fn distinct_paths(first: &Path, second: &Path) -> Result<(), String> {
    let resolved = |p: &Path| -> Result<PathBuf, String> {
        if let Ok(path) = p.canonicalize() {
            if !path.is_file() {
                return Err(format!("{} is not a regular file", p.display()));
            }
            return Ok(path);
        }
        if p.symlink_metadata().is_ok_and(|m| m.is_symlink()) {
            return Err(format!("{} is an unresolved link", p.display()));
        }
        let dir = p
            .parent()
            .filter(|d| !d.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let name = p.file_name().ok_or("missing output filename")?;
        Ok(dir
            .canonicalize()
            .map_err(|e| format!("{}: {e}", dir.display()))?
            .join(name))
    };
    if resolved(first)? == resolved(second)? {
        return Err("choose separate paths for input and outputs".into());
    }
    #[cfg(unix)]
    if let (Ok(a), Ok(b)) = (first.metadata(), second.metadata()) {
        use std::os::unix::fs::MetadataExt;
        if a.dev() == b.dev() && a.ino() == b.ino() {
            return Err("input and output paths refer to the same file".into());
        }
    }
    Ok(())
}

fn read_source(input: &str, bounded: bool) -> Result<Vec<u8>, String> {
    use std::io::Read;
    const LIMIT: usize = 64 << 20;
    let mut data = Vec::new();
    let mut src = std::fs::File::open(input).map_err(|e| format!("{input}: {e}"))?;
    src.by_ref().take(4).read_to_end(&mut data).map_err(|e| format!("{input}: {e}"))?;
    let limit = if bounded && sums::detect(&data).is_none() { LIMIT } else { sums::LIMIT };
    src.take((limit + 1 - data.len()) as u64)
        .read_to_end(&mut data)
        .map_err(|e| format!("{input}: {e}"))?;
    if data.len() > limit {
        return Err(format!("input exceeds the {} MiB search limit", limit >> 20));
    }
    Ok(data)
}

fn cmd_salvage(args: &[String]) -> Result<ExitCode, String> {
    let o = parse(args, &["-o", "--output", "--mask"])?;
    let [input] = o.pos.as_slice() else {
        return Err("expected one input image".into());
    };
    let output = o.val(&["-o", "--output"]).ok_or("salvage needs -o preview.png")?;
    let mask = o.val(&["--mask"]);
    let json = o.has(&["--json"]);
    distinct_paths(Path::new(input), Path::new(output))?;
    if let Some(path) = mask {
        distinct_paths(Path::new(input), Path::new(path))?;
        distinct_paths(Path::new(output), Path::new(path))?;
    }
    let bytes = read_source(input, true)?;
    let Some(preview) = salvage::recover(&bytes, mask.is_some(), json) else {
        if json {
            println!(r#"{{"mode":"salvage","decoded_pixels":0,"verified":false,"written":false}}"#);
        } else {
            eprintln!("No decodable pixels within the supported limits. No preview written.");
        }
        return Ok(ExitCode::from(1));
    };
    std::fs::write(output, preview.image).map_err(|e| format!("{output}: {e}"))?;
    if let (Some(path), Some(bytes)) = (mask, preview.mask) {
        std::fs::write(path, bytes)
            .map_err(|e| format!("wrote preview to {output}, but could not write mask to {path}: {e}"))?;
    }
    println!("{}", preview.summary);
    Ok(ExitCode::SUCCESS)
}

fn cmd_repair(args: &[String], check_only: bool) -> Result<ExitCode, String> {
    let o = parse(args, &["-o", "--output"])?;
    let [input] = o.pos.as_slice() else {
        return Err("expected one INPUT file".into());
    };
    let verbose = o.has(&["-v", "--verbose"]);
    let json = o.has(&["--json"]);
    if !check_only {
        if let Some(dest) = o.val(&["-o", "--output"]) {
            distinct_paths(Path::new(input), Path::new(dest))?;
        }
    }
    let data = read_source(input, o.has(&["--deep", "--byte-errors"]))?;
    let t0 = Instant::now();
    if !o.has(&["--byte-errors"]) && detect(&data).is_none() {
        if let Some(kind) = sums::detect(&data) {
            let report = sums::examine(kind, &data, o.has(&["--deep"]));
            if verbose {
                if let Some(details) = report.diagnostics() {
                    eprintln!("{details}");
                }
            }
            if verbose && json {
                eprintln!("{}", report.describe(&data, false));
            }
            return finish_repair(&o, check_only, &data, report.output.as_deref().unwrap_or(&data),
                report.valid, &report.describe(&data, json));
        }
    }
    if o.has(&["--deep"]) {
        if o.has(&["--byte-errors"]) {
            return Err("choose --deep or --byte-errors".into());
        }
        let result = deep::repair(&data);
        let summary = result.describe(json);
        if verbose && json {
            eprintln!("{}", result.describe(false));
        }
        return finish_repair(
            &o,
            check_only,
            &data,
            result.output.as_deref().unwrap_or(&data),
            result.valid,
            &summary,
        );
    }
    if !o.has(&["--byte-errors"]) && detect(&data) == Some(Format::Jpeg) && jpeg::progressive::applies(&data) {
        let r = jpeg::progressive::repair(&data, false);
        if verbose {
            for line in &r.log {
                eprintln!("{line}");
            }
        }
        let summary = progressive_summary(&data, &r, json, t0.elapsed().as_secs_f64());
        return finish_repair(&o, check_only, &data, &r.output, r.valid, &summary);
    }
    if o.has(&["--byte-errors"]) {
        let (fmt, report) = if byte_repair::looks_like(&data, &png::SIGNATURE) {
            ("png", png::byte_repair::repair(&data))
        } else if byte_repair::looks_like(&data, &[0xff, 0xd8, 0xff]) {
            ("jpeg", jpeg::byte_repair::repair(&data))
        } else {
            return Err(format!("{input}: unrecognized JPEG or PNG signature"));
        };
        if verbose && json {
            eprintln!("{}", report.describe(fmt, &data, false));
        }
        let summary = report.describe(fmt, &data, json);
        let fixed = report.edit.as_ref().map(|e| e.apply(&data));
        return finish_repair(&o, check_only, &data, fixed.as_deref().unwrap_or(&data), report.valid, &summary);
    }
    let (out, valid, summary) = match detect(&data) {
        Some(Format::Jpeg) => {
            let (out, info) = jpeg::repair_bytes(&data, verbose).map_err(|e| format!("{input}: {e}"))?;
            let applied: Vec<String> = info
                .rounds
                .iter()
                .filter(|s| s.accepted)
                .map(|s| format!("byte {} bit {} ({})", s.rb.unwrap_or(0), s.bit.unwrap_or(0), s.why))
                .collect();
            let summary = if json {
                let steps: Vec<String> = info
                    .rounds
                    .iter()
                    .map(|s| {
                        format!(
                            "{{\"round\":{},\"byte\":{},\"bit\":{},\"mode\":{},\"accepted\":{},\"rolled_back\":{},\"why\":{},\"tries\":{}}}",
                            s.round,
                            s.rb.map(|v| v.to_string()).unwrap_or("null".into()),
                            s.bit.map(|v| v.to_string()).unwrap_or("null".into()),
                            json_str(&s.mode),
                            s.accepted,
                            s.rolled_back,
                            json_str(s.action.as_deref().unwrap_or(&s.why)),
                            s.tries
                        )
                    })
                    .collect();
                format!(
                    "{{\"format\":\"jpeg\",\"changed\":{},\"valid\":{},\"tries\":{},\"seconds\":{:.3},\"rounds\":[{}]}}",
                    out != data,
                    info.valid,
                    info.tries,
                    t0.elapsed().as_secs_f64(),
                    steps.join(",")
                )
            } else if applied.is_empty() {
                format!("jpeg: no change (strict-valid: {}, {} tries)", info.valid, info.tries)
            } else {
                format!("jpeg: repaired {} (strict-valid: {}, {} tries)", applied.join("; "), info.valid, info.tries)
            };
            (out, info.valid, summary)
        }
        Some(Format::Png) => {
            let (out, rep) = png::repair_bytes(&data, verbose);
            let summary = if json {
                let fixes: Vec<String> = rep
                    .fixes
                    .iter()
                    .map(|f| {
                        let flips: Vec<String> = f.flips.iter().map(|(b, i)| format!("[{b},{i}]")).collect();
                        format!(
                            "{{\"chunk\":{},\"offset\":{},\"flips\":[{}],\"how\":{}}}",
                            json_str(&f.chunk),
                            f.offset,
                            flips.join(","),
                            json_str(&f.how)
                        )
                    })
                    .collect();
                let probs: Vec<String> = rep.problems.iter().map(|p| json_str(p)).collect();
                format!(
                    "{{\"format\":\"png\",\"changed\":{},\"valid\":{},\"was_valid\":{},\"fixes\":[{}],\"problems\":[{}]}}",
                    out != data,
                    rep.valid,
                    rep.was_valid,
                    fixes.join(","),
                    probs.join(",")
                )
            } else {
                let mut s = if rep.fixes.is_empty() {
                    format!("png: no change (valid: {})", rep.valid)
                } else {
                    let f: Vec<String> =
                        rep.fixes.iter().map(|f| format!("{} {:?} [{}]", f.chunk, f.flips, f.how)).collect();
                    format!("png: repaired {} (valid: {})", f.join("; "), rep.valid)
                };
                for p in &rep.problems {
                    s.push_str(&format!("\n  note: {p}"));
                }
                s
            };
            (out, rep.valid, summary)
        }
        None => return Err(format!("{input}: unrecognized file signature")),
    };
    finish_repair(&o, check_only, &data, &out, valid, &summary)
}

fn progressive_summary(data: &[u8], r: &jpeg::progressive::Outcome, json: bool, seconds: f64) -> String {
    let symptom = r.symptom.as_deref().map_or("null".into(), json_str);
    if json {
        let flips: Vec<String> = r.flips.iter().map(|(b, i)| format!("{{\"byte\":{b},\"bit\":{i}}}")).collect();
        return format!(
            "{{\"format\":\"jpeg\",\"progressive\":true,\"changed\":{},\"valid\":{},\"was_valid\":{},\"rebuilt\":false,\"flips\":[{}],\"symptom\":{symptom},\"seconds\":{seconds:.3}}}",
            r.output != data,
            r.valid,
            r.was_valid,
            flips.join(",")
        );
    }
    if r.was_valid {
        return "jpeg: progressive, no change (strict-valid: true)".into();
    }
    if !r.flips.is_empty() {
        let f: Vec<String> = r.flips.iter().map(|(b, i)| format!("byte {b} bit {i}")).collect();
        return format!("jpeg: progressive, repaired {} (strict-valid: {})", f.join("; "), r.valid);
    }
    format!(
        "jpeg: progressive, no exact repair found (strict-valid: false). {}",
        r.symptom.as_deref().unwrap_or_default()
    )
}

fn finish_repair(o: &Opts, check_only: bool, data: &[u8], out: &[u8], valid: bool, summary: &str) -> Result<ExitCode, String> {
    println!("{summary}");
    if !check_only {
        if let Some(path) = o.val(&["-o", "--output"]) {
            std::fs::write(path, out).map_err(|e| format!("{path}: {e}"))?;
        } else if out != data {
            eprintln!("(use -o OUTPUT to save the repaired file)");
        }
    }
    Ok(if valid { ExitCode::SUCCESS } else { ExitCode::from(1) })
}

#[derive(Default, Clone, Copy)]
struct Tally {
    n: u64,
    exact: u64,
    untouched: u64,
    false_repair: u64,
    valid_claims_wrong: u64,
}

impl Tally {
    fn add(&mut self, orig: &[u8], bad: &[u8], out: &[u8], claims_valid: bool) {
        self.n += 1;
        if out == orig {
            self.exact += 1;
        } else if out == bad {
            self.untouched += 1;
        } else {
            self.false_repair += 1;
        }
        if claims_valid && out != orig {
            self.valid_claims_wrong += 1;
        }
    }
    fn merge(&mut self, o: &Tally) {
        self.n += o.n;
        self.exact += o.exact;
        self.untouched += o.untouched;
        self.false_repair += o.false_repair;
        self.valid_claims_wrong += o.valid_claims_wrong;
    }
}

fn cmd_png_trials(args: &[String]) -> Result<ExitCode, String> {
    let o = parse(args, &["--single", "--double", "--seed"])?;
    let [dir] = o.pos.as_slice() else { return Err("expected PNG_DIR".into()) };
    let single = o.num(&["--single"], 200)?;
    let double = o.num(&["--double"], 100)?;
    let seed = o.num(&["--seed"], 1)?;
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir)
        .map_err(|e| format!("{dir}: {e}"))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x.eq_ignore_ascii_case("png")))
        .collect();
    files.sort();
    if files.is_empty() {
        return Err("no .png files".into());
    }
    let mut rng = pyrandom::PyRandom::new(seed);
    let names = ["clean", "1 flip", "2 flips anywhere", "2 flips one chunk", "length field", "type field", "CRC field"];
    let mut total = [Tally::default(); 7];
    let t0 = Instant::now();
    let flip = |d: &mut [u8], p: u64| d[(p / 8) as usize] ^= 0x80 >> (p % 8);
    let run = |bad: &[u8]| -> (Vec<u8>, bool) {
        let (out, rep) = png::repair_bytes(bad, false);
        (out, rep.valid)
    };
    let mut false_cases: Vec<String> = Vec::new();
    for (fi, path) in files.iter().enumerate() {
        let orig = std::fs::read(path).map_err(|e| e.to_string())?;
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        let mut chunks: Vec<(usize, usize)> = Vec::new();
        let mut off = 8;
        while off + 12 <= orig.len() {
            let len = u32::from_be_bytes(orig[off..off + 4].try_into().unwrap()) as usize;
            chunks.push((off, len));
            off += 12 + len;
        }
        let bits = orig.len() as u64 * 8;
        let mut t = [Tally::default(); 7];
        let record = |cat: usize, bad: &[u8], t: &mut [Tally; 7], fc: &mut Vec<String>, desc: String| {
            let (out, valid) = run(bad);
            let before = t[cat].false_repair;
            t[cat].add(&orig, bad, &out, valid);
            if t[cat].false_repair > before && fc.len() < 30 {
                fc.push(format!("{name} [{}] {desc}", names[cat]));
            }
        };
        record(0, &orig, &mut t, &mut false_cases, "clean".into());
        for _ in 0..single {
            let p = rng.randrange(bits);
            let mut bad = orig.clone();
            flip(&mut bad, p);
            record(1, &bad, &mut t, &mut false_cases, format!("bit {p}"));
        }
        for _ in 0..double {
            let p = rng.randrange(bits);
            let mut q = rng.randrange(bits);
            while q == p {
                q = rng.randrange(bits);
            }
            let mut bad = orig.clone();
            flip(&mut bad, p);
            flip(&mut bad, q);
            record(2, &bad, &mut t, &mut false_cases, format!("bits {p},{q}"));
        }
        for _ in 0..double {
            let span: u64 = chunks.iter().map(|&(_, l)| (l as u64 + 8) * 8).sum();
            let mut r = rng.randrange(span);
            let mut ci = 0;
            while r >= (chunks[ci].1 as u64 + 8) * 8 {
                r -= (chunks[ci].1 as u64 + 8) * 8;
                ci += 1;
            }
            let (co, cl) = chunks[ci];
            let width = (cl as u64 + 8) * 8;
            let p = r;
            let mut q = rng.randrange(width);
            while q == p {
                q = rng.randrange(width);
            }
            let base = (co as u64 + 4) * 8;
            let mut bad = orig.clone();
            flip(&mut bad, base + p);
            flip(&mut bad, base + q);
            record(3, &bad, &mut t, &mut false_cases, format!("chunk@{co} bits {},{}", base + p, base + q));
        }
        for &(co, cl) in &chunks {
            for (cat, field) in [(4usize, co), (5, co + 4), (6, co + 8 + cl)] {
                for b in 0..32u64 {
                    let mut bad = orig.clone();
                    let p = field as u64 * 8 + b;
                    flip(&mut bad, p);
                    record(cat, &bad, &mut t, &mut false_cases, format!("chunk@{co} bit {p}"));
                }
            }
        }
        let line: Vec<String> =
            t.iter().zip(names).filter(|(x, _)| x.n > 0).map(|(x, n)| format!("{n}: {}/{} exact, {} false", x.exact, x.n, x.false_repair)).collect();
        println!("[{}/{}] {name}: {}", fi + 1, files.len(), line.join(" | "));
        println!("progress {}/{}", fi + 1, files.len());
        for (a, b) in total.iter_mut().zip(&t) {
            a.merge(b);
        }
    }
    println!("\n{:20} {:>7} {:>7} {:>10} {:>14} {:>17}", "category", "trials", "exact", "untouched", "false repairs", "wrongly 'valid'");
    let mut all = Tally::default();
    for (x, n) in total.iter().zip(names) {
        println!("{n:20} {:>7} {:>7} {:>10} {:>14} {:>17}", x.n, x.exact, x.untouched, x.false_repair, x.valid_claims_wrong);
        all.merge(x);
    }
    println!("{:20} {:>7} {:>7} {:>10} {:>14} {:>17}", "all", all.n, all.exact, all.untouched, all.false_repair, all.valid_claims_wrong);
    println!("clean files changed: {}", total[0].n - total[0].exact);
    println!("time: {:.1}s", t0.elapsed().as_secs_f64());
    for c in &false_cases {
        println!("  FALSE REPAIR {c}");
    }
    let ok = total[0].exact == total[0].n && all.false_repair == 0 && all.valid_claims_wrong == 0;
    Ok(if ok { ExitCode::SUCCESS } else { ExitCode::from(1) })
}

fn flippable_bytes(data: &[u8]) -> Result<Vec<usize>, String> {
    let hdr = jpeg::scan::parse_headers(data).map_err(|e| e.to_string())?;
    let start = hdr.scan_start;
    let end = data.windows(2).rposition(|w| w == [0xFF, 0xD9]).ok_or("no EOI")?;
    let mut ok = vec![false; data.len()];
    for x in &mut ok[start..end] {
        *x = true;
    }
    for i in start..end.saturating_sub(1) {
        if data[i] == 0xFF && (0xD0..=0xD7).contains(&data[i + 1]) {
            ok[i] = false;
            ok[i + 1] = false;
        }
    }
    Ok((0..data.len()).filter(|&i| ok[i]).collect())
}

fn cmd_trials(args: &[String]) -> Result<ExitCode, String> {
    let o = parse(args, &["--single", "--double", "--clean", "--seed", "--only"])?;
    let [testset, out] = o.pos.as_slice() else { return Err("expected TESTSET_DIR OUT_JSONL".into()) };
    let single = o.num(&["--single"], 50)?;
    let double = o.num(&["--double"], 20)?;
    let clean = o.num(&["--clean"], 0)?;
    let seed = o.num(&["--seed"], 1)?;
    let verbose = o.has(&["-v", "--verbose"]);
    let dir = PathBuf::from(testset);
    let man_text = std::fs::read_to_string(dir.join("manifest.json")).map_err(|e| format!("manifest: {e}"))?;
    let man = parse_json(&man_text)?;
    let mut items: Vec<(String, String)> = man
        .as_arr()
        .ok_or("manifest is not a list")?
        .iter()
        .map(|m| {
            (
                m.get("name").and_then(|v| v.as_str()).unwrap_or_default().to_string(),
                m.get("file").and_then(|v| v.as_str()).unwrap_or_default().to_string(),
            )
        })
        .collect();
    for (_, filename) in &items {
        distinct_paths(&dir.join(filename), Path::new(out))?;
    }
    distinct_paths(&dir.join("manifest.json"), Path::new(out))?;
    if let Some(only) = o.val(&["--only"]) {
        items.retain(|(n, _)| n.contains(only));
    }
    if items.is_empty() {
        return Err("no images".into());
    }
    let n = items.len() as u64;
    let mut jobs: Vec<(usize, usize)> = Vec::new();
    for i in 0..single {
        jobs.push(((i % n) as usize, 1));
    }
    for i in 0..double {
        jobs.push((((i * 5 + 3) % n) as usize, 2));
    }
    for i in 0..clean {
        jobs.push(((i % n) as usize, 0));
    }
    let mut rng = pyrandom::PyRandom::new(seed);
    let mut cache: std::collections::HashMap<usize, (Vec<u8>, Vec<usize>)> = Default::default();
    use std::io::Write;
    let mut results = None;
    let total = jobs.len();
    for (ji, &(mi, nf)) in jobs.iter().enumerate() {
        if let std::collections::hash_map::Entry::Vacant(e) = cache.entry(mi) {
            let d = std::fs::read(dir.join(&items[mi].1)).map_err(|e| format!("{}: {e}", items[mi].1))?;
            let fb = flippable_bytes(&d)?;
            e.insert((d, fb));
        }
        let (orig, fb) = &cache[&mi];
        let mut flips: Vec<(usize, u64)> = Vec::new();
        while flips.len() < nf {
            let rb = fb[rng.randrange(fb.len() as u64) as usize];
            let f = (rb, rng.randrange(8));
            if !flips.contains(&f) {
                flips.push(f);
            }
        }
        flips.sort();
        let mut bad = orig.clone();
        for &(rb, bit) in &flips {
            bad[rb] ^= 0x80 >> bit;
        }
        let t0 = Instant::now();
        let mut r = jpeg::Repairer::new(bad, verbose).map_err(|e| e.to_string())?;
        let received = r.data.clone();
        let damaged_valid = r.d.valid;
        let (fixed, info) = r.repair(4);
        let secs = t0.elapsed().as_secs_f64();
        let exact = fixed == *orig;
        let flips_s: Vec<String> = flips.iter().map(|(a, b)| format!("[{a},{b}]")).collect();
        let line = format!(
            "{{\"idx\":{ji},\"image\":{},\"nflips\":{nf},\"flips\":[{}],\"damaged_strict_valid\":{damaged_valid},\"exact\":{exact},\"changed\":{},\"repaired_strict_valid\":{},\"tries\":{},\"seconds\":{secs:.4},\"out_sha256\":\"{}\"}}\n",
            json_str(&items[mi].0),
            flips_s.join(","),
            fixed != *received,
            info.valid,
            info.tries,
            hex(&sha256(&fixed))
        );
        let writer = match &mut results {
            Some(file) => file,
            None => results.insert(std::fs::File::create(out).map_err(|e| format!("{out}: {e}"))?),
        };
        writer.write_all(line.as_bytes()).map_err(|e| format!("{out}: {e}"))?;
        println!(
            "[{ji:3}/{total}] {:28} flips={nf} exact={exact} strict {damaged_valid}->{} tries={} t={secs:.2}s",
            items[mi].0, info.valid, info.tries
        );
        println!("progress {}/{}", ji + 1, total);
    }
    Ok(ExitCode::SUCCESS)
}
