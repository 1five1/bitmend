use std::io::{BufRead, IsTerminal, Write};
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

const PATIENCE: Duration = Duration::from_secs(300);

pub(crate) fn at_terminal() -> bool {
    std::io::stdin().is_terminal() && std::io::stderr().is_terminal()
}

fn line(text: &str) -> Option<String> {
    let text = text.split(['\n', '\r']).next().unwrap_or_default();
    (!text.is_empty()).then(|| text.to_string())
}

pub(crate) fn piped() -> Option<String> {
    let mut text = String::new();
    std::io::stdin().lock().read_line(&mut text).ok()?;
    line(&text)
}

fn question(file: &str, count: usize, wrong: bool) -> String {
    let more = if count > 1 {
        format!(" and {} more", count - 1)
    } else {
        String::new()
    };
    let again = if wrong { "That did not open it. " } else { "" };
    format!("{again}Password for {file}{more}")
}

fn here(question: &str) -> Option<String> {
    eprint!("{question} (what you type stays hidden): ");
    let _ = std::io::stderr().flush();
    if cfg!(windows) {
        let script = "$s = Read-Host -AsSecureString; [Runtime.InteropServices.Marshal]::PtrToStringBSTR([Runtime.InteropServices.Marshal]::SecureStringToBSTR($s))";
        let out = Command::new("powershell")
            .args(["-NoProfile", "-Command", "[Console]::OutputEncoding = [Text.Encoding]::UTF8;", script])
            .stderr(Stdio::inherit())
            .output()
            .ok()?;
        return line(&String::from_utf8(out.stdout).ok()?);
    }
    let echo = |on: &str| Command::new("stty").arg(on).status().is_ok_and(|s| s.success());
    if !echo("-echo") {
        eprintln!();
        return None;
    }
    let text = piped();
    echo("echo");
    eprintln!();
    text
}

fn ran(mut c: Command) -> Option<Option<String>> {
    let out = c.stdin(Stdio::null()).stderr(Stdio::null()).output().ok()?;
    if !out.status.success() {
        return Some(None);
    }
    Some(String::from_utf8(out.stdout).ok().and_then(|t| line(&t)))
}

fn pinentry(question: &str) -> Option<Option<String>> {
    let mut child = Command::new("pinentry")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .ok()?;
    let safe = question.replace('%', "%25").replace('\n', "%0A").replace('\r', "%0D");
    let asked = format!("SETTITLE Bitmend\nSETDESC {safe}\nSETPROMPT Password:\nGETPIN\nBYE\n");
    child.stdin.take()?.write_all(asked.as_bytes()).ok()?;
    let out = child.wait_with_output().ok()?;
    let text = String::from_utf8(out.stdout).ok()?;
    if let Some(found) = text.lines().find_map(|l| l.strip_prefix("D ")) {
        let mut bytes = Vec::new();
        let mut rest = found.bytes();
        while let Some(b) = rest.next() {
            if b == b'%' {
                let pair = [rest.next()?, rest.next()?];
                bytes.push(u8::from_str_radix(std::str::from_utf8(&pair).ok()?, 16).ok()?);
            } else {
                bytes.push(b);
            }
        }
        return Some(String::from_utf8(bytes).ok());
    }
    text.lines().any(|l| l.starts_with("ERR") && l.to_lowercase().contains("cancel")).then_some(None)
}

fn window(question: &str) -> Option<Option<String>> {
    if cfg!(windows) {
        let mut c = Command::new("powershell");
        c.env("BITMEND_QUESTION", question).args([
            "-NoProfile",
            "-Command",
            "[Console]::OutputEncoding = [Text.Encoding]::UTF8; $c = Get-Credential -UserName 'ZIP' -Message $env:BITMEND_QUESTION; if (!$c) { exit 1 }; $c.GetNetworkCredential().Password",
        ]);
        return ran(c);
    }
    if cfg!(target_os = "macos") {
        let mut c = Command::new("osascript");
        c.args([
            "-e",
            "on run argv",
            "-e",
            "text returned of (display dialog (item 1 of argv) default answer \"\" with title \"Bitmend\" with hidden answer)",
            "-e",
            "end run",
            question,
        ]);
        return ran(c);
    }
    if std::env::var_os("DISPLAY").is_none() && std::env::var_os("WAYLAND_DISPLAY").is_none() {
        return None;
    }
    let mut kde = Command::new("kdialog");
    kde.args(["--title", "Bitmend", "--password", question]);
    let mut gnome = Command::new("zenity");
    gnome.args(["--entry", "--hide-text", "--title", "Bitmend", "--text", question]);
    ran(kde).or_else(|| ran(gnome)).or_else(|| pinentry(question))
}

struct Note(PathBuf);

impl Drop for Note {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn note(question: &str) -> Option<String> {
    use std::hash::{BuildHasher, Hasher};
    let odd = std::collections::hash_map::RandomState::new().build_hasher().finish();
    let folder = std::env::temp_dir().join(format!("bitmend-{odd:016x}"));
    let mut maker = std::fs::DirBuilder::new();
    #[cfg(unix)]
    std::os::unix::fs::DirBuilderExt::mode(&mut maker, 0o700);
    maker.create(&folder).ok()?;
    let folder = Note(folder);
    let file = folder.0.join("password.txt");
    std::fs::write(&file, "").ok()?;
    eprintln!(
        "{question}: write it in this file and save it. It is deleted as soon as it is read, or after 5 minutes.\n    {}",
        file.display()
    );
    let start = Instant::now();
    let mut before = String::new();
    while start.elapsed() < PATIENCE {
        std::thread::sleep(Duration::from_millis(400));
        let now = std::fs::read_to_string(&file).unwrap_or_default();
        if !now.is_empty() && now == before {
            let _ = std::fs::write(&file, " ".repeat(now.len()));
            return line(now.trim_start_matches('\u{feff}'));
        }
        before = now;
    }
    eprintln!("nothing was written, so the file was deleted");
    None
}

pub(crate) fn password(file: &str, count: usize, wrong: bool) -> Option<String> {
    let question = question(file, count, wrong);
    if at_terminal() {
        return here(&question);
    }
    match window(&question) {
        Some(answer) => answer,
        None => note(&question),
    }
}
