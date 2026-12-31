mod page;
mod record;
mod scan;
use crate::mend::{Mended, Verdict::*};
use scan::Scan;

const SIG: &[u8] = b"SQLite format 3\0";
type Edit = (usize, usize, usize);

fn word(d: &[u8], p: usize) -> Option<usize> {
    Some(u16::from_be_bytes(d.get(p..p.checked_add(2)?)?.try_into().ok()?) as usize)
}
fn long(d: &[u8], p: usize) -> Option<usize> {
    Some(u32::from_be_bytes(d.get(p..p.checked_add(4)?)?.try_into().ok()?) as usize)
}
pub(crate) fn detect(d: &[u8]) -> bool {
    d.starts_with(SIG)
}
fn page_size(d: &[u8]) -> Option<usize> {
    let n = word(d, 16)?;
    match n {
        1 => Some(65536),
        512..=32768 if n.is_power_of_two() => Some(n),
        _ => None,
    }
}
pub(crate) fn examine(d: &[u8]) -> Mended {
    let wal = matches!(d.get(18..20), Some([2, _] | [_, 2]));
    let report = |verdict, output, mut note: String| {
        if wal {
            note.push_str(", WAL mode may require the matching -wal file")
        }
        Mended { detail: Default::default(),
            kind: "sqlite",
            verdict,
            output,
            note,
        }
    };
    if d.len() < 100 || d.len() > 512 << 20 || !detect(d) {
        return report(
            CannotRead,
            None,
            "no readable SQLite header, possibly encrypted".into(),
        );
    }
    let original = page_size(d);
    let scan = original.and_then(|s| Scan::run(d, s));
    let mut edits = Vec::new();
    let mut message =
        "database size or page size is inconsistent, sqlite_schema is not fully readable"
            .to_string();
    if let Some(scan) = scan {
        if scan.errors == 0 {
            return report(
                Healthy,
                None,
                if scan.checks > 0 {
                    "all page checksums and page links pass"
                } else {
                    "database structure passes, ordinary SQLite data has no checksum"
                }
                .into(),
            );
        }
        if !matches!(d[20], 0 | 8) {
            return report(CannotRead, None, "unrecognized reserved page data".into());
        }
        message = scan.note();
        edits = scan.edits;
    }
    if let Some(size) = original.filter(|&s| d.len() >= s && d.len() % s != 0) {
        if let Some(prefix) = Scan::run(&d[..d.len() / size * size], size) {
            message = format!("truncated page, {}", prefix.note())
        }
    }
    if d.len() % 512 != 0 {
        return report(Broken, None, message);
    }
    if !matches!(d[18], 1 | 2) || !matches!(d[19], 1 | 2) {
        return report(
            CannotRead,
            None,
            "unsupported SQLite read or write version".into(),
        );
    }
    if original.is_none()
        || long(d, 28).is_some_and(|n| {
            n != 0 && n <= d.len() / 512 && d.len() % n == 0 && Some(d.len() / n) != original
        })
    {
        for s in (9..=16).map(|i| 1usize << i) {
            if Some(s) != original && d.len() % s == 0 && long(d, 28) == Some(d.len() / s) {
                edits.push((16, 2, if s == 65536 { 1 } else { s }))
            }
        }
    }
    edits.sort_unstable();
    edits.dedup();
    if edits.len().saturating_mul(d.len()) > 512 << 20 || edits.is_empty() {
        return report(Broken, None, message);
    }
    let mut trial = d.to_vec();
    let mut answer = None;
    for &(at, n, value) in &edits {
        let bytes = (value as u32).to_be_bytes();
        trial[at..at + n].copy_from_slice(&bytes[4 - n..]);
        if let Some(s) = page_size(&trial)
            .and_then(|size| Scan::run(&trial, size))
            .filter(|s| s.errors == 0)
        {
            let proven = s.checks > 0 && s.checks_failed == 0;
            if d[20] != 0 && !proven {
                continue;
            }
            if answer.replace((at, n, value, proven)).is_some() {
                return report(Broken, None, message);
            }
        }
        trial[at..at + n].copy_from_slice(&d[at..at + n]);
    }
    let Some((at, n, value, proven)) = answer else {
        return report(Broken, None, message);
    };
    trial[at..at + n].copy_from_slice(&(value as u32).to_be_bytes()[4 - n..]);
    report(
        if proven { Proven } else { Likely },
        Some(trial),
        if proven {
            format!("field at offset {at} restored, all page checksums pass")
        } else {
            format!("field at offset {at} restored, page links and record structures pass, row values cannot be checked")
        },
    )
}
