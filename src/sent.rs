use crate::detail::Detail;
use crate::mend::{mend_named, Mended, Verdict};
use crate::sums::in_haste;

const NOTE: &str = "it was sent as if it were text, which changed bytes all over it; all of them are back";

fn doubled(d: &[u8]) -> bool {
    let (mut ends, mut last) = (0, 0);
    for &b in d {
        if b == 10 {
            if last != 13 {
                return false;
            }
            ends += 1;
        }
        last = b;
    }
    ends >= 4
}

fn undone(d: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(d.len());
    for (i, &b) in d.iter().enumerate() {
        if b != 13 || d.get(i + 1) != Some(&10) {
            out.push(b);
        }
    }
    out
}

fn healthy(d: &[u8], ending: &str) -> bool {
    in_haste(|| mend_named(d, ending)).verdict == Verdict::Healthy
}

fn restored(d: &[u8], ending: &str) -> Option<Vec<u8>> {
    if healthy(d, ending) {
        return Some(d.to_vec());
    }
    let spots: Vec<usize> = (0..d.len()).filter(|&i| d[i] == 10 && (i == 0 || d[i - 1] != 13)).collect();
    if spots.len() > 4096 || spots.len() * d.len() > 300_000_000 {
        return None;
    }
    let mut found = None;
    let mut trial = Vec::with_capacity(d.len() + 1);
    for at in spots {
        trial.clear();
        trial.extend(&d[..at]);
        trial.push(13);
        trial.extend(&d[at..]);
        if healthy(&trial, ending) && found.replace(trial.clone()).is_some() {
            return None;
        }
    }
    found
}

fn make(kind: &'static str, sure: bool, out: Vec<u8>) -> Mended {
    let detail = Detail { fixed: vec![NOTE.into()], ..Detail::default() };
    Mended { kind, verdict: if sure { Verdict::Proven } else { Verdict::Likely }, output: Some(out), note: NOTE.into(), detail }
}

pub(crate) fn before(d: &[u8], ending: &str, sure: impl Fn(&str) -> bool) -> Option<Mended> {
    if d.len() < 64 || !doubled(d) || healthy(d, ending) {
        return None;
    }
    let out = restored(&undone(d), ending)?;
    let kind = in_haste(|| mend_named(&out, ending)).kind;
    Some(make(kind, sure(kind), out))
}

pub(crate) fn after(d: &[u8], ending: &str, kind: &'static str) -> Option<Mended> {
    if d.len() < 64 || d.windows(2).any(|w| w == b"\r\n") {
        return None;
    }
    restored(d, ending).map(|out| make(kind, true, out))
}
