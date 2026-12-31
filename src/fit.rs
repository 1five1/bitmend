use crate::detail::{percent, Detail};
use crate::mend::{Mended, Verdict};

const DEAF: &str = "nothing wrong was found; this kind has no checksums, so a wrong bit inside the sound or picture cannot be seen";
const FLIPPED: &str = "one flipped bit was put back, and every part fits together again";

pub(crate) fn near(d: &[u8], at: usize, word: &[u8]) -> bool {
    d.get(at..at + word.len()).is_some_and(|w| w.iter().zip(word).map(|(a, b)| (a ^ b).count_ones()).sum::<u32>() <= 2)
}

pub(crate) fn healthy(kind: &'static str) -> Mended {
    Mended::plain(kind, Verdict::Healthy, DEAF)
}

pub(crate) fn broken(kind: &'static str, why: &str) -> Mended {
    let mut m = Mended::plain(kind, Verdict::Broken, "no safe repair was found");
    m.detail.why = why.into();
    m
}

pub(crate) fn flipped(kind: &'static str, output: Vec<u8>) -> Mended {
    Mended { output: Some(output), ..Mended::plain(kind, Verdict::Likely, FLIPPED) }
}

pub(crate) fn saved(kind: &'static str, output: Vec<u8>, note: &str, detail: Detail) -> Mended {
    Mended { output: Some(output), detail, ..Mended::plain(kind, Verdict::Rebuilt, note) }
}

pub(crate) fn inside(bytes: usize) -> String {
    if bytes < 1_000_000 { format!("the first {} KB inside", bytes.div_ceil(1000)) } else { format!("the first {:.1} MB inside", bytes as f64 / 1e6) }
}

pub(crate) fn share(kept: usize, whole: usize) -> f64 {
    (kept as f64 / whole.max(1) as f64).min(1.)
}

pub(crate) fn only(d: &[u8], places: impl Iterator<Item = usize>, fits: impl Fn(&[u8]) -> bool) -> Option<Vec<u8>> {
    let mut trial = d.to_vec();
    let mut found = None;
    for at in places.filter(|&p| p < d.len()) {
        for bit in 0..8 {
            trial[at] ^= 1 << bit;
            if fits(&trial) && found.replace((at, 1u8 << bit)).is_some_and(|f| f != (at, 1 << bit)) {
                return None;
            }
            trial[at] ^= 1 << bit;
        }
    }
    let (at, mask) = found?;
    trial[at] ^= mask;
    Some(trial)
}

pub(crate) fn part(kept: usize, whole: usize, what: &str) -> Detail {
    let p = share(kept, whole);
    Detail {
        percent: Some(p),
        fixed: vec![format!("the first {} of the {what}", percent(p))],
        lost: vec![(format!("the last {} of the {what}", percent(1. - p)), "the file stops too early".into())],
        sort: "partly",
        ..Detail::default()
    }
}
