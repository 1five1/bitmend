use super::{Budget, Parts};

fn number(d: &[u8]) -> Option<usize> {
    let s = std::str::from_utf8(d).ok()?.trim_matches([' ', '\0']);
    if s.is_empty() || !s.bytes().all(|x| matches!(x, b'0'..=b'7')) {
        return None;
    }
    usize::from_str_radix(s, 8).ok()
}

fn sum(h: &[u8]) -> usize {
    h[..148]
        .iter()
        .chain(&h[156..])
        .map(|&x| x as usize)
        .sum::<usize>()
        + 256
}
fn checked(h: &[u8]) -> bool {
    number(&h[148..156]) == Some(sum(h))
}
pub(super) fn detect(d: &[u8]) -> bool {
    d.get(..512).is_some_and(|h| {
        super::close(&h[257..], b"ustar")
            || (checked(h) && number(&h[124..136]).is_some())
            || (d.len() >= 1024 && d.len() % 512 == 0 && d.iter().all(|&x| x == 0))
    })
}

fn legal(h: &[u8]) -> bool {
    if h[0] == 0 || !matches!(h[156], 0 | b'0'..=b'7' | b'L' | b'K' | b'x' | b'g') {
        return false;
    }
    if !matches!(&h[257..265], b"ustar\000" | b"ustar  \0") {
        return false;
    }
    for field in [
        &h[..100],
        &h[157..257],
        &h[265..297],
        &h[297..329],
        &h[345..500],
    ] {
        if let Some(p) = field.iter().position(|&x| x == 0) {
            if field[p..].iter().any(|&x| x != 0) {
                return false;
            }
        }
    }
    for field in [
        &h[100..108],
        &h[108..116],
        &h[116..124],
        &h[124..136],
        &h[136..148],
        &h[148..156],
        &h[329..337],
        &h[337..345],
    ] {
        if field.iter().all(|&x| x == 0) && field.len() == 8 {
            continue;
        }
        if !matches!(field.last(), Some(0 | b' ')) || number(field).is_none() {
            return false;
        }
    }
    h[500..].iter().all(|&x| x == 0)
}

fn span(h: &[u8]) -> Option<usize> {
    let n = number(&h[124..136])?;
    (n <= super::LIMIT).then(|| 512 + n.next_multiple_of(512))
}
fn candidate(d: &[u8], budget: &mut Budget) -> Option<(usize, u8)> {
    let mut h = [0; 512];
    h.copy_from_slice(d.get(..512)?);
    let mut answer = None;
    let delta = number(&h[148..156])
        .and_then(|v| i32::try_from(v).ok())
        .map(|n| n - sum(&h) as i32);
    for i in 0..512 {
        let old = h[i];
        let checksum = (148..156).contains(&i);
        let range = if checksum {
            0..=255
        } else if let Some(v) = delta
            .and_then(|x| x.checked_add(old as i32))
            .and_then(|x| u8::try_from(x).ok())
        {
            v..=v
        } else {
            continue;
        };
        for v in range {
            budget.spend(512)?;
            h[i] = v;
            if v == old || !legal(&h) || !checked(&h) {
                continue;
            }
            let Some(next) = span(&h).and_then(|n| d.get(n..n + 512)) else {
                continue;
            };
            if (checked(next) || next == [0; 512]) && answer.replace((i, v)).is_some() {
                return None;
            }
        }
        h[i] = old;
    }
    answer
}

pub(super) fn repair(mut d: &mut [u8], budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    parts.unconfirmed = true;
    parts.foreign = true;
    let mut edited = false;
    let mut suggestion = None;
    let total = d.len();
    loop {
        let h = d.get(..512)?;
        if h == [0; 512] {
            if edited && (d.len() < 1024 || d.iter().any(|&x| x != 0)) {
                return None;
            }
            parts.suggestion = suggestion;
            parts.foreign = false;
            return Some(());
        }
        if !checked(h) {
            let signed = h[..148]
                .iter()
                .chain(&h[156..])
                .map(|&b| b as i8 as i32)
                .sum::<i32>()
                + 256;
            if edited || number(&h[148..156]) == Some(signed as usize) || d.len() % 512 != 0 {
                return None;
            }
            let (p, v) = candidate(d, budget)?;
            suggestion = Some((total - d.len() + p, v));
            d[p] = v;
            edited = true;
        }
        let h = &d[..512];
        if !matches!(h[156], 0 | b'0'..=b'7' | b'L' | b'K' | b'x' | b'g') {
            return None;
        }
        let n = span(h)?;
        if matches!(h[156], b'x' | b'g') {
            let data = d.get(512..512 + number(&h[124..136])?)?;
            if data.windows(7).any(|w| w == b"sparse.") || data.windows(6).any(|w| w == b" size=") {
                return None;
            }
        }
        d = d.get_mut(n..)?;
    }
}
