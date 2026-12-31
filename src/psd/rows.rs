#[derive(Clone, Default)]
pub struct Rows {
    pub spots: Vec<(usize, usize)>,
    pub bad: Vec<usize>,
    pub fixes: Vec<(usize, u8)>,
    pub plain: bool,
}

impl Rows {
    pub fn plain(at: usize, n: usize, row: usize) -> Self {
        Rows { spots: (0..n).map(|k| (at + k * row, row)).collect(), plain: true, ..Rows::default() }
    }
}

pub fn unpack(d: &[u8], width: usize, mut out: Option<&mut Vec<u8>>) -> Option<usize> {
    let (mut at, mut made) = (0, 0);
    while made < width {
        let n = *d.get(at)? as usize;
        at += 1;
        match n {
            0..=127 => {
                let s = d.get(at..at + n + 1)?;
                if let Some(o) = &mut out {
                    o.extend_from_slice(s);
                }
                at += n + 1;
                made += n + 1;
            }
            128 => (),
            _ => {
                let b = *d.get(at)?;
                if let Some(o) = &mut out {
                    o.resize(o.len() + 257 - n, b);
                }
                at += 1;
                made += 257 - n;
            }
        }
    }
    (made == width).then_some(at)
}

fn good(d: &[u8], a: usize, n: usize, width: usize) -> bool {
    d.get(a..a + n).is_some_and(|s| unpack(s, width, None).is_some_and(|used| used == n || used + 1 == n && matches!(s[used], 0 | 128)))
}

pub fn pack(row: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut at = 0;
    while at < row.len() {
        let same = row[at..].iter().take(128).take_while(|&&b| b == row[at]).count();
        if same > 2 || same == row.len() - at && same > 1 {
            out.extend_from_slice(&[(257 - same) as u8, row[at]]);
            at += same;
            continue;
        }
        let rest = &row[at..];
        let n = (0..rest.len().min(128)).find(|&k| k > 0 && k + 2 < rest.len() && rest[k] == rest[k + 1] && rest[k] == rest[k + 2]).unwrap_or(rest.len().min(128));
        out.push(n as u8 - 1);
        out.extend_from_slice(&rest[..n]);
        at += n;
    }
    out
}

fn count(d: &[u8], at: usize, big: bool) -> usize {
    if big { u32::from_be_bytes([d[at], d[at + 1], d[at + 2], d[at + 3]]) as usize } else { u16::from_be_bytes([d[at], d[at + 1]]) as usize }
}

pub fn sound(d: &[u8], at: usize, n: usize, width: usize, big: bool) -> bool {
    let wide = if big { 4 } else { 2 };
    if n.checked_mul(wide).is_none_or(|t| at + t >= d.len()) {
        return false;
    }
    let mut pos = at + n * wide;
    let tries = n.min(24);
    let mut right = 0;
    for k in 0..tries {
        let c = count(d, at + k * wide, big);
        right += usize::from(good(d, pos, c, width));
        pos += c;
    }
    right * 4 >= tries * 3
}

pub fn rows(d: &[u8], at: usize, end: usize, n: usize, width: usize, big: bool) -> Option<Rows> {
    let wide = if big { 4 } else { 2 };
    let from = at.checked_add(n.checked_mul(wide)?)?;
    if from > end {
        return None;
    }
    let mut r = Rows::default();
    let mut pos = from;
    for k in 0..n {
        let place = at + k * wide;
        let c = count(d, place, big);
        if pos <= end && c <= end - pos && good(d, pos, c, width) {
            r.spots.push((pos, c));
            pos += c;
            continue;
        }
        let rest = &d[pos.min(end)..end];
        if let Some(true_count) = unpack(rest, width, None).filter(|t| (t ^ c).is_power_of_two()) {
            let next = pos + true_count;
            let follows = k + 1 == n || good(d, next, count(d, place + wide, big), width);
            if follows {
                let bit = (true_count ^ c).trailing_zeros() as usize;
                let p = place + wide - 1 - bit / 8;
                r.fixes.push((p, d[p] ^ 1 << (bit % 8)));
                r.spots.push((pos, true_count));
                pos = next;
                continue;
            }
        }
        if c <= rest.len() && c < 1 << 16 {
            let mut line = rest[..c].to_vec();
            let mut hits = Vec::new();
            let mut p = 0;
            while p < c {
                let was = line[p];
                for bit in 0..8 {
                    line[p] = was ^ 1 << bit;
                    if unpack(&line, width, None) == Some(c) {
                        hits.push((pos + p, line[p]));
                    }
                }
                line[p] = was;
                p += match was { 0..=127 => was as usize + 2, 128 => 1, _ => 2 };
            }
            if let [hit] = hits[..] {
                r.fixes.push(hit);
                r.spots.push((pos, c));
                pos += c;
                continue;
            }
        }
        r.bad.push(k);
        r.spots.push((pos.min(end), c.min(end - pos.min(end))));
        pos = (pos + c).min(end);
    }
    Some(r)
}

pub fn begun(d: &[u8], image: usize, n: usize, width: usize, big: bool) -> Option<Rows> {
    let at = image + 2;
    match u16::from_be_bytes([d[image], d[image + 1]]) {
        0 => Some(Rows::plain(at, ((d.len() - at) / width.max(1)).min(n), width)),
        1 => rows(d, at, d.len(), n, width, big),
        _ => None,
    }
}
