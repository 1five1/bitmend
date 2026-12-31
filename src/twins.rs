use std::collections::HashMap;

use crate::{deep, jpeg, png, Format};

const KEY: usize = 24;
const STRIDE: usize = 8;
const JOIN: usize = 6;
const MOST_SPOTS: usize = 4096;
const MOST_LOOKS: usize = 6000;
const TOO_CLOSE: f64 = 6.;

struct Spot {
    a: std::ops::Range<usize>,
    b: std::ops::Range<usize>,
}

pub(crate) struct Joined {
    pub data: Vec<u8>,
    pub spots: usize,
    pub alike: usize,
}

#[derive(Clone, Copy, PartialEq)]
struct Look {
    valid: bool,
    reached: f64,
    rough: f64,
}

impl Look {
    fn beats(self, other: Look) -> bool {
        if self.valid != other.valid {
            return self.valid;
        }
        if (self.reached - other.reached).abs() > 1e-9 {
            return self.reached > other.reached;
        }
        self.rough < other.rough - 1e-6
    }
}

fn differences(a: &[u8], b: &[u8]) -> Option<Vec<Spot>> {
    let mut spots: Vec<Spot> = Vec::new();
    let mut add = |x: std::ops::Range<usize>, y: std::ops::Range<usize>| {
        if x.is_empty() && y.is_empty() {
            return;
        }
        if let Some(last) = spots.last_mut() {
            if x.start - last.a.end < JOIN && y.start - last.b.end < JOIN {
                last.a.end = x.end;
                last.b.end = y.end;
                return;
            }
        }
        spots.push(Spot { a: x, b: y });
    };
    let level = |i: usize, j: usize| a[i..].iter().zip(&b[j..]).take_while(|(x, y)| x == y).count();
    let mut places: HashMap<&[u8], usize> = HashMap::new();
    let mut at = 0;
    while at + KEY <= b.len() {
        places.entry(&b[at..at + KEY]).and_modify(|p| *p = usize::MAX).or_insert(at);
        at += STRIDE;
    }
    let (mut i, mut j) = (0, 0);
    loop {
        let same = level(i, j);
        i += same;
        j += same;
        if i >= a.len() || j >= b.len() {
            add(i..a.len(), j..b.len());
            break;
        }
        let near = (1..=64).find(|&n| {
            let (x, y) = (i + n, j + n);
            x + 16 <= a.len() && y + 16 <= b.len() && a[x..x + 16] == b[y..y + 16]
        });
        if let Some(n) = near {
            let mut k = 0;
            while k < n {
                if a[i + k] != b[j + k] {
                    let mut e = k + 1;
                    while e < n && a[i + e] != b[j + e] {
                        e += 1;
                    }
                    add(i + k..i + e, j + k..j + e);
                    k = e;
                } else {
                    k += 1;
                }
            }
            i += n;
            j += n;
            continue;
        }
        let mut found = None;
        let mut x = i;
        while x + KEY <= a.len() {
            if let Some(&y) = places.get(&a[x..x + KEY]) {
                if y != usize::MAX && y >= j {
                    let mut back = 0;
                    while x - back > i && y - back > j && a[x - back - 1] == b[y - back - 1] {
                        back += 1;
                    }
                    found = Some((x - back, y - back));
                    break;
                }
            }
            x += 1;
        }
        let Some((x, y)) = found else {
            add(i..a.len(), j..b.len());
            break;
        };
        add(i..x, j..y);
        i = x;
        j = y;
    }
    (spots.len() <= MOST_SPOTS).then_some(spots)
}

fn blank(part: &[u8]) -> bool {
    part.len() >= 16 && part.iter().all(|&x| x == part[0])
}

fn build(a: &[u8], b: &[u8], spots: &[Spot], second: &[bool]) -> Vec<u8> {
    let mut out = Vec::with_capacity(a.len().max(b.len()));
    let mut at = 0;
    for (s, &take) in spots.iter().zip(second) {
        out.extend_from_slice(&a[at..s.a.start]);
        out.extend_from_slice(if take { &b[s.b.clone()] } else { &a[s.a.clone()] });
        at = s.a.end;
    }
    out.extend_from_slice(&a[at..]);
    out
}

fn look(format: Format, data: &[u8]) -> Look {
    match format {
        Format::Png => {
            let (valid, reached) = png::byte_repair::reached(data);
            Look {
                valid,
                reached: reached as f64 / data.len().max(1) as f64,
                rough: 0.,
            }
        }
        Format::Jpeg => jpeg::inspect(data).map_or(
            Look {
                valid: false,
                reached: -1.,
                rough: 0.,
            },
            |(valid, reached, rough)| Look { valid, reached, rough },
        ),
    }
}

fn settle_checksums(a: &[u8], b: &[u8], spots: &[Spot], second: &mut [bool]) {
    if spots.iter().any(|s| s.a != s.b) {
        return;
    }
    let mut now = build(a, b, spots, second);
    let mut at = 8;
    while let Some(head) = now.get(at..at + 8) {
        let len = u32::from_be_bytes([head[0], head[1], head[2], head[3]]) as usize;
        let Some(end) = at.checked_add(len + 12).filter(|&e| e <= now.len()) else {
            return;
        };
        let miss = |d: &[u8]| png::crc32(&d[at + 4..end - 4]) ^ u32::from_be_bytes(d[end - 4..end].try_into().unwrap());
        let start = miss(&now);
        if start != 0 {
            let inside: Vec<usize> = (0..spots.len())
                .filter(|&i| spots[i].a.start >= at + 4 && spots[i].a.end <= end)
                .collect();
            let mut rows: Vec<(u32, Vec<usize>)> = Vec::new();
            let mut goal: (u32, Vec<usize>) = (start, Vec::new());
            let mut free = false;
            for &i in &inside {
                let mut d = now.clone();
                let r = spots[i].a.clone();
                d[r.clone()].copy_from_slice(if second[i] { &a[r] } else { &b[r] });
                let mut row = (miss(&d) ^ start, vec![i]);
                for (value, parts) in &rows {
                    if row.0 ^ value < row.0 {
                        row.0 ^= value;
                        row.1.extend(parts);
                    }
                }
                if row.0 == 0 {
                    free = true;
                } else {
                    rows.push(row);
                    rows.sort_by(|x, y| y.0.cmp(&x.0));
                }
            }
            for (value, parts) in &rows {
                if goal.0 ^ value < goal.0 {
                    goal.0 ^= value;
                    goal.1.extend(parts);
                }
            }
            if goal.0 == 0 && !free {
                for i in goal.1 {
                    second[i] = !second[i];
                }
                now = build(a, b, spots, second);
            }
        }
        at = end;
    }
}

pub(crate) fn join(a: &[u8], b: &[u8]) -> Result<Joined, &'static str> {
    let format = match (deep::identify(a), deep::identify(b)) {
        (Some(x), Some(y)) if x == y => x,
        (Some(x), None) | (None, Some(x)) => x,
        _ => return Err("the two files are not the same kind of picture"),
    };
    let spots = differences(a, b).ok_or("the two files differ in too many places")?;
    let kept: usize = a.len() - spots.iter().map(|s| s.a.len()).sum::<usize>();
    if kept * 4 < a.len().max(b.len()) {
        return Err("the two files are not copies of the same picture");
    }
    let mut second: Vec<bool> = spots
        .iter()
        .map(|s| {
            let (x, y) = (&a[s.a.clone()], &b[s.b.clone()]);
            match (blank(x), blank(y)) {
                (true, false) => true,
                (false, true) => false,
                _ => y.len() > x.len(),
            }
        })
        .collect();
    if format == Format::Png {
        settle_checksums(a, b, &spots, &mut second);
    }
    let mut best = look(format, &build(a, b, &spots, &second));
    let mut looks = 1;
    let mut margin = vec![f64::INFINITY; spots.len()];
    for _ in 0..4 {
        let mut improved = false;
        for i in 0..spots.len() {
            if best.valid && best.rough == 0. || looks >= MOST_LOOKS {
                break;
            }
            second[i] = !second[i];
            let trial = look(format, &build(a, b, &spots, &second));
            looks += 1;
            if trial.beats(best) {
                margin[i] = f64::INFINITY;
                if trial.valid && best.valid {
                    margin[i] = best.rough - trial.rough;
                }
                best = trial;
                improved = true;
            } else {
                margin[i] = if trial.valid && best.valid { trial.rough - best.rough } else { f64::INFINITY };
                second[i] = !second[i];
            }
        }
        for i in 1..spots.len() {
            if best.valid && best.rough == 0. || looks >= MOST_LOOKS {
                break;
            }
            second[i - 1] = !second[i - 1];
            second[i] = !second[i];
            let trial = look(format, &build(a, b, &spots, &second));
            looks += 1;
            if trial.beats(best) {
                best = trial;
                improved = true;
            } else {
                second[i - 1] = !second[i - 1];
                second[i] = !second[i];
            }
        }
        if !improved {
            break;
        }
    }
    Ok(Joined {
        data: build(a, b, &spots, &second),
        spots: spots.len(),
        alike: if format == Format::Jpeg { margin.iter().filter(|&&m| m < TOO_CLOSE).count() } else { 0 },
    })
}
