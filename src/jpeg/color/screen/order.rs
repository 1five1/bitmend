use super::{Block, Repairer};

#[derive(Clone, Copy)]
struct Sample {
    strong: i32,
    weak: i32,
    independent: bool,
}

fn bracket(samples: &[Sample], at: i32) -> Option<(i32, bool)> {
    let mut pairs: Vec<_> = samples
        .iter()
        .filter(|v| v.independent)
        .map(|v| (v.strong, v.weak))
        .collect();
    if pairs.len() < 8 {
        return None;
    }
    pairs.sort_unstable();
    let mut levels = Vec::new();
    let mut rising = true;
    let mut falling = true;
    let mut i = 0;
    while i < pairs.len() {
        let (x, lo) = pairs[i];
        let mut hi = lo;
        i += 1;
        while i < pairs.len() && pairs[i].0 == x {
            hi = pairs[i].1;
            i += 1;
        }
        if let Some(&(_, a, b)) = levels.last() {
            rising &= b <= lo;
            falling &= a >= hi;
        }
        levels.push((x, lo, hi));
    }
    if rising == falling {
        return None;
    }
    let left = levels.partition_point(|v| v.0 < at).checked_sub(2)?;
    let right = levels.partition_point(|v| v.0 <= at) + 1;
    let (lower, value, _) = levels[left];
    let upper = levels.get(right)?.0;
    if 2 * (upper - lower) > levels.last()?.0 - levels.first()?.0
        || levels
            .iter()
            .filter(|&&(_, lo, hi)| lo != value && hi != value)
            .count()
            < 2
        || samples
            .iter()
            .any(|v| (lower..=upper).contains(&v.strong) && v.weak != value)
    {
        return None;
    }
    Some((value, rising))
}

pub(super) fn prefer_second(
    r: &Repairer,
    blocks: &[Block],
    protected: &[bool],
    main: usize,
    prior: usize,
    g: usize,
    options: [&Block; 2],
) -> Option<bool> {
    let m = g / r.ns;
    let geo = r.geo();
    let full = |j: usize| j % geo.mcux < geo.x / 16 && j / geo.mcux < geo.y / 16;
    if r.ns != 6
        || !(1..=2).contains(&main)
        || g % 6 != 6 - main
        || !full(m)
        || protected[m]
        || m == prior
    {
        return None;
    }
    let strong = 3 + main;
    let weak = g % 6;
    let mut choice = None;
    let mut count = 0;
    let mut nonzero = false;
    for k in 0..64 {
        if options[0][k] == options[1][k] {
            continue;
        }
        if k < 8 || k % 8 == 0 {
            return None;
        }
        let mut samples = Vec::new();
        for (j, tile) in blocks.chunks_exact(6).enumerate() {
            if j == m || j == prior || protected[j] || !full(j) {
                continue;
            }
            samples.push(Sample {
                strong: tile[strong][k] as i32,
                weak: tile[weak][k] as i32,
                independent: j % geo.mcux != m % geo.mcux && j / geo.mcux != m / geo.mcux,
            });
        }
        let (value, rising) = bracket(&samples, blocks[6 * m + strong][k] as i32)?;
        let second = options[1][k] == value as f32;
        if !second && options[0][k] != value as f32 {
            return None;
        }
        if choice
            .replace((second, rising))
            .is_some_and(|old| old != (second, rising))
        {
            return None;
        }
        nonzero |= value != 0;
        count += 1;
    }
    (nonzero && count >= 2).then_some(choice?.0)
}
