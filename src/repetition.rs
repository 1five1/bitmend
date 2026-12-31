use std::collections::HashMap;
use std::ops::Range;

const FLANK: usize = 16;
const MIN_RUN: usize = 8;
const MAX_RUN: usize = 8192;
const MAX_HOLES: usize = 256;
const MAX_PROPOSALS: usize = 4;
const MAX_FILE: usize = 64 << 20;
const MAX_MATCHES: usize = 1 << 20;
const MAX_COMPARED: usize = 256 << 20;
const MAX_VALIDATED: usize = 256 << 20;

fn overlap(a: Range<usize>, b: Range<usize>) -> bool {
    a.start < b.end && b.start < a.end
}

struct Hole {
    span: Range<usize>,
    first: Option<usize>,
    second: Option<usize>,
    conflict: bool,
}

impl Hole {
    fn window(&self) -> Range<usize> {
        self.span.start - FLANK..self.span.end + FLANK
    }

    fn witness(&self, pos: usize) -> Range<usize> {
        pos + FLANK..pos + FLANK + self.span.len()
    }

    fn consider(&mut self, data: &[u8], pos: usize, budget: &mut usize) -> Option<()> {
        let width = self.window().len();
        if pos + width > data.len() || overlap(pos..pos + width, self.window()) {
            return Some(());
        }
        let src = self.witness(pos);
        if data[src.end..src.end + FLANK] != data[self.span.end..self.span.end + FLANK] {
            return Some(());
        }
        *budget = budget.checked_sub(self.span.len())?;
        let body = &data[src];
        if let Some(first) = self.first {
            if body != &data[self.witness(first)] {
                self.conflict = true;
            } else if self.second.is_none() && pos >= first + width {
                self.second = Some(pos);
            }
        } else {
            let fill = data[self.span.start];
            if body.iter().all(|&x| x == body[0])
                || body.iter().filter(|&&x| x != fill).nth(1).is_none()
            {
                self.conflict = true;
            } else {
                self.first = Some(pos);
            }
        }
        Some(())
    }

    fn depends_on(&self, other: &Self) -> bool {
        overlap(self.window(), other.span.clone())
            || [self.first, self.second]
                .into_iter()
                .flatten()
                .any(|pos| overlap(pos..pos + self.window().len(), other.span.clone()))
    }
}

fn informative(side: &[u8]) -> bool {
    side.windows(2).filter(|w| w[0] != w[1]).nth(1).is_some()
}

fn holes(data: &[u8]) -> Option<Vec<Hole>> {
    let mut candidates = Vec::new();
    let mut pos = 0;
    while pos < data.len() {
        let start = pos;
        let byte = data[pos];
        pos += 1;
        if !matches!(byte, 0 | 255) {
            continue;
        }
        while pos < data.len() && data[pos] == byte {
            pos += 1;
        }
        if (MIN_RUN..=MAX_RUN).contains(&(pos - start))
            && start >= FLANK
            && pos + FLANK <= data.len()
            && informative(&data[start - FLANK..start])
            && informative(&data[pos..pos + FLANK])
        {
            if candidates.len() == MAX_HOLES {
                return None;
            }
            candidates.push(Hole {
                span: start..pos,
                first: None,
                second: None,
                conflict: false,
            });
        }
    }
    Some(candidates)
}

pub(crate) fn repair(data: &[u8], mut validate: impl FnMut(&[u8]) -> bool) -> Option<Vec<u8>> {
    if data.len() < 3 * (2 * FLANK + MIN_RUN) || data.len() > MAX_FILE {
        return None;
    }
    let mut gaps = holes(data)?;
    if gaps.is_empty() {
        return None;
    }

    let mut index: HashMap<&[u8], Vec<usize>> = HashMap::new();
    let mut endings = vec![false; 65536];
    let ending = |b: &[u8]| usize::from(b[FLANK - 2]) * 256 + usize::from(b[FLANK - 1]);
    for (id, gap) in gaps.iter().enumerate() {
        let left = &data[gap.span.start - FLANK..gap.span.start];
        index.entry(left).or_default().push(id);
        endings[ending(left)] = true;
    }
    let mut matches = MAX_MATCHES;
    let mut compared = MAX_COMPARED;
    for (pos, left) in data.windows(FLANK).enumerate() {
        if !endings[ending(left)] {
            continue;
        }
        if let Some(ids) = index.get(left) {
            matches = matches.checked_sub(ids.len())?;
            for &id in ids {
                let gap = &mut gaps[id];
                if !gap.conflict {
                    gap.consider(data, pos, &mut compared)?;
                }
            }
        }
    }
    gaps.retain(|gap| !gap.conflict && gap.second.is_some());
    if gaps.is_empty() || gaps.len() > MAX_PROPOSALS {
        return None;
    }
    for (i, gap) in gaps.iter().enumerate() {
        if gaps
            .iter()
            .enumerate()
            .any(|(j, other)| i != j && gap.depends_on(other))
        {
            return None;
        }
    }

    let limit = 1usize << gaps.len();
    if limit * data.len() > MAX_VALIDATED || validate(data) {
        return None;
    }
    let apply = |out: &mut [u8], mask: usize| {
        for (i, gap) in gaps.iter().enumerate() {
            let src = if mask & (1 << i) == 0 {
                gap.span.clone()
            } else {
                gap.witness(gap.first.unwrap())
            };
            out[gap.span.clone()].copy_from_slice(&data[src]);
        }
    };
    let mut out = data.to_vec();
    let mut winner = None;
    for mask in 1..limit {
        apply(&mut out, mask);
        if validate(&out) && winner.replace(mask).is_some() {
            return None;
        }
    }
    apply(&mut out, winner?);
    Some(out)
}
