use super::{byte_evidence, byte_repair, byte_restarts, motifs, Repairer};

const FLANK: usize = 16;
const BURST: usize = 16;
const MAX_PERIOD: usize = 64;

struct Patch {
    at: usize,
    remove: usize,
    bytes: Vec<u8>,
    donors: [usize; 3],
}

impl Patch {
    fn apply(&self, actual: &[u8]) -> Vec<u8> {
        let mut out = actual.to_vec();
        out.splice(self.at..self.at + self.remove, self.bytes.iter().copied());
        out
    }

    fn conflicts(&self, actual: &[u8], other: &[u8]) -> bool {
        let i = self.at;
        let j = i + self.remove;
        let Some(end) = other.len().checked_sub(actual.len() - j) else {
            return false;
        };
        end >= i
            && other[i - FLANK..i] == actual[i - FLANK..i]
            && other[end..end + FLANK] == actual[j..j + FLANK]
            && other[i..end] != self.bytes
    }
}

fn informative(flank: &[u8]) -> bool {
    flank
        .windows(2)
        .filter(|pair| pair[0] != pair[1])
        .take(4)
        .count()
        == 4
        && flank.iter().any(|&x| x != 0 && x != 255)
}

fn localized(observed: &[u8], predicted: &[u8]) -> bool {
    if observed.is_empty() {
        return true;
    }
    let changed = observed.iter().zip(predicted);
    (observed.len() <= 4 && changed.clone().all(|(a, b)| a != b))
        || (matches!(observed[0], 0 | 255) && observed.iter().all(|&b| b == observed[0]))
        || changed.into_iter().all(|(&a, &b)| a == !b)
}

fn predict(runs: &[&[u8]], broken: usize) -> Option<Patch> {
    let actual = runs[broken];
    if actual.len() < 2 * FLANK {
        return None;
    }
    let mut winner: Option<(Patch, Vec<u8>)> = None;
    let mut probes = 64usize;
    let mut visited = 4usize << 20;
    for stride in 1..=MAX_PERIOD.min(broken).min(runs.len() - 1 - broken) {
        let before = broken - stride;
        let after = broken + stride;
        let donor = runs[before];
        let Some(lost) = donor.len().checked_sub(actual.len()) else {
            continue;
        };
        if lost > BURST || runs[after].len() != donor.len() {
            continue;
        }
        let prior = before.checked_sub(stride);
        let next = (after + stride < runs.len()).then_some(after + stride);
        if prior.is_none() && next.is_none() {
            continue;
        }
        visited = visited.checked_sub(actual.len())?;
        for i in FLANK..=actual.len() - FLANK {
            if lost == 0 && actual[i] == donor[i] {
                continue;
            }
            let start = i - FLANK;
            if actual[start..i] != donor[start..i] || !informative(&actual[start..i]) {
                continue;
            }
            let widths = if lost == 0 {
                1..=BURST.min(actual.len() - i - FLANK)
            } else {
                0..=0
            };
            for n in widths {
                let j = i + n;
                let stop = j + lost + FLANK;
                let right = &actual[j..j + FLANK];
                if right != &donor[j + lost..stop]
                    || !informative(right)
                    || donor[start..stop] != runs[after][start..stop]
                {
                    continue;
                }
                let body = &donor[i..j + lost];
                if !localized(&actual[i..j], body) {
                    continue;
                }
                let Some(third) = [prior, next].into_iter().flatten().find(|&k| {
                    runs[k].len() == donor.len() && runs[k][start..stop] == donor[start..stop]
                }) else {
                    continue;
                };
                probes = probes.checked_sub(1)?;
                let patch = Patch {
                    at: i,
                    remove: n,
                    bytes: body.to_vec(),
                    donors: [before, after, third],
                };
                if runs
                    .iter()
                    .enumerate()
                    .any(|(k, other)| k != broken && patch.conflicts(actual, other))
                {
                    return None;
                }
                let output = patch.apply(actual);
                match &winner {
                    Some((_, known)) if output != *known => return None,
                    Some(_) => (),
                    None => winner = Some((patch, output)),
                }
            }
        }
    }
    winner.map(|v| v.0)
}

fn aligned(r: &Repairer, runs: &[&[u8]], index: usize, patch: &Patch) -> Option<()> {
    let d = &r.d;
    let mut start = d.start;
    let mut anchor = [0i64; 4];
    let ids = [index, patch.donors[0], patch.donors[1], patch.donors[2]];
    for (k, run) in runs.iter().enumerate() {
        if let Some(j) = ids.iter().position(|&x| x == k) {
            let mut byte = start + patch.at;
            if d.u_of(byte) < 0 {
                byte = byte.checked_sub(1)?;
            }
            let u = d.u_of(byte);
            if u < 0 {
                return None;
            }
            anchor[j] = u * 8;
        }
        start += run.len() + 2;
    }
    let bases = ids.map(|i| d.iv[i].m0 as usize * r.ns);
    let len = r.ns * d.hdr().ri;
    let positions = &d.blk_pos[bases[0]..bases[0] + len];
    let lo = positions
        .partition_point(|&v| v <= anchor[0])
        .checked_sub(1)?;
    let stop = anchor[0] + (patch.bytes.len() as i64 + 1) * 8;
    let hi = positions.partition_point(|&v| v < stop);
    for j in 1..4 {
        for k in lo..hi {
            let a = bases[0] + k;
            let b = bases[j] + k;
            if d.blk_pos[a] - anchor[0] != d.blk_pos[b] - anchor[j]
                || d.coef_block(a) != d.coef_block(b)
            {
                return None;
            }
        }
    }
    Some(())
}

pub(super) fn repair(r: &Repairer) -> Option<Vec<u8>> {
    let d = &r.d;
    let ri = d.hdr().ri;
    if d.valid
        || ri == 0
        || d.n / ri < 4
        || r.pix.len() > 32768
        || r.geo().ncomp > 4
        || r.data.len() > 2 << 20
    {
        return None;
    }
    let runs = motifs::restart_runs(r)?;
    let full = d.n / ri;
    let mut reader = byte_restarts::Interval::default();
    let mut broken = None;
    let mut start = d.start;
    for (k, &payload) in runs.iter().enumerate() {
        let count = ri.min(d.n - k * ri);
        if let Some(n) = reader.boundary(payload, &r.sh, count) {
            if n == payload.len() {
                start += n + 2;
                continue;
            }
            if payload[n..].iter().all(|&b| b == 255) {
                return None;
            }
        }
        if k >= full || payload.is_empty() || d.iv[k].valid || broken.replace((k, start)).is_some()
        {
            return None;
        }
        start += payload.len() + 2;
    }
    let (index, at) = broken?;
    let patch = predict(&runs[..full], index)?;
    if (2..=4).contains(&patch.remove) && patch.bytes.len() == patch.remove {
        let span = patch.at..patch.at + patch.remove;
        let raw = runs[index];
        let actual = &raw[span.clone()];
        let fill = matches!(actual[0], 0 | 255) && actual.iter().all(|&x| x == actual[0]);
        let inverted = actual.iter().zip(&patch.bytes).all(|(&a, &b)| a == !b);
        if !fill && !inverted && !super::restart_burst::necessary(r, raw, &patch.apply(raw), span) {
            return None;
        }
    }
    let mut candidate = r.data.as_ref().clone();
    let begin = at + patch.at;
    candidate.splice(begin..begin + patch.remove, patch.bytes.iter().copied());
    let checked = Repairer::new(candidate, false).ok()?;
    if !byte_repair::complete(&checked) {
        return None;
    }
    let repaired = motifs::restart_runs(&checked)?;
    aligned(&checked, &repaired, index, &patch)?;
    if motifs::encode(&checked, &checked.d.coef_array())? != *checked.data {
        return None;
    }
    byte_evidence::score(&checked)?;
    Some(checked.data.as_ref().clone())
}
