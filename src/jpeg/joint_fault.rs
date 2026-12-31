use super::{
    bit_consensus, byte_evidence,
    byte_repair::{self, Interval},
    byte_scan, edit_vote, feasible, Repairer,
};
use crate::byte_repair::Edit;

const MAX_REGIONS: usize = 8;
const MAX_RAW: usize = 8192;
const MAX_CHOICES: usize = 4096;
const MARGIN: f64 = byte_evidence::MIN_MARGIN;

fn independent(r: &Repairer) -> Option<Vec<Interval>> {
    let d = &r.d;
    let end = d.eoi?;
    let failed = d.iv.iter().filter(|iv| !iv.valid).count();
    if !(2..=MAX_REGIONS).contains(&failed)
        || d.hdr().ri == 0
        || d.iv.len() != d.intervals.len()
        || end + 2 != r.data.len()
        || !d.bogus.is_empty()
    {
        return None;
    }
    let width = r.geo().mcux;
    let mut spans = Vec::with_capacity(failed);
    let mut left = d.start;
    let mut bytes = 0;
    for (k, iv) in d.iv.iter().enumerate() {
        if !iv.has_data || (k > 0 && iv.rst != Some(((k - 1) % 8) as u8)) {
            return None;
        }
        let right = if k + 1 == d.iv.len() {
            end
        } else {
            left + r
                .data
                .get(left..end)?
                .windows(2)
                .position(|w| w[0] == 255 && (208..=215).contains(&w[1]))?
        };
        if !iv.valid {
            let raw = r.data.get(left..right)?;
            bytes += raw.len();
            if raw.is_empty()
                || bytes > MAX_RAW
                || raw.windows(4).any(|p| p == [0; 4] || p == [255; 4])
            {
                return None;
            }
            for m in iv.m0 as usize..iv.m1 as usize {
                let bad = |j: usize| {
                    let other = d.interval_of_mcu(j as i64);
                    other != k && !d.iv[other].valid
                };
                if (m % width > 0 && bad(m - 1))
                    || (m % width + 1 < width && bad(m + 1))
                    || (m >= width && bad(m - width))
                    || (m + width < d.n && bad(m + width))
                {
                    return None;
                }
            }
            spans.push(Interval {
                offset: left,
                end: right,
                mcu: iv.m0 as usize,
                count: (iv.m1 - iv.m0) as usize,
            });
        }
        left = right + 2;
    }
    Some(spans)
}

struct Choices {
    offset: usize,
    best: u8,
    costs: [f64; 256],
    rival: f64,
    free: u8,
}

impl Choices {
    fn forced(&self) -> u8 {
        self.best & !self.free
    }

    fn acceptable(&self, mask: u8, tolerance: f64) -> bool {
        let cost = self.costs[mask as usize];
        let alternative_code = self
            .costs
            .iter()
            .enumerate()
            .any(|(m, &other)| (m as u8 ^ mask) & !self.free != 0 && other <= cost + MARGIN);
        cost.is_finite()
            && cost <= self.costs[self.best as usize] + tolerance
            && self.rival > cost + MARGIN
            && !alternative_code
    }
}

fn choices(r: &Repairer, span: &Interval, budget: &mut usize) -> Option<Choices> {
    let raw = &r.data[span.offset..span.end];
    let blocks = span.count * r.ns;
    let unit = raw.len() + 64 * blocks;
    let mut evaluator = byte_repair::Evaluator::new(span, r);
    let mut subs = Vec::new();
    let mut rival = f64::INFINITY;
    let mut count = 0;
    let done = byte_scan::deep_interval(raw, &r.sh, blocks, |pos, n, b| {
        count += 1;
        if count > MAX_CHOICES || *budget < unit {
            return false;
        }
        *budget -= unit;
        let edit = Edit {
            offset: span.offset + pos,
            remove: raw[pos..pos + n].to_vec(),
            insert: b.to_vec(),
        };
        if let Some(cost) = evaluator.cost(&edit) {
            if n == 1 && b.len() == 1 && b[0] != 255 && raw[pos] != 255 {
                subs.push((cost, edit.offset, raw[pos] ^ b[0]));
            } else {
                rival = rival.min(cost);
            }
        }
        true
    });
    if !done {
        return None;
    }
    let &(minimum, offset, best) = subs.iter().min_by(|a, b| a.0.total_cmp(&b.0))?;
    let mut costs = [f64::INFINITY; 256];
    for (cost, at, mask) in subs {
        if at == offset {
            costs[mask as usize] = cost;
        } else {
            rival = rival.min(cost);
        }
    }
    (rival > minimum + MARGIN).then_some(Choices {
        offset,
        best,
        costs,
        rival,
        free: 0,
    })
}

fn separated(groups: &[Choices], chosen: &[u8]) -> bool {
    let limit = MARGIN
        + groups
            .iter()
            .zip(chosen)
            .map(|(g, &m)| g.costs[m as usize])
            .sum::<f64>();
    for mask in 1..=255u8 {
        if chosen.iter().all(|&v| v == mask) {
            continue;
        }
        if groups
            .iter()
            .map(|g| g.costs[mask as usize].min(g.rival))
            .sum::<f64>()
            <= limit
        {
            return false;
        }
    }
    if chosen.iter().any(|m| !m.is_power_of_two()) {
        let singles = groups
            .iter()
            .map(|g| (0..8).map(|bit| g.costs[1 << bit]).fold(g.rival, f64::min))
            .sum::<f64>();
        if singles <= limit {
            return false;
        }
    }
    true
}

fn resolve(groups: &[Choices]) -> Option<Vec<u8>> {
    let mut required = 0;
    let mut known = 0;
    let mut corroborated = 0u8;
    let mut compatible = true;
    let mut single = true;
    for g in groups {
        let code = g.forced();
        if code == 0 {
            return None;
        }
        single &= code.is_power_of_two();
        compatible &= (required ^ code) & known & !g.free == 0;
        corroborated |= required & code;
        required |= code;
        known |= !g.free;
    }
    if single {
        if !groups.iter().all(|g| g.acceptable(g.forced(), 1.)) {
            return None;
        }
        if compatible
            && (1..=255u8).any(|m| {
                groups.iter().any(|g| g.forced() != m)
                    && groups
                        .iter()
                        .all(|g| g.costs[m as usize] <= g.costs[g.forced() as usize] + MARGIN)
            })
        {
            return None;
        }
        let result: Vec<_> = groups.iter().map(Choices::forced).collect();
        return separated(groups, &result).then_some(result);
    }
    if !compatible
        || known != 255
        || corroborated.count_ones() < 2
        || !groups.iter().all(|g| g.acceptable(required, 6.))
    {
        return None;
    }
    let result = vec![required; groups.len()];
    separated(groups, &result).then_some(result)
}

pub(super) fn repair(r: &Repairer) -> Option<Vec<u8>> {
    if r.d.valid || r.pix.len() > 32768 || r.data.len() > 2 << 20 {
        return None;
    }
    let spans = independent(r)?;
    let mut budget = 64 << 20;
    let mut groups = Vec::new();
    let mut bytes = r.data.as_ref().clone();
    for span in &spans {
        let g = choices(r, span, &mut budget)?;
        bytes[g.offset] ^= g.best;
        groups.push(g);
    }
    {
        let provisional = byte_repair::decode(&bytes).ok()??;
        if !byte_repair::complete(&provisional) {
            return None;
        }
        for g in &mut groups {
            g.free = bit_consensus::amplitudes(&provisional, g.offset)?;
        }
    }
    for (g, mask) in groups.iter().zip(resolve(&groups)?) {
        bytes[g.offset] = r.data[g.offset] ^ mask;
    }
    let checked = byte_repair::decode(&bytes).ok()??;
    if !byte_repair::complete(&checked)
        || checked.first_conflict().is_some()
        || (0..checked.d.n).any(|m| feasible::conflicts(&checked, m))
        || edit_vote::consistency(&checked) == Some(false)
    {
        return None;
    }
    byte_evidence::score(&checked)?;
    Some(bytes)
}
