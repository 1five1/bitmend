use super::{
    crc::{flip, Crc::Ogg},
    le32, Budget,
};
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
struct Stream {
    next: u32,
    granule: u64,
    continued: bool,
    ended: bool,
}
type Streams = BTreeMap<u32, Stream>;

fn length(d: &[u8]) -> Option<usize> {
    let h = 27 + *d.get(26)? as usize;
    Some(h + d.get(27..h)?.iter().map(|&v| v as usize).sum::<usize>())
}

fn page(d: &[u8], streams: &Streams) -> Option<(u32, Stream)> {
    if !d.starts_with(b"OggS\0")
        || length(d)? != d.len()
        || d[5] & !7 != 0
        || Ogg.sum(d) != le32(d, 22)
    {
        return None;
    }
    let serial = le32(d, 14);
    let seq = le32(d, 18);
    let granule = u64::from_le_bytes(d[6..14].try_into().ok()?);
    let start = d[5] & 2 != 0;
    let old = streams.get(&serial);
    if start != old.is_none() {
        return None;
    }
    let mut s = old.copied().unwrap_or(Stream {
        next: 0,
        granule: 0,
        continued: false,
        ended: false,
    });
    if s.ended || seq != s.next || (d[5] & 1 != 0) != s.continued {
        return None;
    }
    if granule != u64::MAX {
        if granule < s.granule {
            return None;
        }
        s.granule = granule;
    }
    s.next = seq.wrapping_add(1);
    s.continued = d[26] != 0 && d[26 + d[26] as usize] == 255;
    s.ended = d[5] & 4 != 0;
    if s.ended && s.continued {
        return None;
    }
    Some((serial, s))
}

pub(super) fn repair(mut d: &mut [u8], budget: &mut Budget) -> Option<()> {
    let mut streams = Streams::new();
    let mut repaired = 0;
    while !d.is_empty() {
        budget.spend(32)?;
        if streams.len() > 65536 {
            return budget.stop();
        }
        let nominal = length(d);
        if let Some((n, (serial, s))) =
            nominal.and_then(|n| Some((n, page(d.get(..n)?, &streams)?)))
        {
            streams.insert(serial, s);
            d = &mut d[n..];
            continue;
        }
        repaired += 1;
        if repaired > 128 || streams.len() > 65536 {
            return budget.stop();
        }
        let mut ends = Vec::new();
        if let Some(n) = nominal.filter(|&n| n <= d.len()) {
            ends.push(n)
        }
        for n in 27..=d.len().min(65307) {
            if n == d.len() || d[n..].starts_with(b"OggS") {
                if !ends.contains(&n) {
                    ends.push(n)
                }
                if ends.len() > 8 {
                    return budget.stop();
                }
            }
        }
        let mut answer = None;
        for end in ends {
            let p = &mut d[..end];
            let erased = super::erased(p);
            let delta = Ogg.sum(p) ^ le32(p, 22);
            if delta == 0 {
                continue;
            }
            for edit in Ogg.solve(0..end, Some(22), delta, budget)? {
                budget.spend(end)?;
                flip(p, &edit);
                let result = page(p, &streams);
                flip(p, &edit);
                if let Some((serial, s)) = result {
                    if answer.is_some() || (erased && edit.len() != 1) {
                        return None;
                    }
                    answer = Some((end, edit, serial, s))
                }
            }
        }
        let (end, edit, serial, s) = answer?;
        flip(d, &edit);
        streams.insert(serial, s);
        d = &mut d[end..];
    }
    (!streams.is_empty() && streams.values().all(|s| s.ended)).then_some(())
}
