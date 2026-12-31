use super::Histogram;
use crate::jpeg::{byte_repair, motifs, repair::Step, scan::HuffTable, Repairer};

fn compact(table: &HuffTable) -> bool {
    let Some(last) = table.bits.iter().rposition(|&n| n != 0) else {
        return false;
    };
    table.bits[..=last]
        .iter()
        .fold(1i32, |free, &n| 2 * free - i32::from(n))
        == 1
}

fn passes(r: &Repairer) -> Option<u8> {
    let counts = Histogram::base(r, 0..0)?;
    if motifs::encode(r, &r.d.coef_array())?.as_slice() != r.data.as_slice() {
        return None;
    }
    Some(counts.table_results(r))
}

fn rollback_to(
    r: &Repairer,
    original: &[u8],
    broken: bool,
    rounds: &[Step],
) -> Option<(usize, Vec<u8>)> {
    let n = rounds.iter().filter(|s| s.accepted).count();
    if n <= usize::from(broken)
        || n > 8
        || !byte_repair::complete(r)
        || r.data.len() > 2 << 20
        || r.pix.len() > 8192
        || original.len() != r.data.len()
    {
        return None;
    }
    let hdr = r.d.hdr();
    let mut used = 0u8;
    let mut substantial = 0u8;
    for s in &hdr.scan {
        if s.td >= 4 || s.ta >= 4 {
            return None;
        }
        for (index, table) in [
            (s.td, hdr.dc[s.td as usize].as_ref()?),
            (4 + s.ta, hdr.ac[s.ta as usize].as_ref()?),
        ] {
            if !compact(table) || table.vals.len() >= 162 {
                return None;
            }
            used |= 1 << index;
            if table.vals.len() >= 4 {
                substantial |= 1 << index;
            }
        }
    }
    let final_pass = passes(r)?;
    if final_pass == used {
        return None;
    }

    let mut bytes = original.to_vec();
    let mut first = None;
    let mut matching = None;
    let applied = rounds.iter().enumerate().filter(|(_, s)| s.accepted);
    for (position, (i, step)) in applied.enumerate() {
        if !broken || position != 0 {
            if let Some(prefix) = byte_repair::decode(&bytes).ok()? {
                if byte_repair::complete(&prefix) && prefix.first_conflict().is_none() {
                    let passed = passes(&prefix)?;
                    if passed == used {
                        matching = Some((i, bytes.clone()));
                    } else if first.is_none() && matching.is_none() {
                        first = Some((i, bytes.clone(), passed));
                    }
                }
            }
        }
        let (offset, bit) = (step.rb?, step.bit?);
        if !(r.d.start..r.d.eoi?).contains(&offset) || bit > 7 {
            return None;
        }
        bytes[offset] ^= 128 >> bit;
    }
    if bytes.as_slice() != r.data.as_slice() {
        return None;
    }
    if matching.is_some() {
        return matching;
    }
    let (i, bytes, prior_pass) = first?;
    let evidence = final_pass & substantial;
    if prior_pass == final_pass
        || final_pass & !prior_pass != 0
        || (evidence & 0xf0 == 0 && evidence.count_ones() < 2)
    {
        return None;
    }
    Some((i, bytes))
}

pub(in crate::jpeg) fn guard(r: &mut Repairer, original: &[u8], broken: bool, rounds: &mut [Step]) {
    if let Some((keep, bytes)) = rollback_to(r, original, broken, rounds) {
        r.load(bytes);
        for step in rounds[keep..].iter_mut().filter(|s| s.accepted) {
            step.accepted = false;
            step.rolled_back = true;
        }
    }
}
