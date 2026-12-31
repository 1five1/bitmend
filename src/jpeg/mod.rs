pub mod repair;
pub mod scan;

mod ac_context;
mod ac_dictionary;
mod ac_feasible;
mod ac_repeat;
mod alternatives;
mod axis_profile;
mod bit_consensus;
mod broken_review;
mod byte_evidence;
mod byte_markers;
pub(crate) mod byte_repair;
mod byte_restarts;
mod byte_scan;
mod changed_interval;
mod channel_outlier;
mod coefficient_line;
mod color;
mod competing_slip;
mod curvature;
mod dc_panel;
mod dc_recovery;
mod dc_series;
mod deep;
mod detail;
mod detect;
pub(crate) mod diagnose;
mod diagonal;
mod driver;
mod duplicate;
mod duplicate_evidence;
mod edge_extension;
mod edit_review;
mod edit_vote;
mod false_local;
mod fill_evidence;
mod factor;
mod feasible;
mod grain;
pub(crate) mod header_rebuild;
mod graphic_period;
mod harmonic;
mod islands;
mod joint_fault;
mod local;
mod log;
mod local_shape;
mod motifs;
mod noisy_restart;
mod normal;
mod padding_evidence;
mod paired_dc;
mod paired_rows;
mod patch_copies;
mod peer_detail;
mod periodic_bit;
mod plane;
mod predictor;
pub(crate) mod realign;
mod profiles;
pub(crate) mod progressive;
mod quiet_channel;
mod rarity;
mod raster;
pub(crate) mod recovery;
mod repeated_detail;
mod repeated_scan;
mod resize;
mod restart_burst;
mod restart_confidence;
mod restart_review;
mod reversible;
mod row_group;
mod ruled;
mod run_witness;
pub(crate) mod salvage;
mod search;
pub(crate) mod seams;
mod second_sign;
mod segment_shift;
mod surplus;
mod silent;
mod smooth_patch;
mod surface;
mod swap_evidence;
mod sparse;
mod structural;
mod tables;
mod texture;
mod texture_guard;
mod tile_repair;
mod trajectory;
mod translated;

pub use repair::{RepairInfo, Repairer};
pub(crate) use seams::inspect;
pub use scan::JpegError;

pub(crate) fn stops(r: &Repairer) -> bool {
    let tail = r.data.len().saturating_sub(2);
    let ending = r.data[tail..].iter().fold(0u16, |v, &b| v << 8 | b as u16);
    if r.d.eoi.is_some() || !r.d.bogus.is_empty() || (ending ^ 0xffd9).count_ones() < 2 {
        return false;
    }
    let Some(first) = r.d.iv.iter().position(|iv| !iv.valid) else { return false };
    let iv = &r.d.iv[first];
    let missing = r.d.n as i64 - iv.err_mcu.unwrap_or(iv.m0);
    matches!(iv.why, Some(scan::Why::Eod | scan::Why::Short | scan::Why::MissingData))
        && missing >= r.geo().mcux as i64
        && r.d.iv[first + 1..].iter().all(|iv| iv.why == Some(scan::Why::MissingData))
}

pub(crate) fn zero_endings(r: &Repairer) -> Vec<(usize, u8)> {
    let raw = r.raw_index();
    let mut zeros = Vec::new();
    let mut others = 0;
    for iv in &r.d.iv {
        let Some(&end) = iv.starts.get((iv.m1 - iv.m0) as usize) else { continue };
        let left = iv.bit_end - end;
        if left == 0 {
            continue;
        }
        let at = (end >> 3) as usize;
        let mask = ((1u16 << left.clamp(0, 8)) - 1) as u8;
        match (r.d.buf.get(at), raw.get(at)) {
            (Some(b), Some(&raw)) if (1..=7).contains(&left) && b & mask == 0 => zeros.push((r.d.start + raw, mask)),
            _ => others += 1,
        }
    }
    if zeros.len() >= 2 && zeros.len() > 3 * others {
        zeros
    } else {
        Vec::new()
    }
}

pub fn repair_bytes(data: &[u8], verbose: bool) -> Result<(Vec<u8>, RepairInfo), JpegError> {
    let mut r = Repairer::new(data.to_vec(), verbose)?;
    Ok(r.repair(crate::mend::MOST_FIXES))
}
