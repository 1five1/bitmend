use super::aac::silent;
use super::check::{shape_of, Probe, State};
use super::index::{Movie, Track};
use super::nal::{kind_of, nals, Codec};
use super::write::{write, Data, OutSample, OutTrack};

pub(super) fn template(t: &Track, movie_scale: u32) -> OutTrack {
    let e = t.entries.first();
    let mut delay = 0u64;
    let mut media_time = 0i64;
    for &(dur, mt) in &t.elst {
        if mt < 0 {
            delay += dur * t.timescale.max(1) as u64 / movie_scale.max(1) as u64;
        } else {
            media_time = mt;
            break;
        }
    }
    OutTrack {
        id: t.id,
        sound: &t.handler == b"soun",
        timescale: t.timescale,
        tkhd: Some(t.tkhd.clone()),
        hdlr: Some(t.hdlr.clone()),
        mhd: Some(t.mhd.clone()),
        mdhd: Some(t.mdhd.clone()),
        stsd: t.stsd.clone(),
        width: e.map_or(0, |e| e.width),
        height: e.map_or(0, |e| e.height),
        samples: Vec::new(),
        delay,
        media_time,
    }
}

pub(super) fn rasl(codec: Codec, d: &[u8], ls: usize) -> bool {
    codec == Codec::Hevc && nals(d, ls).iter().find_map(|n| kind_of(codec, n).filter(|&t| t < 32)).is_some_and(|t| t == 8 || t == 9)
}

pub(super) struct Saved {
    pub out: Vec<u8>,
    pub note: String,
}

pub(super) fn salvage(d: &[u8], movie: &Movie, probe: &Probe, shifts: &[u64], ftyp: &[u8]) -> Option<Saved> {
    let mut order: Vec<(u64, usize, usize)> = Vec::new();
    for (ti, t) in movie.tracks.iter().enumerate() {
        for (si, s) in t.samples.iter().enumerate() {
            order.push((s.at, ti, si));
        }
    }
    order.sort();
    let plain: Vec<Vec<bool>> = movie
        .tracks
        .iter()
        .map(|t| t.samples.iter().map(|s| probe.state(t, s, s.at) == State::Good).collect())
        .collect();
    let mut shift = 0u64;
    let mut moved: Vec<Vec<bool>> = movie.tracks.iter().map(|t| vec![false; t.samples.len()]).collect();
    let mut boundary = u64::MAX;
    let mut best_gain = 0usize;
    for &sh in shifts.iter().filter(|&&s| s > 0) {
        let m: Vec<Vec<bool>> = movie
            .tracks
            .iter()
            .map(|t| t.samples.iter().map(|s| s.at >= sh && probe.state(t, s, s.at - sh) == State::Good).collect())
            .collect();
        let video_moved = movie
            .tracks
            .iter()
            .enumerate()
            .filter(|(_, t)| t.video().is_some())
            .map(|(ti, _)| m[ti].iter().zip(&plain[ti]).filter(|(a, b)| **a && !**b).count())
            .sum::<usize>();
        let mut after_ok: usize = order.iter().filter(|&&(_, ti, si)| m[ti][si]).count();
        let mut before_ok = 0usize;
        let mut best = (after_ok, 0u64);
        for &(at, ti, si) in &order {
            if plain[ti][si] {
                before_ok += 1;
            }
            if m[ti][si] {
                after_ok -= 1;
            }
            if before_ok + after_ok > best.0 {
                best = (before_ok + after_ok, at + 1);
            }
        }
        let base: usize = plain.iter().flatten().filter(|&&g| g).count();
        let has_video = movie.tracks.iter().any(|t| t.video().is_some());
        let sound_moved = m.iter().flatten().filter(|&&g| g).count();
        if (video_moved >= 2 || (!has_video && sound_moved >= 4)) && best.0 > base + best_gain {
            best_gain = best.0 - base;
            shift = sh;
            boundary = best.1;
            moved = m;
        }
    }
    let mut plain = plain;
    if shift > 0 {
        let hi = order.iter().filter(|&&(at, ti, si)| at >= boundary && moved[ti][si]).map(|o| o.0).min().unwrap_or(u64::MAX);
        let limit = hi.saturating_sub(shift);
        for &(at, ti, si) in &order {
            let end = at + movie.tracks[ti].samples[si].size as u64;
            if at < boundary && end > limit {
                plain[ti][si] = false;
            }
        }
    }
    let mut tracks = Vec::new();
    let mut lost_pictures = 0usize;
    let mut total_pictures = 0usize;
    let mut silenced = 0usize;
    let mut dropped_other = 0usize;
    for (ti, t) in movie.tracks.iter().enumerate() {
        let mut out = template(t, movie.timescale);
        let video = t.video();
        let shape = shape_of(t);
        let mut need_key = false;
        let mut after_restart = false;
        let last_good = t
            .samples
            .iter()
            .enumerate()
            .rev()
            .find(|(si, s)| if s.at >= boundary { moved[ti][*si] } else { plain[ti][*si] })
            .map(|(si, _)| si);
        if last_good.is_none() {
            continue;
        }
        for (si, s) in t.samples.iter().enumerate() {
            let (good, at) = if s.at >= boundary && shift > 0 {
                (moved[ti][si], s.at - shift)
            } else {
                (plain[ti][si], s.at)
            };
            if video.is_some() {
                total_pictures += 1;
            }
            let mut keep = good;
            if let Some((codec, ls)) = video {
                if !good {
                    need_key = true;
                } else if need_key {
                    if s.key {
                        need_key = false;
                        after_restart = true;
                    } else {
                        keep = false;
                    }
                } else if after_restart && !s.key {
                    let bytes = d.get(at as usize..at as usize + s.size as usize).unwrap_or(&[]);
                    if rasl(codec, bytes, ls) {
                        keep = false;
                    } else {
                        after_restart = false;
                    }
                }
            }
            if keep {
                out.samples.push(OutSample {
                    data: Data::At(at, s.size),
                    dur: s.dur,
                    cto: s.cto,
                    key: s.key,
                    desc: s.desc,
                    order: at,
                });
                continue;
            }
            if video.is_some() {
                lost_pictures += 1;
            }
            if last_good.is_some_and(|l| si > l) {
                continue;
            }
            if let (Some(shape), true) = (shape, !good) {
                silenced += 1;
                let order = out.samples.last().map_or(s.at, |x| x.order);
                out.samples.push(OutSample {
                    data: Data::Own(silent(shape.channels, 0)),
                    dur: s.dur,
                    cto: 0,
                    key: true,
                    desc: s.desc,
                    order,
                });
                continue;
            }
            if video.is_none() {
                dropped_other += 1;
            }
            match out.samples.last_mut() {
                Some(prev) => prev.dur = prev.dur.saturating_add(s.dur),
                None => out.delay += s.dur as u64,
            }
        }
        if !out.samples.is_empty() {
            tracks.push(out);
        }
    }
    if tracks.is_empty() || tracks.iter().all(|t| t.samples.iter().all(|s| matches!(s.data, Data::Own(_)))) {
        return None;
    }
    let out = write(d, ftyp, &tracks)?;
    let mut note = Vec::new();
    if total_pictures > 0 {
        if lost_pictures == 0 {
            note.push("every picture kept".to_string());
        } else {
            note.push(format!("{} of {} pictures", total_pictures - lost_pictures, total_pictures));
        }
    }
    if silenced > 0 {
        note.push(format!("{silenced} missing pieces of sound are silent now"));
    }
    if dropped_other > 0 {
        note.push(format!("{dropped_other} other damaged pieces were left out"));
    }
    if shift > 0 {
        note.push(format!("a piece was missing in the middle, and the rest was moved back into place"));
    }
    Some(Saved { out, note: note.join("; ") })
}
