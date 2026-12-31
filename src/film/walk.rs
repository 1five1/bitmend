use super::aac::{self, nearest_rate, Asc, Hints, Shape, Want};
use super::bits::be;
use super::index::{Movie, Track};
use super::nal::{picture, Codec, Order, Params, Pic};
use super::salvage::{template, Saved};
use super::write::{picture_entry, sound_entry, write, Data, OutSample, OutTrack};

#[derive(Clone)]
pub(super) struct Picture {
    pub codec: Codec,
    pub ls: usize,
    pub params: Params,
    pub stsd: Vec<u8>,
    pub timescale: u32,
    pub dur: u32,
    pub tpl: Option<OutTrack>,
}

#[derive(Clone)]
pub(super) struct Sound {
    pub asc: Asc,
    pub stsd: Vec<u8>,
    pub timescale: u32,
    pub tpl: Option<OutTrack>,
    pub tag: u32,
    pub hints: Hints,
    pub fits: bool,
}

#[derive(Clone, Default)]
pub(super) struct Profile {
    pub picture: Option<Picture>,
    pub sound: Option<Sound>,
    pub ftyp: Option<Vec<u8>>,
}

fn median(mut v: Vec<u32>) -> u32 {
    if v.is_empty() {
        return 0;
    }
    v.sort_unstable();
    v[v.len() / 2]
}

fn sound_stats(d: &[u8], t: &Track, asc: &Asc) -> (u32, Hints, bool) {
    let mut tags = [0usize; 16];
    let mut frames = Vec::new();
    for s in t.samples.iter().take(4000) {
        let (a, b) = (s.at as usize, (s.at as usize).saturating_add(s.size as usize));
        if b > d.len() || a >= b {
            continue;
        }
        tags[((d[a] >> 1) & 15) as usize] += 1;
        frames.push((a, b));
    }
    let tag = (0..16).max_by_key(|&i| tags[i]).unwrap_or(0) as u32;
    let shape = Shape {
        channels: asc.channels,
        rate: asc.rate,
        tag,
    };
    let ok = frames.iter().filter(|f| aac::frame_ok(&d[f.0..f.1], &shape)).count();
    let hints = aac::learn(d, &frames, &shape);
    (tag, hints, !frames.is_empty() && ok * 10 >= frames.len() * 9)
}

pub(super) fn from_movie(d: &[u8], movie: &Movie, ftyp: Option<Vec<u8>>) -> Profile {
    let mut p = Profile {
        ftyp,
        ..Profile::default()
    };
    if let Some(t) = movie.tracks.iter().find(|t| t.video().is_some()) {
        let (codec, ls) = t.video().unwrap_or((Codec::Avc, 4));
        if let Some(params) = t.entries[0].params.clone() {
            let mut tpl = template(t, movie.timescale);
            tpl.delay = 0;
            p.picture = Some(Picture {
                codec,
                ls,
                params,
                stsd: t.stsd.clone(),
                timescale: t.timescale,
                dur: median(t.samples.iter().map(|s| s.dur).collect()),
                tpl: Some(tpl),
            });
        }
    }
    if let Some(t) = movie.tracks.iter().find(|t| t.aac().is_some()) {
        if let Some(asc) = t.aac().cloned() {
            let (tag, hints, fits) = sound_stats(d, t, &asc);
            let mut tpl = template(t, movie.timescale);
            tpl.delay = 0;
            p.sound = Some(Sound {
                asc,
                stsd: t.stsd.clone(),
                timescale: t.timescale,
                tpl: Some(tpl),
                tag,
                hints,
                fits,
            });
        }
    }
    p
}

pub(super) fn from_scraps(d: &[u8], from: usize, to: usize) -> Profile {
    let mut p = Profile::default();
    let hay = d.get(from..to.min(d.len())).unwrap_or(&[]);
    for (i, w) in hay.windows(4).enumerate() {
        let at = from + i;
        if at < 4 {
            continue;
        }
        let kind: [u8; 4] = [w[0], w[1], w[2], w[3]];
        let Some(a) = super::boxes::head(d, at - 4, to) else { continue };
        match &kind {
            b"avcC" | b"hvcC" if p.picture.is_none() => {
                let codec = if &kind == b"avcC" { Codec::Avc } else { Codec::Hevc };
                if let Some((ls, params)) = super::index::config(&d[a.body..a.end], codec) {
                    if params.known() {
                        p.picture = Some(Picture {
                            codec,
                            ls,
                            params,
                            stsd: Vec::new(),
                            timescale: 0,
                            dur: 0,
                            tpl: None,
                        });
                    }
                }
            }
            b"esds" if p.sound.is_none() => {
                if let Some(asc) = esds_scrap(d, &a) {
                    p.sound = Some(Sound {
                        stsd: Vec::new(),
                        timescale: asc.rate,
                        asc,
                        tpl: None,
                        tag: 0,
                        hints: Hints::default(),
                        fits: true,
                    });
                }
            }
            _ => {}
        }
    }
    p
}

fn esds_scrap(d: &[u8], a: &super::boxes::Atom) -> Option<Asc> {
    let body = d.get(a.body..a.end)?;
    let at = body.windows(1).position(|w| w[0] == 5)?;
    let mut p = at + 1;
    let mut len = 0usize;
    for _ in 0..4 {
        let b = *body.get(p)?;
        p += 1;
        len = (len << 7) | (b & 0x7f) as usize;
        if b & 0x80 == 0 {
            break;
        }
    }
    let asc = Asc::parse(body.get(p..p + len)?)?;
    asc.plain().then_some(asc)
}

fn quick(codec: Codec, d: &[u8], q: usize, ls: usize, to: usize) -> bool {
    let Some(n) = be(d, q, ls) else { return false };
    let n = n as usize;
    if n < 2 || q + ls + n > to {
        return false;
    }
    let h = d[q + ls];
    if h & 0x80 != 0 {
        return false;
    }
    match codec {
        Codec::Avc => matches!(h & 31, 1 | 5 | 6 | 7 | 8 | 9),
        Codec::Hevc => {
            let h2 = d[q + ls + 1];
            h & 1 == 0 && h2 >> 3 == 0 && h2 & 7 != 0 && matches!((h >> 1) & 63, 0..=9 | 16..=21 | 32..=35 | 39)
        }
    }
}

fn find_next(d: &[u8], from: usize, to: usize, ls: usize, params: &mut Params) -> Option<Pic> {
    let mut q = from;
    while q + ls + 2 <= to {
        if quick(params.codec, d, q, ls, to) {
            let mut trial = params.clone();
            if let Some(pic) = picture(d, q, to, ls, &mut trial) {
                let mut after = trial.clone();
                let any = Shape { channels: 0, rate: 0, tag: 0 };
                let confirmed = pic.strong
                    || pic.end == to
                    || pic.nals >= 2
                    || d.get(pic.end..to).is_some_and(|rest| aac::head(rest, &any).is_some())
                    || picture(d, pic.end, to, ls, &mut after).is_some();
                if confirmed {
                    *params = trial;
                    return Some(pic);
                }
            }
        }
        q += 1;
    }
    None
}

enum Item {
    Pic(Pic),
    Gap(usize, usize),
}

fn walk(d: &[u8], from: usize, to: usize, ls: usize, params: &mut Params, most: usize) -> Vec<Item> {
    let mut items = Vec::new();
    let mut p = from;
    let mut pics = 0;
    while p < to && pics < most {
        if let Some(pic) = picture(d, p, to, ls, params) {
            p = pic.end;
            items.push(Item::Pic(pic));
            pics += 1;
            continue;
        }
        match find_next(d, p + 1, to, ls, params) {
            Some(pic) => {
                items.push(Item::Gap(p, pic.start));
                p = pic.end;
                items.push(Item::Pic(pic));
                pics += 1;
            }
            None => {
                items.push(Item::Gap(p, to));
                p = to;
            }
        }
    }
    items
}

const RATES: [(u32, u32); 13] = [
    (24000, 1001),
    (24, 1),
    (25, 1),
    (30000, 1001),
    (30, 1),
    (48, 1),
    (50, 1),
    (60000, 1001),
    (60, 1),
    (15, 1),
    (12, 1),
    (10, 1),
    (120, 1),
];

fn snap(fps: f64) -> Option<(u32, u32)> {
    RATES
        .iter()
        .copied()
        .min_by(|a, b| {
            let fa = (a.0 as f64 / a.1 as f64 - fps).abs();
            let fb = (b.0 as f64 / b.1 as f64 - fps).abs();
            fa.partial_cmp(&fb).unwrap_or(std::cmp::Ordering::Equal)
        })
        .filter(|r| ((r.0 as f64 / r.1 as f64) - fps).abs() / fps < 0.03)
}

fn clock(num: u32, den: u32) -> (u32, u32) {
    let (num, den) = if den > 0 && num % den == 0 { (num / den, 1) } else { (num, den) };
    if den == 1 && 90000 % num.max(1) == 0 {
        (90000, 90000 / num.max(1))
    } else {
        (num, den)
    }
}

pub(super) struct Region {
    pub from: usize,
    pub to: usize,
}

pub(super) fn rebuild(d: &[u8], region: &Region, own: Option<&Profile>, reference: Option<&Profile>, ftyp: Option<Vec<u8>>) -> Option<Saved> {
    let (from, to) = (region.from, region.to.min(d.len()));
    if from >= to {
        return None;
    }
    let mut said: Vec<String> = Vec::new();
    let mut vsaid: Vec<String> = Vec::new();
    let pic_prof = own.and_then(|p| p.picture.clone()).map(|p| (p, "its own damaged index")).or_else(|| reference.and_then(|p| p.picture.clone()).map(|p| (p, "the working video")));
    let sound_prof = own.and_then(|p| p.sound.clone()).map(|p| (p, "its own damaged index")).or_else(|| reference.and_then(|p| p.sound.clone()).map(|p| (p, "the working video")));
    let mut options: Vec<(Codec, usize, Params)> = Vec::new();
    if let Some((p, _)) = &pic_prof {
        options.push((p.codec, p.ls, p.params.clone()));
    }
    for c in [Codec::Avc, Codec::Hevc] {
        if !options.iter().any(|o| o.0 == c) {
            options.push((c, 4, Params::new(c)));
        }
    }
    let probe_to = to.min(from + (8 << 20));
    let mut best: Option<(usize, usize)> = None;
    for (i, (_, ls, params)) in options.iter().enumerate() {
        let mut p = params.clone();
        let items = walk(d, from, probe_to, *ls, &mut p, 60);
        let n = items.iter().filter(|it| matches!(it, Item::Pic(_))).count();
        if n >= 3 && best.is_none_or(|b| n > b.1) {
            best = Some((i, n));
        }
        if n >= 30 && i == 0 {
            break;
        }
    }
    let mut params;
    let ls;
    let codec;
    let items: Vec<Item> = match best {
        Some((i, _)) => {
            codec = options[i].0;
            ls = options[i].1;
            params = options[i].2.clone();
            if pic_prof.as_ref().is_some_and(|p| p.0.codec != codec) {
                said.push("*the second video is of another kind, so it could not help with the picture".into());
            }
            walk(d, from, to, ls, &mut params, usize::MAX)
        }
        None => {
            codec = Codec::Avc;
            ls = 4;
            params = Params::new(codec);
            vec![Item::Gap(from, to)]
        }
    };
    let use_prof = pic_prof.as_ref().filter(|p| p.0.codec == codec && p.0.ls == ls);
    let pics: Vec<&Pic> = items
        .iter()
        .filter_map(|it| match it {
            Item::Pic(p) => Some(p),
            _ => None,
        })
        .collect();
    let gaps: Vec<(usize, usize, usize)> = {
        let mut n = 0;
        let mut v = Vec::new();
        for it in &items {
            match it {
                Item::Pic(_) => n += 1,
                Item::Gap(a, b) => v.push((*a, *b, n)),
            }
        }
        v
    };
    let mut shape: Option<Shape> = None;
    let mut hints = Hints::default();
    let mut sound_from = None;
    if let Some((s, src)) = &sound_prof {
        shape = Some(Shape {
            channels: s.asc.channels,
            rate: s.asc.rate,
            tag: s.tag,
        });
        hints = s.hints;
        sound_from = Some(*src);
        if !s.fits {
            said.push("the working video's sound does not follow the usual layout, so finding the sound was harder".into());
        }
    } else {
        let mut best_ch = (0usize, 0u32);
        for ch in [2u32, 1] {
            let sh = Shape { channels: ch, rate: 0, tag: 0 };
            let tiled = gaps
                .iter()
                .filter(|g| g.1 > g.0)
                .take(12)
                .filter(|g| aac::split(d, g.0, g.1.min(g.0 + (1 << 20)), &sh, None, &Hints::default(), None).lost.is_none())
                .count();
            if tiled > best_ch.0 {
                best_ch = (tiled, ch);
            }
        }
        if best_ch.0 > 0 {
            shape = Some(Shape {
                channels: best_ch.1,
                rate: 0,
                tag: 0,
            });
        }
    }
    let pass = |hints: &Hints, sh: &Shape| -> Vec<aac::Split> {
        let mut out = Vec::new();
        let mut prev = None;
        for g in &gaps {
            let s = aac::split(d, g.0, g.1, sh, None, hints, prev);
            if let Some(h) = aac::last_head(d, &s, sh) {
                prev = Some(h);
            }
            out.push(s);
        }
        out
    };
    let mut first_pass: Vec<aac::Split> = Vec::new();
    let mut widest = 0u32;
    if let Some(sh) = &shape {
        first_pass = pass(&hints, sh);
        let frames: Vec<(usize, usize)> = first_pass.iter().flat_map(|s| s.frames.iter().copied()).collect();
        if sound_prof.is_none() {
            hints = aac::learn(d, &frames, sh);
            first_pass = pass(&hints, sh);
        }
        for s in &first_pass {
            for f in &s.frames {
                if let Some(h) = aac::head(&d[f.0..f.1], sh).filter(|h| h.window != 2) {
                    widest = widest.max(h.max_sfb);
                }
            }
        }
    }
    let audio_count: usize = first_pass.iter().map(|s| s.frames.len()).sum();
    let have_params = params.known() && pics.iter().any(|p| p.strong);
    let sps_fps = params.first_sps().and_then(|s| s.fps);
    let mut rate = shape.map(|s| s.rate).filter(|&r| r > 0);
    let mut fps: Option<(u32, u32)> = None;
    if let Some((p, src)) = use_prof.filter(|p| p.0.dur > 0 && p.0.timescale > 0) {
        fps = Some((p.timescale, p.dur));
        vsaid.push(format!("frame rate taken from {src}"));
    } else if let Some((n, d2)) = sps_fps {
        let (ts, dur) = clock(n, d2);
        fps = Some((ts, dur));
        vsaid.push("frame rate taken from the picture settings".into());
    }
    if rate.is_none() && widest > 49 {
        rate = Some(32000);
        said.push("sound sample rate 32000 worked out from the sound's frequency bands".into());
    }
    if rate.is_none() && audio_count > 0 {
        if let (Some((ts, dur)), false) = (fps, pics.is_empty()) {
            let secs = pics.len() as f64 * dur as f64 / ts as f64;
            let r = nearest_rate(audio_count as f64 * 1024.0 / secs);
            rate = Some(r);
            said.push(format!("sound sample rate {r} worked out from the number of sound and picture frames"));
        } else {
            rate = Some(48000);
            said.push("*the speed of the sound had to be guessed".into());
        }
    }
    if fps.is_none() && !pics.is_empty() {
        if let (Some(r), true) = (rate, audio_count > 0) {
            let secs = audio_count as f64 * 1024.0 / r as f64;
            if let Some((n, d2)) = snap(pics.len() as f64 / secs) {
                fps = Some(clock(n, d2));
                vsaid.push(format!("frame rate {:.3} worked out from the number of sound and picture frames", n as f64 / d2 as f64));
            }
        }
        if fps.is_none() {
            fps = Some((90000, 3000));
            vsaid.push("*the speed of the picture had to be guessed".into());
        }
    }
    let rate = rate.unwrap_or(48000);
    let (vts, vdur) = fps.unwrap_or((90000, 3000));
    let frame_secs = vdur as f64 / vts as f64;
    let per_sec = rate as f64 / 1024.0;
    let mut splits: Vec<aac::Split> = Vec::new();
    if let Some(sh) = &shape {
        let mut residuals: Vec<f64> = Vec::new();
        let mut cum = 0usize;
        for (g, s) in gaps.iter().zip(&first_pass) {
            cum += s.frames.len();
            if s.lost.is_none() {
                residuals.push(cum as f64 - g.2 as f64 * frame_secs * per_sec);
            }
        }
        residuals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let off = residuals.get(residuals.len() / 2).copied().unwrap_or(0.0);
        let mut cum = 0usize;
        let mut prev = None;
        for (g, s) in gaps.iter().zip(first_pass) {
            if pics.is_empty() {
                splits.push(s);
                continue;
            }
            let expect = (g.2 as f64 * frame_secs * per_sec + off).round() as i64 - cum as i64;
            let target = expect.max(0) as usize;
            let slack = 1 + target / 8;
            let again = aac::split(d, g.0, g.1, sh, Some(&Want { target, slack }), &hints, prev);
            let chosen = if again.lost.is_none() || s.lost.is_some() { again } else { s };
            cum += chosen.frames.len();
            if let Some(h) = aac::last_head(d, &chosen, sh) {
                prev = Some(h);
            }
            splits.push(chosen);
        }
    }
    let shape_ch = shape.map_or(2, |s| s.channels);
    let tag = shape.map_or(0, |s| s.tag);
    let sound_bytes: usize = splits.iter().flat_map(|s| s.frames.iter()).map(|f| f.1 - f.0).sum();
    let pic_bytes: usize = pics.iter().map(|p| p.end - p.start).sum();
    let total_time = if !pics.is_empty() {
        pics.len() as f64 * frame_secs
    } else {
        audio_count as f64 / per_sec
    };
    let byte_rate = if total_time > 0.0 { (sound_bytes + pic_bytes) as f64 / total_time } else { 0.0 };
    let mut video = OutTrack {
        id: 1,
        sound: false,
        timescale: vts,
        tkhd: None,
        hdlr: None,
        mhd: None,
        mdhd: None,
        stsd: Vec::new(),
        width: 0,
        height: 0,
        samples: Vec::new(),
        delay: 0,
        media_time: 0,
    };
    if let Some((p, _)) = use_prof {
        if let Some(t) = &p.tpl {
            video = t.clone();
            video.id = 1;
            video.timescale = vts;
            video.media_time = 0;
        }
    }
    let mut sound = OutTrack {
        id: 2,
        sound: true,
        timescale: rate,
        tkhd: None,
        hdlr: None,
        mhd: None,
        mdhd: None,
        stsd: Vec::new(),
        width: 0,
        height: 0,
        samples: Vec::new(),
        delay: 0,
        media_time: 0,
    };
    if let Some((s, _)) = &sound_prof {
        if let Some(t) = &s.tpl {
            sound = t.clone();
            sound.id = 2;
        }
        sound.timescale = s.timescale.max(1);
    }
    let sound_frame = if sound.timescale == rate { 1024 } else { (1024u64 * sound.timescale as u64 / rate as u64) as u32 };
    let mut need_key = true;
    let mut restart = false;
    let mut order = Order::new();
    let mut pocs: Vec<Option<(usize, i64)>> = Vec::new();
    let mut lost_pictures = 0usize;
    let mut lost_bytes = 0usize;
    let mut silenced = 0usize;
    let mut gap_index = 0usize;
    let mut walk_params = use_prof.map_or_else(|| Params::new(codec), |p| p.0.params.clone());
    let lose_time = |video: &mut OutTrack, sound: &mut OutTrack, secs: f64, silenced: &mut usize, at: u64| {
        let frames = (secs / frame_secs).round() as u32;
        if let Some(last) = video.samples.last_mut() {
            last.dur = last.dur.saturating_add(frames.saturating_mul(vdur));
        } else {
            video.delay += frames as u64 * vdur as u64;
        }
        if shape.is_some() {
            let n = (secs * per_sec).round() as usize;
            for _ in 0..n.min(100_000) {
                sound.samples.push(OutSample {
                    data: Data::Own(aac::silent(shape_ch, tag)),
                    dur: sound_frame,
                    cto: 0,
                    key: true,
                    desc: 1,
                    order: at,
                });
                *silenced += 1;
            }
        }
    };
    for it in &items {
        match it {
            Item::Pic(pic) => {
                for n in super::nal::nals(&d[pic.start..pic.end], ls) {
                    if super::nal::is_param(codec, n) {
                        walk_params.add(n);
                    }
                }
                let mut keep = true;
                if need_key {
                    if pic.key {
                        need_key = false;
                        restart = true;
                        order.restart();
                    } else {
                        keep = false;
                    }
                } else if restart && codec == Codec::Hevc && super::nal::hevc_rasl(pic.t) {
                    keep = false;
                } else if !pic.key {
                    restart = false;
                }
                if !keep {
                    lost_pictures += 1;
                    match video.samples.last_mut() {
                        Some(last) => last.dur = last.dur.saturating_add(vdur),
                        None => video.delay += vdur as u64,
                    }
                    continue;
                }
                pocs.push(order.next(codec, pic, &walk_params));
                video.samples.push(OutSample {
                    data: Data::At(pic.start as u64, (pic.end - pic.start) as u32),
                    dur: vdur,
                    cto: 0,
                    key: pic.key,
                    desc: 1,
                    order: pic.start as u64,
                });
            }
            Item::Gap(a, b) => {
                let split = splits.get(gap_index);
                gap_index += 1;
                match split {
                    Some(s) => {
                        let mut frames = s.frames.iter().peekable();
                        let lost = s.lost.filter(|l| l.1 > l.0);
                        while let Some(&&(fa, fb)) = frames.peek() {
                            if lost.is_some_and(|l| fa >= l.1) {
                                break;
                            }
                            sound.samples.push(OutSample {
                                data: Data::At(fa as u64, (fb - fa) as u32),
                                dur: sound_frame,
                                cto: 0,
                                key: true,
                                desc: 1,
                                order: fa as u64,
                            });
                            frames.next();
                        }
                        if let Some(l) = lost {
                            let n = l.1 - l.0;
                            if n >= 64 {
                                lost_bytes += n;
                                need_key = true;
                                if byte_rate > 0.0 && l.1 < to {
                                    lose_time(&mut video, &mut sound, n as f64 / byte_rate, &mut silenced, l.0 as u64);
                                }
                            }
                        }
                        for &(fa, fb) in frames {
                            sound.samples.push(OutSample {
                                data: Data::At(fa as u64, (fb - fa) as u32),
                                dur: sound_frame,
                                cto: 0,
                                key: true,
                                desc: 1,
                                order: fa as u64,
                            });
                        }
                    }
                    None => {
                        let n = b - a;
                        if n >= 64 {
                            lost_bytes += n;
                            need_key = true;
                            if byte_rate > 0.0 && *b < to {
                                lose_time(&mut video, &mut sound, n as f64 / byte_rate, &mut silenced, *a as u64);
                            }
                        }
                    }
                }
            }
        }
    }
    let mut order_known = true;
    if !video.samples.is_empty() {
        let mut periods: Vec<(usize, usize)> = Vec::new();
        for (i, p) in pocs.iter().enumerate() {
            match p {
                Some((per, _)) => match periods.last_mut() {
                    Some(last) if pocs[last.0].map(|x| x.0) == Some(*per) => last.1 = i + 1,
                    _ => periods.push((i, i + 1)),
                },
                None => order_known = false,
            }
        }
        if order_known {
            let mut rank = vec![0i64; pocs.len()];
            for &(a, b) in &periods {
                let mut idx: Vec<usize> = (a..b).collect();
                idx.sort_by_key(|&i| pocs[i].map_or(0, |x| x.1));
                for (r, &i) in idx.iter().enumerate() {
                    rank[i] = (a + r) as i64;
                }
            }
            let shift = (0..pocs.len()).map(|i| i as i64 - rank[i]).max().unwrap_or(0).max(0);
            for (i, s) in video.samples.iter_mut().enumerate() {
                s.cto = ((rank[i] - i as i64 + shift) * vdur as i64) as i32;
            }
            video.media_time = shift * vdur as i64;
        } else {
            vsaid.push("*the order of some pictures had to be guessed".into());
        }
    }
    let mut tracks = Vec::new();
    let mut parts = Vec::new();
    if !video.samples.is_empty() {
        if have_params || use_prof.is_some() {
            let changed = use_prof.is_none_or(|p| p.0.params.sps.iter().map(|s| &s.raw).ne(walk_params.sps.iter().map(|s| &s.raw)));
            if let (Some((p, src)), false) = (use_prof.filter(|p| !p.0.stsd.is_empty()), changed) {
                video.stsd = p.stsd.clone();
                vsaid.push(format!("picture settings taken from {src}"));
            } else {
                let sps = walk_params.first_sps()?;
                video.stsd = picture_entry(&walk_params, sps.width, sps.height)?;
                video.width = sps.width;
                video.height = sps.height;
                vsaid.push("picture settings found inside the media data".into());
            }
            parts.push(format!("{} pictures", video.samples.len()));
            said.append(&mut vsaid);
            tracks.push(video);
        } else {
            said.push("*the picture needs a working video from the same camera as a second file".into());
        }
    }
    if !sound.samples.is_empty() {
        if let Some((s, _)) = &sound_prof {
            sound.stsd = s.stsd.clone();
            if sound.stsd.is_empty() {
                let asc = Asc::build(rate, shape_ch);
                sound.stsd = sound_entry(&asc.raw, shape_ch, rate);
            }
            if let Some(src) = sound_from {
                said.push(format!("sound settings taken from {src}"));
            }
        } else {
            let asc = Asc::build(rate, shape_ch);
            sound.stsd = sound_entry(&asc.raw, shape_ch, rate);
            said.push(format!("sound taken as plain AAC with {} channel{}", shape_ch, if shape_ch == 1 { "" } else { "s" }));
            said.push("any start-up delay of the sound was not known, so it may be a few hundredths of a second late".into());
        }
        parts.push(format!("{} pieces of sound", sound.samples.len()));
        tracks.push(sound);
    }
    if tracks.is_empty() {
        return None;
    }
    if tracks.iter().all(|t| t.samples.iter().all(|s| matches!(s.data, Data::Own(_)))) {
        return None;
    }
    let covered = pic_bytes + sound_bytes;
    if covered * 3 < (to - from) {
        return None;
    }
    if tracks.len() == 1 {
        if tracks[0].sound && !pics.is_empty() {
        } else if !tracks[0].sound {
            said.push("*no sound was found".into());
        }
    }
    let ftyp = ftyp.or_else(|| reference.and_then(|r| r.ftyp.clone())).unwrap_or_else(|| super::write::ftyp(false));
    let out = write(d, &ftyp, &tracks)?;
    let mut note = format!("{} saved", parts.join(" and "));
    if lost_pictures > 0 {
        note += &format!("; {lost_pictures} damaged pictures were left out");
    }
    if silenced > 0 {
        note += &format!("; {silenced} missing pieces of sound are silent now");
    }
    let _ = lost_bytes;
    for line in said.iter().filter(|line| line.starts_with('*')) {
        note += "; ";
        note += &line[1..];
    }
    Some(Saved { out, note })
}
