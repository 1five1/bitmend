use super::bits::unescape;
use super::boxes::Out;
use super::nal::{Codec, Params};

#[derive(Clone)]
pub(super) enum Data {
    At(u64, u32),
    Own(Vec<u8>),
}
impl Data {
    fn len(&self) -> u64 {
        match self {
            Data::At(_, n) => *n as u64,
            Data::Own(v) => v.len() as u64,
        }
    }
}

#[derive(Clone)]
pub(super) struct OutSample {
    pub data: Data,
    pub dur: u32,
    pub cto: i32,
    pub key: bool,
    pub desc: u32,
    pub order: u64,
}

#[derive(Clone)]
pub(super) struct OutTrack {
    pub id: u32,
    pub sound: bool,
    pub timescale: u32,
    pub tkhd: Option<Vec<u8>>,
    pub hdlr: Option<Vec<u8>>,
    pub mhd: Option<Vec<u8>>,
    pub mdhd: Option<Vec<u8>>,
    pub stsd: Vec<u8>,
    pub width: u32,
    pub height: u32,
    pub samples: Vec<OutSample>,
    pub delay: u64,
    pub media_time: i64,
}

fn put_box(o: &mut Out, raw: &[u8]) {
    o.bytes(raw)
}

fn patch_u(raw: &mut [u8], at: usize, v: u64, wide: bool) {
    if wide {
        if let Some(s) = raw.get_mut(at..at + 8) {
            s.copy_from_slice(&v.to_be_bytes());
        }
    } else if let Some(s) = raw.get_mut(at..at + 4) {
        s.copy_from_slice(&(v.min(u32::MAX as u64) as u32).to_be_bytes());
    }
}

fn tkhd(o: &mut Out, t: &OutTrack, duration: u64) {
    if let Some(raw) = t.tkhd.as_ref().filter(|r| r.len() >= 92) {
        let mut raw = raw.clone();
        let v1 = raw[8] == 1;
        if v1 && raw.len() >= 104 {
            patch_u(&mut raw, 8 + 20, t.id as u64, false);
            patch_u(&mut raw, 8 + 28, duration, true);
        } else if !v1 {
            patch_u(&mut raw, 8 + 12, t.id as u64, false);
            patch_u(&mut raw, 8 + 20, duration, false);
        }
        raw[11] |= 1;
        return put_box(o, &raw);
    }
    let at = o.full(b"tkhd", 0, 3);
    o.u32(0);
    o.u32(0);
    o.u32(t.id);
    o.u32(0);
    o.u32(duration.min(u32::MAX as u64) as u32);
    o.zeros(8);
    o.u16(0);
    o.u16(if t.sound { 1 } else { 0 });
    o.u16(if t.sound { 0x0100 } else { 0 });
    o.u16(0);
    for v in [0x10000u32, 0, 0, 0, 0x10000, 0, 0, 0, 0x4000_0000] {
        o.u32(v);
    }
    o.u32(if t.sound { 0 } else { t.width << 16 });
    o.u32(if t.sound { 0 } else { t.height << 16 });
    o.close(at);
}

fn mdhd(o: &mut Out, t: &OutTrack, duration: u64) {
    if let Some(raw) = t.mdhd.as_ref().filter(|r| r.len() >= 32) {
        let mut raw = raw.clone();
        if raw[8] == 1 && raw.len() >= 44 {
            patch_u(&mut raw, 8 + 20, t.timescale as u64, false);
            patch_u(&mut raw, 8 + 24, duration, true);
        } else {
            patch_u(&mut raw, 8 + 12, t.timescale as u64, false);
            patch_u(&mut raw, 8 + 16, duration, false);
        }
        return put_box(o, &raw);
    }
    let at = o.full(b"mdhd", 0, 0);
    o.u32(0);
    o.u32(0);
    o.u32(t.timescale);
    o.u32(duration.min(u32::MAX as u64) as u32);
    o.u16(0x55c4);
    o.u16(0);
    o.close(at);
}

fn runs<T: PartialEq + Copy>(v: impl Iterator<Item = T>) -> Vec<(u32, T)> {
    let mut out: Vec<(u32, T)> = Vec::new();
    for x in v {
        match out.last_mut() {
            Some((n, y)) if *y == x => *n += 1,
            _ => out.push((1, x)),
        }
    }
    out
}

fn stbl(o: &mut Out, t: &OutTrack, offsets: &[u64]) {
    let at = o.open(b"stbl");
    put_box(o, &t.stsd);
    let s = o.full(b"stts", 0, 0);
    let r = runs(t.samples.iter().map(|x| x.dur));
    o.u32(r.len() as u32);
    for (n, v) in r {
        o.u32(n);
        o.u32(v);
    }
    o.close(s);
    if t.samples.iter().any(|x| x.cto != 0) {
        let neg = t.samples.iter().any(|x| x.cto < 0);
        let s = o.full(b"ctts", if neg { 1 } else { 0 }, 0);
        let r = runs(t.samples.iter().map(|x| x.cto));
        o.u32(r.len() as u32);
        for (n, v) in r {
            o.u32(n);
            o.u32(v as u32);
        }
        o.close(s);
    }
    if t.samples.iter().any(|x| !x.key) {
        let s = o.full(b"stss", 0, 0);
        let keys: Vec<u32> = t.samples.iter().enumerate().filter(|(_, x)| x.key).map(|(i, _)| i as u32 + 1).collect();
        o.u32(keys.len() as u32);
        for k in keys {
            o.u32(k);
        }
        o.close(s);
    }
    let s = o.full(b"stsc", 0, 0);
    let r = runs(t.samples.iter().map(|x| x.desc.max(1)));
    o.u32(r.len() as u32);
    let mut chunk = 1;
    for (n, desc) in r {
        o.u32(chunk);
        o.u32(1);
        o.u32(desc);
        chunk += n;
    }
    o.close(s);
    let s = o.full(b"stsz", 0, 0);
    o.u32(0);
    o.u32(t.samples.len() as u32);
    for x in &t.samples {
        o.u32(x.data.len() as u32);
    }
    o.close(s);
    let wide = offsets.iter().any(|&v| v > u32::MAX as u64);
    let s = o.full(if wide { b"co64" } else { b"stco" }, 0, 0);
    o.u32(offsets.len() as u32);
    for &v in offsets {
        if wide {
            o.u64(v)
        } else {
            o.u32(v as u32)
        }
    }
    o.close(s);
    o.close(at);
}

fn moov(tracks: &[OutTrack], offsets: &[Vec<u64>]) -> Vec<u8> {
    let mut o = Out::new();
    let scale = 1000u64;
    let lengths: Vec<u64> = tracks
        .iter()
        .map(|t| {
            let media: u64 = t.samples.iter().map(|s| s.dur as u64).sum();
            let ts = t.timescale.max(1) as u64;
            (media.saturating_sub(t.media_time.max(0) as u64) + t.delay) * scale / ts
        })
        .collect();
    let at = o.open(b"moov");
    let m = o.full(b"mvhd", 0, 0);
    o.u32(0);
    o.u32(0);
    o.u32(scale as u32);
    o.u32(lengths.iter().copied().max().unwrap_or(0).min(u32::MAX as u64) as u32);
    o.u32(0x10000);
    o.u16(0x100);
    o.zeros(10);
    for v in [0x10000u32, 0, 0, 0, 0x10000, 0, 0, 0, 0x4000_0000] {
        o.u32(v);
    }
    o.zeros(24);
    o.u32(tracks.iter().map(|t| t.id).max().unwrap_or(0) + 1);
    o.close(m);
    for (i, t) in tracks.iter().enumerate() {
        let media: u64 = t.samples.iter().map(|s| s.dur as u64).sum();
        let ts = t.timescale.max(1) as u64;
        let tr = o.open(b"trak");
        tkhd(&mut o, t, lengths[i]);
        if t.delay > 0 || t.media_time != 0 {
            let e = o.open(b"edts");
            let l = o.full(b"elst", 0, 0);
            o.u32(if t.delay > 0 { 2 } else { 1 });
            if t.delay > 0 {
                o.u32((t.delay * scale / ts) as u32);
                o.u32(u32::MAX);
                o.u32(0x10000);
            }
            o.u32((media.saturating_sub(t.media_time.max(0) as u64) * scale / ts) as u32);
            o.u32(t.media_time.max(0) as u32);
            o.u32(0x10000);
            o.close(l);
            o.close(e);
        }
        let md = o.open(b"mdia");
        mdhd(&mut o, t, media);
        match &t.hdlr {
            Some(h) => put_box(&mut o, h),
            None => {
                let h = o.full(b"hdlr", 0, 0);
                o.u32(0);
                o.bytes(if t.sound { b"soun" } else { b"vide" });
                o.zeros(12);
                o.bytes(if t.sound { b"SoundHandler\0" } else { b"VideoHandler\0" });
                o.close(h);
            }
        }
        let mi = o.open(b"minf");
        match &t.mhd {
            Some(h) if !h.is_empty() => put_box(&mut o, h),
            _ if t.sound => {
                let h = o.full(b"smhd", 0, 0);
                o.u32(0);
                o.close(h);
            }
            _ => {
                let h = o.full(b"vmhd", 0, 1);
                o.zeros(8);
                o.close(h);
            }
        }
        let di = o.open(b"dinf");
        let dr = o.full(b"dref", 0, 0);
        o.u32(1);
        let u = o.full(b"url ", 0, 1);
        o.close(u);
        o.close(dr);
        o.close(di);
        stbl(&mut o, t, &offsets[i]);
        o.close(mi);
        o.close(md);
        o.close(tr);
    }
    o.close(at);
    o.d
}

pub(super) fn write(d: &[u8], ftyp: &[u8], tracks: &[OutTrack]) -> Option<Vec<u8>> {
    let mut order: Vec<(u64, usize, usize)> = Vec::new();
    for (ti, t) in tracks.iter().enumerate() {
        for (si, s) in t.samples.iter().enumerate() {
            order.push((s.order, ti, si));
        }
    }
    order.sort();
    let total: u64 = tracks.iter().flat_map(|t| t.samples.iter()).map(|s| s.data.len()).sum();
    let mdat_head = if total + 8 > u32::MAX as u64 { 16 } else { 8 };
    let mut rel: Vec<Vec<u64>> = tracks.iter().map(|t| vec![0; t.samples.len()]).collect();
    let mut at = 0u64;
    for &(_, ti, si) in &order {
        rel[ti][si] = at;
        at += tracks[ti].samples[si].data.len();
    }
    let first = moov(tracks, &rel);
    let base = (ftyp.len() + first.len() + mdat_head) as u64;
    let shifted: Vec<Vec<u64>> = rel.iter().map(|v| v.iter().map(|x| x + base).collect()).collect();
    let mut m = moov(tracks, &shifted);
    if m.len() != first.len() {
        let base = (ftyp.len() + m.len() + mdat_head) as u64;
        let shifted: Vec<Vec<u64>> = rel.iter().map(|v| v.iter().map(|x| x + base).collect()).collect();
        m = moov(tracks, &shifted);
    }
    let mut out = Vec::with_capacity(ftyp.len() + m.len() + mdat_head + total as usize);
    out.extend_from_slice(ftyp);
    out.extend_from_slice(&m);
    if mdat_head == 16 {
        out.extend_from_slice(&1u32.to_be_bytes());
        out.extend_from_slice(b"mdat");
        out.extend_from_slice(&(total + 16).to_be_bytes());
    } else {
        out.extend_from_slice(&((total + 8) as u32).to_be_bytes());
        out.extend_from_slice(b"mdat");
    }
    for &(_, ti, si) in &order {
        match &tracks[ti].samples[si].data {
            Data::At(p, n) => out.extend_from_slice(d.get(*p as usize..(*p as usize).checked_add(*n as usize)?)?),
            Data::Own(v) => out.extend_from_slice(v),
        }
    }
    Some(out)
}

pub(super) fn ftyp(mov: bool) -> Vec<u8> {
    let mut o = Out::new();
    let at = o.open(b"ftyp");
    if mov {
        o.bytes(b"qt  ");
        o.u32(0x200);
        o.bytes(b"qt  ");
    } else {
        o.bytes(b"isom");
        o.u32(0x200);
        for b in [b"isom", b"iso2", b"avc1", b"mp41"] {
            o.bytes(b);
        }
    }
    o.close(at);
    o.d
}

fn esds(o: &mut Out, asc: &[u8]) {
    let at = o.full(b"esds", 0, 0);
    let dec_len = 13 + 2 + asc.len();
    o.u8(3);
    o.u8((3 + 2 + dec_len + 3) as u8);
    o.u16(1);
    o.u8(0);
    o.u8(4);
    o.u8(dec_len as u8);
    o.u8(0x40);
    o.u8(0x15);
    o.zeros(3);
    o.u32(0);
    o.u32(0);
    o.u8(5);
    o.u8(asc.len() as u8);
    o.bytes(asc);
    o.u8(6);
    o.u8(1);
    o.u8(2);
    o.close(at);
}

pub(super) fn sound_entry(asc: &[u8], channels: u32, rate: u32) -> Vec<u8> {
    let mut o = Out::new();
    let s = o.full(b"stsd", 0, 0);
    o.u32(1);
    let at = o.open(b"mp4a");
    o.zeros(6);
    o.u16(1);
    o.zeros(8);
    o.u16(channels as u16);
    o.u16(16);
    o.u16(0);
    o.u16(0);
    o.u32(if rate <= 0xffff { rate << 16 } else { 0 });
    esds(&mut o, asc);
    o.close(at);
    o.close(s);
    o.d
}

fn nal_list(o: &mut Out, list: &[&[u8]]) {
    for n in list {
        o.u16(n.len() as u16);
        o.bytes(n);
    }
}

pub(super) fn picture_entry(params: &Params, width: u32, height: u32) -> Option<Vec<u8>> {
    let sps = params.first_sps()?;
    let pps: Vec<&[u8]> = params.pps.iter().map(|p| p.raw.as_slice()).collect();
    let sps_list: Vec<&[u8]> = params.sps.iter().map(|s| s.raw.as_slice()).collect();
    let mut o = Out::new();
    let s = o.full(b"stsd", 0, 0);
    o.u32(1);
    let at = o.open(if params.codec == Codec::Avc { b"avc1" } else { b"hvc1" });
    o.zeros(6);
    o.u16(1);
    o.zeros(16);
    o.u16(width as u16);
    o.u16(height as u16);
    o.u32(0x0048_0000);
    o.u32(0x0048_0000);
    o.u32(0);
    o.u16(1);
    o.zeros(32);
    o.u16(0x18);
    o.u16(0xffff);
    match params.codec {
        Codec::Avc => {
            let raw = &sps.raw;
            if raw.len() < 4 {
                return None;
            }
            let c = o.open(b"avcC");
            o.u8(1);
            o.bytes(&raw[1..4]);
            o.u8(0xff);
            o.u8(0xe0 | sps_list.len() as u8);
            nal_list(&mut o, &sps_list);
            o.u8(pps.len() as u8);
            nal_list(&mut o, &pps);
            if [100, 110, 122, 144].contains(&sps.profile) {
                o.u8(0xfc | sps.chroma as u8);
                o.u8(0xf8 | (sps.depth_luma - 8) as u8);
                o.u8(0xf8 | (sps.depth_chroma - 8) as u8);
                o.u8(0);
            }
            o.close(c);
        }
        Codec::Hevc => {
            let r = unescape(sps.raw.get(2..)?, 64);
            if r.len() < 13 {
                return None;
            }
            let c = o.open(b"hvcC");
            o.u8(1);
            o.bytes(&r[1..13]);
            o.u16(0xf000);
            o.u8(0xfc);
            o.u8(0xfc | sps.chroma as u8);
            o.u8(0xf8 | (sps.depth_luma - 8) as u8);
            o.u8(0xf8 | (sps.depth_chroma - 8) as u8);
            o.u16(0);
            let layers = ((r[0] >> 1) & 7) + 1;
            o.u8((layers << 3) | ((r[0] & 1) << 2) | 3);
            let vps: Vec<&[u8]> = params.vps.iter().map(|v| v.as_slice()).collect();
            let arrays = [(32u8, vps), (33, sps_list), (34, pps)];
            o.u8(arrays.iter().filter(|a| !a.1.is_empty()).count() as u8);
            for (t, list) in arrays.iter().filter(|a| !a.1.is_empty()) {
                o.u8(0x80 | t);
                o.u16(list.len() as u16);
                nal_list(&mut o, list);
            }
            o.close(c);
        }
    }
    o.close(at);
    o.close(s);
    Some(o.d)
}
