use super::bits::{be, clean_escapes, unescape, Bits};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Codec {
    Avc,
    Hevc,
}

#[derive(Clone, Default, Debug)]
pub(super) struct Sps {
    pub id: u32,
    pub width: u32,
    pub height: u32,
    pub fps: Option<(u32, u32)>,
    pub profile: u32,
    pub chroma: u32,
    pub separate: bool,
    pub depth_luma: u32,
    pub depth_chroma: u32,
    pub frame_num_bits: u32,
    pub poc_type: u32,
    pub poc_bits: u32,
    pub delta_zero: bool,
    pub frame_mbs_only: bool,
    pub units: u32,
    pub raw: Vec<u8>,
}

#[derive(Clone, Default, Debug)]
pub(super) struct Pps {
    pub id: u32,
    pub sps: u32,
    pub cabac: bool,
    pub bottom: bool,
    pub groups: u32,
    pub l0: u32,
    pub l1: u32,
    pub weighted: bool,
    pub bipred: u32,
    pub deblock: bool,
    pub redundant: bool,
    pub dependent: bool,
    pub output_flag: bool,
    pub extra_bits: u32,
    pub raw: Vec<u8>,
}

#[derive(Clone, Debug)]
pub(super) struct Params {
    pub codec: Codec,
    pub vps: Vec<Vec<u8>>,
    pub sps: Vec<Sps>,
    pub pps: Vec<Pps>,
}
impl Params {
    pub fn new(codec: Codec) -> Self {
        Params {
            codec,
            vps: Vec::new(),
            sps: Vec::new(),
            pps: Vec::new(),
        }
    }
    pub fn known(&self) -> bool {
        !self.sps.is_empty() && !self.pps.is_empty()
    }
    pub fn add(&mut self, nal: &[u8]) -> bool {
        match (self.codec, kind_of(self.codec, nal)) {
            (Codec::Avc, Some(7)) | (Codec::Hevc, Some(33)) => match parse_sps(self.codec, nal) {
                Some(s) => {
                    self.sps.retain(|o| o.id != s.id);
                    self.sps.push(s);
                    true
                }
                None => false,
            },
            (Codec::Avc, Some(8)) | (Codec::Hevc, Some(34)) => match parse_pps(self.codec, nal) {
                Some(p) => {
                    self.pps.retain(|o| o.id != p.id);
                    self.pps.push(p);
                    true
                }
                None => false,
            },
            (Codec::Hevc, Some(32)) => {
                if nal.len() >= 4 && !self.vps.iter().any(|v| v == nal) {
                    self.vps.push(nal.to_vec());
                }
                true
            }
            _ => false,
        }
    }
    pub fn sps_for(&self, pps: &Pps) -> Option<&Sps> {
        self.sps.iter().find(|s| s.id == pps.sps)
    }
    pub fn pps(&self, id: u32) -> Option<&Pps> {
        self.pps.iter().find(|p| p.id == id)
    }
    pub fn first_sps(&self) -> Option<&Sps> {
        self.pps.first().and_then(|p| self.sps_for(p)).or(self.sps.first())
    }
}

pub(super) fn kind_of(codec: Codec, nal: &[u8]) -> Option<u8> {
    let b = *nal.first()?;
    if b & 0x80 != 0 {
        return None;
    }
    Some(match codec {
        Codec::Avc => b & 31,
        Codec::Hevc => (b >> 1) & 63,
    })
}

fn rbsp(codec: Codec, nal: &[u8], most: usize) -> Vec<u8> {
    let skip = if codec == Codec::Avc { 1 } else { 2 };
    unescape(nal.get(skip..).unwrap_or(&[]), most)
}

fn scaling_list(b: &mut Bits, size: usize) -> Option<()> {
    let (mut last, mut next) = (8i32, 8i32);
    for _ in 0..size {
        if next != 0 {
            let delta = b.se()?;
            if !(-128..=127).contains(&delta) {
                return None;
            }
            next = (last + delta + 256) % 256;
        }
        if next != 0 {
            last = next;
        }
    }
    Some(())
}

fn avc_vui(b: &mut Bits) -> Option<Option<(u32, u32)>> {
    if b.flag()? {
        if b.read(8)? == 255 {
            b.read(16)?;
            b.read(16)?;
        }
    }
    if b.flag()? {
        b.flag()?;
    }
    if b.flag()? {
        b.read(4)?;
        if b.flag()? {
            b.read(24)?;
        }
    }
    if b.flag()? {
        b.ue()?;
        b.ue()?;
    }
    if b.flag()? {
        let units = b.read(32)?;
        let scale = b.read(32)?;
        b.flag()?;
        if units > 0 && scale > 0 {
            return Some(Some((scale, units.checked_mul(2)?)));
        }
    }
    Some(None)
}

fn avc_sps(nal: &[u8]) -> Option<Sps> {
    let d = rbsp(Codec::Avc, nal, 4096);
    let mut b = Bits::new(&d);
    let mut s = Sps {
        profile: b.read(8)?,
        raw: nal.to_vec(),
        chroma: 1,
        depth_luma: 8,
        depth_chroma: 8,
        ..Sps::default()
    };
    b.read(16)?;
    s.id = b.ue()?;
    if s.id > 31 {
        return None;
    }
    if [100, 110, 122, 244, 44, 83, 86, 118, 128, 138, 139, 134, 135].contains(&s.profile) {
        s.chroma = b.ue()?;
        if s.chroma > 3 {
            return None;
        }
        if s.chroma == 3 {
            s.separate = b.flag()?;
        }
        s.depth_luma = b.ue()? + 8;
        s.depth_chroma = b.ue()? + 8;
        if s.depth_luma > 14 || s.depth_chroma > 14 {
            return None;
        }
        b.flag()?;
        if b.flag()? {
            for i in 0..if s.chroma != 3 { 8 } else { 12 } {
                if b.flag()? {
                    scaling_list(&mut b, if i < 6 { 16 } else { 64 })?;
                }
            }
        }
    }
    s.frame_num_bits = b.ue()? + 4;
    s.poc_type = b.ue()?;
    if s.frame_num_bits > 16 || s.poc_type > 2 {
        return None;
    }
    if s.poc_type == 0 {
        s.poc_bits = b.ue()? + 4;
        if s.poc_bits > 16 {
            return None;
        }
    } else if s.poc_type == 1 {
        s.delta_zero = b.flag()?;
        b.se()?;
        b.se()?;
        let n = b.ue()?;
        if n > 255 {
            return None;
        }
        for _ in 0..n {
            b.se()?;
        }
    }
    if b.ue()? > 16 {
        return None;
    }
    b.flag()?;
    let w = b.ue()? + 1;
    let h = b.ue()? + 1;
    s.frame_mbs_only = b.flag()?;
    if !s.frame_mbs_only {
        b.flag()?;
    }
    b.flag()?;
    let rows = if s.frame_mbs_only { 1 } else { 2 };
    let (cx, cy) = match (s.chroma, s.separate) {
        (0, _) | (3, true) => (1, rows),
        (1, _) => (2, 2 * rows),
        (2, _) => (2, rows),
        _ => (1, rows),
    };
    let (mut l, mut r, mut t, mut bt) = (0, 0, 0, 0);
    if b.flag()? {
        l = b.ue()?;
        r = b.ue()?;
        t = b.ue()?;
        bt = b.ue()?;
    }
    if w > 1024 || h > 1024 {
        return None;
    }
    s.width = (w * 16).checked_sub(cx * (l + r))?;
    s.height = (rows * h * 16).checked_sub(cy * (t + bt))?;
    s.units = w * h * rows;
    if b.flag()? {
        s.fps = avc_vui(&mut b).flatten();
    }
    (s.width > 0 && s.height > 0).then_some(s)
}

fn avc_pps(nal: &[u8]) -> Option<Pps> {
    let d = rbsp(Codec::Avc, nal, 4096);
    let mut b = Bits::new(&d);
    let mut p = Pps {
        raw: nal.to_vec(),
        ..Pps::default()
    };
    p.id = b.ue()?;
    p.sps = b.ue()?;
    if p.id > 255 || p.sps > 31 {
        return None;
    }
    p.cabac = b.flag()?;
    p.bottom = b.flag()?;
    p.groups = b.ue()? + 1;
    if p.groups > 1 {
        return None;
    }
    p.l0 = b.ue()? + 1;
    p.l1 = b.ue()? + 1;
    if p.l0 > 32 || p.l1 > 32 {
        return None;
    }
    p.weighted = b.flag()?;
    p.bipred = b.read(2)?;
    if p.bipred > 2 {
        return None;
    }
    let qp = b.se()?;
    let qs = b.se()?;
    let cq = b.se()?;
    if !(-26 - 36..=25).contains(&qp) || !(-26..=25).contains(&qs) || !(-12..=12).contains(&cq) {
        return None;
    }
    p.deblock = b.flag()?;
    b.flag()?;
    p.redundant = b.flag()?;
    Some(p)
}

fn ptl(b: &mut Bits, layers: u32) -> Option<()> {
    b.skip(8 + 32 + 48 + 8)?;
    let mut sub = Vec::new();
    for _ in 0..layers {
        sub.push((b.flag()?, b.flag()?));
    }
    if layers > 0 {
        for _ in layers..8 {
            b.read(2)?;
        }
    }
    for (p, l) in sub {
        if p {
            b.skip(88)?;
        }
        if l {
            b.skip(8)?;
        }
    }
    Some(())
}

fn hevc_scaling(b: &mut Bits) -> Option<()> {
    for size in 0..4u32 {
        let mut m = 0;
        while m < 6 {
            if !b.flag()? {
                b.ue()?;
            } else {
                let n = 64.min(1usize << (4 + (size << 1)));
                if size > 1 {
                    b.se()?;
                }
                for _ in 0..n {
                    b.se()?;
                }
            }
            m += if size == 3 { 3 } else { 1 };
        }
    }
    Some(())
}

pub(crate) fn ref_set(b: &mut Bits, idx: usize, count: usize, sets: &mut Vec<u32>) -> Option<u32> {
    let inter = idx != 0 && b.flag()?;
    let total = if inter {
        let delta = if idx == count { b.ue()? as usize + 1 } else { 1 };
        b.flag()?;
        b.ue()?;
        let from = *sets.get(idx.checked_sub(delta)?)?;
        let mut n = 0;
        for _ in 0..=from {
            let used = b.flag()?;
            if used || b.flag()? {
                n += 1;
            }
        }
        n
    } else {
        let neg = b.ue()?;
        let pos = b.ue()?;
        if neg > 16 || pos > 16 {
            return None;
        }
        for _ in 0..neg + pos {
            b.ue()?;
            b.flag()?;
        }
        neg + pos
    };
    if idx < count {
        sets.push(total);
    }
    Some(total)
}

fn hevc_sps(nal: &[u8]) -> Option<Sps> {
    let d = rbsp(Codec::Hevc, nal, 4096);
    let mut b = Bits::new(&d);
    b.read(4)?;
    let layers = b.read(3)?;
    if layers > 6 {
        return None;
    }
    b.flag()?;
    let general = d.get(1..2)?[0];
    ptl(&mut b, layers)?;
    let mut s = Sps {
        raw: nal.to_vec(),
        profile: (general & 31) as u32,
        ..Sps::default()
    };
    s.id = b.ue()?;
    s.chroma = b.ue()?;
    if s.id > 15 || s.chroma > 3 {
        return None;
    }
    if s.chroma == 3 {
        s.separate = b.flag()?;
    }
    let w = b.ue()?;
    let h = b.ue()?;
    if w == 0 || h == 0 || w > 16888 || h > 16888 {
        return None;
    }
    let (sx, sy) = match s.chroma {
        1 => (2, 2),
        2 => (2, 1),
        _ => (1, 1),
    };
    let (mut l, mut r, mut t, mut bt) = (0, 0, 0, 0);
    if b.flag()? {
        l = b.ue()?;
        r = b.ue()?;
        t = b.ue()?;
        bt = b.ue()?;
    }
    s.width = w.checked_sub(sx * (l.checked_add(r)?))?;
    s.height = h.checked_sub(sy * (t.checked_add(bt)?))?;
    s.depth_luma = b.ue()? + 8;
    s.depth_chroma = b.ue()? + 8;
    s.poc_bits = b.ue()? + 4;
    if s.depth_luma > 16 || s.depth_chroma > 16 || s.poc_bits > 16 {
        return None;
    }
    let ordering = b.flag()?;
    for _ in if ordering { 0 } else { layers }..=layers {
        b.ue()?;
        b.ue()?;
        b.ue()?;
    }
    let min_cb = b.ue()? + 3;
    let diff = b.ue()?;
    if min_cb + diff > 6 {
        return None;
    }
    let ctb = 1u32 << (min_cb + diff);
    s.units = w.div_ceil(ctb) * h.div_ceil(ctb);
    b.ue()?;
    b.ue()?;
    b.ue()?;
    b.ue()?;
    if b.flag()? && b.flag()? {
        hevc_scaling(&mut b)?;
    }
    b.flag()?;
    b.flag()?;
    if b.flag()? {
        b.read(8)?;
        b.ue()?;
        b.ue()?;
        b.flag()?;
    }
    let count = b.ue()? as usize;
    if count > 64 {
        return None;
    }
    let mut sets = Vec::new();
    for i in 0..count {
        ref_set(&mut b, i, count, &mut sets)?;
    }
    s.frame_num_bits = count as u32;
    if b.flag()? {
        let n = b.ue()?;
        if n > 32 {
            return None;
        }
        for _ in 0..n {
            b.read(s.poc_bits)?;
            b.flag()?;
        }
    }
    b.flag()?;
    b.flag()?;
    if b.flag()? {
        if b.flag()? && b.read(8)? == 255 {
            b.read(32)?;
        }
        if b.flag()? {
            b.flag()?;
        }
        if b.flag()? {
            b.read(4)?;
            if b.flag()? {
                b.read(24)?;
            }
        }
        if b.flag()? {
            b.ue()?;
            b.ue()?;
        }
        b.read(3)?;
        if b.flag()? {
            b.ue()?;
            b.ue()?;
            b.ue()?;
            b.ue()?;
        }
        if b.flag()? {
            let units = b.read(32)?;
            let scale = b.read(32)?;
            if units > 0 && scale > 0 {
                s.fps = Some((scale, units));
            }
        }
    }
    Some(s)
}

fn hevc_pps(nal: &[u8]) -> Option<Pps> {
    let d = rbsp(Codec::Hevc, nal, 4096);
    let mut b = Bits::new(&d);
    let mut p = Pps {
        raw: nal.to_vec(),
        groups: 1,
        ..Pps::default()
    };
    p.id = b.ue()?;
    p.sps = b.ue()?;
    if p.id > 63 || p.sps > 15 {
        return None;
    }
    p.dependent = b.flag()?;
    p.output_flag = b.flag()?;
    p.extra_bits = b.read(3)?;
    Some(p)
}

pub(super) fn parse_sps(codec: Codec, nal: &[u8]) -> Option<Sps> {
    match codec {
        Codec::Avc => avc_sps(nal),
        Codec::Hevc => hevc_sps(nal),
    }
}
pub(super) fn parse_pps(codec: Codec, nal: &[u8]) -> Option<Pps> {
    match codec {
        Codec::Avc => avc_pps(nal),
        Codec::Hevc => hevc_pps(nal),
    }
}

#[derive(Clone, Copy, Default, Debug)]
pub(super) struct Slice {
    pub first: bool,
    pub kind: u32,
    pub pps: u32,
    pub frame_num: u32,
    pub poc_lsb: u32,
    pub mmco5: bool,
    pub full: bool,
}

fn mod_list(b: &mut Bits) -> Option<()> {
    if b.flag()? {
        for _ in 0..40 {
            match b.ue()? {
                0..=2 => {
                    b.ue()?;
                }
                3 => return Some(()),
                _ => return None,
            }
        }
        return None;
    }
    Some(())
}

fn weights(b: &mut Bits, n: u32, chroma: bool) -> Option<()> {
    for _ in 0..n {
        if b.flag()? {
            b.se()?;
            b.se()?;
        }
        if chroma && b.flag()? {
            for _ in 0..4 {
                b.se()?;
            }
        }
    }
    Some(())
}

fn avc_slice(nal: &[u8], params: Option<&Params>) -> Option<Slice> {
    let t = nal[0] & 31;
    let ref_idc = (nal[0] >> 5) & 3;
    let idr = t == 5;
    let d = rbsp(Codec::Avc, nal, 256);
    let mut b = Bits::new(&d);
    let first_mb = b.ue()?;
    let kind = b.ue()?;
    let pps_id = b.ue()?;
    if kind > 9 || pps_id > 255 || first_mb > 1 << 20 {
        return None;
    }
    let st = kind % 5;
    if idr && st != 2 && st != 4 {
        return None;
    }
    let mut s = Slice {
        first: first_mb == 0,
        kind: st,
        pps: pps_id,
        ..Slice::default()
    };
    let Some(params) = params.filter(|p| p.known()) else { return Some(s) };
    let pps = params.pps(pps_id)?;
    let sps = params.sps_for(pps)?;
    if first_mb >= sps.units {
        return None;
    }
    if sps.separate {
        b.read(2)?;
    }
    s.frame_num = b.read(sps.frame_num_bits)?;
    if idr && s.frame_num != 0 {
        return None;
    }
    let mut field = false;
    if !sps.frame_mbs_only {
        field = b.flag()?;
        if field {
            b.flag()?;
        }
    }
    if idr && b.ue()? > 65535 {
        return None;
    }
    if sps.poc_type == 0 {
        s.poc_lsb = b.read(sps.poc_bits)?;
        if pps.bottom && !field {
            b.se()?;
        }
    }
    if sps.poc_type == 1 && !sps.delta_zero {
        b.se()?;
        if pps.bottom && !field {
            b.se()?;
        }
    }
    if pps.redundant && b.ue()? > 127 {
        return None;
    }
    if st == 1 {
        b.flag()?;
    }
    let (mut l0, mut l1) = (pps.l0, pps.l1);
    if matches!(st, 0 | 1 | 3) && b.flag()? {
        l0 = b.ue()? + 1;
        if st == 1 {
            l1 = b.ue()? + 1;
        }
        if l0 > 32 || l1 > 32 {
            return None;
        }
    }
    if st != 2 && st != 4 {
        mod_list(&mut b)?;
    }
    if st == 1 {
        mod_list(&mut b)?;
    }
    if (pps.weighted && (st == 0 || st == 3)) || (pps.bipred == 1 && st == 1) {
        let chroma = !sps.separate && sps.chroma != 0;
        if b.ue()? > 7 {
            return None;
        }
        if chroma && b.ue()? > 7 {
            return None;
        }
        weights(&mut b, l0, chroma)?;
        if st == 1 {
            weights(&mut b, l1, chroma)?;
        }
    }
    if ref_idc != 0 {
        if idr {
            b.flag()?;
            b.flag()?;
        } else if b.flag()? {
            let mut done = false;
            for _ in 0..70 {
                match b.ue()? {
                    0 => {
                        done = true;
                        break;
                    }
                    1 | 2 | 4 | 6 => {
                        b.ue()?;
                    }
                    3 => {
                        b.ue()?;
                        b.ue()?;
                    }
                    5 => s.mmco5 = true,
                    _ => return None,
                }
            }
            if !done {
                return None;
            }
        }
    }
    if pps.cabac && st != 2 && st != 4 && b.ue()? > 2 {
        return None;
    }
    let qp = b.se()?;
    if !(-87..=87).contains(&qp) {
        return None;
    }
    if st == 3 || st == 4 {
        if st == 3 {
            b.flag()?;
        }
        b.se()?;
    }
    if pps.deblock {
        let idc = b.ue()?;
        if idc > 2 {
            return None;
        }
        if idc != 1 {
            let a = b.se()?;
            let c = b.se()?;
            if !(-6..=6).contains(&a) || !(-6..=6).contains(&c) {
                return None;
            }
        }
    }
    if pps.cabac {
        while !b.aligned() {
            if b.bit()? != 1 {
                return None;
            }
        }
    }
    s.full = true;
    Some(s)
}

fn hevc_slice(nal: &[u8], params: Option<&Params>) -> Option<Slice> {
    let t = (nal[0] >> 1) & 63;
    let d = rbsp(Codec::Hevc, nal, 256);
    let mut b = Bits::new(&d);
    let first = b.flag()?;
    let irap = (16..=23).contains(&t);
    if irap {
        b.flag()?;
    }
    let pps_id = b.ue()?;
    if pps_id > 63 {
        return None;
    }
    let mut s = Slice {
        first,
        pps: pps_id,
        kind: 2,
        ..Slice::default()
    };
    let Some(params) = params.filter(|p| p.known()) else { return Some(s) };
    let pps = params.pps(pps_id)?;
    let sps = params.sps_for(pps)?;
    let mut dependent = false;
    if !first {
        if pps.dependent {
            dependent = b.flag()?;
        }
        let bits = 32 - sps.units.saturating_sub(1).leading_zeros();
        let addr = b.read(bits)?;
        if addr == 0 || addr >= sps.units {
            return None;
        }
    }
    if !dependent {
        b.read(pps.extra_bits)?;
        s.kind = b.ue()?;
        if s.kind > 2 || (irap && s.kind != 2) {
            return None;
        }
        if pps.output_flag {
            b.flag()?;
        }
        if sps.separate {
            b.read(2)?;
        }
        if t != 19 && t != 20 {
            s.poc_lsb = b.read(sps.poc_bits)?;
        }
    }
    s.full = true;
    Some(s)
}

fn sei_ok(codec: Codec, nal: &[u8]) -> Option<Vec<u32>> {
    let d = rbsp(codec, nal, usize::MAX);
    let mut at = 0;
    let mut kinds = Vec::new();
    loop {
        if d.len() == at + 1 && d[at] == 0x80 {
            return Some(kinds);
        }
        let mut read = || -> Option<u32> {
            let mut v = 0u32;
            loop {
                let b = *d.get(at)?;
                at += 1;
                v = v.checked_add(b as u32)?;
                if b != 0xff {
                    return Some(v);
                }
            }
        };
        let kind = read()?;
        let size = read()? as usize;
        at = at.checked_add(size)?;
        if at >= d.len() {
            return None;
        }
        kinds.push(kind);
        if kinds.len() > 64 {
            return None;
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Nal {
    pub t: u8,
    pub vcl: bool,
    pub starts: bool,
    pub key: bool,
    pub recovery: bool,
    pub ref_idc: u8,
    pub tid: u8,
    pub slice: Option<Slice>,
    pub strong: bool,
}

pub(super) fn check_nal(codec: Codec, nal: &[u8], params: Option<&Params>) -> Option<Nal> {
    if nal.len() < 2 || !clean_escapes(nal) {
        return None;
    }
    let t = kind_of(codec, nal)?;
    let mut n = Nal {
        t,
        ..Nal::default()
    };
    match codec {
        Codec::Avc => {
            n.ref_idc = (nal[0] >> 5) & 3;
            match t {
                1 | 5 => {
                    if t == 5 && n.ref_idc == 0 {
                        return None;
                    }
                    n.vcl = true;
                    n.key = t == 5;
                    let s = avc_slice(nal, params)?;
                    n.starts = s.first;
                    n.strong = s.full;
                    n.slice = Some(s);
                }
                6 => {
                    if n.ref_idc != 0 {
                        return None;
                    }
                    let kinds = sei_ok(codec, nal)?;
                    n.recovery = kinds.contains(&6);
                    n.starts = true;
                    n.strong = true;
                }
                7 | 8 => {
                    if n.ref_idc == 0 || parse_sps_or_pps(codec, t, nal).is_none() {
                        return None;
                    }
                    n.starts = true;
                    n.strong = true;
                }
                9 => {
                    if n.ref_idc != 0 || nal.len() != 2 || nal[1] & 0x1f != 0x10 {
                        return None;
                    }
                    n.starts = true;
                    n.strong = true;
                }
                10 | 11 | 12 => {
                    if n.ref_idc != 0 {
                        return None;
                    }
                }
                _ => return None,
            }
        }
        Codec::Hevc => {
            let layer = ((nal[0] & 1) << 5) | (nal[1] >> 3);
            let tid1 = nal[1] & 7;
            if layer != 0 || tid1 == 0 {
                return None;
            }
            n.tid = tid1 - 1;
            match t {
                0..=9 | 16..=21 => {
                    if t >= 16 && n.tid != 0 {
                        return None;
                    }
                    n.vcl = true;
                    n.key = t >= 16;
                    let s = hevc_slice(nal, params)?;
                    n.starts = s.first;
                    n.strong = s.full;
                    n.slice = Some(s);
                }
                32..=34 => {
                    if n.tid != 0 || parse_sps_or_pps(codec, t, nal).is_none() {
                        return None;
                    }
                    n.starts = true;
                    n.strong = true;
                }
                35 => {
                    if nal.len() != 3 || nal[2] & 0x1f != 0x10 {
                        return None;
                    }
                    n.starts = true;
                    n.strong = true;
                }
                36..=38 => {}
                39 | 40 => {
                    sei_ok(codec, nal)?;
                    n.starts = t == 39;
                    n.strong = true;
                }
                _ => return None,
            }
        }
    }
    Some(n)
}

fn parse_sps_or_pps(codec: Codec, t: u8, nal: &[u8]) -> Option<()> {
    match (codec, t) {
        (Codec::Avc, 7) | (Codec::Hevc, 33) => parse_sps(codec, nal).map(|_| ()),
        (Codec::Avc, 8) | (Codec::Hevc, 34) => parse_pps(codec, nal).map(|_| ()),
        (Codec::Hevc, 32) => (nal.len() >= 4).then_some(()),
        _ => None,
    }
}

pub(super) fn tiles(d: &[u8], ls: usize) -> bool {
    let mut at = 0;
    while at < d.len() {
        let Some(n) = be(d, at, ls) else { return false };
        let n = n as usize;
        if n == 0 {
            return false;
        }
        let Some(next) = (at + ls).checked_add(n) else { return false };
        if next > d.len() || d[at + ls] & 0x80 != 0 {
            return false;
        }
        at = next;
    }
    !d.is_empty()
}

pub(super) fn nals(d: &[u8], ls: usize) -> Vec<&[u8]> {
    let mut out = Vec::new();
    let mut at = 0;
    while let Some(n) = be(d, at, ls) {
        let Some(end) = (at + ls).checked_add(n as usize).filter(|&e| e <= d.len()) else { break };
        out.push(&d[at + ls..end]);
        at = end;
    }
    out
}

#[derive(Clone, Debug, Default)]
pub(super) struct Pic {
    pub start: usize,
    pub end: usize,
    pub key: bool,
    pub t: u8,
    pub ref_idc: u8,
    pub tid: u8,
    pub slice: Slice,
    pub strong: bool,
    pub nals: usize,
}

pub(super) fn picture(d: &[u8], at: usize, end: usize, ls: usize, params: &mut Params) -> Option<Pic> {
    let mut q = at;
    let mut pic = Pic {
        start: at,
        ..Pic::default()
    };
    let mut vcl = false;
    let mut strong_all = true;
    let mut recovery = false;
    let mut local: Option<Params> = None;
    while q < end {
        let Some(n) = be(d, q, ls) else { break };
        let Some(stop) = (q + ls).checked_add(n as usize).filter(|&e| e <= end) else { break };
        let nal = &d[q + ls..stop];
        let now = local.as_ref().unwrap_or(params);
        let known = now.known();
        let Some(info) = check_nal(now.codec, nal, known.then_some(now)) else { break };
        if vcl && info.starts {
            break;
        }
        if !vcl && info.vcl && !info.starts {
            return None;
        }
        if is_param(params.codec, nal) {
            local.get_or_insert_with(|| params.clone()).add(nal);
        }
        if info.vcl {
            if !vcl {
                pic.key = info.key;
                pic.t = info.t;
                pic.ref_idc = info.ref_idc;
                pic.tid = info.tid;
                pic.slice = info.slice.unwrap_or_default();
            }
            if known && !info.strong {
                strong_all = false;
            }
            vcl = true;
        }
        recovery |= info.recovery;
        pic.nals += 1;
        q = stop;
        if pic.nals > 4096 {
            return None;
        }
    }
    if !vcl {
        return None;
    }
    if let Some(l) = local {
        *params = l;
    }
    if recovery && pic.slice.kind == 2 && params.codec == Codec::Avc {
        pic.key = true;
    }
    pic.end = q;
    pic.strong = params.known() && strong_all;
    Some(pic)
}

pub(super) fn is_param(codec: Codec, nal: &[u8]) -> bool {
    matches!((codec, kind_of(codec, nal)), (Codec::Avc, Some(7 | 8)) | (Codec::Hevc, Some(32..=34)))
}

pub(super) fn hevc_rasl(t: u8) -> bool {
    t == 8 || t == 9
}

pub(super) struct Order {
    prev_msb: i64,
    prev_lsb: i64,
    period: usize,
    started: bool,
}
impl Order {
    pub fn new() -> Self {
        Order {
            prev_msb: 0,
            prev_lsb: 0,
            period: 0,
            started: false,
        }
    }
    pub fn restart(&mut self) {
        self.started = false;
    }
    pub fn next(&mut self, codec: Codec, pic: &Pic, params: &Params) -> Option<(usize, i64)> {
        let pps = params.pps(pic.slice.pps)?;
        let sps = params.sps_for(pps)?;
        match codec {
            Codec::Avc => {
                if sps.poc_type == 2 {
                    if pic.t == 5 || !self.started {
                        self.period += 1;
                        self.started = true;
                        self.prev_lsb = 0;
                    }
                    self.prev_lsb += 1;
                    return Some((self.period, self.prev_lsb));
                }
                if sps.poc_type != 0 {
                    return None;
                }
                let max = 1i64 << sps.poc_bits;
                let lsb = pic.slice.poc_lsb as i64;
                if pic.t == 5 || !self.started {
                    self.period += 1;
                    self.started = true;
                    self.prev_msb = 0;
                    self.prev_lsb = if pic.t == 5 { 0 } else { lsb };
                }
                let msb = if lsb < self.prev_lsb && self.prev_lsb - lsb >= max / 2 {
                    self.prev_msb + max
                } else if lsb > self.prev_lsb && lsb - self.prev_lsb > max / 2 {
                    self.prev_msb - max
                } else {
                    self.prev_msb
                };
                let poc = msb + lsb;
                if pic.ref_idc != 0 {
                    self.prev_msb = msb;
                    self.prev_lsb = lsb;
                }
                if pic.slice.mmco5 {
                    self.period += 1;
                    self.prev_msb = 0;
                    self.prev_lsb = 0;
                }
                Some((self.period, poc))
            }
            Codec::Hevc => {
                let max = 1i64 << sps.poc_bits;
                let lsb = pic.slice.poc_lsb as i64;
                let reset = matches!(pic.t, 16..=20) || (pic.t == 21 && !self.started);
                if reset {
                    self.period += 1;
                    self.started = true;
                    self.prev_msb = 0;
                    self.prev_lsb = 0;
                    let poc = if pic.t == 19 || pic.t == 20 { 0 } else { lsb };
                    self.prev_lsb = poc;
                    return Some((self.period, poc));
                }
                let msb = if lsb < self.prev_lsb && self.prev_lsb - lsb >= max / 2 {
                    self.prev_msb + max
                } else if lsb > self.prev_lsb && lsb - self.prev_lsb > max / 2 {
                    self.prev_msb - max
                } else {
                    self.prev_msb
                };
                let poc = msb + lsb;
                let sub_non_ref = pic.t <= 14 && pic.t % 2 == 0;
                if pic.tid == 0 && !matches!(pic.t, 6..=9) && !sub_non_ref {
                    self.prev_msb = msb;
                    self.prev_lsb = lsb;
                }
                Some((self.period, poc))
            }
        }
    }
}
