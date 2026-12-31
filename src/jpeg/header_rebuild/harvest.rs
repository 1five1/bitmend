#[derive(Clone, PartialEq, Eq)]
pub(super) struct Table {
    pub bits: [u8; 16],
    pub vals: Vec<u8>,
}

#[derive(Clone)]
pub(super) struct FrameComp {
    pub id: u8,
    pub h: usize,
    pub v: usize,
    pub tq: usize,
}

#[derive(Clone)]
pub(super) struct Frame {
    pub width: usize,
    pub height: usize,
    pub comps: Vec<FrameComp>,
}

#[derive(Clone)]
pub(super) struct ScanComp {
    pub id: u8,
    pub td: usize,
    pub ta: usize,
}

#[derive(Clone)]
pub(super) struct Sos {
    pub comps: Vec<ScanComp>,
    pub start: usize,
}

#[derive(Clone, Default)]
pub(super) struct Harvest {
    pub qt: [Option<[u8; 64]>; 4],
    pub dc: [Option<Table>; 4],
    pub ac: [Option<Table>; 4],
    pub frame: Option<Frame>,
    pub sos: Option<Sos>,
    pub ri: Option<usize>,
    pub keep: Vec<(usize, usize)>,
    pub exif: Option<(usize, usize)>,
    pub floor: usize,
    pub foreign: bool,
    pub found: usize,
}

fn be16(d: &[u8], i: usize) -> Option<usize> {
    Some(usize::from(*d.get(i)?) << 8 | usize::from(*d.get(i + 1)?))
}

fn marker_follows(data: &[u8], at: usize) -> bool {
    data.get(at) == Some(&0xff) && data.get(at + 1).is_some_and(|&t| t != 0)
}

fn quant_tables(body: &[u8]) -> Vec<(usize, usize, [u8; 64])> {
    let mut out = Vec::new();
    let mut j = 0;
    while j < body.len() {
        let (pq, tq) = (body[j] >> 4, usize::from(body[j] & 15));
        if pq != 0 || tq > 3 {
            break;
        }
        let Some(v) = body.get(j + 1..j + 65) else {
            break;
        };
        if v.contains(&0) {
            break;
        }
        j += 65;
        out.push((j, tq, v.try_into().unwrap()));
    }
    out
}

pub(super) fn valid_huffman(class: u8, bits: &[u8], vals: &[u8]) -> bool {
    let total: usize = bits.iter().map(|&b| usize::from(b)).sum();
    if total == 0 || total > 256 || vals.len() != total {
        return false;
    }
    let mut code = 0usize;
    for (l, &n) in bits.iter().enumerate() {
        code += usize::from(n);
        if code > 1 << (l + 1) {
            return false;
        }
        code <<= 1;
    }
    vals.iter().all(|&v| {
        if class == 0 {
            v <= 11
        } else {
            let (r, s) = (v >> 4, v & 15);
            s <= 10 && (s != 0 || r == 0 || r == 15)
        }
    })
}

fn huffman_tables(body: &[u8]) -> Vec<(usize, u8, usize, Table)> {
    let mut out = Vec::new();
    let mut j = 0;
    while j + 17 <= body.len() {
        let (tc, th) = (body[j] >> 4, usize::from(body[j] & 15));
        if tc > 1 || th > 3 {
            break;
        }
        let bits: [u8; 16] = body[j + 1..j + 17].try_into().unwrap();
        let n: usize = bits.iter().map(|&b| usize::from(b)).sum();
        let Some(vals) = body.get(j + 17..j + 17 + n) else {
            break;
        };
        if !valid_huffman(tc, &bits, vals) {
            break;
        }
        j += 17 + n;
        out.push((
            j,
            tc,
            th,
            Table {
                bits,
                vals: vals.to_vec(),
            },
        ));
    }
    out
}

fn pick_end(data: &[u8], i: usize, declared: Option<usize>, ends: &[usize]) -> Option<usize> {
    if let Some(l) = declared {
        if let Some(k) = ends.iter().position(|&e| e + 2 == l) {
            return Some(k);
        }
    }
    let k = ends.len().checked_sub(1)?;
    marker_follows(data, i + 4 + ends[k]).then_some(k)
}

fn frame(body: &[u8]) -> Option<(usize, Frame)> {
    let width = be16(body, 3)?;
    let height = be16(body, 1)?;
    let n = usize::from(*body.get(5)?);
    if body[0] != 8 || width == 0 || height == 0 || !(1..=4).contains(&n) {
        return None;
    }
    let mut comps = Vec::new();
    for c in body.get(6..6 + 3 * n)?.chunks(3) {
        let (h, v, tq) = (usize::from(c[1] >> 4), usize::from(c[1] & 15), usize::from(c[2]));
        if !(1..=4).contains(&h) || !(1..=4).contains(&v) || tq > 3 || comps.iter().any(|x: &FrameComp| x.id == c[0]) {
            return None;
        }
        comps.push(FrameComp { id: c[0], h, v, tq });
    }
    Some((6 + 3 * n, Frame { width, height, comps }))
}

fn scan_header(body: &[u8]) -> Option<(usize, Vec<ScanComp>, bool)> {
    let n = usize::from(*body.first()?);
    if !(1..=4).contains(&n) {
        return None;
    }
    let mut comps = Vec::new();
    for c in body.get(1..1 + 2 * n)?.chunks(2) {
        let (td, ta) = (usize::from(c[1] >> 4), usize::from(c[1] & 15));
        if td > 3 || ta > 3 || comps.iter().any(|x: &ScanComp| x.id == c[0]) {
            return None;
        }
        comps.push(ScanComp { id: c[0], td, ta });
    }
    let tail = body.get(1 + 2 * n..4 + 2 * n)?;
    let baseline = tail == [0, 63, 0];
    if !baseline && (tail[0] > 63 || tail[1] > 63 || tail[0] > tail[1]) {
        return None;
    }
    Some((4 + 2 * n, comps, baseline))
}

fn exif_dims(body: &[u8]) -> Option<(usize, usize)> {
    let t = body.strip_prefix(b"Exif\0\0")?;
    let le = match t.get(..4)? {
        b"II*\0" => true,
        b"MM\0*" => false,
        _ => return None,
    };
    let u16_at = |i: usize| -> Option<usize> {
        let b = t.get(i..i + 2)?;
        Some(usize::from(if le { u16::from_le_bytes([b[0], b[1]]) } else { u16::from_be_bytes([b[0], b[1]]) }))
    };
    let u32_at = |i: usize| -> Option<usize> {
        let b: [u8; 4] = t.get(i..i + 4)?.try_into().ok()?;
        Some(if le { u32::from_le_bytes(b) } else { u32::from_be_bytes(b) } as usize)
    };
    let entries = |ifd: usize| -> Option<Vec<(usize, usize)>> {
        let n = u16_at(ifd)?;
        let mut out = Vec::new();
        for k in 0..n.min(512) {
            let e = ifd + 2 + 12 * k;
            let (tag, kind) = (u16_at(e)?, u16_at(e + 2)?);
            let value = match kind {
                3 => u16_at(e + 8)?,
                4 => u32_at(e + 8)?,
                _ => continue,
            };
            out.push((tag, value));
        }
        Some(out)
    };
    let ifd0 = entries(u32_at(4)?)?;
    let pointer = ifd0.iter().find(|e| e.0 == 0x8769)?.1;
    let sub = entries(pointer)?;
    let w = sub.iter().find(|e| e.0 == 0xa002)?.1;
    let h = sub.iter().find(|e| e.0 == 0xa003)?.1;
    (w > 0 && h > 0 && w < 65536 && h < 65536).then_some((w, h))
}

fn find_eoi(data: &[u8], from: usize) -> Option<usize> {
    data.get(from..)?.windows(2).position(|w| w == [0xff, 0xd9]).map(|p| p + from)
}

pub(super) fn harvest(data: &[u8]) -> Harvest {
    let mut h = Harvest::default();
    let mut i = 0;
    while i + 4 <= data.len() {
        if data[i] != 0xff {
            i += 1;
            continue;
        }
        let tag = data[i + 1];
        if tag == 0xd8 && i > 0 && data[i + 2] == 0xff {
            if let Some(e) = find_eoi(data, i + 2) {
                i = e + 2;
                continue;
            }
        }
        if tag == 0xd9 && h.sos.is_some() {
            if data[i + 2..].windows(2).any(|w| w[0] == 0xff && matches!(w[1], 0xc0 | 0xc1 | 0xc4 | 0xda | 0xdb)) {
                h = Harvest {
                    foreign: h.foreign,
                    ..Harvest::default()
                };
                i += 2;
                continue;
            }
            break;
        }
        match segment(data, i, &mut h) {
            Some(end) => {
                h.found += 1;
                h.floor = end;
                i = end;
            }
            None => i += 1,
        }
    }
    h
}

fn segment(data: &[u8], i: usize, h: &mut Harvest) -> Option<usize> {
    let tag = data[i + 1];
    let declared = be16(data, i + 2).filter(|&l| l >= 2);
    let body = &data[i + 4..];
    match tag {
        0xdb => {
            let parts = quant_tables(body);
            let ends: Vec<usize> = parts.iter().map(|p| p.0).collect();
            let k = pick_end(data, i, declared, &ends)?;
            for (_, tq, t) in &parts[..=k] {
                h.qt[*tq] = Some(*t);
            }
            Some(i + 4 + parts[k].0)
        }
        0xc4 => {
            let parts = huffman_tables(body);
            let ends: Vec<usize> = parts.iter().map(|p| p.0).collect();
            let k = pick_end(data, i, declared, &ends)?;
            for (_, class, th, t) in &parts[..=k] {
                if *class == 0 {
                    h.dc[*th] = Some(t.clone());
                } else {
                    h.ac[*th] = Some(t.clone());
                }
            }
            Some(i + 4 + parts[k].0)
        }
        0xc0..=0xcf if !matches!(tag, 0xc4 | 0xc8 | 0xcc) => {
            let (n, f) = frame(body)?;
            if declared != Some(n + 2) && !marker_follows(data, i + 4 + n) {
                return None;
            }
            if matches!(tag, 0xc0 | 0xc1) && matches!(f.comps.len(), 1 | 3) {
                h.frame = Some(f);
            } else {
                h.foreign = true;
            }
            Some(i + 4 + n)
        }
        0xda => {
            let (n, comps, baseline) = scan_header(body)?;
            if declared != Some(n + 2) {
                return None;
            }
            if !baseline {
                h.foreign = true;
            }
            h.sos = Some(Sos {
                comps,
                start: i + 4 + n,
            });
            Some(i + 4 + n)
        }
        0xdd => {
            let ri = be16(body, 0)?;
            if declared != Some(4) && !marker_follows(data, i + 6) {
                return None;
            }
            h.ri = Some(ri);
            Some(i + 6)
        }
        0xe0..=0xef | 0xfe => {
            let l = declared?;
            let end = i + 2 + l;
            if !marker_follows(data, end) {
                return None;
            }
            if tag == 0xe1 {
                if let Some(d) = exif_dims(&data[i + 4..end]) {
                    h.exif = Some(d);
                }
            }
            h.keep.push((i, end));
            Some(end)
        }
        _ => None,
    }
}
