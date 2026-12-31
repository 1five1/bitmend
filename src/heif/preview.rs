use super::{valid, Atom, Item, Items, Tag};
fn atom(tag: &Tag, payload: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(payload.len() + 8);
    out.extend_from_slice(&((payload.len() + 8) as u32).to_be_bytes());
    out.extend_from_slice(tag);
    out.extend_from_slice(payload);
    out
}

fn standalone(d: &[u8], root: &Atom, item: &Item) -> Option<Vec<u8>> {
    if item.properties.len() > 127 {
        return None;
    }
    let hdlr = root.child(b"meta")?.child(b"hdlr")?;
    let mut props = vec![];
    let mut map = vec![0, 0, 0, 0, 0, 0, 0, 1, 0, 1, item.properties.len() as u8];
    for (i, (prop, essential)) in item.properties.iter().enumerate() {
        if props.len() + prop.end - prop.start > 1 << 20 {
            return None;
        }
        props.extend_from_slice(&d[prop.start..prop.end]);
        map.push((i + 1) as u8 | if *essential { 128 } else { 0 });
    }
    let ty = if item.ty == *b"av01" {
        b"avif"
    } else {
        b"heic"
    };
    let ftyp = atom(b"ftyp", &[&ty[..], &[0; 4], b"mif1", ty].concat());
    let mut meta = vec![0; 4];
    meta.extend_from_slice(&d[hdlr.start..hdlr.end]);
    meta.extend(atom(b"pitm", &[0, 0, 0, 0, 0, 1]));
    let mut entry = vec![2, 0, 0, 0, 0, 1, 0, 0];
    entry.extend(item.ty);
    entry.push(0);
    let mut info = vec![0, 0, 0, 0, 0, 1];
    info.extend(atom(b"infe", &entry));
    meta.extend(atom(b"iinf", &info));
    meta.extend(atom(
        b"iprp",
        &[atom(b"ipco", &props), atom(b"ipma", &map)].concat(),
    ));
    let data = item.data(d)?;
    let mut loc = vec![0, 0, 0, 0, 0x44, 0, 0, 1, 0, 1, 0, 0, 0, 1];
    loc.extend_from_slice(&((ftyp.len() + 8 + meta.len() + 30 + 8) as u32).to_be_bytes());
    loc.extend_from_slice(&(data.len() as u32).to_be_bytes());
    meta.extend(atom(b"iloc", &loc));
    let out = [ftyp, atom(b"meta", &meta), atom(b"mdat", &data)].concat();
    valid(&out).then_some(out)
}

fn jpeg(data: &[u8]) -> Option<(Vec<u8>, usize, usize)> {
    let mut budget = 16 << 20;
    let mut best = None;
    for (i, _) in data
        .windows(3)
        .enumerate()
        .filter(|(_, p)| *p == [255, 216, 255])
        .take(16)
    {
        let rest = &data[i..];
        let Some(stop) = rest.windows(2).position(|p| p == [255, 217]) else {
            continue;
        };
        if stop + 2 > budget {
            break;
        }
        budget -= stop + 2;
        let b = &rest[..stop + 2];
        let Ok(h) = crate::jpeg::scan::parse_headers(b) else {
            continue;
        };
        if h.x.saturating_mul(h.y) <= 4 << 20
            && matches!(crate::deep::strict(b), Some(crate::Format::Jpeg))
        {
            best = Some((b.to_vec(), h.x, h.y))
        }
    }
    best
}

pub(super) fn extract(
    d: &[u8],
    root: &Atom,
    id: usize,
    items: &Items,
) -> Option<(Vec<u8>, usize, usize)> {
    let primary = &items[&id];
    if primary.good
        && !primary
            .refs
            .iter()
            .any(|(t, k)| t == b"dimg" && !items[k].good)
    {
        return None;
    }
    let mut candidates = items
        .values()
        .filter(|i| {
            i.good
                && i.refs.contains(&(*b"thmb", id))
                && matches!(&i.ty, b"hvc1" | b"av01" | b"hev1")
        })
        .filter_map(|i| i.shape(d).map(|(w, h)| (i, w, h)))
        .collect::<Vec<_>>();
    candidates.sort_by_key(|(_, w, h)| std::cmp::Reverse(w.saturating_mul(*h)));
    for (item, w, h) in candidates {
        if let Some(out) = standalone(d, root, item) {
            return Some((out, w, h));
        }
    }
    for item in items.values().filter(|i| i.ty == *b"Exif" && i.good) {
        if let Some(x) = jpeg(&item.data(d)?) {
            return Some(x);
        }
    }
    None
}
