use super::{syntax::*, xref::Objects};

fn resource_dict(v: &Value) -> bool {
    let Value::Dict(m) = v else { return false };
    m.keys().all(|k| {
        matches!(
            k.as_slice(),
            b"ExtGState"
                | b"ColorSpace"
                | b"Pattern"
                | b"Shading"
                | b"XObject"
                | b"Font"
                | b"ProcSet"
                | b"Properties"
        )
    })
}

fn resolve<'a>(v: &'a Value, objects: &'a Objects) -> Option<&'a Value> {
    if let Value::Ref(id) = v {
        Some(&objects.get(id)?.value)
    } else {
        Some(v)
    }
}

fn uncertain_size(rect: &[Value]) -> bool {
    let [Value::Num(0, _), Value::Num(0, _), Value::Num(w, _), Value::Num(h, _)] = rect else {
        return false;
    };
    let dimensions = (*w.min(h), *w.max(h));
    let paper = [
        (2384, 3370),
        (1684, 2384),
        (1191, 1684),
        (842, 1191),
        (595, 842),
        (420, 595),
        (298, 420),
        (612, 792),
        (612, 1008),
        (792, 1224),
    ];
    if paper.contains(&dimensions) {
        return false;
    }
    let same_or_flip = |n: usize, m: usize| {
        let a = n.to_string();
        let b = m.to_string();
        a.len() == b.len()
            && a.bytes()
                .zip(b.bytes())
                .map(|(x, y)| (x ^ y).count_ones())
                .sum::<u32>()
                == 1
    };
    paper.iter().any(|&(x, y)| {
        (dimensions.0 == x && same_or_flip(dimensions.1, y))
            || (dimensions.1 == y && same_or_flip(dimensions.0, x))
    })
}

fn dates(d: &[u8]) -> bool {
    for (i, _) in d.windows(3).enumerate().filter(|(_, w)| *w == b"(D:") {
        let date = &d[i + 3..];
        let count = date.iter().take_while(|c| c.is_ascii_digit()).count();
        if count < 4 || count > 14 || count % 2 != 0 {
            return false;
        }
        for (pos, min, max) in [(4, 1, 12), (6, 1, 31), (8, 0, 23), (10, 0, 59), (12, 0, 60)] {
            if count >= pos + 2
                && !super::number(&date[pos..pos + 2]).is_some_and(|n| (min..=max).contains(&n))
            {
                return false;
            }
        }
        if matches!(date.get(count), Some(b'+' | b'-'))
            && !date
                .get(count + 1..count + 3)
                .and_then(super::number)
                .is_some_and(|n| n <= 14)
        {
            return false;
        }
    }
    true
}

pub(super) fn quantization(jpeg: &[u8]) -> bool {
    let mut p = 2;
    while p + 4 <= jpeg.len() && jpeg[p] == 255 && jpeg[p + 1] != 218 {
        let size = u16::from_be_bytes([jpeg[p + 2], jpeg[p + 3]]) as usize;
        if size < 2 || p + 2 + size > jpeg.len() {
            return false;
        }
        if jpeg[p + 1] == 219 {
            let mut data = &jpeg[p + 4..p + 2 + size];
            while let Some(&tag) = data.first() {
                if tag >> 4 != 0 || data.len() < 65 {
                    return false;
                }
                let table = &data[1..65];
                if table.windows(9).any(|w| {
                    w[4] != w[0]
                        && (w[4] ^ w[0]).is_power_of_two()
                        && w.iter().filter(|&&b| b == w[0]).count() == 8
                }) {
                    return false;
                }
                data = &data[65..];
            }
        }
        p += size + 2;
    }
    true
}

fn fields(v: &Value, objects: &Objects) -> bool {
    let Value::Dict(m) = v else { return true };
    if m.values().any(|x| matches!(x, Value::Opaque)) {
        return false;
    }
    if v.get(b"MediaBox")
        .and_then(Value::array)
        .is_some_and(uncertain_size)
    {
        return false;
    }
    for key in [
        b"MediaBox".as_slice(),
        b"CropBox",
        b"BleedBox",
        b"ArtBox",
        b"TrimBox",
    ] {
        if let Some(field) = v.get(key) {
            if !resolve(field, objects)
                .and_then(Value::array)
                .is_some_and(|a| a.len() == 4)
            {
                return false;
            }
        }
    }
    if let Some(resources) = v.get(b"Resources") {
        if !resolve(resources, objects).is_some_and(resource_dict) {
            return false;
        }
    }
    if let Some(set) = v.get(b"ProcSet") {
        let Some(items) = resolve(set, objects).and_then(Value::array) else {
            return false;
        };
        if !items.iter().all(|item| {
            [b"PDF".as_slice(), b"Text", b"ImageB", b"ImageC", b"ImageI"]
                .iter()
                .any(|name| item.named(name))
        }) {
            return false;
        }
    }
    m.values().all(|x| fields(x, objects))
}

fn metadata(raw: &[u8]) -> bool {
    let Ok(xml) = std::str::from_utf8(raw) else {
        return false;
    };
    for suffix in xml.split("Date=").skip(1) {
        let Some(quote) = suffix.chars().next().filter(|c| matches!(c, '\'' | '"')) else {
            return false;
        };
        let Some((date, _)) = suffix[1..].split_once(quote) else {
            return false;
        };
        if date.len() < 10
            || !date.bytes().enumerate().take(10).all(|(i, b)| {
                if i == 4 || i == 7 {
                    b == b'-'
                } else {
                    b.is_ascii_digit()
                }
            })
        {
            return false;
        }
    }
    true
}

pub(super) fn check(d: &[u8], objects: &Objects) -> bool {
    if let Some(first) = objects.values().filter(|o| !o.packed).map(|o| o.pos).min() {
        for line in d[..first].split(|b| matches!(b, 10 | 13)) {
            if line.starts_with(b"%")
                && line.len() > 8
                && line.iter().filter(|b| !b.is_ascii()).count() == 1
            {
                return false;
            }
        }
    }
    if d.windows(6)
        .any(|w| w.starts_with(b"%%EOF") && !matches!(w[5], b'\r' | b'\n'))
    {
        return false;
    }
    objects.values().all(|o| {
        if !o.packed && !dates(&d[o.pos..o.stream.as_ref().map_or(o.end, |r| r.start)]) {
            return false;
        }
        if !fields(&o.value, objects) {
            return false;
        }
        if o.value.is(b"Metadata") && o.value.get(b"Filter").is_none() {
            return o.stream.clone().is_some_and(|s| metadata(&d[s]));
        }
        true
    })
}
