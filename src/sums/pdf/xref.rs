use super::{deflate, syntax::*, Budget};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

pub enum Link {
    Free,
    Direct(usize, usize, Option<Range<usize>>),
    Packed(usize, usize),
}
pub struct Index {
    pub root: Id,
    pub entries: BTreeMap<usize, Link>,
    pub updated: bool,
    pub direct: BTreeMap<usize, Id>,
}
pub fn start(d: &[u8]) -> Option<(usize, Range<usize>)> {
    let i = d.windows(9).rposition(|w| w == b"startxref")?;
    let mut c = Cursor { d, p: i + 9 };
    c.skip();
    let p = c.p;
    let n = number(c.token()?).unwrap_or(usize::MAX);
    Some((n, p..c.p))
}

pub(super) fn table(
    c: &mut Cursor,
    budget: &mut Budget,
    strict: bool,
) -> Option<(Value, Vec<(usize, Link)>)> {
    let mut rows = Vec::new();
    let mut first_free = 0;
    loop {
        c.skip();
        if c.eat(b"trailer") {
            break;
        }
        let first = c.num()?;
        let count = c.num()?;
        if first > 10_000_000 || count > 100_000 || rows.len() + count > 100_000 {
            return budget.stop();
        }
        for id in first..first + count {
            c.skip();
            let p = c.p;
            let offset = c.num()?;
            let span = p..c.p;
            let generation = c.num()?;
            let link = match c.token()? {
                b"f" if !strict || id != 0 || matches!(generation, 65535 | 65536) => Link::Free,
                b"n" => Link::Direct(offset, generation, Some(span)),
                _ => return None,
            };
            if id == 0 && matches!(link, Link::Free) {
                first_free = offset;
            }
            rows.push((id, link));
        }
    }
    let trailer = c.value(budget, 0)?;
    if strict
        && first_free != 0
        && (first_free >= trailer.int(b"Size")?
            || rows
                .iter()
                .any(|(n, link)| *n == first_free && !matches!(link, Link::Free)))
    {
        return None;
    }
    Some((trailer, rows))
}
fn predict(bytes: Vec<u8>, v: &Value, width: usize) -> Option<Vec<u8>> {
    let Some(params) = v.get(b"DecodeParms") else {
        return Some(bytes);
    };
    if params.int(b"Predictor").unwrap_or(1) == 1 {
        return Some(bytes);
    }
    if !(10..=15).contains(&params.int(b"Predictor")?)
        || params.int(b"Columns")? != width
        || bytes.len() % (width + 1) != 0
    {
        return None;
    }
    let mut out = Vec::<u8>::new();
    for row in bytes.chunks_exact(width + 1) {
        for (i, &x) in row[1..].iter().enumerate() {
            let p = out.len();
            let a = if i > 0 { out[p - 1] } else { 0 };
            let b = if p >= width { out[p - width] } else { 0 };
            let c = if i > 0 && p > width {
                out[p - width - 1]
            } else {
                0
            };
            let base = match row[0] {
                0 => 0,
                1 => a,
                2 => b,
                3 => ((a as u16 + b as u16) / 2) as u8,
                4 => {
                    let t = a as i32 + b as i32 - c as i32;
                    [a, b, c]
                        .into_iter()
                        .min_by_key(|v| (t - *v as i32).abs())?
                }
                _ => return None,
            };
            out.push(base.wrapping_add(x))
        }
    }
    Some(out)
}

pub fn raw(d: &[u8], obj: &Object, budget: &mut Budget) -> Option<Vec<u8>> {
    let data = d.get(obj.stream.clone()?)?;
    if obj.value.flate() {
        deflate::zlib(data, budget)
    } else if obj.value.get(b"Filter").is_none() {
        budget.spend(data.len())?;
        Some(data.to_vec())
    } else {
        None
    }
}

fn stream(d: &[u8], p: usize, budget: &mut Budget) -> Option<(Value, Vec<(usize, Link)>)> {
    let obj = object(d, p, budget)?;
    let v = &obj.value;
    if !v.is(b"XRef") {
        return None;
    }
    let w = v.get(b"W")?.array()?;
    if w.len() != 3 {
        return None;
    }
    let sizes = [w[0].num()?, w[1].num()?, w[2].num()?];
    if sizes.iter().any(|&n| n > 8) {
        return None;
    }
    let width = sizes.iter().sum();
    if width == 0 {
        return None;
    }
    let data = predict(raw(d, &obj, budget)?, v, width)?;
    let subset = if let Some(idx) = v.get(b"Index") {
        idx.array()?
            .iter()
            .map(Value::num)
            .collect::<Option<Vec<_>>>()?
    } else {
        vec![0, v.int(b"Size")?]
    };
    if subset.len() % 2 != 0 {
        return None;
    }
    let mut rows = Vec::new();
    let mut off = 0;
    for pair in subset.chunks_exact(2) {
        if pair[0] > 10_000_000 || pair[1] > 100000 || rows.len() + pair[1] > 100000 {
            return budget.stop();
        }
        for id in pair[0]..pair[0] + pair[1] {
            let mut fields = [0; 3];
            for (f, n) in fields.iter_mut().zip(sizes) {
                let mut value = 0u64;
                for &b in data.get(off..off + n)? {
                    value = value << 8 | b as u64
                }
                *f = usize::try_from(value).ok()?;
                off += n;
            }
            let [mut ty, a, b] = fields;
            if sizes[0] == 0 {
                ty = 1
            }
            rows.push((
                id,
                match ty {
                    0 => Link::Free,
                    1 => Link::Direct(a, b, None),
                    2 => Link::Packed(a, b),
                    _ => return None,
                },
            ));
        }
    }
    (off == data.len()).then_some((obj.value, rows))
}

pub fn read(d: &[u8], p: usize, budget: &mut Budget) -> Option<Index> {
    checked(d, p, budget, false)
}
pub fn checked(d: &[u8], mut p: usize, budget: &mut Budget, strict: bool) -> Option<Index> {
    let mut entries = BTreeMap::new();
    let mut direct = BTreeMap::new();
    let mut root = None;
    let mut seen = BTreeSet::new();
    loop {
        if !seen.insert(p) || seen.len() > 64 {
            return None;
        }
        let mut c = Cursor { d, p };
        let (trailer, mut rows) = if c.eat(b"xref") {
            table(&mut c, budget, strict)?
        } else {
            stream(d, p, budget)?
        };
        if let Some(hybrid) = trailer.get(b"XRefStm") {
            let pos = hybrid.num()?;
            if !seen.insert(pos) {
                return None;
            }
            let (extra, mut supplement) = stream(d, pos, budget)?;
            if extra.get(b"Encrypt").is_some() || extra.int(b"Size") != trailer.int(b"Size") {
                return None;
            }
            supplement.append(&mut rows);
            rows = supplement;
        }
        if trailer.get(b"Encrypt").is_some() {
            return None;
        }
        let size = trailer.int(b"Size")?;
        root = root.or_else(|| trailer.get(b"Root")?.id());
        budget.spend(rows.len() * 512)?;
        for (id, link) in rows {
            if id >= size {
                return None;
            }
            if let Link::Direct(at, g, _) = &link {
                if direct
                    .insert(*at, (id, *g))
                    .is_some_and(|prior| prior != (id, *g))
                {
                    return None;
                }
            }
            entries.entry(id).or_insert(link);
        }
        if entries.len() > 100000 {
            return budget.stop();
        }
        let Some(prev) = trailer.get(b"Prev") else {
            break;
        };
        p = prev.num()?;
    }
    Some(Index {
        root: root?,
        entries,
        updated: seen.len() > 1,
        direct,
    })
}

pub type Objects = BTreeMap<Id, Object>;

pub fn expand(
    d: &[u8],
    objects: &mut Objects,
    budget: &mut Budget,
) -> Option<BTreeMap<usize, (usize, usize)>> {
    let mut packed = BTreeMap::new();
    let streams = objects
        .values()
        .filter(|o| o.value.is(b"ObjStm"))
        .map(|o| o.id)
        .collect::<Vec<_>>();
    for id in streams {
        let obj = objects.get(&id)?;
        let first = obj.value.int(b"First")?;
        let n = obj.value.int(b"N")?;
        if n > 100000 || objects.len() + n > 100000 {
            return budget.stop();
        }
        let bytes = raw(d, obj, budget)?;
        let mut c = Cursor {
            d: bytes.get(..first)?,
            p: 0,
        };
        let mut locations = Vec::with_capacity(n);
        for _ in 0..n {
            let num = c.num()?;
            let pos = first.checked_add(c.num()?)?;
            if num == 0 || num >= 10_000_000 || pos >= bytes.len() {
                return None;
            }
            locations.push((num, pos));
        }
        for (i, &(num, p)) in locations.iter().enumerate() {
            let bound = locations.get(i + 1).map_or(bytes.len(), |v| v.1);
            if bound <= p {
                return None;
            }
            let mut body = Cursor {
                d: &bytes[..bound],
                p,
            };
            let value = body.value(budget, 0)?;
            if packed.insert(num, (id.0, i)).is_some() {
                return None;
            }
            let key = (num, 0);
            if objects
                .insert(
                    key,
                    Object {
                        id: key,
                        pos: p,
                        end: body.p,
                        value,
                        stream: None,
                        packed: true,
                    },
                )
                .is_some()
            {
                return None;
            }
        }
    }
    Some(packed)
}
