use super::*;

const NAMES:&str="Type Subtype Root Size Prev XRefStm Index W Info ID Encrypt Filter Length Decode DecodeParms Columns Colors Predictor BitsPerComponent ImageMask Mask SMask XObject Image DCTDecode DCT FlateDecode Fl ASCIIHexDecode ASCII85Decode RunLengthDecode LZWDecode CCITTFaxDecode JBIG2Decode JPXDecode ColorSpace DeviceGray DeviceRGB DeviceCMYK Indexed Pattern CalGray CalRGB ICCBased Lab Width Height Interpolate Intent Metadata XML XRef ObjStm N First Extends Catalog Version Pages Page Kids Parent Count Contents Resources MediaBox CropBox BleedBox TrimBox ArtBox Rotate Annots Dur Trans Group CS S Transparency I K StructParents UserUnit OutputIntents PageMode PageLayout Names Outlines OpenAction ViewerPreferences Lang MarkInfo StructTreeRoot AcroForm Marked Title Author Subject Keywords Creator CreationDate ModDate Producer Trapped True False Unknown Font FontDescriptor FontName Type0 Type1 TrueType BaseFont Encoding WinAnsiEncoding MacRomanEncoding FirstChar LastChar Widths FontBBox Flags Ascent Descent ItalicAngle CapHeight StemV FontFile FontFile2 FontFile3 ToUnicode DescendantFonts CIDSystemInfo ProcSet PDF Text ImageB ImageC ImageI Form FormType Matrix BBox ExtGState PatternType Shading Properties BM CA ca AIS SA SM None Normal";
fn standard(name: &[u8]) -> bool {
    NAMES.split_ascii_whitespace().any(|s| s.as_bytes() == name)
}
fn names(v: &Value, found: &mut BTreeSet<Vec<u8>>) {
    match v {
        Value::Name(n) => {
            found.insert(n.clone());
        }
        Value::Dict(m) => {
            for (key, value) in m {
                found.insert(key.clone());
                names(value, found)
            }
        }
        Value::Array(list) => {
            for value in list {
                names(value, found)
            }
        }
        _ => (),
    }
}
fn allowed(v: &Value, other: &BTreeSet<Vec<u8>>) -> bool {
    let mut keys = BTreeSet::new();
    names(v, &mut keys);
    keys.iter().all(|n| other.contains(n) || standard(n))
}
fn near(a: &[u8], b: &[u8]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .map(|(x, y)| (x ^ y).count_ones())
            .sum::<u32>()
            == 1
}

pub(super) fn suspect(obj: &Object, d: &[u8]) -> bool {
    let Value::Dict(m) = &obj.value else {
        return false;
    };
    if m.get(b"Type".as_slice()).is_some_and(|name|matches!(name,Value::Name(n) if !standard(n) && [b"Pages".as_slice(),b"Page",b"Catalog",b"XRef",b"ObjStm"].iter().any(|target|near(n,target)))){return true}
    if obj.value.is(b"Catalog") && obj.value.get(b"Pages").and_then(Value::id).is_none() {
        return true;
    }
    if obj.value.is(b"Pages")
        && (obj.value.get(b"Kids").is_none() || obj.value.int(b"Count").is_none())
    {
        return true;
    }
    if !obj.value.known() {
        return true;
    }
    if let Some(r) = obj.stream.clone() {
        if let Some(Value::Num(usize::MAX, span)) = obj.value.get(b"Length") {
            if span.len() != r.len().to_string().len() {
                return true;
            }
        }
        if !m.contains_key(b"Length".as_slice()) {
            return true;
        }
        if !m.contains_key(b"Filter".as_slice())
            && m.keys().any(|k| near(k, b"Filter"))
            && deflate::zlib_header(&d[r])
        {
            return true;
        }
    }
    false
}

struct Region {
    span: Range<usize>,
    id: Option<Id>,
    table: bool,
}

fn locate(d: &[u8], budget: &mut Budget, other: &mut BTreeSet<Vec<u8>>) -> Option<Region> {
    let (at, _) = xref::start(d)?;
    let Some(index) = xref::read(d, at, budget) else {
        let mut section = None;
        for (stop, _) in d
            .windows(9)
            .enumerate()
            .filter(|(_, s)| *s == b"startxref")
            .take(64)
        {
            let mut cursor = Cursor { d, p: stop + 9 };
            let Some(start) = cursor.num() else { continue };
            if start < stop && (start == at || xref::read(d, start, budget).is_none()) {
                section = Some((start, stop));
                break;
            }
        }
        let (at, stop) = section?;
        if let Some((id, _)) = header(d, at) {
            return Some(Region {
                span: at..stop,
                id: Some(id),
                table: false,
            });
        }
        return Some(Region {
            span: at..stop,
            id: None,
            table: true,
        });
    };
    let mut target = None;
    let mut rows = index.direct.iter().peekable();
    while let Some((&p, &id)) = rows.next() {
        let bound = rows.peek().map_or(d.len(), |(&n, _)| n);
        if p >= bound || bound > d.len() {
            return None;
        }
        let obj = object(&d[..bound], p, budget);
        if let Some(o) = obj.as_ref().filter(|o| o.id == id && !suspect(o, d)) {
            if matches!(&o.value,Value::Dict(m) if m.values().any(|v|matches!(v,Value::Opaque))) {
                return None;
            }
            if o.stream.is_some() && !o.value.flate() {
                return None;
            }
            if let Value::Array(a) = &o.value {
                if a.first().is_some_and(|v| v.named(b"Pattern"))
                    && a.get(1)
                        .is_some_and(|v| matches!(v,Value::Name(name) if !standard(name)))
                {
                    return None;
                }
            }
            names(&o.value, other);
            continue;
        }
        let span = p..obj.map_or(bound, |o| o.end);
        if target
            .replace(Region {
                span,
                id: Some(id),
                table: false,
            })
            .is_some()
        {
            return None;
        }
    }
    target
}

fn ranges(d: &[u8], region: &Region) -> Option<Vec<Range<usize>>> {
    let span = region.span.clone();
    let bytes = &d[span.clone()];
    if region.table {
        return Some(vec![span]);
    }
    let end = bytes
        .windows(6)
        .position(|s| s == b"endobj")
        .map_or(span.end, |p| span.start + p + 6);
    let stream = bytes
        .windows(6)
        .position(|s| near(s, b"stream") || s == b"stream");
    if let Some(start) = stream {
        let stop = bytes
            .windows(9)
            .rposition(|s| near(s, b"endstream") || s == b"endstream")?;
        if stop <= start + 6 {
            return None;
        }
        return Some(vec![
            span.start..span.start + start + 6,
            span.start + stop..span.end,
        ]);
    }
    Some(vec![span.start..end])
}

fn valid(d: &[u8], region: &Region, other: &BTreeSet<Vec<u8>>, budget: &mut Budget) -> Option<()> {
    let begin = region.span.start;
    let end = region.span.end;
    if region.table {
        let mut c = Cursor {
            d: &d[..end],
            p: begin,
        };
        if !c.eat(b"xref") {
            return None;
        }
        let (trailer, _) = xref::table(&mut c, budget, true)?;
        for line in d[begin..end]
            .split(|&b| b == 10 || b == 13)
            .take_while(|l| !l.starts_with(b"trailer"))
        {
            if line.len() >= 17
                && (line.get(10) != Some(&32)
                    || line.get(16) != Some(&32)
                    || !matches!(line.get(18..), Some(b"" | b" ")))
            {
                return None;
            }
        }
        if !allowed(&trailer, other) {
            return None;
        }
    } else {
        let obj = object(&d[..end], begin, budget)?;
        if region.id != Some(obj.id) || suspect(&obj, d) || !allowed(&obj.value, other) {
            return None;
        }
    }
    Some(())
}

pub(super) fn repair(d: &mut [u8], budget: &mut Budget) -> Option<()> {
    let mut other = BTreeSet::new();
    let region = locate(d, budget, &mut other)?;
    if find(d, b"/Type /Metadata").is_some() || find(d, b"/Type/Metadata").is_some() {
        return None;
    }
    let ranges = ranges(d, &region)?;
    let n: usize = ranges.iter().map(|r| r.len()).sum();
    if n > 8192 || region.span.len() > 4 << 20 {
        return None;
    }
    let mut answer = None;
    for p in ranges.into_iter().flatten() {
        for bit in 0..8 {
            let mask = 1 << bit;
            let b = d[p] ^ mask;
            if !space(b) && !(33..=126).contains(&b) {
                continue;
            }
            budget.spend(region.span.len())?;
            d[p] = b;
            let parses = valid(d, &region, &other, budget).is_some();
            let ok = parses && inspect(d, budget, true).is_some_and(|edits| edits.is_empty());
            d[p] ^= mask;
            if budget.limited {
                return None;
            }
            if ok && answer.replace((p, b)).is_some() {
                return None;
            }
        }
    }
    let (p, b) = answer?;
    d[p] = b;
    Some(())
}
