use super::page::var;

pub(super) struct Root {
    pub name: String,
    pub page: usize,
    pub table: bool,
}
fn decode(d: &[u8], encoding: usize) -> Option<String> {
    if encoding <= 1 {
        return Some(std::str::from_utf8(d).ok()?.to_owned());
    }
    if d.len() % 2 != 0 {
        return None;
    }
    let text = d
        .chunks_exact(2)
        .map(|c| {
            if encoding == 2 {
                u16::from_le_bytes([c[0], c[1]])
            } else {
                u16::from_be_bytes([c[0], c[1]])
            }
        })
        .collect::<Vec<_>>();
    String::from_utf16(&text).ok()
}
pub(super) fn record(
    d: &[u8],
    size: usize,
    schema: bool,
    encoding: usize,
    roots: &mut Vec<Root>,
) -> Option<()> {
    let mut p = 0;
    let end = usize::try_from(var(d, &mut p)?).ok()?;
    if end < p || end > size {
        return None;
    }
    if end > d.len() {
        return if schema { None } else { Some(()) };
    }
    let mut q = end;
    let mut cols = 0;
    let mut table = false;
    let mut parent = None;
    let mut root = 0;
    while p < end {
        let t = usize::try_from(var(d, &mut p)?).ok()?;
        let len = match t {
            0 | 8 | 9 => 0,
            1..=4 => t,
            5 => 6,
            6 | 7 => 8,
            10 | 11 => return None,
            _ => (t - 12) / 2,
        };
        if len > size - q {
            return None;
        }
        if schema && cols <= 3 {
            let field = d.get(q..q + len)?;
            match cols {
                0 => table = decode(field, encoding)? == "table",
                2 => {
                    if field.len() > 8192 {
                        return None;
                    }
                    parent = Some(decode(field, encoding)?)
                }
                3 => {
                    if !matches!(t, 0..=6 | 8 | 9) {
                        return None;
                    }
                    let value = if t == 9 {
                        1
                    } else {
                        field.iter().fold(0u64, |a, &b| (a << 8) | b as u64)
                    };
                    root = usize::try_from(value).ok()?;
                }
                _ => (),
            }
        }
        cols += 1;
        q += len;
    }
    if p != end || q != size || cols == 0 {
        return None;
    }
    if schema {
        if cols != 5 {
            return None;
        }
        if root != 0 {
            if roots.len() >= 32768 {
                return None;
            }
            roots.push(Root {
                name: parent?,
                page: root,
                table,
            });
        }
    }
    Some(())
}
