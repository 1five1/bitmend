use crate::sums::Budget;

#[derive(Default, Clone, Copy)]
pub(super) struct Info {
    x: Option<i32>,
    z: Option<i32>,
}
impl Info {
    pub fn slot(self) -> Option<usize> {
        Some((self.x? as usize & 31) + 32 * (self.z? as usize & 31))
    }
}

struct Reader<'a> {
    d: &'a [u8],
    p: usize,
    info: Info,
    fields: Option<&'a mut Vec<usize>>,
    work: &'a mut Budget,
    strict: bool,
}
impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let p = self.p;
        self.p = p.checked_add(n)?;
        self.d.get(p..self.p)
    }
    fn field(&mut self, n: usize) -> Option<&'a [u8]> {
        if let Some(fields) = self.fields.as_mut() {
            if fields.len() + n > 65536 {
                return None;
            }
            fields.extend(self.p..self.p + n);
        }
        self.take(n)
    }
    fn named(&mut self) -> Option<(u8, &'a [u8])> {
        let kind = self.field(1)?[0];
        if kind == 0 {
            return Some((0, &[]));
        }
        let n = u16::from_be_bytes(self.field(2)?.try_into().ok()?) as usize;
        let name = self.take(n)?;
        if self.strict {
            self.work.spend(n)?;
        }
        if self.strict && (name.contains(&0) || std::str::from_utf8(name).is_err()) {
            return None;
        }
        Some((kind, name))
    }
    fn value(&mut self, kind: u8, depth: usize, coords: bool) -> Option<()> {
        if depth > 96 {
            return None;
        }
        self.work.spend(16)?;
        match kind {
            1..=6 => {
                self.take([0, 1, 2, 4, 8, 4, 8][kind as usize])?;
            }
            7 | 11 | 12 => {
                let n = u32::from_be_bytes(self.take(4)?.try_into().ok()?) as usize;
                let width = match kind {
                    7 => 1,
                    11 => 4,
                    _ => 8,
                };
                self.take(n.checked_mul(width)?)?;
            }
            8 => {
                let n = u16::from_be_bytes(self.take(2)?.try_into().ok()?) as usize;
                self.take(n)?;
            }
            9 => {
                let element = self.field(1)?[0];
                let n = i32::from_be_bytes(self.field(4)?.try_into().ok()?);
                if n <= 0 {
                    return Some(());
                }
                if !(1..=12).contains(&element) {
                    return None;
                }
                if (1..=6).contains(&element) {
                    let width = [0, 1, 2, 4, 8, 4, 8][element as usize];
                    self.take((n as usize).checked_mul(width)?)?;
                } else {
                    if n as usize > self.d.len() - self.p {
                        return None;
                    }
                    for _ in 0..n {
                        self.value(element, depth + 1, false)?
                    }
                }
            }
            10 => loop {
                let (t, name) = self.named()?;
                if t == 0 {
                    break;
                }
                if coords && t == 3 && matches!(name, b"xPos" | b"zPos") {
                    let val = i32::from_be_bytes(self.take(4)?.try_into().ok()?);
                    let entry = if name == b"xPos" {
                        &mut self.info.x
                    } else {
                        &mut self.info.z
                    };
                    if entry.replace(val).is_some() {
                        return None;
                    }
                } else {
                    self.value(t, depth + 1, depth == 0 && name == b"Level" && t == 10)?
                }
            },
            _ => return None,
        }
        Some(())
    }
}

fn parse(
    d: &[u8],
    fields: Option<&mut Vec<usize>>,
    strict: bool,
    work: &mut Budget,
) -> Option<Info> {
    let mut r = Reader {
        d,
        p: 0,
        info: Info::default(),
        fields,
        strict,
        work,
    };
    let (kind, _) = r.named()?;
    if kind != 10 {
        return None;
    }
    r.value(kind, 0, true)?;
    (r.p == d.len()).then_some(r.info)
}

pub(super) fn check(d: &[u8], work: &mut Budget) -> Option<Info> {
    parse(d, None, false, work)
}

pub(super) fn raw(d: &mut [u8], work: &mut Budget) -> Option<()> {
    let mut fields = Vec::new();
    if parse(d, Some(&mut fields), false, work).is_some() || fields.len() >= 65532 {
        return None;
    }
    let mut answer = None;
    for i in fields {
        if i >= d.len() {
            continue;
        }
        for bit in 0..8 {
            d[i] ^= 1 << bit;
            let ok = parse(d, None, true, work).is_some();
            d[i] ^= 1 << bit;
            if work.limited || ok && answer.replace((i, bit)).is_some() {
                return None;
            }
        }
    }
    let (i, b) = answer?;
    d[i] ^= 1 << b;
    Some(())
}
