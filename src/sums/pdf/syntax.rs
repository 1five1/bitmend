use super::Budget;
use std::collections::BTreeMap;
use std::ops::Range;

pub type Id = (usize, usize);
pub fn space(b: u8) -> bool {
    matches!(b, 0 | 9 | 10 | 12 | 13 | 32)
}
fn stop(b: u8) -> bool {
    space(b) || b"()<>[]{}/%".contains(&b)
}
pub fn find(d: &[u8], s: &[u8]) -> Option<usize> {
    d.windows(s.len()).position(|w| w == s)
}
pub fn number(s: &[u8]) -> Option<usize> {
    if s.is_empty() || s.len() > 20 || !s.iter().all(u8::is_ascii_digit) {
        return None;
    }
    std::str::from_utf8(s).ok()?.parse().ok()
}

#[derive(Debug)]
pub enum Value {
    Num(usize, Range<usize>),
    Ref(Id),
    Name(Vec<u8>),
    Dict(BTreeMap<Vec<u8>, Value>),
    Array(Vec<Value>),
    Opaque,
    Other,
}
impl Value {
    pub fn get(&self, key: &[u8]) -> Option<&Self> {
        if let Self::Dict(m) = self {
            m.get(key)
        } else {
            None
        }
    }
    pub fn num(&self) -> Option<usize> {
        if let Self::Num(n, _) = self {
            Some(*n)
        } else {
            None
        }
    }
    pub fn int(&self, k: &[u8]) -> Option<usize> {
        self.get(k)?.num()
    }
    pub fn id(&self) -> Option<Id> {
        if let Self::Ref(id) = self {
            Some(*id)
        } else {
            None
        }
    }
    pub fn array(&self) -> Option<&[Value]> {
        if let Self::Array(a) = self {
            Some(a)
        } else {
            None
        }
    }
    pub fn named(&self, n: &[u8]) -> bool {
        matches!(self,Self::Name(s) if s==n)
    }
    pub fn is(&self, n: &[u8]) -> bool {
        self.get(b"Type").is_some_and(|v| v.named(n))
    }
    pub fn dct(&self) -> bool {
        let Some(filter) = self.get(b"Filter") else {
            return false;
        };
        let name = match filter.array() {
            Some([one]) => one,
            Some(_) => return false,
            None => filter,
        };
        name.named(b"DCTDecode") || name.named(b"DCT")
    }
    pub fn flate(&self) -> bool {
        let Some(mut v) = self.get(b"Filter") else {
            return false;
        };
        if let Some(a) = v.array() {
            if let Some(first) = a.first() {
                v = first
            }
        }
        v.named(b"FlateDecode") || v.named(b"Fl")
    }
    pub fn known(&self) -> bool {
        let Value::Dict(dict) = self else { return true };
        if self.is(b"Page") || self.is(b"Pages") {
            let keys="Type Parent Kids Count ProcSet LastModified Resources MediaBox CropBox BleedBox TrimBox ArtBox BoxColorInfo Contents Rotate Group Thumb B Dur Trans Annots AA Metadata PieceInfo StructParents ID PZ SeparationInfo Tabs TemplateInstantiated PresSteps UserUnit VP DPart AF OutputIntents AssociatedFiles";
            if dict
                .keys()
                .any(|key| !keys.split_whitespace().any(|name| name.as_bytes() == key))
            {
                return false;
            }
        }
        if let Some(filter) = self.get(b"Filter") {
            let allowed = |f: &Value| {
                [b"FlateDecode".as_slice(), b"Fl", b"DCTDecode", b"DCT"]
                    .iter()
                    .any(|n| f.named(n))
            };
            if !allowed(filter) && !filter.array().is_some_and(|a| a.iter().all(allowed)) {
                return false;
            }
        }
        true
    }
    pub fn refs(&self, out: &mut Vec<Id>) {
        match self {
            Self::Ref(id) => out.push(*id),
            Self::Dict(m) => {
                for v in m.values() {
                    v.refs(out)
                }
            }
            Self::Array(a) => {
                for v in a {
                    v.refs(out)
                }
            }
            _ => (),
        }
    }
}

#[derive(Clone, Copy)]
pub struct Cursor<'a> {
    pub d: &'a [u8],
    pub p: usize,
}
impl<'a> Cursor<'a> {
    pub fn skip(&mut self) {
        while let Some(&b) = self.d.get(self.p) {
            if b == b'%' {
                while self.p < self.d.len() && !matches!(self.d[self.p], 10 | 13) {
                    self.p += 1
                }
            } else if space(b) {
                self.p += 1
            } else {
                break;
            }
        }
    }
    pub fn eat(&mut self, w: &[u8]) -> bool {
        if self.d.get(self.p..).is_some_and(|s| s.starts_with(w)) {
            self.p += w.len();
            true
        } else {
            false
        }
    }
    pub fn token(&mut self) -> Option<&'a [u8]> {
        self.skip();
        let p = self.p;
        while self.p < self.d.len() && !stop(self.d[self.p]) {
            self.p += 1
        }
        if p == self.p {
            return None;
        }
        self.d.get(p..self.p)
    }
    pub fn num(&mut self) -> Option<usize> {
        number(self.token()?)
    }
    fn name(&mut self) -> Option<Vec<u8>> {
        if !self.eat(b"/") {
            return None;
        }
        let p = self.p;
        while self.p < self.d.len() && !stop(self.d[self.p]) {
            self.p += 1
        }
        let key = self.d.get(p..self.p)?;
        if key.len() > 512 {
            return None;
        }
        if !key.contains(&b'#') {
            return Some(key.to_vec());
        }
        let mut decoded = Vec::with_capacity(key.len());
        let mut bytes = key.iter().copied();
        while let Some(b) = bytes.next() {
            if b == b'#' {
                let hi = (bytes.next()? as char).to_digit(16)?;
                let lo = (bytes.next()? as char).to_digit(16)?;
                decoded.push((16 * hi + lo) as u8);
            } else {
                decoded.push(b)
            }
        }
        Some(decoded)
    }
    pub fn value(&mut self, budget: &mut Budget, depth: usize) -> Option<Value> {
        if depth > 48 {
            return budget.stop();
        }
        budget.spend(2048)?;
        self.skip();
        if self.eat(b"<<") {
            let mut m = BTreeMap::new();
            loop {
                self.skip();
                if self.eat(b">>") {
                    return Some(Value::Dict(m));
                }
                let k = self.name()?;
                let before = *self;
                let mut value = match self.value(budget, depth + 1) {
                    Some(v) => v,
                    None if k == b"Length" => {
                        *self = before;
                        self.skip();
                        let pos = self.p;
                        let token = self.token()?;
                        if token.len() > 10
                            || token.iter().filter(|b| !b.is_ascii_digit()).count() != 1
                        {
                            return None;
                        }
                        Value::Num(usize::MAX, pos..self.p)
                    }
                    None => return None,
                };
                if matches!(
                    k.as_slice(),
                    b"Creator" | b"Producer" | b"Title" | b"Author" | b"Subject"
                ) {
                    let field = &self.d[before.p..self.p];
                    if !field.is_ascii()
                        && !field.windows(2).any(|v| v == [254, 255] || v == [255, 254])
                    {
                        value = Value::Opaque;
                    }
                }
                if m.insert(k, value).is_some() {
                    return None;
                }
            }
        }
        if self.eat(b"[") {
            let mut list = vec![];
            loop {
                self.skip();
                if self.eat(b"]") {
                    return Some(Value::Array(list));
                }
                list.push(self.value(budget, depth + 1)?)
            }
        }
        if self.eat(b"(") {
            let start = self.p;
            let mut n = 1;
            while n > 0 {
                let b = *self.d.get(self.p)?;
                self.p += 1;
                match b {
                    b'(' => n += 1,
                    b')' => n -= 1,
                    b'\\' => self.p += 1,
                    _ => (),
                }
            }
            let text = self.d.get(start..self.p - 1)?;
            if text.starts_with(b"D:") && !text.is_ascii() {
                return None;
            }
            return Some(Value::Other);
        }
        if self.eat(b"<") {
            self.p += self.d.get(self.p..)?.iter().position(|&x| x == b'>')? + 1;
            return Some(Value::Other);
        }
        if self.d.get(self.p) == Some(&b'/') {
            return Some(Value::Name(self.name()?));
        }
        let p = self.p;
        let t = self.token()?;
        if let Some(n) = number(t) {
            let mut next = *self;
            if let Some(g) = next.num() {
                if next.token() == Some(b"R") {
                    *self = next;
                    return Some(Value::Ref((n, g)));
                }
            }
            return Some(Value::Num(n, p..self.p));
        }
        (matches!(t, b"null" | b"true" | b"false")
            || t.iter().all(|b| b.is_ascii_digit() || b"+-.".contains(b)))
        .then_some(Value::Other)
    }
}

pub struct Object {
    pub id: Id,
    pub pos: usize,
    pub end: usize,
    pub value: Value,
    pub stream: Option<Range<usize>>,
    pub packed: bool,
}
pub fn header(d: &[u8], p: usize) -> Option<(Id, usize)> {
    if !d.get(p)?.is_ascii_digit() {
        return None;
    }
    let mut c = Cursor { d, p };
    let id = (c.num()?, c.num()?);
    (id.0 > 0 && id.0 < 10_000_000 && id.1 <= 65535 && c.token()? == b"obj").then_some((id, c.p))
}
pub fn object(d: &[u8], pos: usize, budget: &mut Budget) -> Option<Object> {
    let (id, p) = header(d, pos)?;
    let mut c = Cursor { d, p };
    let value = c.value(budget, 0)?;
    c.skip();
    let mut stream = None;
    if c.eat(b"stream") {
        if !matches!(value, Value::Dict(_)) {
            return None;
        }
        while c.eat(b" ") {}
        c.eat(b"\r");
        if !c.eat(b"\n") {
            return None;
        }
        let start = c.p;
        let exact = value
            .int(b"Length")
            .and_then(|n| start.checked_add(n))
            .filter(|&end| {
                let mut test = Cursor { d, p: end };
                test.eat(b"\r");
                test.eat(b"\n");
                test.eat(b"endstream")
            });
        let end = if let Some(n) = exact {
            n
        } else {
            let m = start + find(&d[start..], b"endstream")?;
            let mut n = m;
            if n > start && d[n - 1] == 10 {
                n -= 1
            }
            if n > start && d[n - 1] == 13 {
                n -= 1
            }
            n
        };
        c.p = end;
        c.eat(b"\r");
        c.eat(b"\n");
        if !c.eat(b"endstream") {
            return None;
        }
        stream = Some(start..end)
    }
    if c.token()? != b"endobj" {
        return None;
    }
    Some(Object {
        id,
        pos,
        end: c.p,
        value,
        stream,
        packed: false,
    })
}
