use super::{letter, Reader};

#[derive(Clone, Copy, PartialEq)]
enum Next {
    Value,
    Key,
    Colon,
    Comma,
}

#[derive(Clone)]
pub struct Json {
    at: usize,
    open: Vec<u8>,
    next: Next,
    some: bool,
}

impl Json {
    fn string(&self, d: &[u8]) -> Result<usize, usize> {
        let mut at = self.at + 1;
        loop {
            match d.get(at) {
                None | Some(b'\n' | b'\r' | b'\t') => return Err(at),
                Some(b'"') => return Ok(at + 1),
                Some(b'\\') => {
                    at += match d.get(at + 1) {
                        Some(b'"' | b'\\' | b'/' | b'b' | b'f' | b'n' | b'r' | b't') => 2,
                        Some(b'u') if d.get(at + 2..at + 6).is_some_and(|s| s.iter().all(u8::is_ascii_hexdigit)) => 6,
                        _ => return Err(at + 1),
                    }
                }
                Some(0x7f) => at += 1,
                Some(_) => at += letter(d, at).ok_or(at)?,
            }
        }
    }

    fn plain(&self, d: &[u8]) -> Result<usize, usize> {
        let n = d[self.at..].iter().take_while(|b| b.is_ascii_alphanumeric() || matches!(b, b'+' | b'-' | b'.')).count();
        let s = &d[self.at..self.at + n];
        if matches!(s, b"true" | b"false" | b"null" | b"NaN" | b"Infinity" | b"-Infinity") {
            return Ok(self.at + n);
        }
        let t = s.strip_prefix(b"-").unwrap_or(s);
        let whole = t.iter().take_while(|b| b.is_ascii_digit()).count();
        let lead = whole > 1 && t[0] == b'0';
        let good = whole > 0 && !lead && t.last().is_some_and(u8::is_ascii_digit) && std::str::from_utf8(s).is_ok_and(|s| s.parse::<f64>().is_ok());
        if good { Ok(self.at + n) } else { Err(self.at + n) }
    }

    fn after(&mut self) {
        self.next = Next::Comma;
    }
}

impl Reader for Json {
    fn new() -> Self {
        Json { at: 0, open: Vec::new(), next: Next::Value, some: false }
    }

    fn at(&self) -> usize {
        self.at
    }

    fn step(&mut self, d: &[u8]) -> Result<bool, usize> {
        if self.at == 0 && d.starts_with(&[0xef, 0xbb, 0xbf]) {
            self.at = 3;
        }
        loop {
            self.at += d[self.at.min(d.len())..].iter().take_while(|b| b.is_ascii_whitespace()).count();
            let rest = &d[self.at.min(d.len())..];
            let skip = if rest.starts_with(b"//") {
                rest.iter().position(|&b| b == b'\n').or(Some(rest.len()))
            } else if rest.starts_with(b"/*") {
                rest.windows(2).position(|w| w == b"*/").map(|p| p + 2)
            } else {
                None
            };
            let Some(n) = skip else { break };
            self.at += n;
        }
        let Some(&b) = d.get(self.at) else {
            return if self.open.is_empty() && self.some && self.next == Next::Comma { Ok(false) } else { Err(d.len()) };
        };
        if self.open.is_empty() && self.some && self.next == Next::Comma {
            let fresh = d[..self.at].iter().rev().take_while(|b| b.is_ascii_whitespace()).any(|&b| b == b'\n');
            if !fresh || !matches!(b, b'{' | b'[') {
                return Err(self.at);
            }
            self.next = Next::Value;
        }
        match (self.next, b) {
            (Next::Value | Next::Key | Next::Comma, b'}' | b']') => {
                let want = if b == b'}' { b'{' } else { b'[' };
                let wrong = self.open.last() != Some(&want) || b == b'}' && self.next == Next::Value;
                if wrong {
                    return Err(self.at);
                }
                self.open.pop();
                self.at += 1;
                self.after();
            }
            (Next::Comma, b',') => {
                self.at += 1;
                self.next = if self.open.last() == Some(&b'{') { Next::Key } else { Next::Value };
            }
            (Next::Key, b'"') => {
                self.at = self.string(d)?;
                self.next = Next::Colon;
            }
            (Next::Colon, b':') => {
                self.at += 1;
                self.next = Next::Value;
            }
            (Next::Value, b'{' | b'[') => {
                self.open.push(b);
                self.some = true;
                self.at += 1;
                self.next = if b == b'{' { Next::Key } else { Next::Value };
            }
            (Next::Value, b'"') => {
                self.at = self.string(d)?;
                self.after();
            }
            (Next::Value, _) => {
                self.at = self.plain(d)?;
                self.after();
            }
            _ => return Err(self.at),
        }
        Ok(true)
    }

    fn salvage(d: &[u8]) -> (Vec<u8>, usize) {
        let mut j = Json::new();
        let mut last = (0, Vec::new());
        while let Ok(true) = j.step(d) {
            if j.next == Next::Comma || d[..j.at].ends_with(b"{") || d[..j.at].ends_with(b"[") {
                last = (j.at, j.open.clone());
            }
        }
        let mut out = d[..last.0].to_vec();
        out.extend(last.1.iter().rev().map(|b| if *b == b'{' { b'}' } else { b']' }));
        out.push(b'\n');
        (out, last.0)
    }
}
