use super::{letter, Reader};
use std::collections::HashMap;

#[derive(Clone)]
pub struct Xml {
    at: usize,
    open: Vec<(usize, usize)>,
    root: bool,
    free: bool,
}

fn name(d: &[u8], at: usize) -> usize {
    let first = d.get(at).is_some_and(|b| b.is_ascii_alphabetic() || matches!(b, b'_' | b':' | 0x80..));
    if !first {
        return 0;
    }
    d[at..].iter().take_while(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b':' | b'-' | b'.' | 0x80..)).count()
}

fn find(d: &[u8], at: usize, what: &[u8]) -> Option<usize> {
    d.get(at..)?.windows(what.len()).position(|w| w == what).map(|p| at + p)
}

fn draws(b: u8) -> bool {
    b.is_ascii_digit() || b.is_ascii_whitespace() || b",.+-eEMmLlHhVvCcSsQqTtAaZz".contains(&b)
}

fn stray(value: &[u8]) -> Option<usize> {
    let odd: Vec<usize> = (0..value.len()).filter(|&k| !draws(value[k])).collect();
    let one = matches!(odd[..], [_] | [_, _] | [_, _, _]) && value.len() > 12 * odd.len();
    let near = odd.iter().all(|&k| (0..8).any(|b| draws(value[k] ^ 1 << b)) && (k == 0 || k + 1 == value.len() || draws(value[k - 1]) && draws(value[k + 1])));
    (one && near).then(|| odd[0])
}

fn space(d: &[u8], at: usize) -> usize {
    at + d.get(at..).unwrap_or(&[]).iter().take_while(|b| b.is_ascii_whitespace()).count()
}

impl Xml {
    fn clean(&self, d: &[u8], from: usize, to: usize) -> Result<(), usize> {
        let mut at = from;
        while at < to {
            at += if self.free && d[at] >= 0x7f || d[at] == 0x7f { 1 } else { letter(d, at).ok_or(at)? };
        }
        Ok(())
    }

    fn char(&self, d: &[u8], at: usize) -> Result<usize, usize> {
        if d.get(at) == Some(&b'&') {
            let end = d[at..].iter().take(60).position(|&b| b == b';').ok_or(at + 1)?;
            let s = &d[at + 1..at + end];
            let good = match s {
                [b'#', b'x', rest @ ..] => !rest.is_empty() && rest.iter().all(u8::is_ascii_hexdigit),
                [b'#', rest @ ..] => !rest.is_empty() && rest.iter().all(u8::is_ascii_digit),
                _ => end > 1 && name(d, at + 1) == end - 1,
            };
            return if good { Ok(end + 1) } else { Err(at + 1) };
        }
        if self.free && d.get(at).is_some_and(|&b| b >= 0x7f) {
            return Ok(1);
        }
        match letter(d, at) {
            Some(n) => Ok(n),
            None if d.get(at) == Some(&0x7f) => Ok(1),
            None => Err(at),
        }
    }

    fn tag(&mut self, d: &[u8]) -> Result<(), usize> {
        let begin = self.at + 1;
        let n = name(d, begin);
        if n == 0 {
            return Err(begin);
        }
        self.clean(d, begin, begin + n)?;
        let mut at = begin + n;
        let mut all: Vec<&[u8]> = Vec::new();
        loop {
            let next = space(d, at);
            match d.get(next) {
                Some(b'>') => {
                    self.open.push((begin, n));
                    self.at = next + 1;
                    return Ok(());
                }
                Some(b'/') if d.get(next + 1) == Some(&b'>') => {
                    self.at = next + 2;
                    return Ok(());
                }
                Some(_) if next > at => (),
                _ => return Err(next),
            }
            let n = name(d, next);
            if n == 0 {
                return Err(next);
            }
            self.clean(d, next, next + n)?;
            let word = &d[next..next + n];
            let odd = word.len() > 4 && word[..5].iter().zip(b"xmlns").map(|(a, b)| (a ^ b).count_ones()).sum::<u32>() == 1;
            if odd || all.contains(&word) {
                return Err(next + n);
            }
            all.push(word);
            at = space(d, next + n);
            if d.get(at) != Some(&b'=') {
                return Err(at);
            }
            at = space(d, at + 1);
            let quote = *d.get(at).filter(|b| matches!(b, b'"' | b'\'')).ok_or(at)?;
            at += 1;
            let value = at;
            while d.get(at) != Some(&quote) {
                if d.get(at) == Some(&b'<') {
                    return Err(at);
                }
                at += self.char(d, at)?;
            }
            if word == b"d" && d[begin..].starts_with(b"path") || word == b"points" && d[begin..].starts_with(b"poly") {
                if let Some(p) = stray(&d[value..at]) {
                    return Err(value + p);
                }
            }
            at += 1;
        }
    }
}

impl Reader for Xml {
    fn new() -> Self {
        Xml { at: 0, open: Vec::new(), root: false, free: false }
    }

    fn at(&self) -> usize {
        self.at
    }

    fn step(&mut self, d: &[u8]) -> Result<bool, usize> {
        if self.at == 0 && d.starts_with(&[0xef, 0xbb, 0xbf]) {
            self.at = 3;
        }
        if self.at >= d.len() {
            return if self.open.is_empty() && self.root { Ok(false) } else { Err(d.len()) };
        }
        let rest = &d[self.at..];
        if rest[0] != b'<' {
            let from = self.at;
            let mut at = from;
            while at < d.len() && d[at] != b'<' {
                if self.open.is_empty() && !d[at].is_ascii_whitespace() {
                    return Err(at);
                }
                at += self.char(d, at)?;
            }
            let text = &d[from..at];
            let head = text.iter().take_while(|b| b.is_ascii_whitespace()).count();
            let end = text.trim_ascii_end();
            if text.get(head).is_some_and(|b| (b ^ b'<').is_power_of_two()) && end.ends_with(b"/>") && name(d, from + head + 1) > 0 && find(text, 0, b"=\"").is_some() {
                return Err(from + head);
            }
            self.at = at;
            return Ok(true);
        }
        let past = |what: &[u8]| find(d, self.at + 2, what).map(|p| p + what.len()).ok_or(d.len());
        if rest.starts_with(b"<!--") {
            let end = past(b"-->")?;
            self.clean(d, self.at, end)?;
            self.at = end;
        } else if rest.starts_with(b"<![CDATA[") && !self.open.is_empty() {
            let end = past(b"]]>")?;
            self.clean(d, self.at, end)?;
            self.at = end;
        } else if rest.starts_with(b"<?") {
            if name(d, self.at + 2) == 0 {
                return Err(self.at + 2);
            }
            let end = past(b"?>")?;
            let head = &d[self.at..end];
            if head.contains(&b'<') && head[1..].contains(&b'<') {
                return Err(self.at + 1 + head[1..].iter().position(|&b| b == b'<').unwrap_or(0));
            }
            if self.at < 4 && !rest.starts_with(b"<?xml") {
                return Err(self.at + 5);
            }
            if rest.starts_with(b"<?xml ") {
                if find(head, 0, b"version=").is_none() {
                    return Err(self.at + 8);
                }
                if let Some(p) = find(head, 0, b"encoding=") {
                    let name = head[p + 10..].to_ascii_lowercase();
                    let n = name.iter().take_while(|b| b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_')).count();
                    if !matches!(head[p + 9], b'"' | b'\'') || head.get(p + 10 + n) != Some(&head[p + 9]) || n < 3 {
                        return Err(self.at + p + 9);
                    }
                    self.free = !name.starts_with(b"utf") && !name.starts_with(b"us-ascii");
                }
            }
            self.clean(d, self.at, end)?;
            if head[1..].contains(&b'?') && rest.starts_with(b"<?xml ") && head.iter().filter(|b| matches!(b, b'"' | b'\'')).count() % 2 == 1 {
                return Err(self.at + 20);
            }
            self.at = end;
        } else if rest.starts_with(b"<!DOCTYPE") && !self.root {
            let mut deep = 0;
            let end = rest.iter().position(|&b| {
                deep += match b { b'[' => 1, b']' => -1, _ => 0 };
                b == b'>' && deep == 0
            });
            let end = self.at + end.ok_or(d.len())? + 1;
            self.clean(d, self.at, end)?;
            self.at = end;
        } else if rest.starts_with(b"</") {
            let n = name(d, self.at + 2);
            let end = space(d, self.at + 2 + n);
            let Some(&(a, m)) = self.open.last() else { return Err(self.at + 1) };
            if n == 0 || d[a..a + m] != d[self.at + 2..self.at + 2 + n] {
                return Err(self.at + 2 + n);
            }
            if d.get(end) != Some(&b'>') {
                return Err(end);
            }
            self.open.pop();
            self.at = end + 1;
        } else {
            if self.root && self.open.is_empty() {
                return Err(self.at);
            }
            self.root = true;
            self.tag(d)?;
        }
        Ok(true)
    }

    fn pair(&self, d: &[u8], p: usize) -> Vec<(usize, u8)> {
        let head = d.get(self.at..p).unwrap_or(&[]);
        if head.starts_with(b"<path") || head.starts_with(b"<poly") {
            let open = head.iter().rposition(|b| matches!(b, b'"' | b'\''));
            if open.is_some_and(|q| head[..q].ends_with(b" d=") || head[..q].ends_with(b" points=")) && !matches!(d.get(p), None | Some(b'<')) {
                return (0..8).map(|b| (p, d[p] ^ 1 << b)).filter(|x| draws(x.1)).collect();
            }
        }
        if !d[self.at..].starts_with(b"</") {
            return Vec::new();
        }
        let (Some(&(a, m)), b) = (self.open.last(), self.at + 2) else { return Vec::new() };
        let Some(s) = d.get(b..b + m) else { return Vec::new() };
        let odd: Vec<usize> = (0..m).filter(|&k| d[a + k] != s[k]).collect();
        let [k] = odd[..] else { return Vec::new() };
        if !(d[a + k] ^ s[k]).is_power_of_two() || !matches!(d.get(b + m), Some(b'>' | b' ' | b'\n')) {
            return Vec::new();
        }
        let times = |n: &[u8]| {
            let full = [b"<", n].concat();
            d.windows(full.len() + 1).filter(|w| w.starts_with(&full) && !w[full.len()].is_ascii_alphanumeric()).count()
        };
        let (first, last) = (&d[a..a + m], s);
        match times(first).saturating_sub(1).cmp(&times(last)) {
            std::cmp::Ordering::Less => vec![(a + k, s[k])],
            std::cmp::Ordering::Greater => vec![(b + k, first[k])],
            _ => vec![(a + k, s[k]), (b + k, first[k])],
        }
    }

    fn salvage(d: &[u8]) -> (Vec<u8>, usize) {
        let mut x = Xml::new();
        let mut out = Vec::with_capacity(d.len());
        let mut names: Vec<Vec<u8>> = Vec::new();
        let mut seen: HashMap<Vec<u8>, usize> = HashMap::new();
        let mut kept = 0;
        while x.at < d.len() {
            let from = x.at;
            let before = x.open.len();
            let close = d[from..].starts_with(b"</");
            if close {
                let n = name(d, from + 2);
                let word = d[from + 2..from + 2 + n].to_vec();
                let end = space(d, from + 2 + n);
                if n > 0 && d.get(end) == Some(&b'>') && seen.get(&word).is_some_and(|&c| c > 0) {
                    while let Some(top) = names.pop() {
                        out.extend_from_slice(b"</");
                        out.extend_from_slice(&top);
                        out.push(b'>');
                        x.open.pop();
                        *seen.entry(top.clone()).or_default() -= 1;
                        if top == word {
                            break;
                        }
                    }
                }
                x.at = if d.get(end) == Some(&b'>') { end + 1 } else { end.max(from + 2) };
                if names.is_empty() && x.root {
                    break;
                }
                continue;
            }
            match x.step(d) {
                Ok(_) => {
                    out.extend_from_slice(&d[from..x.at]);
                    kept += x.at - from;
                    if x.open.len() > before {
                        let (a, n) = x.open[before];
                        names.push(d[a..a + n].to_vec());
                        *seen.entry(d[a..a + n].to_vec()).or_default() += 1;
                    }
                }
                Err(p) => {
                    let part = &d[from..p.min(d.len())];
                    if part.starts_with(b"<path") && p > from {
                        if let Some(line) = drawn(part) {
                            out.extend_from_slice(&line);
                            kept += line.len();
                        }
                    }
                    let skip = d[from + 1..].iter().position(|&b| b == b'<');
                    x.at = skip.map_or(d.len(), |s| from + 1 + s);
                }
            }
        }
        for n in names.iter().rev() {
            out.extend_from_slice(b"</");
            out.extend_from_slice(n);
            out.push(b'>');
        }
        out.push(b'\n');
        (out, kept)
    }
}

fn drawn(part: &[u8]) -> Option<Vec<u8>> {
    let at = find(part, 0, b" d=\"")? + 4;
    let body = &part[at..];
    if body.contains(&b'"') {
        return None;
    }
    let end = body.iter().rposition(|b| b.is_ascii_alphabetic() && *b != b'e')?;
    if end < 8 {
        return None;
    }
    let mut out = part[..at + end].to_vec();
    out.extend_from_slice(b"\"/>");
    Some(out)
}
