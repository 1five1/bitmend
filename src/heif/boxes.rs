use super::{be, Patch};

pub(super) type Tag = [u8; 4];

pub(super) struct Atom {
    pub tag: Tag,
    pub start: usize,
    pub body: usize,
    pub end: usize,
    pub children: Vec<Atom>,
}

impl Atom {
    pub fn child(&self, key: &Tag) -> Option<&Atom> {
        let mut iter = self.children.iter().filter(|b| b.tag == *key);
        let found = iter.next()?;
        iter.next().is_none().then_some(found)
    }
    pub fn contents<'a>(&self, d: &'a [u8]) -> &'a [u8] {
        &d[self.body..self.end]
    }
}

const NAMES: &[&Tag] = &[
    b"ftyp", b"meta", b"mdat", b"hdlr", b"pitm", b"iinf", b"infe", b"iloc", b"iprp", b"ipma",
    b"ipco", b"iref", b"idat", b"thmb", b"auxl", b"dimg", b"hvcC", b"av1C", b"ispe", b"pixi",
    b"colr", b"auxC", b"clap",
];

#[derive(Default)]
pub(super) struct Scan {
    pub damaged: bool,
    pub edits: Vec<Patch>,
    pub trial: bool,
    nodes: usize,
    scanned: usize,
}

impl Scan {
    pub fn suggest(&mut self, d: &[u8], p: usize, value: &[u8]) {
        if self.trial || self.edits.len() >= 256 {
            return;
        }
        if let Some(old) = d.get(p..p + value.len()) {
            if old.iter().zip(value).filter(|(a, b)| a != b).count() == 1 {
                let i = old.iter().zip(value).position(|(a, b)| a != b).unwrap();
                let edit = (p + i, value[i]);
                if !self.edits.contains(&edit) {
                    self.edits.push(edit)
                }
            }
        }
    }

    fn sizes(&mut self, d: &[u8], start: usize, body: usize, limit: usize) {
        if self.trial {
            return;
        }
        let mut candidate = |q: usize| {
            if body == start + 16 {
                self.suggest(d, start + 8, &((q - start) as u64).to_be_bytes())
            } else {
                self.suggest(d, start, &((q - start) as u32).to_be_bytes())
            }
        };
        candidate(limit);
        for q in body..limit.saturating_sub(7).min(body + 65536) {
            if d[q + 4].is_ascii_alphabetic() && NAMES.iter().any(|tag| tag[..] == d[q + 4..q + 8])
            {
                candidate(q)
            }
        }
    }

    pub fn parse(&mut self, d: &[u8]) -> Atom {
        let mut root = Atom {
            tag: *b"root",
            start: 0,
            body: 0,
            end: d.len(),
            children: vec![],
        };
        self.children(d, &mut root, 0, 0);
        root
    }

    fn children(&mut self, d: &[u8], a: &mut Atom, mut p: usize, depth: usize) {
        if depth > 12 || p > a.end {
            self.damaged = true;
            return;
        }
        while p < a.end {
            self.nodes += 1;
            if self.nodes > 32768 || a.end - p < 8 {
                self.damaged = true;
                return;
            }
            let tag: Tag = d[p + 4..p + 8].try_into().unwrap();
            let size = be(d, p, 4).unwrap();
            let body = p + if size == 1 { 16 } else { 8 };
            if body > a.end {
                self.damaged = true;
                return;
            }
            let n = match size {
                0 => a.end - p,
                1 => be(d, p + 8, 8).unwrap_or(usize::MAX),
                _ => size,
            };
            let stop = p.saturating_add(n);
            if !NAMES.contains(&&tag) && !self.trial {
                for name in NAMES {
                    self.suggest(d, p + 4, *name)
                }
            }
            let bad_next = stop < a.end
                && (a.end - stop < 8
                    || be(d, stop, 4).is_none_or(|sz| sz > a.end - stop)
                    || !d[stop + 4..stop + 8].iter().all(u8::is_ascii_graphic));
            if stop < body || stop > a.end || bad_next || stop == a.end && tag != *b"mdat" {
                if self.scanned < 8 << 20 {
                    self.sizes(d, p, body, a.end);
                    self.scanned += 65536.min(a.end - body);
                }
            }
            if stop < body || stop > a.end {
                self.damaged = true;
                if stop < body || tag != *b"mdat" {
                    return;
                }
            }
            let mut child = Atom {
                tag,
                start: p,
                body,
                end: stop.min(a.end),
                children: vec![],
            };
            let sub = match (&tag, &a.tag) {
                (b"meta", _) | (b"iref", b"meta") => Some(body + 4),
                (b"iinf", b"meta") => Some(body + 4 + if d.get(body) == Some(&0) { 2 } else { 4 }),
                (b"iprp", b"meta") | (b"ipco", b"iprp") => Some(body),
                (
                    b"moov" | b"trak" | b"mdia" | b"minf" | b"stbl" | b"dinf" | b"edts" | b"mvex"
                    | b"moof" | b"traf",
                    _,
                ) => Some(body),
                _ => None,
            };
            if let Some(start) = sub {
                self.children(d, &mut child, start, depth + 1)
            }
            a.children.push(child);
            p = stop;
        }
    }
}
