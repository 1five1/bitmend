use super::{deflate, le16, le32, Budget, Parts, CENTRAL, END, LOCAL};
use crate::png::crc32;
use std::ops::Range;

#[derive(Clone)]
pub(crate) struct Torn {
    pub label: String,
    pub method: usize,
    pub data: Range<usize>,
    pub size: usize,
    pub cut: bool,
}

pub(crate) fn named(label: &str, what: &str) -> String {
    let start = label.rfind('/').map_or(0, |p| p + 1);
    match label[start..].rfind('.').filter(|&p| p > 0) {
        Some(p) => format!("{} ({what}){}", &label[..start + p], &label[start + p..]),
        None => format!("{label} ({what})"),
    }
}

pub(crate) fn blank(d: &[u8]) -> usize {
    let (mut run, mut at) = (0, 0);
    for (i, &b) in d.iter().enumerate() {
        if b != 0 {
            run = 0;
            at = i + 1;
        } else {
            run += 1;
            if run == 64 {
                return at;
            }
        }
    }
    d.len()
}

fn piece(src: &[u8], t: &Torn, budget: &mut Budget) -> Option<(Vec<u8>, String)> {
    let raw = src.get(t.data.clone())?;
    let share = |n: usize| match t.size {
        0 => "first part".to_string(),
        size => format!("first {}", crate::detail::percent((n as f64 / size as f64).min(0.999))),
    };
    if t.method == 0 {
        let text = if raw.len() < t.size { share(raw.len()) } else { "damaged".into() };
        return (raw.len() >= 64 && raw.iter().any(|&b| b != 0)).then(|| (raw.to_vec(), text));
    }
    let most = if t.size > 0 { t.size } else { super::super::LIMIT };
    if let Some(out) = deflate::unpacked(raw, t.size, budget) {
        return Some((out, "damaged".into()));
    }
    let solid = blank(raw);
    let (out, ran_out) = deflate::beginning(&raw[..solid], most, budget);
    let text = if ran_out && (t.cut || solid < raw.len()) { share(out.len()) } else { "damaged".into() };
    (out.len() >= 64).then_some((out, text))
}

#[derive(Default)]
pub(crate) struct Pack {
    d: Vec<u8>,
    central: Vec<u8>,
    count: usize,
}

impl Pack {
    pub fn put(&mut self, name: &str, data: &[u8]) -> bool {
        if self.d.len() + data.len() + self.central.len() > super::super::LIMIT || self.count >= 65535 || name.len() > 65535 {
            return false;
        }
        let offset = self.d.len() as u32;
        let mut head = vec![20, 0, 0, 8, 0, 0, 0, 0, 33, 0];
        head.extend(crc32(data).to_le_bytes());
        head.extend((data.len() as u32).to_le_bytes());
        head.extend((data.len() as u32).to_le_bytes());
        head.extend((name.len() as u16).to_le_bytes());
        head.extend([0, 0]);
        self.d.extend(LOCAL);
        self.d.extend(&head);
        self.d.extend(name.as_bytes());
        self.d.extend(data);
        self.central.extend(CENTRAL);
        self.central.extend([20, 0]);
        self.central.extend(&head);
        self.central.extend([0; 10]);
        self.central.extend(offset.to_le_bytes());
        self.central.extend(name.as_bytes());
        self.count += 1;
        true
    }

    pub fn finish(mut self) -> Option<Vec<u8>> {
        if self.count == 0 {
            return None;
        }
        let start = self.d.len() as u32;
        self.d.extend(&self.central);
        self.d.extend(END);
        self.d.extend([0; 4]);
        self.d.extend((self.count as u16).to_le_bytes());
        self.d.extend((self.count as u16).to_le_bytes());
        self.d.extend((self.central.len() as u32).to_le_bytes());
        self.d.extend(start.to_le_bytes());
        self.d.extend([0, 0]);
        Some(self.d)
    }
}

pub(super) fn add(d: &mut Vec<u8>, src: &[u8], budget: &mut Budget, parts: &mut Parts) -> Option<()> {
    let mut work = budget.fresh();
    let mut found = Vec::new();
    for t in &parts.torn {
        if let Some((data, what)) = piece(src, t, &mut work) {
            found.push((t.label.clone(), named(&t.label, &what), what, data));
        }
    }
    if found.is_empty() {
        return None;
    }
    let mut out = Pack::default();
    if parts.rebuilt {
        let end = d.len().checked_sub(22).filter(|&p| d[p..].starts_with(END))?;
        let start = le32(d, end + 16) as usize;
        out = Pack { count: le16(d, end + 10), central: d.get(start..end)?.to_vec(), d: d[..start].to_vec() };
    }
    for (label, name, what, data) in found {
        if out.put(&name, &data) {
            parts.pieces.push((label, what));
        }
    }
    *d = out.finish()?;
    parts.rebuilt = true;
    Some(())
}
