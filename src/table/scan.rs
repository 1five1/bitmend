use super::{
    long,
    page::{Cell, Page},
    record::{record, Root},
    Edit,
};
use std::collections::{BTreeMap, BTreeSet};

pub(super) struct Scan<'a> {
    d: &'a [u8],
    size: usize,
    usable: usize,
    encoding: usize,
    auto: bool,
    marks: Vec<u8>,
    duplicates: BTreeSet<usize>,
    roots: Vec<Root>,
    rights: Vec<(usize, usize)>,
    rows: BTreeMap<String, usize>,
    affected: BTreeSet<String>,
    pub edits: Vec<Edit>,
    pub errors: usize,
    pub checks: usize,
    pub checks_failed: usize,
}
fn sum(d: &[u8]) -> [u8; 8] {
    let (mut a, mut b) = (0u32, 0u32);
    for w in d.chunks_exact(8) {
        let x = u32::from_le_bytes([w[0], w[1], w[2], w[3]]);
        let y = u32::from_le_bytes([w[4], w[5], w[6], w[7]]);
        a = a.wrapping_add(x).wrapping_add(b);
        b = b.wrapping_add(y).wrapping_add(a)
    }
    let mut out = [0; 8];
    out[..4].copy_from_slice(&a.to_le_bytes());
    out[4..].copy_from_slice(&b.to_le_bytes());
    out
}
impl<'a> Scan<'a> {
    fn page(&self, p: usize) -> Option<&'a [u8]> {
        if p == 0 || p >= self.marks.len() {
            return None;
        }
        let at = (p - 1) * self.size;
        self.d.get(at..at + self.usable)
    }
    fn claim(&mut self, p: usize, kind: u8, parent: usize) -> Option<&'a [u8]> {
        let d = self.page(p)?;
        if self.marks[p] != 0 {
            self.duplicates.insert(p);
            return None;
        }
        self.marks[p] = kind;
        if self.auto && p != 1 {
            let stride = self.usable / 5 + 1;
            let map = 2 + (p - 2) / stride * stride;
            if map == p {
                return None;
            }
            let entry = self.page(map)?;
            let at = (p - map - 1) * 5;
            if *entry.get(at)? != kind || long(entry, at + 1)? != parent {
                self.errors += 1
            }
        }
        Some(d)
    }
    fn free(&mut self) -> Option<usize> {
        let mut first = long(self.d, 32)?;
        let mut total = 0;
        while first != 0 {
            let d = self.claim(first, 2, 0)?;
            let count = long(d, 4)?;
            if count > self.usable / 4 - 2 {
                return None;
            }
            for i in 0..count {
                self.claim(long(d, 8 + 4 * i)?, 2, 0)?;
            }
            first = long(d, 0)?;
            total += 1 + count;
        }
        Some(total)
    }
    fn payload(&mut self, page: usize, d: &[u8], c: &Cell, schema: bool) -> Option<()> {
        if c.rest > self.d.len() {
            return None;
        }
        let local = &d[c.bytes.clone()];
        if c.rest == 0 {
            return record(local, local.len(), schema, self.encoding, &mut self.roots);
        }
        let mut v = local.to_vec();
        let mut left = c.rest;
        let mut link = long(d, c.bytes.end)?;
        let (mut kind, mut parent) = (3, page);
        while left != 0 {
            let next = self.claim(link, kind, parent)?;
            let n = left.min(self.usable - 4);
            let copy = n.min(65536 - v.len());
            v.extend_from_slice(&next[4..4 + copy]);
            parent = link;
            kind = 4;
            left -= n;
            link = long(next, 0)?;
        }
        if link != 0 {
            return None;
        }
        record(
            &v,
            local.len() + c.rest,
            schema,
            self.encoding,
            &mut self.roots,
        )
    }
    fn tree(&mut self, root: &Root, schema: bool) {
        let before = self.errors;
        let mut queue = vec![(root.page, 0usize, 0usize)];
        let mut family = if schema {
            Some(true)
        } else if root.table {
            None
        } else {
            Some(false)
        };
        let mut leaf = None;
        let mut rows = 0;
        while let Some((p, parent, depth)) = queue.pop() {
            let Some(data) = self.claim(p, if parent == 0 { 1 } else { 5 }, parent) else {
                self.errors += 1;
                continue;
            };
            let h = if p == 1 { 100 } else { 0 };
            if depth > 48 {
                self.errors += 1;
                continue;
            }
            let Some(page) = Page::read(data, h) else {
                self.errors += 1;
                if self.edits.len() < 64 {
                    self.edits.extend(
                        Page::alternatives(data, h)
                            .into_iter()
                            .map(|(at, width, v)| ((p - 1) * self.size + at, width, v)),
                    )
                }
                continue;
            };
            let table = matches!(page.kind, 5 | 13);
            if *family.get_or_insert(table) != table {
                self.errors += 1;
                continue;
            }
            if let Some(right) = page.right {
                self.rights.push(((p - 1) * self.size + h + 8, right));
                queue.push((right, p, depth + 1));
            } else if *leaf.get_or_insert(depth) != depth {
                self.errors += 1
            }
            if queue.len() + page.cells.len() > 1 << 20 {
                self.errors += 1;
                break;
            }
            for cell in page.cells {
                if let Some(child) = cell.child {
                    queue.push((child, p, depth + 1))
                }
                if page.kind != 5 {
                    if self.payload(p, data, &cell, schema).is_some() {
                        rows += 1
                    } else {
                        self.errors += 1
                    }
                }
            }
        }
        if root.table {
            self.rows.insert(root.name.clone(), rows);
        }
        if self.errors > before {
            self.affected.insert(root.name.clone());
        }
    }
    pub fn note(&self) -> String {
        let list = self
            .rows
            .iter()
            .filter(|(name, _)| self.affected.is_empty() || self.affected.contains(*name))
            .take(20)
            .map(|(name, n)| format!("{name} ({n} readable rows)"))
            .collect::<Vec<_>>()
            .join(", ");
        if list.is_empty() {
            "schema or page ownership could not be verified".into()
        } else {
            format!("page checks failed, {list}")
        }
    }
    fn field(&mut self, p: usize, w: usize, value: usize) {
        self.errors += 1;
        self.edits.push((p, w, value))
    }
    pub fn run(d: &'a [u8], size: usize) -> Option<Self> {
        if d.len() < size || d.len() % size != 0 {
            return None;
        }
        let pages = d.len() / size;
        let usable = size.checked_sub(d[20] as usize)?;
        if usable < 480 {
            return None;
        }
        let auto = long(d, 52)? != 0;
        let encoding = long(d, 56)?;
        let mut s = Self {
            d,
            size,
            usable,
            encoding,
            auto,
            marks: vec![0; pages + 1],
            duplicates: BTreeSet::new(),
            roots: Vec::new(),
            rights: Vec::new(),
            rows: BTreeMap::new(),
            affected: BTreeSet::new(),
            edits: Vec::new(),
            errors: 0,
            checks: 0,
            checks_failed: 0,
        };
        if d[20] == 8 {
            for page in d.chunks_exact(size) {
                if sum(&page[..usable]) == page[usable..] && page[usable..] != [0; 8] {
                    s.checks += 1
                } else {
                    s.checks_failed += 1
                }
            }
            if s.checks > 0 && s.checks_failed != 0 {
                s.errors += 1
            }
        }
        let count = long(d, 28)?;
        if count != 0 && count != pages && long(d, 24)? == long(d, 92)? {
            s.field(28, 4, pages)
        }
        for (i, &v) in [64, 32, 32].iter().enumerate() {
            if d[21 + i] != v {
                s.field(21 + i, 1, v as usize)
            }
        }
        for i in [18, 19] {
            if !matches!(d[i], 1 | 2) {
                s.errors += 1
            }
        }
        if long(d, 44)? > 4 || encoding > 3 {
            s.errors += 1
        }
        if auto {
            for i in (2..=pages).step_by(usable / 5 + 1) {
                s.marks[i] = 6
            }
        }
        match s.free() {
            Some(count) if count != long(d, 36)? => s.field(36, 4, count),
            None => s.errors += 1,
            _ => (),
        }
        s.tree(
            &Root {
                page: 1,
                name: "sqlite_schema".into(),
                table: true,
            },
            true,
        );
        let roots = std::mem::take(&mut s.roots);
        if auto {
            let largest = roots.iter().map(|x| x.page).max().unwrap_or(1);
            if largest != long(d, 52)? {
                s.errors += 1
            }
        }
        for root in &roots {
            s.tree(root, false)
        }
        let missing = s
            .marks
            .iter()
            .enumerate()
            .skip(1)
            .filter_map(|(n, &v)| (v == 0).then_some(n))
            .take(129)
            .collect::<Vec<_>>();
        if !missing.is_empty() {
            s.errors += 1;
            if missing.len() <= 128 {
                for &(at, old) in &s.rights {
                    if old != 0 && old <= pages && !s.duplicates.contains(&old) {
                        continue;
                    }
                    for &p in &missing {
                        if s.edits.len() >= 256 {
                            return Some(s);
                        }
                        if matches!(s.page(p)?[0], 2 | 5 | 10 | 13) {
                            s.edits.push((at, 4, p))
                        }
                    }
                }
            }
        }
        Some(s)
    }
}
