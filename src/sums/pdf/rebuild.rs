use super::xref::Index;
use super::*;

fn scan(d: &[u8], budget: &mut Budget) -> Option<(Objects, usize, BTreeSet<Id>)> {
    let mut objects = Objects::new();
    let mut lost = BTreeSet::new();
    let mut c = Cursor { d, p: 0 };
    let mut end = 0;
    loop {
        c.skip();
        if c.p >= d.len() || d[c.p..].starts_with(b"xref") || d[c.p..].starts_with(b"startxref") {
            break;
        }
        if objects.len() + lost.len() > 100000 {
            return budget.stop();
        }
        if let Some((id, _)) = header(d, c.p) {
            if objects.contains_key(&id) || lost.contains(&id) {
                return None;
            }
            if let Some(o) = object(d, c.p, budget) {
                c.p = o.end;
                end = c.p;
                objects.insert(id, o);
                continue;
            }
            budget.spend(d.len() - c.p)?;
            lost.insert(id);
        }
        c.p += d[c.p..]
            .iter()
            .position(|&v| matches!(v, 10 | 13))
            .unwrap_or(d.len() - c.p);
    }
    let mut tail = Cursor { d, p: end };
    tail.skip();
    Some((objects, tail.p, lost))
}

fn position(d: &[u8], tail: usize, objects: &Objects) -> Option<usize> {
    if d.get(tail..)?.starts_with(b"xref") {
        return Some(tail);
    }
    objects
        .values()
        .find(|o| o.value.is(b"XRef"))
        .map(|o| o.pos)
}

fn offsets(objects: &Objects, index: &Index) -> Option<Vec<Edit>> {
    let mut edits = Vec::new();
    for (&n, loc) in &index.entries {
        if let Link::Direct(pos, g, span) = loc {
            let obj = objects.get(&(n, *g))?;
            if obj.pos != *pos {
                let field = span.clone()?;
                if field.len() != 10 {
                    return None;
                }
                edits.push(Edit {
                    span: field,
                    bytes: format!("{:010}", obj.pos).into_bytes(),
                    proven: false,
                })
            }
        }
    }
    Some(edits)
}

fn alive(
    id: Id,
    objects: &Objects,
    lost: &BTreeSet<Id>,
    seen: &mut BTreeSet<Id>,
    depth: usize,
    budget: &mut Budget,
) -> Option<bool> {
    if lost.contains(&id) || !objects.contains_key(&id) {
        return Some(false);
    }
    if !seen.insert(id) {
        return Some(true);
    }
    if depth > 64 {
        return None;
    }
    let v = &objects.get(&id)?.value;
    if v.is(b"Pages") || v.is(b"Catalog") {
        return Some(true);
    }
    let mut refs = vec![];
    v.refs(&mut refs);
    budget.spend(128 + refs.len() * 32)?;
    for child in refs {
        if !alive(child, objects, lost, seen, depth + 1, budget)? {
            return Some(false);
        }
    }
    Some(true)
}

struct Tree<'a> {
    objects: &'a Objects,
    lost: &'a BTreeSet<Id>,
    seen: BTreeSet<Id>,
    replace: BTreeMap<Id, (usize, Vec<Id>)>,
}

impl Tree<'_> {
    fn visit(&mut self, id: Id, depth: usize, budget: &mut Budget) -> Option<usize> {
        if !self.seen.insert(id) || depth > 64 {
            return None;
        }
        let v = &self.objects.get(&id)?.value;
        if !v.is(b"Pages") {
            return None;
        }
        let Value::Dict(dict) = v else { return None };
        let mut refs = vec![];
        for (key, value) in dict {
            if key != b"Kids" && key != b"Parent" {
                value.refs(&mut refs)
            }
        }
        let mut inherited = BTreeSet::new();
        for r in refs {
            if !alive(r, self.objects, self.lost, &mut inherited, 0, budget)? {
                return None;
            }
        }
        let kids = v.get(b"Kids")?.array()?;
        let mut kept = vec![];
        let mut count = 0;
        for kid in kids {
            let child = kid.id()?;
            let Some(o) = self.objects.get(&child) else {
                continue;
            };
            let n = if o.value.is(b"Pages") {
                self.visit(child, depth + 1, budget)?
            } else if o.value.is(b"Page") {
                usize::from(alive(
                    child,
                    self.objects,
                    self.lost,
                    &mut BTreeSet::new(),
                    0,
                    budget,
                )?)
            } else {
                return None;
            };
            if n != 0 {
                kept.push(child);
                count += n
            }
        }
        if kept.len() != kids.len() || v.int(b"Count")? != count {
            self.replace.insert(id, (count, kept));
        }
        Some(count)
    }
}

fn append(
    d: &mut Vec<u8>,
    id: Id,
    body: &[u8],
    entries: &mut BTreeMap<usize, (usize, usize)>,
) -> Option<()> {
    if d.len() + body.len() + 64 > MAX {
        return None;
    }
    entries.insert(id.0, (d.len(), id.1));
    d.extend_from_slice(format!("{} {} obj\n", id.0, id.1).as_bytes());
    d.extend_from_slice(body);
    d.extend_from_slice(b"\nendobj\n");
    Some(())
}

fn page_dict(body: &[u8], n: usize, kids: &[Id], budget: &mut Budget) -> Option<Vec<u8>> {
    let mut fields = Vec::new();
    for (key, text) in [
        (
            b"/Kids".as_slice(),
            format!(
                "[{}]",
                kids.iter()
                    .map(|(a, b)| format!("{a} {b} R"))
                    .collect::<Vec<_>>()
                    .join(" ")
            ),
        ),
        (b"/Count", n.to_string()),
    ] {
        let start = find(body, key)? + key.len();
        let mut c = Cursor { d: body, p: start };
        c.value(budget, 0)?;
        fields.push((start..c.p, text))
    }
    fields.sort_by_key(|(r, _)| r.start);
    if fields[0].0.end > fields[1].0.start {
        return None;
    }
    let mut new = body.to_vec();
    for (range, s) in fields.into_iter().rev() {
        new.splice(range, format!(" {s} ").bytes());
    }
    Some(new)
}

fn write(
    d: &mut Vec<u8>,
    objects: &Objects,
    root: Id,
    lost: &BTreeSet<Id>,
    replace: &BTreeMap<Id, (usize, Vec<Id>)>,
    lengths: &BTreeMap<Id, (Range<usize>, usize)>,
    budget: &mut Budget,
) -> Option<()> {
    let mut entries = BTreeMap::new();
    let mut packed = BTreeMap::new();
    d.push(b'\n');
    for (&id, o) in objects {
        if lost.contains(&id) || o.packed {
            continue;
        }
        if o.value.is(b"ObjStm") {
            let bytes = xref::raw(d, o, budget)?;
            let mut c = Cursor { d: &bytes, p: 0 };
            for _ in 0..o.value.int(b"N")? {
                let key = (c.num()?, 0);
                c.num()?;
                let q = objects.get(&key)?;
                let body = bytes.get(q.pos..q.end)?.to_vec();
                if packed.insert(key, body).is_some() {
                    return None;
                }
            }
            continue;
        }
        if entries.insert(id.0, (o.pos, id.1)).is_some() {
            return None;
        }
    }
    for (&id, body) in &packed {
        if !lost.contains(&id) && !replace.contains_key(&id) {
            append(d, id, body, &mut entries)?
        }
    }
    for (&id, (span, n)) in lengths {
        let o = objects.get(&id)?;
        let p = header(d, o.pos)?.1;
        if span.start < p || span.end > o.end - 6 {
            return None;
        }
        let mut body = d.get(p..o.end - 6)?.to_vec();
        body.splice(span.start - p..span.end - p, n.to_string().bytes());
        append(d, id, &body, &mut entries)?;
    }
    for (&id, (n, kids)) in replace {
        let o = objects.get(&id)?;
        let raw = if o.packed {
            packed.get(&id)?.as_slice()
        } else {
            let p = header(d, o.pos)?.1;
            d.get(p..o.end - 6)?
        };
        let body = page_dict(raw, *n, kids, budget)?;
        append(d, id, &body, &mut entries)?;
    }
    let size = entries.keys().next_back()?.checked_add(1)?;
    if size > 200000 {
        return budget.stop();
    }
    let pos = d.len();
    if pos + size * 20 + 256 > MAX {
        return budget.stop();
    }
    d.extend_from_slice(format!("xref\n0 {size}\n0000000000 65535 f \n").as_bytes());
    for i in 1..size {
        if let Some((p, g)) = entries.get(&i) {
            d.extend_from_slice(format!("{p:010} {g:05} n \n").as_bytes());
        } else {
            d.extend_from_slice(b"0000000000 00000 f \n")
        }
    }
    d.extend_from_slice(
        format!(
            "trailer\n<< /Size {size} /Root {} {} R >>\nstartxref\n{pos}\n%%EOF\n",
            root.0, root.1
        )
        .as_bytes(),
    );
    Some(())
}

pub(super) fn recover(
    d: &mut Vec<u8>,
    budget: &mut Budget,
    parts: &mut Parts,
    cut: bool,
) -> Option<()> {
    let (mut objects, tail, mut lost) = scan(d, budget)?;
    indirect_lengths(d, &mut objects);
    let at = position(d, tail, &objects);
    let pointer = xref::start(d);
    let index = at.and_then(|p| xref::read(d, p, budget));
    let mut edits = vec![];
    let mut lengths = BTreeMap::new();
    let mut framing = cut || index.is_none();
    if let Some(i) = &index {
        if i.updated {
            return None;
        }
        if !objects.get(&i.root).is_some_and(|o| o.value.is(b"Catalog"))
            && objects.values().any(|o| o.value.is(b"Catalog"))
        {
            framing = true;
            let catalogs = objects
                .values()
                .filter(|o| o.value.is(b"Catalog"))
                .collect::<Vec<_>>();
            if catalogs.len() == 1 && catalogs[0].id.1 == i.root.1 && d[tail..].starts_with(b"xref")
            {
                let trailer = tail + find(&d[tail..], b"trailer")?;
                let mut c = Cursor {
                    d,
                    p: trailer + find(&d[trailer..], b"/Root")? + 5,
                };
                c.skip();
                let begin = c.p;
                if c.num()? == i.root.0 {
                    if let Some(e) = decimal(d, begin..c.p, catalogs[0].id.0) {
                        edits.push(e)
                    }
                }
            }
        }
        if let Some((p, span)) = &pointer {
            if Some(*p) != at {
                framing = true;
                if let Some(e) = decimal(d, span.clone(), at?) {
                    edits.push(e)
                }
            }
        } else {
            framing = true
        }
        if let Some(fixes) = offsets(&objects, i) {
            framing |= !fixes.is_empty();
            edits.extend(fixes)
        } else {
            framing = true
        }
        for (&n, loc) in &i.entries {
            if let Link::Direct(_, g, _) = loc {
                if !objects.contains_key(&(n, *g)) {
                    lost.insert((n, *g));
                }
            }
        }
    }
    let blank = super::super::erased(d);
    let shortened = at
        .zip(pointer.as_ref())
        .is_some_and(|(actual, (claimed, _))| actual < *claimed && *claimed - actual >= 8);
    let loss = cut || blank || shortened;
    if !loss && index.is_none() && d[tail..].starts_with(b"xref") && d[tail..].contains(&b'#') {
        return None;
    }
    if !loss && !lost.is_empty() {
        return None;
    }
    let mut bad = vec![];
    for (&id, o) in &objects {
        let Some(span) = o.stream.clone() else {
            continue;
        };
        if o.value.flate() && deflate::zlib(&d[span.clone()], budget).is_none() {
            bad.push((id, span));
            continue;
        }
        let Value::Num(n, r) = length(&o.value, &objects)? else {
            return None;
        };
        if *n != span.len() {
            if !o.value.flate() {
                return None;
            }
            if let Some(e) = decimal(d, r.clone(), span.len()) {
                edits.push(e)
            }
            let target = o.value.get(b"Length")?.id().unwrap_or(id);
            lengths.insert(target, (r.clone(), span.len()));
            framing = true;
        }
    }
    if !cut
        && edits.len() == 1
        && bad.is_empty()
        && lost.is_empty()
        && attempt(d, &edits[0], budget, parts)
    {
        return Some(());
    }
    if budget.limited {
        return None;
    }
    if !bad.is_empty() && !loss {
        parts.foreign = false;
        return None;
    }
    if index.is_none() && !loss && objects.values().any(|o| o.value.is(b"XRef")) {
        return None;
    }
    for (id, _) in bad {
        lost.insert(id);
    }
    if !framing && !blank {
        return None;
    }
    if !edits.is_empty() && !framing {
        return None;
    }
    for id in &lost {
        objects.remove(id);
    }
    xref::expand(d, &mut objects, budget)?;
    if objects.values().any(|o| !o.value.known()) {
        return None;
    }
    let mut catalogs = objects.values().filter(|o| o.value.is(b"Catalog"));
    let root = catalogs.next()?;
    if catalogs.next().is_some() {
        return None;
    }
    let pages = root.value.get(b"Pages")?.id()?;
    for o in objects.values() {
        let mut refs = vec![];
        o.value.refs(&mut refs);
        for id in refs {
            if !objects.contains_key(&id) {
                lost.insert(id);
            }
        }
    }
    if !loss && !lost.is_empty() {
        return None;
    }
    let mut tree = Tree {
        objects: &objects,
        lost: &lost,
        seen: BTreeSet::new(),
        replace: BTreeMap::new(),
    };
    if tree.visit(pages, 0, budget)? == 0 {
        return None;
    }
    write(d, &objects, root.id, &lost, &tree.replace, &lengths, budget)?;
    if !inspect(d, budget, false)?.is_empty() {
        return None;
    }
    parts.rebuilt = true;
    parts.damaged = lost.iter().map(|(n, g)| format!("{n} {g} obj")).collect();
    parts.intact = objects
        .keys()
        .map(|(n, g)| format!("{n} {g} obj"))
        .collect();
    Some(())
}
