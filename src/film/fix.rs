use super::aac::frame_ok;
use super::bits::{be, be32};
use super::boxes::{children, distance, head, known, Atom};
use super::check::{media, shape_of, Probe, State};
use super::index::{parse_movie, Broken, Movie};

pub(super) fn movie_of(m: &[u8]) -> Result<Movie, Broken> {
    let a = head(m, 0, m.len()).filter(|a| a.end == m.len()).ok_or(Broken::At(0))?;
    parse_movie(m, &a)
}

fn tables_ok(movie: &Movie) -> bool {
    movie.tracks.iter().all(|t| t.tables.is_ok())
}

pub(super) fn verified(d: &[u8], m: &[u8], area: &[(usize, usize)], runs: &[(usize, usize)]) -> bool {
    let Ok(movie) = movie_of(m) else { return false };
    if !tables_ok(&movie) || movie.tracks.is_empty() {
        return false;
    }
    let r = media(d, &movie, area, runs);
    r.clean()
}

const CONTAINERS: &[&[u8; 4]] = &[b"moov", b"trak", b"mdia", b"minf", b"stbl", b"edts", b"dinf", b"mvex"];

fn headers(m: &[u8], from: usize, to: usize, out: &mut Vec<(usize, usize)>, depth: u32) {
    let mut at = from;
    while at + 8 <= to {
        out.push((at, to));
        match head(m, at, to) {
            Some(a) if !a.open => {
                if CONTAINERS.contains(&&a.kind) && depth < 8 {
                    headers(m, a.body, a.end, out, depth + 1);
                }
                at = a.end;
            }
            _ => break,
        }
    }
}

fn plausible_at(m: &[u8], q: usize, to: usize) -> bool {
    let Some(kind) = m.get(q + 4..q + 8) else { return false };
    let kind: [u8; 4] = [kind[0], kind[1], kind[2], kind[3]];
    known(&kind) && head(m, q, to).is_some_and(|a| !a.open)
}

fn candidates(m: &[u8], s: usize, pe: usize) -> Vec<usize> {
    let mut ends = vec![pe];
    let cur = be32(m, s).unwrap_or(0) as usize;
    for b in 0..32 {
        let v = cur ^ (1 << b);
        if v >= 8 && s + v <= pe {
            ends.push(s + v);
        }
    }
    for q in s + 8..pe {
        if m.get(q + 4..q + 8).is_some_and(|k| k.iter().all(|c| c.is_ascii_alphanumeric() || *c == b' ')) && plausible_at(m, q, pe) {
            ends.push(q);
        }
    }
    ends.sort_unstable();
    ends.dedup();
    ends.retain(|&e| e != s + cur);
    ends
}

fn unique<T>(mut found: Vec<T>) -> Option<T> {
    if found.len() == 1 {
        found.pop()
    } else {
        None
    }
}

fn walked(m: &[u8]) -> usize {
    let mut list = Vec::new();
    headers(m, 8, m.len(), &mut list, 0);
    list.len()
}

pub(super) fn sizes(d: &[u8], m: &[u8], area: &[(usize, usize)], runs: &[(usize, usize)]) -> Option<Vec<u8>> {
    let mut list = Vec::new();
    headers(m, 8, m.len(), &mut list, 0);
    let mut cheap: Vec<(usize, Vec<u8>)> = Vec::new();
    for &(s, pe) in &list {
        if m.get(s + 8).is_none() || be32(m, s) == Some(1) {
            continue;
        }
        for e in candidates(m, s, pe) {
            let mut t = m.to_vec();
            t[s..s + 4].copy_from_slice(&((e - s) as u32).to_be_bytes());
            if movie_of(&t).is_ok_and(|mv| tables_ok(&mv) && !mv.tracks.is_empty()) && !cheap.iter().any(|c| c.1 == t) {
                cheap.push((walked(&t), t));
                if cheap.len() > 200 {
                    return None;
                }
            }
        }
    }
    cheap.sort_by(|a, b| b.0.cmp(&a.0));
    let most = cheap.first()?.0;
    let top: Vec<Vec<u8>> = cheap.into_iter().filter(|c| c.0 == most).map(|c| c.1).collect();
    if top.len() > 6 {
        return None;
    }
    unique(top.into_iter().filter(|t| verified(d, t, area, runs)).collect())
}

pub(super) fn names(d: &[u8], m: &[u8], area: &[(usize, usize)], runs: &[(usize, usize)]) -> Option<Vec<u8>> {
    let Err(Broken::Missing(parent, kind)) = movie_of(m) else { return None };
    let list = children(m, parent.body, parent.end).ok()?;
    let mut found = Vec::new();
    for c in list.iter().filter(|c| c.kind != kind && distance(&c.kind, &kind) <= 2) {
        let mut t = m.to_vec();
        t[c.start + 4..c.start + 8].copy_from_slice(&kind);
        if verified(d, &t, area, runs) {
            found.push(t);
        } else if let Some(t2) = sizes(d, &t, area, runs) {
            found.push(t2);
        }
    }
    unique(found)
}

fn entry_pos(m: &[u8], stbl: &Atom, kinds: &[&[u8; 4]]) -> Option<(Atom, usize)> {
    let list = children(m, stbl.body, stbl.end).ok()?;
    for k in kinds {
        if let Some(a) = list.iter().find(|a| &a.kind == *k) {
            return Some((*a, kinds.iter().position(|x| x == k)?));
        }
    }
    None
}

pub(super) fn entries(d: &[u8], m: &[u8], area: &[(usize, usize)], runs: &[(usize, usize)]) -> Option<Vec<u8>> {
    let movie = movie_of(m).ok()?;
    if !tables_ok(&movie) {
        return None;
    }
    let probe = Probe { d, media: area, runs };
    let report = media(d, &movie, area, runs);
    let mut bad: Vec<(usize, usize)> = report.hard.iter().chain(&report.soft).chain(&report.masked).map(|h| (h.0, h.1)).collect();
    bad.sort_unstable();
    bad.dedup();
    if bad.is_empty() {
        return None;
    }
    let mut ranges: Vec<(u64, u64, usize, usize)> = Vec::new();
    for (ti, t) in movie.tracks.iter().enumerate() {
        let mut si = 0;
        for (ci, c) in t.chunks.iter().enumerate() {
            let n = c.1 as usize;
            let len: u64 = t.samples[si..si + n].iter().map(|s| s.size as u64).sum();
            ranges.push((c.0, c.0 + len, ti, ci));
            si += n;
        }
    }
    let mut chunk_of: Vec<Vec<usize>> = Vec::new();
    for t in &movie.tracks {
        let mut v = Vec::with_capacity(t.samples.len());
        for (ci, c) in t.chunks.iter().enumerate() {
            v.extend(std::iter::repeat_n(ci, c.1 as usize));
        }
        chunk_of.push(v);
    }
    let mut bad_chunks: Vec<(usize, usize)> = bad.iter().map(|&(ti, si)| (ti, chunk_of[ti][si])).collect();
    bad_chunks.sort_unstable();
    bad_chunks.dedup();
    if bad_chunks.len() > 3 {
        return None;
    }
    let mut hard: Vec<(usize, usize)> = report.hard.iter().map(|h| (h.0, chunk_of[h.0][h.1])).collect();
    let mut tally: std::collections::HashMap<(usize, usize), usize> = std::collections::HashMap::new();
    for h in &report.masked {
        *tally.entry((h.0, chunk_of[h.0][h.1])).or_insert(0) += 1;
    }
    for h in &report.masked {
        let c = (h.0, chunk_of[h.0][h.1]);
        if h.2 == super::check::Bad::Content || tally.get(&c).is_some_and(|&n| n >= 8) {
            hard.push(c);
        }
    }
    hard.sort_unstable();
    hard.dedup();
    let mut out = m.to_vec();
    for &(ti, ci) in &bad_chunks {
        let t = &movie.tracks[ti];
        let first = chunk_of[ti].iter().position(|&c| c == ci)?;
        let n = t.chunks[ci].1 as usize;
        let span: u64 = t.samples[first..first + n].iter().map(|s| s.size as u64).sum();
        let cur = t.chunks[ci].0;
        let overlaps = |a: u64, b: u64| ranges.iter().any(|r| (r.2, r.3) != (ti, ci) && r.0 < b && a < r.1);
        let strong = hard.contains(&(ti, ci)) || overlaps(cur, cur + span);
        let next = ranges.iter().filter(|r| r.0 > cur && (r.2, r.3) != (ti, ci)).map(|r| r.0).min();
        let fits_at = |base: u64| -> bool {
            let mut at = base;
            for s in &t.samples[first..first + n] {
                if probe.state(t, s, at) != State::Good {
                    return false;
                }
                at += s.size as u64;
            }
            !overlaps(base, base + span)
        };
        let mut cands: Vec<u64> = ranges.iter().map(|r| r.1).collect();
        for b in 0..32 {
            cands.push(cur ^ (1 << b));
        }
        cands.sort_unstable();
        cands.dedup();
        let good: Vec<u64> = cands.into_iter().filter(|&c| c != cur && fits_at(c)).collect();
        let stbl = t.stbl?;
        if let Some(&new) = good.first().filter(|_| good.len() == 1 && strong) {
            let (a, which) = entry_pos(m, &stbl, &[b"stco", b"co64"])?;
            if which == 0 {
                let p = a.body + 8 + 4 * ci;
                out.get_mut(p..p + 4)?.copy_from_slice(&(u32::try_from(new).ok()?).to_be_bytes());
            } else {
                let p = a.body + 8 + 8 * ci;
                out.get_mut(p..p + 8)?.copy_from_slice(&new.to_be_bytes());
            }
            continue;
        }
        if t.sizes_fixed {
            return None;
        }
        let mut at = cur;
        let mut k = first;
        while k < first + n && probe.state(t, &t.samples[k], at) == State::Good {
            at += t.samples[k].size as u64;
            k += 1;
        }
        if k == first + n {
            return None;
        }
        let s = t.samples[k];
        let mut sizes: Vec<u32> = (0..32).map(|b| s.size ^ (1 << b)).collect();
        let start = at as usize;
        let lim = d.len().min(start + (16 << 20));
        if let Some((_, ls)) = t.video() {
            let mut q = start;
            for _ in 0..512 {
                let Some(len) = be(d, q, ls) else { break };
                q = q + ls + len as usize;
                if q > lim {
                    break;
                }
                sizes.push((q - start) as u32);
            }
        } else if let Some(shape) = shape_of(t) {
            for e in start + 4..lim.min(start + 8192) {
                if frame_ok(&d[start..e], &shape) {
                    sizes.push((e - start) as u32);
                }
            }
        }
        sizes.sort_unstable();
        sizes.dedup();
        let rest: u64 = t.samples[first..first + n].iter().map(|x| x.size as u64).sum::<u64>() - s.size as u64;
        let good: Vec<u32> = sizes
            .into_iter()
            .filter(|&z| z != s.size && z > 0)
            .filter(|&z| {
                let mut p = at;
                let mut s2 = s;
                s2.size = z;
                if probe.state(t, &s2, p) != State::Good {
                    return false;
                }
                p += z as u64;
                for x in &t.samples[k + 1..first + n] {
                    if probe.state(t, x, p) != State::Good {
                        return false;
                    }
                    p += x.size as u64;
                }
                !overlaps(cur, cur + rest + z as u64)
            })
            .collect();
        let exact = |good: &[u32]| -> Option<u32> {
            let next = next?;
            if cur + span == next {
                return None;
            }
            unique(good.iter().copied().filter(|&z| cur + rest + z as u64 == next).collect())
        };
        let chosen = if good.len() == 1 && strong { good[0] } else { exact(&good)? };
        let (a, _) = entry_pos(m, &stbl, &[b"stsz"])?;
        let p = a.body + 12 + 4 * k;
        out.get_mut(p..p + 4)?.copy_from_slice(&chosen.to_be_bytes());
    }
    verified(d, &out, area, runs).then_some(out)
}

pub(super) fn walk_from(d: &[u8], mut at: usize) -> bool {
    while at < d.len() {
        match head(d, at, d.len()) {
            Some(a) => at = a.end,
            None => return false,
        }
    }
    true
}

pub(super) fn top_ends(d: &[u8], s: usize) -> Vec<usize> {
    let mut ends = vec![d.len()];
    let cur = be32(d, s).unwrap_or(0) as usize;
    for b in 0..32 {
        let v = cur ^ (1 << b);
        if v >= 8 && s + v <= d.len() {
            ends.push(s + v);
        }
    }
    let hay = &d[s + 8..];
    for kind in [b"moov", b"mdat", b"free", b"moof", b"mfra", b"skip", b"wide", b"uuid", b"meta"] {
        let mut i = 0;
        while let Some(p) = hay[i..].windows(4).position(|w| w == kind) {
            let q = s + 8 + i + p;
            if q >= s + 12 && head(d, q - 4, d.len()).is_some() {
                ends.push(q - 4);
            }
            i += p + 1;
            if ends.len() > 4000 {
                break;
            }
        }
    }
    ends.sort_unstable();
    ends.dedup();
    ends.retain(|&e| e != s + cur && e > s + 8);
    ends
}

const EXPECTED: &[(&[u8; 4], &[&[u8; 4]])] = &[
    (b"moov", &[b"mvhd", b"trak", b"mvex", b"udta", b"meta", b"iods"]),
    (b"trak", &[b"tkhd", b"mdia", b"edts", b"tref", b"udta", b"meta"]),
    (b"mdia", &[b"mdhd", b"hdlr", b"minf", b"udta"]),
    (b"minf", &[b"vmhd", b"smhd", b"gmhd", b"nmhd", b"hmhd", b"sthd", b"dinf", b"stbl", b"hdlr"]),
    (b"stbl", &[b"stsd", b"stts", b"ctts", b"stsc", b"stsz", b"stz2", b"stco", b"co64", b"stss", b"sdtp", b"sgpd", b"sbgp", b"cslg", b"stps", b"subs", b"saiz", b"saio"]),
    (b"dinf", &[b"dref"]),
    (b"edts", &[b"elst"]),
    (b"mvex", &[b"trex", b"mehd"]),
];

fn renames(m: &[u8], from: usize, to: usize, parent: &[u8; 4], out: &mut Vec<(usize, [u8; 4])>, depth: u32) {
    let Ok(list) = children(m, from, to) else { return };
    let want = EXPECTED.iter().find(|e| e.0 == parent).map_or(&[][..], |e| e.1);
    for a in &list {
        if !known(&a.kind) {
            for w in want.iter().filter(|w| distance(&a.kind, w) <= 2) {
                let single = **w != *b"trak";
                if !(single && list.iter().any(|b| b.kind == **w)) {
                    out.push((a.start, **w));
                }
            }
        }
        if CONTAINERS.contains(&&a.kind) && depth < 8 {
            renames(m, a.body, a.end, &a.kind, out, depth + 1);
        }
    }
}

pub(super) fn misnamed(m: &[u8]) -> Vec<(usize, [u8; 4])> {
    let mut out = Vec::new();
    renames(m, 8, m.len(), b"moov", &mut out, 0);
    out
}

pub(super) fn rename(d: &[u8], m: &[u8], area: &[(usize, usize)], runs: &[(usize, usize)]) -> Option<Vec<u8>> {
    let found: Vec<Vec<u8>> = misnamed(m)
        .into_iter()
        .filter_map(|(at, kind)| {
            let mut t = m.to_vec();
            t[at + 4..at + 8].copy_from_slice(&kind);
            verified(d, &t, area, runs).then_some(t)
        })
        .collect();
    unique(found)
}
