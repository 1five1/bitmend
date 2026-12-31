mod harvest;
mod layout;
mod padding;
mod quality;
mod stream;

use super::scan::Block;
use harvest::{Harvest, Table};
use stream::{Dec, Part, Plan, Stream};

pub(crate) struct Rebuilt {
    pub bytes: Vec<u8>,
    pub guessed: Vec<&'static str>,
    cost: f32,
}

const MAX_INPUT: usize = 16 << 20;
const WORK: usize = 48 << 20;
const WINDOW: usize = 8192;
const MAX_STARTS: usize = 1024;
const MARGIN: f32 = 1.08;

#[derive(Clone)]
struct Shape {
    ids: Vec<u8>,
    hv: Vec<(usize, usize)>,
    tq: Vec<usize>,
    sel: Vec<(usize, usize)>,
    sampling: bool,
}

fn default_table(class: usize, id: usize) -> Option<Table> {
    let p = super::tables::DEFAULTS.get(id * 2 + class).filter(|_| id < 2)?;
    Some(Table {
        bits: p[1..17].try_into().ok()?,
        vals: p[17..].to_vec(),
    })
}

const SAMPLING: [(usize, usize); 4] = [(2, 2), (2, 1), (1, 1), (1, 2)];

fn color(ids: [u8; 3], sel: Vec<(usize, usize)>, y: (usize, usize)) -> Shape {
    Shape {
        ids: ids.to_vec(),
        hv: vec![y, (1, 1), (1, 1)],
        tq: vec![0, 1, 1],
        sel,
        sampling: true,
    }
}

fn shapes(h: &Harvest) -> Option<Vec<Shape>> {
    let standard = |n: usize| (0..n).map(|i| (i.min(1), i.min(1))).collect::<Vec<_>>();
    if let Some(f) = &h.frame {
        let n = f.comps.len();
        let sel = match &h.sos {
            Some(s) if s.comps.len() != n => return None,
            Some(s) => s.comps.iter().map(|c| (c.td, c.ta)).collect(),
            None => standard(n),
        };
        let hmax = f.comps.iter().map(|c| c.h).max()?;
        let vmax = f.comps.iter().map(|c| c.v).max()?;
        if f.comps.iter().any(|c| hmax % c.h != 0 || vmax % c.v != 0) {
            return None;
        }
        return Some(vec![Shape {
            ids: f.comps.iter().map(|c| c.id).collect(),
            hv: if n == 1 {
                vec![(1, 1)]
            } else {
                f.comps.iter().map(|c| (c.h, c.v)).collect()
            },
            tq: f.comps.iter().map(|c| c.tq).collect(),
            sel,
            sampling: false,
        }]);
    }
    let gray = |id: u8, sel: (usize, usize)| Shape {
        ids: vec![id],
        hv: vec![(1, 1)],
        tq: vec![0],
        sel: vec![sel],
        sampling: false,
    };
    if let Some(s) = &h.sos {
        let sel: Vec<_> = s.comps.iter().map(|c| (c.td, c.ta)).collect();
        return match s.comps.len() {
            1 => Some(vec![gray(s.comps[0].id, sel[0])]),
            3 => {
                let ids = [s.comps[0].id, s.comps[1].id, s.comps[2].id];
                Some(SAMPLING.iter().map(|&y| color(ids, sel.clone(), y)).collect())
            }
            _ => None,
        };
    }
    let mut out = vec![gray(1, (0, 0))];
    out.extend(SAMPLING.iter().map(|&y| color([1, 2, 3], standard(3), y)));
    Some(out)
}

#[derive(Clone)]
struct Tables {
    dc: Vec<Table>,
    ac: Vec<Table>,
    used: Vec<(usize, usize)>,
    guessed: bool,
}

fn tables(h: &Harvest, shape: &Shape) -> Option<Tables> {
    let mut t = Tables {
        dc: Vec::new(),
        ac: Vec::new(),
        used: Vec::new(),
        guessed: false,
    };
    for &(td, ta) in &shape.sel {
        for (class, id) in [(0, td), (1, ta)] {
            if t.used.contains(&(class, id)) {
                continue;
            }
            t.used.push((class, id));
        }
    }
    t.used.sort_unstable_by_key(|&(c, i)| (i, c));
    for class in 0..2 {
        let list = if class == 0 { &mut t.dc } else { &mut t.ac };
        for id in 0..4 {
            let found = if class == 0 { &h.dc[id] } else { &h.ac[id] };
            let table = match found {
                Some(x) => x.clone(),
                None if t.used.contains(&(class, id)) => {
                    t.guessed = true;
                    default_table(class, id)?
                }
                None => Table {
                    bits: [0; 16],
                    vals: Vec::new(),
                },
            };
            list.push(table);
        }
    }
    Some(t)
}

fn lut_set(t: &Tables) -> Option<stream::Luts> {
    let pick = |list: &[Table], class: usize| -> Vec<Table> {
        list.iter()
            .enumerate()
            .map(|(id, x)| {
                if t.used.contains(&(class, id)) {
                    x.clone()
                } else {
                    default_table(class, 0).unwrap()
                }
            })
            .collect()
    };
    stream::luts(&pick(&t.dc, 0), &pick(&t.ac, 1))
}

fn plan(shape: &Shape, ri: Option<usize>) -> Plan {
    Plan {
        parts: shape
            .hv
            .iter()
            .zip(&shape.sel)
            .map(|(&(h, v), &(dc, ac))| Part { h, v, dc, ac })
            .collect(),
        ri,
    }
}

fn starts(data: &[u8], h: &Harvest, s: &Stream) -> Vec<usize> {
    if let Some(sos) = &h.sos {
        return vec![sos.start];
    }
    let barrier = s.barrier();
    let lo = s.base + s.raw.partition_point(|&u| (u as usize) < barrier);
    let hi = s.end.min(lo + WINDOW);
    (lo.max(h.floor)..hi)
        .filter(|&p| data[p] != 0xff && (p == 0 || data[p - 1] != 0xff) && data.get(p..p + 4) != Some(&[0; 4]))
        .take(MAX_STARTS)
        .collect()
}

#[derive(Clone)]
struct Trial {
    start: usize,
    dec: Dec,
}

struct Choice {
    cost: f32,
    fine: f32,
    shape: usize,
    cols: usize,
    start: usize,
    mcus: usize,
}

fn head(rf: &Dec, cand: Option<&Dec>, count: usize, per: usize, parts: &[(usize, usize)]) -> Vec<[i16; 64]> {
    let mut out = Vec::with_capacity(count * per);
    let (own, from, offset) = match cand.and_then(|c| c.meet.map(|m| (c, m))) {
        Some((_, (ci, rj, preds))) => {
            let r = rf.preds.get(rj).copied().unwrap_or_default();
            (ci, rj, std::array::from_fn::<i32, 4, _>(|k| preds[k] - i32::from(r[k])))
        }
        None => (0, 0, [0; 4]),
    };
    if let Some(c) = cand {
        out.extend_from_slice(&c.blocks[..own.min(count) * per]);
    }
    let mut m = from;
    while out.len() < count * per && (m + 1) * per <= rf.blocks.len() {
        let mut k = 0;
        for (c, &(h, v)) in parts.iter().enumerate() {
            for _ in 0..h * v {
                let mut b = rf.blocks[m * per + k];
                b[0] = (i32::from(b[0]) + offset[c]).clamp(-2047, 2047) as i16;
                out.push(b);
                k += 1;
            }
        }
        m += 1;
    }
    out
}

fn mcu_size(shape: &Shape) -> (usize, usize) {
    if shape.hv.len() == 1 {
        return (8, 8);
    }
    let h = shape.hv.iter().map(|p| p.0).max().unwrap_or(1);
    let v = shape.hv.iter().map(|p| p.1).max().unwrap_or(1);
    (8 * h, 8 * v)
}

fn mid_luma(h: &Harvest, shape: &Shape) -> Block {
    match h.qt[shape.tq[0]] {
        Some(t) => quality::natural(&t),
        None => quality::natural(&quality::scaled(false, 75)),
    }
}

pub(crate) fn rebuild(data: &[u8]) -> Option<Rebuilt> {
    if data.len() > MAX_INPUT || data.len() < 32 {
        return None;
    }
    from_parts(data, harvest::harvest(data))
}

pub(crate) fn rebuild_like(data: &[u8], lender: &[u8]) -> Option<Rebuilt> {
    if data.len() > MAX_INPUT || data.len() < 32 {
        return None;
    }
    let other = harvest::harvest(lender);
    let frame = other.frame.as_ref().filter(|_| !other.foreign)?;
    let own = harvest::harvest(data);
    let turned = harvest::Frame {
        width: frame.height,
        height: frame.width,
        comps: frame.comps.clone(),
    };
    let attempt = |size: Option<harvest::Frame>| {
        let mut h = harvest::harvest(data);
        let mut borrowed = Vec::new();
        if size.is_some() {
            h.frame = size;
            h.found += 1;
            borrowed.push("size borrowed from the other photo");
        }
        let missing = h.qt.iter().zip(&other.qt).any(|(a, b)| a.is_none() && b.is_some())
            || h.dc.iter().zip(&other.dc).chain(h.ac.iter().zip(&other.ac)).any(|(a, b)| a.is_none() && b.is_some());
        if missing {
            for i in 0..4 {
                h.qt[i] = h.qt[i].or(other.qt[i]);
                h.dc[i] = h.dc[i].take().or_else(|| other.dc[i].clone());
                h.ac[i] = h.ac[i].take().or_else(|| other.ac[i].clone());
            }
            h.found += 1;
            borrowed.push("colour and detail tables borrowed from the other photo");
        }
        if borrowed.is_empty() {
            return None;
        }
        h.ri = h.ri.or(other.ri);
        let mut made = from_parts(data, h)?;
        borrowed.append(&mut made.guessed);
        made.guessed = borrowed;
        Some(made)
    };
    if own.frame.is_some() {
        return attempt(None);
    }
    let upright = attempt(Some(frame.clone()));
    let sideways = attempt(Some(turned));
    match (upright, sideways) {
        (Some(a), Some(b)) => Some(if b.cost * MARGIN < a.cost { b } else { a }),
        (a, b) => a.or(b).or_else(|| attempt(None)),
    }
}

fn from_parts(data: &[u8], h: Harvest) -> Option<Rebuilt> {
    if h.foreign {
        return None;
    }
    let base = h.sos.as_ref().map_or(h.floor, |s| s.start);
    let s = stream::unstuff(data, base);
    let cands = starts(data, &h, &s);
    if cands.is_empty() || (h.found == 0 && !s.eoi) {
        return None;
    }
    let shapes = shapes(&h)?;
    let mut budget = WORK;
    let mut trials: Vec<Option<(Vec<Trial>, Tables)>> = Vec::new();
    for (i, shape) in shapes.iter().enumerate() {
        let same = shapes[..i].iter().position(|o| {
            o.sel == shape.sel && o.hv.iter().map(|p| p.0 * p.1).eq(shape.hv.iter().map(|p| p.0 * p.1))
        });
        if let Some(j) = same {
            let copy = trials[j].clone();
            trials.push(copy);
            continue;
        }
        let Some(tab) = tables(&h, shape) else {
            trials.push(None);
            continue;
        };
        let Some(luts) = lut_set(&tab) else {
            trials.push(None);
            continue;
        };
        let mut found: Vec<Trial> = Vec::new();
        for ri in [h.ri, None] {
            let plan = plan(shape, ri);
            for &p in &cands {
                let st = s.raw[p - s.base] as usize;
                let refer = found.first().map(|t| &t.dec);
                if let Some(dec) = stream::decode(&s, st, &luts, &plan, refer, true, &mut budget) {
                    found.push(Trial { start: p, dec });
                }
                if budget == 0 {
                    break;
                }
            }
            if !found.is_empty() || h.ri.is_none() {
                break;
            }
        }
        trials.push((!found.is_empty()).then_some((found, tab)));
    }
    let mut options: Vec<Choice> = Vec::new();
    let mut views = Vec::new();
    for (i, shape) in shapes.iter().enumerate() {
        let Some((found, _)) = &trials[i] else {
            views.push(None);
            continue;
        };
        let rf = &found[0].dec;
        let per: usize = shape.hv.iter().map(|p| p.0 * p.1).sum();
        let (hy, vy) = shape.hv[0];
        let (mw, mh) = mcu_size(shape);
        let qt = mid_luma(&h, shape);
        let e = layout::edges(&rf.blocks, per, hy * vy, &qt);
        let mut counts: Vec<usize> = found.iter().map(|t| t.dec.mcus).collect();
        counts.sort_unstable();
        counts.dedup();
        let mut cols: Vec<usize> = Vec::new();
        for &n in &counts {
            let pairs = match &h.frame {
                Some(f) => {
                    let (c, r) = (f.width.div_ceil(mw), f.height.div_ceil(mh));
                    if c * r == n {
                        vec![(c, r)]
                    } else {
                        vec![]
                    }
                }
                None => layout::factor_pairs(n, mw, mh),
            };
            for (c, _) in pairs {
                if !cols.contains(&c) {
                    cols.push(c);
                }
            }
        }
        for c in cols {
            let k = layout::cost(&e, hy, vy, c, rf.mcus);
            options.push(Choice {
                cost: k.total(),
                fine: k.fine(),
                shape: i,
                cols: c,
                start: usize::MAX,
                mcus: 0,
            });
        }
        views.push(Some(qt));
    }
    options.sort_by(|a, b| a.cost.total_cmp(&b.cost));
    let first = options.first()?.cost;
    for o in options.iter_mut().take(4).filter(|o| o.cost < first * MARGIN * MARGIN) {
        let shape = &shapes[o.shape];
        let (found, _) = trials[o.shape].as_ref()?;
        let qt = views[o.shape]?;
        let rf = &found[0].dec;
        let per: usize = shape.hv.iter().map(|p| p.0 * p.1).sum();
        let (hy, vy) = shape.hv[0];
        let c = o.cols;
        let mut tops: Vec<(f32, usize, usize)> = Vec::new();
        for t in found.iter().filter(|t| t.dec.mcus % c == 0) {
            let top = if found.len() == 1 {
                0.
            } else {
                let cand = (t.start != found[0].start).then_some(&t.dec);
                let blocks = head(rf, cand, 2 * c, per, &shape.hv);
                let he = layout::edges(&blocks, per, hy * vy, &qt);
                layout::cost(&he, hy, vy, c, 2 * c).fine()
            };
            tops.push((top, t.start, t.dec.mcus));
        }
        let least = tops.iter().map(|t| t.0).fold(f32::INFINITY, f32::min);
        let limit = (4. * o.fine).max(3. * least);
        let mut best: Option<(f32, usize, usize)> = None;
        for &t in tops.iter().filter(|t| t.0 <= limit) {
            if best.is_none_or(|b| t.2 > b.2 || (t.2 == b.2 && t.0 < b.0)) {
                best = Some(t);
            }
        }
        if let Some((_, start, mcus)) = best {
            o.start = start;
            o.mcus = mcus;
        }
    }
    options.retain(|o| o.start != usize::MAX);
    let best = options.first()?;
    if let Some(second) = options.get(1) {
        if second.cost < best.cost * MARGIN {
            return None;
        }
    }
    let shape = &shapes[best.shape];
    let (found, tab) = trials[best.shape].as_ref()?;
    let chosen = found.iter().find(|t| t.start == best.start)?;
    let full;
    let dec = if chosen.dec.meet.is_none() {
        &chosen.dec
    } else {
        let mut b = WORK;
        let luts = lut_set(tab)?;
        full = stream::decode(&s, s.raw[best.start - s.base] as usize, &luts, &plan(shape, Some(chosen.dec.ri).filter(|&r| r > 0).or(h.ri)), None, true, &mut b)?;
        &full
    };
    if dec.mcus != best.mcus {
        return None;
    }
    let mut guessed: Vec<&'static str> = Vec::new();
    if tab.guessed {
        guessed.push("standard Huffman tables");
    }
    if shape.sampling {
        guessed.push("chroma sampling");
    }
    if h.sos.is_none() {
        guessed.push("scan start");
    }
    let rows = best.mcus / best.cols;
    let ri = if dec.ri > 0 { dec.ri } else { 0 };
    if h.ri.is_none_or(|r| r != ri) && ri > 0 {
        guessed.push("restart interval (from marker spacing)");
    }
    let mut qt: [Option<[u8; 64]>; 4] = [None; 4];
    let luma_tq = shape.tq[0];
    let chroma_tq = shape.tq.get(1).copied();
    for &tq in &shape.tq {
        qt[tq] = h.qt[tq];
    }
    let missing = shape.tq.iter().any(|&tq| qt[tq].is_none());
    if missing {
        let luma_known = qt[luma_tq];
        let chroma_known = chroma_tq.and_then(|c| qt[c]);
        let q = match (luma_known, chroma_known) {
            (Some(t), _) => {
                guessed.push("chroma quantization table (same quality as the surviving table)");
                quality::exact(&t, false).unwrap_or_else(|| quality::nearest(&t, false))
            }
            (None, Some(t)) => {
                guessed.push("luminance quantization table (same quality as the surviving table)");
                quality::exact(&t, true).unwrap_or_else(|| quality::nearest(&t, true))
            }
            (None, None) => {
                guessed.push("quantization tables (brightness and contrast are estimated)");
                estimate(dec, shape, best.cols, rows)
            }
        };
        if qt[luma_tq].is_none() {
            qt[luma_tq] = Some(quality::scaled(false, q));
        }
        if let Some(c) = chroma_tq {
            if qt[c].is_none() {
                qt[c] = Some(quality::scaled(true, q));
            }
        }
    }
    let (mw, mh) = mcu_size(shape);
    let fits = |w: usize, hh: usize| w.div_ceil(mw) == best.cols && hh.div_ceil(mh) == rows;
    let (width, height) = match (&h.frame, h.exif) {
        (Some(f), _) => (f.width, f.height),
        (None, Some((w, hh))) if fits(w, hh) => {
            guessed.push("image size (from the EXIF block)");
            (w, hh)
        }
        _ => {
            let tables: Vec<Block> = shape.tq.iter().map(|&t| quality::natural(&qt[t].unwrap_or([1; 64]))).collect();
            let grid = padding::Grid {
                blocks: &dec.blocks,
                parts: &shape.hv,
                tables: &tables,
                cols: best.cols,
                rows,
            };
            let tall = padding::edge(&grid, true);
            let wide = padding::edge(&grid, false);
            guessed.push(match (wide.is_some(), tall.is_some()) {
                (true, true) => "image size (read from the encoder's edge padding)",
                (false, true) => "image size (height read from the encoder's edge padding, width left at whole blocks)",
                (true, false) => "image size (width read from the encoder's edge padding, height left at whole blocks)",
                (false, false) => "image size (whole blocks; the edge padding gave no clear evidence)",
            });
            (
                wide.map_or(best.cols * mw, |k| (best.cols - 1) * mw + k),
                tall.map_or(rows * mh, |k| (rows - 1) * mh + k),
            )
        }
    };
    let bytes = assemble(data, &h, shape, tab, &qt, width, height, ri, best.start, &s);
    (bytes != data).then_some(Rebuilt {
        bytes,
        guessed,
        cost: best.cost,
    })
}

fn estimate(dec: &Dec, shape: &Shape, cols: usize, rows: usize) -> usize {
    let parts: Vec<(usize, usize)> = shape.hv.clone();
    let view = quality::View {
        blocks: &dec.blocks,
        parts: &parts,
        cols,
        rows,
    };
    let metrics: Vec<quality::Plausible> = (0..=100)
        .map(|q| {
            let q = q.max(1);
            let tables: Vec<Block> = (0..shape.hv.len())
                .map(|c| quality::natural(&quality::scaled(c > 0, q)))
                .collect();
            quality::plausible(&view, &tables, 12)
        })
        .collect();
    let over = |q: usize| metrics[q].over;
    let rise = |q: usize| (over(q - 1) + 3e-4).ln() - (over(q) + 3e-4).ln();
    let jump = (6..=100)
        .filter(|&q| over(q) <= 0.03)
        .fold(None, |best: Option<(f32, usize)>, q| match best {
            Some((j, _)) if rise(q) <= j => best,
            _ => Some((rise(q), q)),
        })
        .map_or(100, |b| b.1);
    (jump..=(jump + 2).min(100))
        .filter(|&q| q == jump || over(q) <= 0.03)
        .min_by(|&a, &b| metrics[a].blocky.total_cmp(&metrics[b].blocky))
        .unwrap_or(jump)
}

fn segment(out: &mut Vec<u8>, tag: u8, body: &[u8]) {
    out.extend_from_slice(&[0xff, tag]);
    out.extend_from_slice(&((body.len() + 2) as u16).to_be_bytes());
    out.extend_from_slice(body);
}

#[allow(clippy::too_many_arguments)]
fn assemble(
    data: &[u8],
    h: &Harvest,
    shape: &Shape,
    tab: &Tables,
    qt: &[Option<[u8; 64]>; 4],
    width: usize,
    height: usize,
    ri: usize,
    start: usize,
    s: &Stream,
) -> Vec<u8> {
    let mut out = vec![0xff, 0xd8];
    for &(a, b) in &h.keep {
        out.extend_from_slice(&data[a..b]);
    }
    for (tq, t) in qt.iter().enumerate() {
        if let Some(t) = t {
            let mut body = vec![tq as u8];
            body.extend_from_slice(t);
            segment(&mut out, 0xdb, &body);
        }
    }
    let mut sof = vec![8];
    sof.extend_from_slice(&(height as u16).to_be_bytes());
    sof.extend_from_slice(&(width as u16).to_be_bytes());
    sof.push(shape.ids.len() as u8);
    for (i, &id) in shape.ids.iter().enumerate() {
        let (hh, v) = if shape.hv.len() == 1 {
            h.frame.as_ref().map_or((1, 1), |f| (f.comps[0].h, f.comps[0].v))
        } else {
            shape.hv[i]
        };
        sof.extend_from_slice(&[id, (hh << 4 | v) as u8, shape.tq[i] as u8]);
    }
    segment(&mut out, 0xc0, &sof);
    for &(class, id) in &tab.used {
        let t = if class == 0 { &tab.dc[id] } else { &tab.ac[id] };
        let mut body = vec![(class << 4 | id) as u8];
        body.extend_from_slice(&t.bits);
        body.extend_from_slice(&t.vals);
        segment(&mut out, 0xc4, &body);
    }
    if ri > 0 {
        segment(&mut out, 0xdd, &(ri as u16).to_be_bytes());
    }
    let mut sos = vec![shape.ids.len() as u8];
    for (i, &id) in shape.ids.iter().enumerate() {
        let (td, ta) = shape.sel[i];
        sos.extend_from_slice(&[id, (td << 4 | ta) as u8]);
    }
    sos.extend_from_slice(&[0, 63, 0]);
    segment(&mut out, 0xda, &sos);
    out.extend_from_slice(&data[start..s.end]);
    out.extend_from_slice(&[0xff, 0xd9]);
    out
}
