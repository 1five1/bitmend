use super::{
    ac_repeat::Correction,
    byte_evidence, byte_repair, byte_restarts,
    edge_extension::Side,
    edit_vote, motifs,
    scan::{decode_span, padding_ok, unstuff, windows32, Block, Kind, Rec, FAR, ZIGZAG},
    Repairer,
};
use std::ops::Range;

type Flip = (usize, u8);

#[derive(Clone, Copy)]
struct Site {
    g: usize,
    axis: usize,
    dummy: bool,
}

struct Boundary {
    sides: [Option<Side>; 2],
    sites: Vec<Site>,
}

fn resumes_tail(old: &Block, fixed: &Block) -> bool {
    let mut added = 0;
    for &k in &ZIGZAG {
        if old[k] != fixed[k] {
            added += 1;
        }
        if added != 0 && (k == 0 || old[k] != 0.) {
            return false;
        }
    }
    added >= 8
}

fn predicted_signs(side: &Side, vertical: bool, old: &Block, fixed: &Block) -> bool {
    if side.excess(fixed) > 1e-5 {
        return false;
    }
    let mut trial = *fixed;
    let mut lines = 0u8;
    for k in 1..64 {
        let (line, mode) = if vertical {
            (k % 8, k / 8)
        } else {
            (k / 8, k % 8)
        };
        if mode == 0 || lines & (1 << line) != 0 || old[k] != 0. || fixed[k] == 0. {
            continue;
        }
        trial[k] = -fixed[k];
        if side.excess(&trial) >= 3. {
            lines |= 1 << line;
            if lines.count_ones() >= 4 {
                return true;
            }
        }
        trial[k] = fixed[k];
    }
    false
}

impl Boundary {
    fn new(r: &Repairer) -> Option<Self> {
        let geo = r.geo();
        if geo.x % (8 * geo.hmax) == 0 && geo.y % (8 * geo.vmax) == 0 {
            return None;
        }
        let sides = [
            Side::new(geo.x, 1, false, &r.qt[0]),
            Side::new(geo.y, 1, true, &r.qt[0]),
        ];
        let mut sites = Vec::new();
        for (g, &si) in geo.blk_comp.iter().enumerate() {
            if si != 0 {
                continue;
            }
            let bottom = geo.blk_by[g] * 8 >= geo.y;
            if bottom || geo.blk_bx[g] * 8 >= geo.x {
                if g % r.ns == 0 || geo.blk_comp[g - 1] != 0 {
                    return None;
                }
                sites.push(Site {
                    g,
                    axis: usize::from(bottom),
                    dummy: true,
                });
            } else {
                for (axis, side) in sides.iter().enumerate() {
                    if side.as_ref().is_some_and(|s| s.covers(r, g)) {
                        sites.push(Site {
                            g,
                            axis,
                            dummy: false,
                        });
                    }
                }
            }
        }
        (4..=384)
            .contains(&sites.len())
            .then_some(Self { sides, sites })
    }

    fn violates(&self, site: Site, blocks: &[Block], base: usize) -> bool {
        let i = site.g - base;
        if site.dummy {
            blocks[i][0] != blocks[i - 1][0] || blocks[i][1..].iter().any(|&x| x != 0.)
        } else {
            self.sides[site.axis]
                .as_ref()
                .is_some_and(|side| side.excess(&blocks[i]) > 1e-5)
        }
    }

    fn suspect(&self, r: &Repairer) -> Option<Site> {
        let mut mcu = None;
        let mut pivot = None;
        let mut dummy = None;
        for &site in &self.sites {
            let b = r.d.coef_block(site.g);
            if site.dummy {
                if r.d.dc[site.g] == r.d.dc[site.g - 1] && b[1..].iter().all(|&v| v == 0.) {
                    continue;
                }
                if b[1..].iter().filter(|&&v| v != 0.).take(2).count() == 2 {
                    dummy = Some(site);
                }
            } else {
                let excess = self.sides[site.axis].as_ref()?.excess(&b);
                if excess <= 1e-5 {
                    continue;
                }
                if excess >= 3. {
                    pivot = Some(site);
                }
            }
            if mcu
                .replace(site.g / r.ns)
                .is_some_and(|m| m != site.g / r.ns)
            {
                return None;
            }
        }
        dummy.or(pivot)
    }

    fn visible_support(
        &self,
        r: &Repairer,
        checked: &Repairer,
        old: &[Block],
        excluded: &[usize],
        g: usize,
    ) -> Option<()> {
        if r.impossible_blocks(&[g], &r.pix[g..=g]) {
            return Some(());
        }
        for &site in &self.sites {
            if site.g != g || site.dummy {
                continue;
            }
            let len = if site.axis == 0 { r.geo().x } else { r.geo().y };
            if len % 8 != 1 {
                continue;
            }
            let forbidden = (1..64)
                .filter(|&k| {
                    let frequency = if site.axis == 0 { k % 8 } else { k / 8 };
                    frequency != 0 && old[g][k] != 0.
                })
                .take(2)
                .count();
            if forbidden == 2 && self.supported(r, old, site, excluded) {
                return Some(());
            }
        }
        let m = g / r.ns;
        let span = m * r.ns..(m + 1) * r.ns;
        let iv = byte_repair::Interval {
            offset: r.d.start,
            end: r.d.eoi?,
            mcu: m,
            count: 1,
        };
        let mut trial = r.pix[span.clone()].to_vec();
        let a = edit_vote::boundaries(r, &iv, &trial)?;
        let dc = &checked.d.dc[span];
        let before = byte_evidence::score_patch(r, m, dc, &trial)?;
        trial[g % r.ns] = checked.pix[g];
        let b = edit_vote::boundaries(r, &iv, &trial)?;
        let after = byte_evidence::score_patch(r, m, dc, &trial)?;
        (before - after >= 2. && a.iter().zip(b).filter(|(u, v)| **u > *v).count() >= 4)
            .then_some(())
    }

    fn displaced_tail(
        &self,
        r: &Repairer,
        checked: &Repairer,
        g: usize,
        [applied, replacement]: [Flip; 2],
        blocks: &[Block],
        excluded: &[usize],
    ) -> bool {
        let positions = |(at, bit): Flip| {
            if r.data[at] == 255 || checked.data[at] == 255 {
                return None;
            }
            let u = r.d.u_of(at);
            (u >= 0 && u == checked.d.u_of(at)).then_some(8 * u + i64::from(bit))
        };
        let (Some(early), Some(late)) = (positions(applied), positions(replacement)) else {
            return false;
        };
        let a = &r.d.blk_pos;
        let b = &checked.d.blk_pos;
        if a[g] != b[g]
            || a[g + 2] != b[g + 2]
            || !(a[g]..a[g + 1]).contains(&early)
            || !(a[g + 1]..b[g + 1]).contains(&late)
            || !self
                .sides
                .iter()
                .all(|s| s.as_ref().is_some_and(|side| side.covers(r, g)))
            || blocks[g + 1][1..]
                .iter()
                .filter(|&&v| v != 0.)
                .take(4)
                .count()
                < 4
        {
            return false;
        }
        let old = &blocks[g];
        let fixed = checked.d.coef_block(g);
        resumes_tail(old, &fixed)
            && self.sides.iter().enumerate().any(|(axis, s)| {
                let side_site = Site {
                    g,
                    axis,
                    dummy: false,
                };
                self.peers(r, blocks, side_site, excluded).0 >= 3
                    && s.as_ref()
                        .is_some_and(|side| predicted_signs(side, axis == 1, old, &fixed))
            })
    }

    fn supported(&self, r: &Repairer, blocks: &[Block], pivot: Site, excluded: &[usize]) -> bool {
        let (peers, intervals) = self.peers(r, blocks, pivot, excluded);
        peers >= 3 && intervals >= 2
    }

    fn peers(
        &self,
        r: &Repairer,
        blocks: &[Block],
        pivot: Site,
        excluded: &[usize],
    ) -> (usize, usize) {
        let mut peers = 0;
        let mut previous = None;
        let mut intervals = 0;
        let mut last = None;
        for s in &self.sites {
            if s.axis != pivot.axis || s.dummy != pivot.dummy {
                continue;
            }
            let m = s.g / r.ns;
            let index = r.d.interval_of_mcu(m as i64);
            if excluded.contains(&index) || previous == Some(m) {
                continue;
            }
            let mut visible = s.g;
            if s.dummy {
                while visible % r.ns != 0
                    && (8 * r.geo().blk_bx[visible] >= r.geo().x
                        || 8 * r.geo().blk_by[visible] >= r.geo().y)
                {
                    visible -= 1;
                }
            }
            if blocks[visible][1..].iter().all(|&v| v == 0.) {
                continue;
            }
            peers += 1;
            previous = Some(m);
            if last.replace(index) != Some(index) {
                intervals += 1;
            }
        }
        (peers, intervals)
    }
}

struct Span {
    raw: Range<usize>,
    mcus: Range<usize>,
    applied: Flip,
}

fn span(input: &Repairer, edits: &[Flip], m: usize) -> Option<(Span, Vec<usize>)> {
    let d = &input.d;
    if d.valid
        || !d.bogus.is_empty()
        || d.intervals.len() != d.iv.len()
        || byte_restarts::valid_with_fill(&input.data, &input.sh)
    {
        return None;
    }
    let mut start = d.start;
    let mut touched = Vec::new();
    let mut found = None;
    for (iv, bytes) in d.iv.iter().zip(motifs::restart_runs(input)?) {
        let raw = start..start + bytes.len();
        start = raw.end + 2;
        let mut changes = edits.iter().copied().filter(|&(at, _)| raw.contains(&at));
        let Some(applied) = changes.next() else {
            if !iv.valid {
                return None;
            }
            continue;
        };
        if changes.next().is_some() {
            return None;
        }
        touched.push(iv.k);
        let mcus = iv.m0 as usize..iv.m1 as usize;
        if !iv.valid && mcus.contains(&m) {
            found = Some(Span { raw, mcus, applied });
        }
    }
    (touched.len() == edits.len()).then_some((found?, touched))
}

fn coefficients(r: &Repairer, raw: &[u8], count: usize) -> Option<Vec<Block>> {
    let scan = unstuff(raw, 0);
    if scan.intervals.len() != 1 || scan.eoi.is_some() || !scan.bogus.is_empty() {
        return None;
    }
    let bits = (8 * scan.buf.len()) as i64;
    let mut rec = Rec::default();
    let end = decode_span(
        &windows32(&scan.buf),
        0,
        0,
        0,
        &mut [0; 4],
        count as i64,
        count as i64,
        bits,
        &r.sh.ctx,
        &mut rec,
        0,
        None,
        FAR,
        None,
    );
    if end.kind != Kind::End
        || rec.rd.len() != count * r.ns
        || !padding_ok(&scan.buf, end.pos, bits)
    {
        return None;
    }
    let mut blocks = vec![[0.; 64]; rec.rd.len()];
    for (b, dc) in blocks.iter_mut().zip(rec.rd) {
        b[0] = dc as f32;
    }
    for a in rec.ra {
        blocks[(a >> 17) as usize][ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
    }
    Some(blocks)
}

fn unique(
    r: &Repairer,
    input: &Repairer,
    boundary: &Boundary,
    span: &Span,
    tries: &mut i64,
) -> Option<Flip> {
    let mut raw = input.data[span.raw.clone()].to_vec();
    let count = span.mcus.len();
    let base = span.mcus.start * r.ns;
    let attempts = raw.len() * 8;
    if attempts > 8192
        || tries.checked_add(attempts as i64)? > r.max_tries
        || attempts * (raw.len() + 64 * count * r.ns) > 48 << 20
    {
        return None;
    }
    let mut reader = byte_restarts::Interval::default();
    if reader.boundary(&raw, &r.sh, count) == Some(raw.len()) {
        return None;
    }
    let mut quota = (16384 / (count * r.ns)).min(256);
    let mut found = None;
    for i in 0..raw.len() {
        for bit in 0..8u8 {
            *tries += 1;
            let flip = (span.raw.start + i, bit);
            if flip == span.applied {
                continue;
            }
            raw[i] ^= 128 >> bit;
            if reader.boundary(&raw, &r.sh, count) == Some(raw.len()) {
                quota = quota.checked_sub(1)?;
                let blocks = coefficients(r, &raw, count)?;
                if boundary.sites.iter().all(|&s| {
                    !span.mcus.contains(&(s.g / r.ns)) || !boundary.violates(s, &blocks, base)
                }) && found.replace(flip).is_some()
                {
                    return None;
                }
            }
            raw[i] ^= 128 >> bit;
        }
    }
    found
}

pub(super) fn alternative(
    received: &[u8],
    incumbent: &Repairer,
    edits: &[Flip],
    tries: &mut i64,
) -> Option<Correction> {
    let r = incumbent;
    if !(1..=2).contains(&edits.len())
        || !byte_repair::complete(r)
        || r.max_tries <= 0
        || received.len() != r.data.len()
        || received.len() > 512 << 10
        || r.d.hdr().ri == 0
        || r.d.n > 512
        || !r.d.hdr().allow_ycbcr
        || r.geo().ncomp != 3
        || r.geo().hv[1..] != [(1, 1), (1, 1)]
        || !matches!(r.geo().hv[0], (1, 1) | (2, 1) | (2, 2))
        || !r.d.hdr().scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !r.d.hdr().comps.iter().map(|s| s.id).eq([1, 2, 3])
        || received.get(2..4) != Some(&[255, 224])
        || received.get(6..11) != Some(b"JFIF\0")
    {
        return None;
    }
    let boundary = Boundary::new(r)?;
    let pivot = boundary.suspect(r)?;
    let old = r.d.coef_array();
    let mut replay = received.to_vec();
    for &(at, bit) in edits {
        if bit > 7 || !(r.d.start..r.d.eoi?).contains(&at) {
            return None;
        }
        replay[at] ^= 128 >> bit;
    }
    if replay != *r.data || motifs::encode(r, &old)? != replay {
        return None;
    }
    let input = byte_repair::decode(received).ok()??;
    let (span, excluded) = span(&input, edits, pivot.g / r.ns)?;
    if !boundary.supported(r, &old, pivot, &excluded) {
        return None;
    }
    let (offset, bit) = unique(r, &input, &boundary, &span, tries)?;
    replay[span.applied.0] ^= 128 >> span.applied.1;
    replay[offset] ^= 128 >> bit;
    let checked = byte_repair::decode(&replay).ok()??;
    if !byte_repair::complete(&checked)
        || checked.first_conflict().is_some()
        || edit_vote::contradiction(&checked)
        || edit_vote::consistency(&checked) == Some(false)
    {
        return None;
    }
    let fixed = checked.d.coef_array();
    if motifs::encode(&checked, &fixed)? != replay
        || boundary
            .sites
            .iter()
            .any(|&s| boundary.violates(s, &fixed, 0))
    {
        return None;
    }
    let geo = r.geo();
    for g in 0..fixed.len() {
        if old[g] == fixed[g] {
            continue;
        }
        if g / r.ns != pivot.g / r.ns || geo.blk_comp[g] != 0 {
            return None;
        }
        if geo.blk_bx[g] * 8 < geo.x && geo.blk_by[g] * 8 < geo.y {
            if old[g][0] != fixed[g][0] || !boundary.sites.iter().any(|s| s.g == g) {
                return None;
            }
            if boundary
                .visible_support(r, &checked, &old, &excluded, g)
                .is_none()
                && !(pivot.dummy
                    && pivot.g == g + 1
                    && boundary.displaced_tail(
                        r,
                        &checked,
                        g,
                        [span.applied, (offset, bit)],
                        &old,
                        &excluded,
                    ))
            {
                return None;
            }
        }
    }
    byte_evidence::score(&checked)?;
    Some(Correction {
        bytes: replay,
        offset,
        bit,
    })
}
