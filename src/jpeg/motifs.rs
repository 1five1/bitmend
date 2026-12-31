use super::scan::{Block, HuffTable, ZIGZAG};
use super::{byte_evidence, byte_repair, texture::jpeg_cycle, Repairer};
use std::collections::BTreeMap;

type Book = [(u16, u8); 256];

fn book(table: &HuffTable) -> Option<Book> {
    let mut codes = [(0, 0); 256];
    let mut values = table.vals.iter();
    let mut code = 0u32;
    for (i, &n) in table.bits.iter().enumerate() {
        let len = (i + 1) as u8;
        for _ in 0..n {
            let s = *values.next()? as usize;
            if codes[s].1 != 0 || code >= (1u32 << len) - 1 {
                return None;
            }
            codes[s] = (code as u16, len);
            code += 1;
        }
        code <<= 1;
    }
    values.next().is_none().then_some(codes)
}

struct Books {
    dc: Book,
    ac: Book,
}
impl Books {
    fn new(r: &Repairer) -> Option<Vec<Self>> {
        let header = r.d.hdr();
        header
            .scan
            .iter()
            .map(|c| {
                Some(Self {
                    dc: book(header.dc.get(c.td as usize)?.as_ref()?)?,
                    ac: book(header.ac.get(c.ta as usize)?.as_ref()?)?,
                })
            })
            .collect()
    }
}

#[derive(Default)]
struct Writer {
    data: Vec<u8>,
    bits: u32,
    used: u8,
}
impl Writer {
    fn push(&mut self, value: u32, width: u8) {
        debug_assert!(width <= 16 && value < 1 << width);
        self.bits = (self.bits << width) | value;
        self.used += width;
        while self.used >= 8 {
            self.used -= 8;
            let x = (self.bits >> self.used) as u8;
            self.data.push(x);
            if x == 255 {
                self.data.push(0);
            }
        }
    }
    fn marker(&mut self, tag: u8) {
        if self.used > 0 {
            let pad = 8 - self.used;
            self.push((1 << pad) - 1, pad);
        }
        self.data.extend([255, tag]);
    }
    fn symbol(&mut self, codes: &Book, run: usize, v: i32, max_width: u8) -> Option<()> {
        let width = (32 - v.unsigned_abs().leading_zeros()) as u8;
        if width > max_width {
            return None;
        }
        let (code, len) = codes[(run << 4) + width as usize];
        if len == 0 {
            return None;
        }
        self.push(u32::from(code), len);
        if width > 0 {
            let bits = if v < 0 { v + ((1 << width) - 1) } else { v };
            self.push(bits as u32, width);
        }
        Some(())
    }
    fn block(&mut self, table: &Books, previous: &mut i32, c: &Block) -> Option<()> {
        let dc = c[0] as i32;
        if dc.abs_diff(0) > 2047 || dc as f32 != c[0] {
            return None;
        }
        self.symbol(&table.dc, 0, dc - *previous, 11)?;
        *previous = dc;
        let mut run = 0;
        for &k in &ZIGZAG[1..] {
            if c[k] == 0. {
                run += 1;
                continue;
            }
            let v = c[k] as i32;
            if v as f32 != c[k] {
                return None;
            }
            while run >= 16 {
                self.symbol(&table.ac, 15, 0, 0)?;
                run -= 16;
            }
            self.symbol(&table.ac, run, v, 10)?;
            run = 0;
        }
        if run > 0 {
            self.symbol(&table.ac, 0, 0, 0)?;
        }
        Some(())
    }
}

pub(super) fn encode(r: &Repairer, coefficients: &[Block]) -> Option<Vec<u8>> {
    let tables = Books::new(r)?;
    let scan = entropy(r, &tables, coefficients)?;
    assemble(r, &scan)
}

fn assemble(r: &Repairer, scan: &[u8]) -> Option<Vec<u8>> {
    let mut file = r.data.get(..r.d.start)?.to_vec();
    file.extend_from_slice(scan);
    Some(file)
}

fn entropy(r: &Repairer, tables: &[Books], coefficients: &[Block]) -> Option<Vec<u8>> {
    if coefficients.len() != r.pix.len() {
        return None;
    }
    let mut out = Writer::default();
    let ri = r.d.hdr().ri;
    let mut previous = vec![0; tables.len()];
    for (m, blocks) in coefficients.chunks_exact(r.ns).enumerate() {
        if ri > 0 && m > 0 && m % ri == 0 {
            out.marker(208 + ((m / ri - 1) % 8) as u8);
            previous.fill(0);
        }
        for (slot, c) in blocks.iter().enumerate() {
            let si = r.geo().slot_comp[slot];
            out.block(&tables[si], &mut previous[si], c)?;
        }
        if out.data.len() > 16 << 20 {
            return None;
        }
    }
    out.marker(217);
    Some(out.data)
}

struct Model<'a> {
    r: &'a Repairer,
    tables: Vec<Books>,
    measured: Vec<Block>,
    remaining: usize,
    best: Option<(usize, Vec<u8>)>,
    ambiguous: bool,
}

fn shared_mask(a: &[u8], b: &[u8]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let mut i = 0;
    let mut interval = 0;
    let mut first = None;
    let mut complete = false;
    while i < a.len() {
        if a[i] == 255 || b[i] == 255 {
            if i + 1 == a.len() || a[i..i + 2] != b[i..i + 2] {
                return false;
            }
            match a[i + 1] {
                0 => (),
                217 => return i + 2 == a.len() && complete,
                rst if rst == 208 + (interval % 8) as u8 => interval += 1,
                _ => return false,
            }
            i += 2;
            continue;
        }
        let mask = a[i] ^ b[i];
        if mask != 0 {
            match first {
                None => first = Some((interval, mask)),
                Some((k, m)) if !complete && k != interval && m == mask => complete = true,
                _ => return false,
            }
        }
        i += 1;
    }
    false
}

fn difference(observed: &[u8], predicted: &[u8]) -> Option<usize> {
    let common = observed
        .iter()
        .zip(predicted)
        .take_while(|(a, b)| a == b)
        .count();
    if common == observed.len() && observed.len() < predicted.len() {
        return (!observed.ends_with(&[255, 217])
            && common >= 32
            && common * 3 >= predicted.len() * 2)
            .then_some(predicted.len() - observed.len());
    }
    if !observed.ends_with(&[255, 217]) {
        return None;
    }
    let after = observed[common..]
        .iter()
        .rev()
        .zip(predicted[common..].iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    let bad = &observed[common..observed.len() - after];
    let good = &predicted[common..predicted.len() - after];
    let span = bad.len().max(good.len());
    if span == 0 {
        return None;
    }
    if bad.len() == good.len() {
        let mut bits = 0;
        for (a, b) in bad.iter().zip(good) {
            bits += (a ^ b).count_ones();
            if bits > 4 {
                break;
            }
        }
        if bits <= 4 && observed.len() >= 24 {
            return Some(bits as usize);
        }
        if observed.len() >= 24
            && span >= 4
            && (bad[0] ^ good[0]) == (bad[span - 1] ^ good[span - 1])
            && shared_mask(observed, predicted)
        {
            return Some(5);
        }
    }
    let overlap = common + after - 2;
    if overlap < 24 || overlap * 4 < 3 * observed.len().max(predicted.len()) {
        return None;
    }
    let erased =
        bad.len() == good.len() && (bad.iter().all(|v| *v == 0) || bad.iter().all(|v| *v == 255));
    let inverted = bad.len() == good.len() && bad.iter().zip(good).all(|(a, b)| *a == !*b);
    let swap = bad.len() == good.len()
        && span % 2 == 0
        && bad[..span / 2] == good[span / 2..]
        && good[..span / 2] == bad[span / 2..];
    if span <= 4
        || erased
        || (span <= 32 && (bad.is_empty() || good.is_empty() || inverted || swap))
    {
        Some(4 + span)
    } else {
        None
    }
}

impl Model<'_> {
    fn trial(&mut self, codes: &[usize], patterns: &[(Block, i32)], offset: i32) -> Option<()> {
        self.remaining = self.remaining.checked_sub(codes.len())?;
        let q = (8. * self.r.qt[0][0]) as i32;
        let mut coeff = Vec::with_capacity(codes.len());
        for &ix in codes {
            let (mut b, sum) = patterns[ix];
            let s = sum + 64 * offset;
            b[0] = (s.signum() * ((s.abs() + q / 2) / q)) as f32;
            coeff.push(b);
        }
        self.consider(&coeff);
        Some(())
    }

    fn consider(&mut self, coeff: &[Block]) {
        let Some(encoded) = entropy(self.r, &self.tables, coeff) else {
            return;
        };
        let Some(cost) = difference(&self.r.data[self.r.d.start..], &encoded) else {
            return;
        };
        match &self.best {
            Some((v, _)) if *v < cost => (),
            Some((v, b)) if *v == cost => self.ambiguous |= *b != encoded,
            _ => {
                self.best = Some((cost, encoded));
                self.ambiguous = false;
            }
        }
    }

    fn template(&self, f: impl Fn(usize, usize) -> i32) -> (Block, i32) {
        let samples = std::array::from_fn(|i| f(i % 8, i / 8) as f32);
        let q = &self.r.qt[0];
        (
            jpeg_cycle(&samples, q, true),
            samples.iter().sum::<f32>() as i32,
        )
    }

    fn affine(&mut self) -> Option<()> {
        let geo = self.r.geo();
        let (w, h) = (geo.x as i32, geo.y as i32);
        let full: Vec<_> = (0..self.measured.len())
            .filter(|&i| {
                self.r.d.known[i]
                    && (geo.blk_bx[i] + 1) * 8 <= geo.x
                    && (geo.blk_by[i] + 1) * 8 <= geo.y
            })
            .collect();
        if full.len() < 3 {
            return Some(());
        }
        let axial = full
            .iter()
            .filter(|&&i| (1..64).all(|k| k % 8 == 0 || k / 8 == 0 || self.measured[i][k] == 0.))
            .count();
        if axial < 3 || axial * 3 < full.len() {
            return Some(());
        }
        let dx_max = 255 / (w - 1);
        let dy_max = 255 / (h - 1);
        let codes: Vec<_> = (0..self.measured.len())
            .map(|i| {
                let ex = usize::from((geo.blk_bx[i] + 1) * 8 > geo.x);
                let ey = usize::from((geo.blk_by[i] + 1) * 8 > geo.y);
                ex + 2 * ey
            })
            .collect();
        for dx in -dx_max..=dx_max {
            for dy in -dy_max..=dy_max {
                let span = dx.abs() * (w - 1) + dy.abs() * (h - 1);
                if span == 0 || span > 255 {
                    continue;
                }
                let base = self.template(|x, y| x as i32 * dx + y as i32 * dy);
                let agree = full
                    .iter()
                    .filter(|&&i| self.measured[i][1..] == base.0[1..])
                    .count();
                if agree < 3 || agree * 3 < full.len() {
                    continue;
                }
                let mut tile = [base; 4];
                for (i, entry) in tile.iter_mut().enumerate().skip(1) {
                    let width = if i & 1 == 0 { 8 } else { (geo.x - 1) % 8 + 1 };
                    let height = if i & 2 == 0 { 8 } else { (geo.y - 1) % 8 + 1 };
                    *entry = self.template(|x, y| {
                        x.min(width - 1) as i32 * dx + y.min(height - 1) as i32 * dy
                    });
                }
                let q = (8. * self.r.qt[0][0]) as i32;
                let sums: Vec<_> = codes
                    .iter()
                    .enumerate()
                    .map(|(g, &i)| {
                        tile[i].1 + (geo.blk_bx[g] as i32 * dx + geo.blk_by[g] as i32 * dy) * 512
                    })
                    .collect();
                let mut coeff: Vec<_> = codes.iter().map(|&i| tile[i].0).collect();
                let low = -128 - dx.min(0) * (w - 1) - dy.min(0) * (h - 1);
                for origin in low..=low + 255 - span {
                    self.remaining = self.remaining.checked_sub(coeff.len())?;
                    for (b, &s) in coeff.iter_mut().zip(&sums) {
                        let sum = s + 64 * origin;
                        b[0] = (sum.signum() * ((sum.abs() + q / 2) / q)) as f32;
                    }
                    self.consider(&coeff);
                }
            }
        }
        Some(())
    }
    fn factor_field(&mut self) -> Option<()> {
        let geo = self.r.geo();
        let (w, h) = (geo.x, geo.y);
        let mut pixels = vec![f32::NAN; w * h];
        let mut hist = [0usize; 256];
        for (j, p) in pixels.iter_mut().enumerate() {
            let (x, y) = (j % w, j / w);
            let g = y / 8 * geo.mcux + x / 8;
            if self.r.d.known[g] {
                *p = (self.r.pix[g][(y % 8) * 8 + x % 8] + 128.).clamp(0., 255.);
                hist[p.round() as usize] += 1;
            }
        }
        let total = hist.iter().sum::<usize>();
        if total * 2 < pixels.len() {
            return Some(());
        }
        let percentile = |pct: usize| {
            let mut acc = 0;
            hist.iter()
                .position(|&n| {
                    acc += n;
                    acc * 100 >= pct * total
                })
                .unwrap() as f32
        };
        let mut levels = [percentile(10), percentile(90)];
        for _ in 0..4 {
            if levels[1] - levels[0] < 32. {
                return Some(());
            }
            let mid = (levels[1] + levels[0]) / 2.;
            let mut count = [0; 2];
            let mut sum = [0; 2];
            for (value, &n) in hist.iter().enumerate() {
                let k = usize::from(value as f32 > mid);
                if (value as f32 - levels[k]).abs() <= 30. {
                    count[k] += n;
                    sum[k] += n * value;
                }
            }
            if count.iter().any(|&c| c * 16 < total) {
                return Some(());
            }
            levels = std::array::from_fn(|k| sum[k] as f32 / count[k] as f32);
        }
        let gap = levels[1] - levels[0];
        if gap < 32. {
            return Some(());
        }
        let tol = (gap * 0.2).min(24.);
        let observed: Vec<i8> = pixels
            .iter()
            .map(|&x| {
                if (x - levels[0]).abs() <= tol {
                    -1
                } else if (x - levels[1]).abs() <= tol {
                    1
                } else {
                    0
                }
            })
            .collect();
        let support = observed.iter().filter(|&&v| v != 0).count();
        if support * 3 < total * 2 {
            return Some(());
        }
        let Some(mut cols) = observed
            .chunks_exact(w)
            .max_by_key(|row| row.iter().filter(|&&v| v != 0).count())
            .map(|v| v.to_vec())
        else {
            return Some(());
        };
        let mut rows = vec![0i8; h];
        let majority = |sum: i32, count: i32| {
            if count >= 3 && sum.abs() * 2 >= count {
                sum.signum() as i8
            } else {
                0
            }
        };
        for _ in 0..5 {
            for y in 0..h {
                let mut sum = 0;
                let mut count = 0;
                for x in 0..w {
                    let sign = cols[x] * observed[y * w + x];
                    sum += i32::from(sign);
                    count += i32::from(sign != 0);
                }
                rows[y] = majority(sum, count);
            }
            for x in 0..w {
                let mut sum = 0;
                let mut count = 0;
                for y in 0..h {
                    let sign = rows[y] * observed[y * w + x];
                    sum += i32::from(sign);
                    count += i32::from(sign != 0);
                }
                cols[x] = majority(sum, count);
            }
        }
        if !complete_axis(&mut rows) || !complete_axis(&mut cols) {
            return Some(());
        }
        let errors = observed
            .iter()
            .enumerate()
            .filter(|&(i, &v)| v != 0 && v != rows[i / w] * cols[i % w])
            .count();
        if errors * 10 > support {
            return Some(());
        }
        let mut dictionary = BTreeMap::new();
        let mut codes = Vec::new();
        for g in 0..self.measured.len() {
            let mut mask = 0u64;
            for k in 0..64 {
                let y = (geo.blk_by[g] * 8 + k / 8).min(h - 1);
                let x = (geo.blk_bx[g] * 8 + k % 8).min(w - 1);
                if rows[y] * cols[x] > 0 {
                    mask |= 1 << k;
                }
            }
            let next = dictionary.len();
            codes.push(*dictionary.entry(mask).or_insert(next));
        }
        if dictionary.len() > 512 {
            return Some(());
        }
        let lo0 = levels[0].round() as i32;
        let hi0 = levels[1].round() as i32;
        let n_known = self.r.d.known.iter().filter(|&&v| v).count();
        let mut tile = vec![([0.; 64], 0); dictionary.len()];
        for contrast in (hi0 - lo0 - 16).max(1)..=(hi0 - lo0 + 16).min(255) {
            for (&mask, &code) in &dictionary {
                tile[code] = self.template(|x, y| {
                    if mask & (1 << (8 * y + x)) != 0 {
                        contrast
                    } else {
                        0
                    }
                });
            }
            let agree = codes
                .iter()
                .enumerate()
                .filter(|&(g, &j)| self.r.d.known[g] && tile[j].0[1..] == self.measured[g][1..])
                .count();
            if agree < 4 || agree * 3 < n_known {
                continue;
            }
            for lo in (lo0 - 16).max(0)..=(lo0 + 16).min(255 - contrast) {
                self.trial(&codes, &tile, lo - 128)?;
            }
        }
        Some(())
    }
}

fn complete_axis(axis: &mut [i8]) -> bool {
    if !axis.contains(&0) {
        return true;
    }
    let observed = axis.iter().filter(|&&v| v != 0).count();
    if observed * 2 < axis.len() {
        return false;
    }
    let max_period = (observed / 2).min(2_000_000 / axis.len());
    for period in 1..=max_period {
        for polarity in [1, -1] {
            let mut pattern = vec![0; period];
            let mut votes = vec![0; period];
            let mut valid = true;
            for (i, &v) in axis.iter().enumerate() {
                if v == 0 {
                    continue;
                }
                let sign = if i / period % 2 == 0 { v } else { polarity * v };
                let k = i % period;
                if pattern[k] != 0 && pattern[k] != sign {
                    valid = false;
                    break;
                }
                pattern[k] = sign;
                votes[k] += 1;
            }
            if valid && votes.iter().all(|&n| n >= 2) {
                for (i, v) in axis.iter_mut().enumerate() {
                    *v = pattern[i % period] * if i / period % 2 == 0 { 1 } else { polarity };
                }
                return true;
            }
        }
    }
    false
}

fn flat_colors(r: &Repairer) -> Vec<Option<[i64; 4]>> {
    let mut colors = vec![Some([0; 4]); r.d.n];
    for &a in &r.d.ac {
        colors[(a >> 17) as usize / r.ns] = None;
    }
    for (m, entry) in colors.iter_mut().enumerate() {
        if entry.is_none() {
            continue;
        }
        let mut key = [0; 4];
        for (s, &si) in r.geo().slot_comp.iter().enumerate() {
            let g = m * r.ns + s;
            let dc = r.d.dc[g];
            if !r.d.known[g] || (s != 0 && r.geo().slot_comp[s - 1] == si && key[si] != dc) {
                *entry = None;
                break;
            }
            key[si] = dc;
        }
        if entry.is_some() {
            *entry = Some(key);
        }
    }
    colors
}

fn local_gap(actual: &[u8], expected: &[u8], anchor: usize) -> bool {
    if actual.len() < 2 * anchor || actual.len() > expected.len() || actual == expected {
        return false;
    }
    let left = actual
        .iter()
        .zip(expected)
        .take_while(|(a, b)| a == b)
        .count();
    let right = actual
        .iter()
        .rev()
        .zip(expected.iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    if left.min(right) < anchor {
        return false;
    }
    if actual.len() < expected.len() {
        return left + right >= actual.len();
    }
    let replaced = &actual[left..actual.len() - right];
    replaced.len() <= 64 && (replaced.iter().all(|&b| b == 0) || replaced.iter().all(|&b| b == 255))
}

fn flat_bytes(
    r: &Repairer,
    books: &[Books],
    start: usize,
    count: usize,
) -> Option<(usize, Vec<u8>, usize)> {
    let pos = usize::try_from(r.d.blk_pos[start * r.ns]).ok()?;
    let offset = r.d.start + *r.raw_index().get(pos.div_ceil(8))?;
    let phase = (pos % 8) as u8;
    let mut w = Writer {
        used: phase,
        ..Writer::default()
    };
    let mut bits = 0usize;
    for &si in &r.geo().slot_comp {
        bits += usize::from(books[si].dc[0].1) + usize::from(books[si].ac[0].1);
    }
    for _ in 0..count {
        for &si in &r.geo().slot_comp {
            w.symbol(&books[si].dc, 0, 0, 11)?;
            w.symbol(&books[si].ac, 0, 0, 10)?;
        }
    }
    if phase != 0 && !w.data.is_empty() {
        w.data.remove(0);
    }
    Some((offset, w.data, bits.div_ceil(8).max(3)))
}

pub(super) fn flat_repair(r: &Repairer) -> Option<Vec<u8>> {
    if r.d.valid
        || r.geo().ncomp > 4
        || r.pix.len() > 32768
        || r.data.len() > 2 << 20
        || !r.data.ends_with(&[255, 217])
        || r.d.intervals.len() != r.d.iv.len()
    {
        return None;
    }
    let mut invalid = r.d.iv.iter().filter(|iv| !iv.valid);
    let iv = invalid.next()?;
    if invalid.next().is_some() {
        return None;
    }
    let geo = r.geo();
    let (mx, my) = if geo.ncomp == 1 {
        (1, 1)
    } else {
        (geo.hmax, geo.vmax)
    };
    let (width, height) = (geo.x / (8 * mx), geo.y / (8 * my));
    if width < 5 || height < 4 {
        return None;
    }
    let stride = geo.mcux;
    let colors = flat_colors(r);
    let tables = Books::new(r)?;
    let mut budget = 64.min(262144 / r.pix.len()).min((16 << 20) / r.data.len());
    let mut found = None;
    let mut trial: Option<Repairer> = None;
    for y in 2..height - 1 {
        let mut m = (y * stride).max(iv.m0 as usize);
        let end = (y * stride + width).min(iv.m1 as usize);
        while m < end {
            let start = m;
            m += 1;
            let Some(key) = colors[start] else {
                continue;
            };
            let witness =
                |k: usize| colors[k - stride] == Some(key) && colors[k - 2 * stride] == Some(key);
            if !witness(start) {
                continue;
            }
            while m < end && witness(m) {
                m += 1;
            }
            if m - start < 5 || colors[start + 1] != Some(key) {
                continue;
            }
            let (at, expected, anchor) = flat_bytes(r, &tables, start + 1, m - start - 1)?;
            if expected.len() < 2 * anchor + 1 || r.data[at..].starts_with(&expected) {
                continue;
            }
            for loss in 0..=16.min(expected.len() - 2 * anchor) {
                let stop = at + expected.len() - loss;
                if stop > r.data.len() - 2 || !local_gap(&r.data[at..stop], &expected, anchor) {
                    continue;
                }
                budget = budget.checked_sub(1)?;
                let mut next = r.data.as_ref().clone();
                next.splice(at..stop, expected.iter().copied());
                if found.as_ref() == Some(&next) {
                    continue;
                }
                if let Some(other) = &mut trial {
                    other.load(next);
                } else {
                    trial = Some(Repairer::new(next, false).ok()?);
                }
                let other = trial.as_ref()?;
                if !byte_repair::complete(other) {
                    continue;
                }
                let restored = flat_colors(other);
                if !(start..m)
                    .all(|k| restored[k] == Some(key) && restored[k + stride] == Some(key))
                {
                    continue;
                }
                if byte_evidence::score(other).is_none()
                    || encode(other, &other.d.coef_array())? != *other.data
                {
                    continue;
                }
                if found.is_some() {
                    return None;
                }
                found = Some(other.data.as_ref().clone());
            }
        }
    }
    found
}

pub(super) fn restart_runs(r: &Repairer) -> Option<Vec<&[u8]>> {
    let mut intervals = Vec::with_capacity(r.d.iv.len());
    let mut start = r.d.start;
    for (j, pair) in r.data[start..].windows(2).enumerate() {
        if pair[0] != 255 {
            continue;
        }
        let pos = r.d.start + j;
        match pair[1] {
            208..=215 => {
                if intervals.len() + 1 >= r.d.iv.len()
                    || pair[1] != 208 + (intervals.len() % 8) as u8
                {
                    return None;
                }
                intervals.push(&r.data[start..pos]);
                start = pos + 2;
            }
            217 => {
                if pos + 2 != r.data.len() || intervals.len() + 1 != r.d.iv.len() {
                    return None;
                }
                intervals.push(&r.data[start..pos]);
                return Some(intervals);
            }
            _ => (),
        }
    }
    None
}

fn restart_prefix(r: &Repairer, donor: &[u8], count: usize) -> Option<Vec<u8>> {
    use super::scan::{decode_span, unstuff, windows32, Kind, Rec, FAR};
    let raw = unstuff(donor, 0);
    let n = count as i64;
    let stop = decode_span(
        &windows32(&raw.buf),
        0,
        0,
        0,
        &mut [0; 4],
        0,
        n,
        8 * raw.buf.len() as i64,
        &r.sh.ctx,
        &mut Rec::default(),
        0,
        None,
        FAR,
        None,
    );
    if stop.kind != Kind::End {
        return None;
    }
    let bits = stop.pos as usize;
    let mut result = Vec::new();
    for (i, &byte) in raw.buf[..bits.div_ceil(8)].iter().enumerate() {
        let value = if bits - i * 8 < 8 {
            byte | (255 >> (bits % 8))
        } else {
            byte
        };
        result.push(value);
        if value == 255 {
            result.push(0);
        }
    }
    Some(result)
}

#[derive(PartialEq, Eq)]
enum RestartFault {
    Missing(usize),
    Duplicated(usize),
    Fill(u8),
    Xor([u8; 16]),
}

fn restart_fault(actual: &[u8], expected: &[u8]) -> Option<RestartFault> {
    let left = actual
        .iter()
        .zip(expected)
        .take_while(|(a, b)| a == b)
        .count();
    let right = actual[left..]
        .iter()
        .rev()
        .zip(expected[left..].iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    let bad = &actual[left..actual.len() - right];
    let good = &expected[left..expected.len() - right];
    if bad.len().max(good.len()) > 16 {
        return None;
    }
    match (bad.len(), good.len()) {
        (0, 0) => None,
        (0, n) => Some(RestartFault::Missing(n)),
        (n, 0) if left >= n && actual[left - n..left] == *bad => Some(RestartFault::Duplicated(n)),
        (n, m) if n == m => {
            if n > 1 && matches!(bad[0], 0 | 255) && bad.iter().all(|&v| v == bad[0]) {
                return Some(RestartFault::Fill(bad[0]));
            }
            let mut mask = [0; 16];
            for i in 0..n {
                mask[i] = bad[i] ^ good[i];
            }
            let sparse = mask[..n].iter().map(|b| b.count_ones()).sum::<u32>() <= 3;
            (n <= 2 || sparse || mask[..n].iter().all(|&v| v == 255))
                .then_some(RestartFault::Xor(mask))
        }
        _ => None,
    }
}

fn single_bit(fault: &RestartFault) -> bool {
    matches!(fault, RestartFault::Xor(mask) if mask.iter().map(|b| b.count_ones()).sum::<u32>() == 1)
}

pub(super) fn repeat_repair(r: &Repairer) -> Option<Vec<u8>> {
    let ri = r.d.hdr().ri;
    if ri == 0
        || r.d.iv.len() < 4
        || r.geo().ncomp > 4
        || r.pix.len() > 32768
        || r.data.len() > 2 << 20
    {
        return None;
    }
    let runs = restart_runs(r)?;
    let mut reader = super::byte_restarts::Interval::default();
    let mut broken = Vec::new();
    let mut valid = vec![false; runs.len()];
    let full = r.d.n / ri;
    let aligned = r.d.intervals.len() == runs.len()
        && r.d.bogus.is_empty()
        && r.d.eoi == Some(r.data.len() - 2);
    for (i, &raw) in runs.iter().enumerate() {
        let count = (r.d.n - i * ri).min(ri);
        if aligned && r.d.iv[i].valid {
            let start = i * ri * r.ns;
            if r.d.valid && (start..start + count * r.ns).any(|g| super::islands::impossible(r, g))
            {
                broken.push(i);
            } else {
                valid[i] = true;
            }
            continue;
        }
        if let Some(n) = reader.boundary(raw, &r.sh, count) {
            if n == raw.len() {
                valid[i] = true;
                continue;
            }
            if raw[n..].iter().all(|&b| b == 255) {
                return None;
            }
        }
        broken.push(i);
    }
    if broken.is_empty() || broken.len() > 16 || broken.len() * 2 > runs.len() {
        return None;
    }
    let row_height = if r.geo().ncomp == 1 {
        8
    } else {
        8 * r.geo().vmax
    };
    let padded_last = ri == r.geo().mcux && r.geo().y % row_height != 0;
    let mut restored: Option<Vec<u8>> = None;
    let max_period = (full / 3).min(64).min((16 << 20) / r.data.len());
    'period: for period in 1..=max_period {
        let mut witnesses = vec![(0usize, 0usize); period];
        for i in 0..full {
            if !valid[i] {
                continue;
            }
            let (reference, count) = &mut witnesses[i % period];
            if *count == 0 {
                *reference = i;
            } else if runs[*reference] != runs[i] {
                if padded_last && i + 1 == runs.len() {
                    continue;
                }
                continue 'period;
            }
            *count += 1;
        }
        if witnesses.iter().any(|&(_, n)| n < 3) {
            continue;
        }
        let donor = |k: usize| runs[witnesses[k % period].0];
        let last = if full < runs.len() {
            let prefix = restart_prefix(r, donor(full), r.d.n % ri)?;
            if valid[full] && runs[full] != prefix.as_slice() {
                continue;
            }
            prefix
        } else {
            Vec::new()
        };
        let mut candidate = Vec::with_capacity(r.data.len());
        candidate.extend_from_slice(&r.data[..r.d.start]);
        let mut signature: Option<RestartFault> = None;
        for (i, &raw) in runs.iter().enumerate() {
            if i > 0 {
                candidate.extend([255, 208 + ((i - 1) % 8) as u8]);
            }
            if valid[i] {
                candidate.extend_from_slice(raw);
                continue;
            }
            let prediction = if i == full { last.as_slice() } else { donor(i) };
            let fault = if raw.is_empty() && prediction.len() > 16 {
                if broken.len() != 1
                    || witnesses[i % period].1 < 4
                    || i < period
                    || i + period >= full
                    || runs[i - period] != prediction
                    || runs[i + period] != prediction
                {
                    continue 'period;
                }
                RestartFault::Missing(prediction.len())
            } else if let Some(fault) = restart_fault(raw, prediction) {
                fault
            } else {
                continue 'period;
            };
            if r.d.valid && !single_bit(&fault) {
                continue 'period;
            }
            if signature
                .as_ref()
                .is_some_and(|v| *v != fault && !(single_bit(v) && single_bit(&fault)))
            {
                continue 'period;
            }
            signature = Some(fault);
            candidate.extend_from_slice(prediction);
        }
        candidate.extend([255, 217]);
        if restored.as_ref().is_some_and(|old| *old != candidate) {
            return None;
        }
        restored = Some(candidate);
    }
    let image = Repairer::new(restored?, false).ok()?;
    if !byte_repair::complete(&image)
        || (r.d.valid && image.first_conflict().is_some())
        || encode(&image, &image.d.coef_array())? != *image.data
    {
        return None;
    }
    byte_evidence::score(&image)?;
    Some(image.data.as_ref().clone())
}

pub(super) fn repair(data: &[u8]) -> Option<Vec<u8>> {
    if data.len() > 16 << 20 {
        return None;
    }
    let header = super::scan::parse_headers(data).ok()?;
    if header.comps.len() != 1
        || header.scan.len() != 1
        || header.x.div_ceil(8) * header.y.div_ceil(8) > 16384
    {
        return None;
    }
    let mut image = byte_repair::decode(data).ok()??;
    if image.geo().ncomp != 1
        || image.ns != 1
        || image.geo().x.min(image.geo().y) < 16
        || !(16..=16384).contains(&image.pix.len())
    {
        return None;
    }
    if image.d.valid
        && !(0..image.pix.len()).any(|g| {
            let q = f64::from(image.qdc[0]);
            (image.d.dc[g] as f64 * q + 0.5).abs() > 127.5 + q / 2. + 0.25 / 8.
                || (super::scan::outside8(&image.pix[g])
                    && super::scan::sample_conflicts(&image.pix[g..g + 1], &image.qt[0])[0])
        })
    {
        return None;
    }
    let mut model = Model {
        tables: Books::new(&image)?,
        measured: image.d.coef_array(),
        remaining: 4_000_000,
        best: None,
        ambiguous: false,
        r: &image,
    };
    model.affine()?;
    model.factor_field()?;
    if model.ambiguous {
        return None;
    }
    let bytes = assemble(&image, &model.best?.1)?;
    image.load(bytes);
    if !byte_repair::complete(&image) || byte_evidence::score(&image).is_none() {
        return None;
    }
    Some(image.data.as_ref().clone())
}
