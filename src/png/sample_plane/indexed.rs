use super::{prepare, salvage, Code, Copies, Grid, Pattern, Search, LIMIT};
use crate::png::{be32, header_loose};

pub(super) fn entries(data: &[u8]) -> Option<usize> {
    let mut p = 8;
    while header_loose(data, p) {
        let length = be32(data, p) as usize;
        match &data[p + 4..p + 8] {
            b"PLTE" if (3..=768).contains(&length) && length % 3 == 0 => return Some(length / 3),
            b"IDAT" | b"IEND" => break,
            _ => p += length + 12,
        }
    }
    None
}

impl Grid {
    pub(super) fn levels(&self, pixels: &[u8]) -> Option<[u8; 2]> {
        let mut counts = [0usize; 256];
        let mut n = 0;
        for row in &self.rows {
            if row.start >= pixels.len() {
                break;
            }
            for &p in &pixels[row.start + 1..row.end.min(pixels.len())] {
                counts[usize::from(p)] += 1;
                n += 1;
            }
        }
        let mut seen = counts.iter().enumerate().filter(|&(_, &count)| count != 0);
        let (a, &na) = seen.next()?;
        let (b, &nb) = seen.next()?;
        (n >= 24 && na.min(nb) >= 2 && seen.next().is_none()).then_some([a as u8, b as u8])
    }
}

impl Search<'_> {
    fn supports(&mut self, line: usize, raw: &[u8]) -> bool {
        let Pattern::Indexed(levels) = &self.model else {
            return false;
        };
        let row = self.grid.rows[line];
        let (history, current) = self.pixels[..row.end].split_at_mut(row.start);
        current.copy_from_slice(&raw[row.start..row.end]);
        let previous = row.prev.map_or(&[][..], |p| &history[p + 1..]);
        let filter = current[0];
        salvage::unfilter(&mut current[1..], previous, 1, filter)
            && current[1..].iter().all(|value| levels.contains(value))
    }

    fn row_copy(
        &mut self,
        book: &Copies,
        raw: &mut Vec<u8>,
        line: usize,
        prior: Code,
        bits: u128,
        used: usize,
    ) -> Result<(), &'static str> {
        if used >= (self.file.len() - 4) * 8 {
            return self.check(bits, used);
        }
        let Some(row) = self.grid.rows.get(line).copied() else {
            return Ok(());
        };
        let start = raw.len();
        if prior.len == 0 && start == row.start {
            for filter in 0..=4u8 {
                let code = self.codes[usize::from(filter)];
                if code.len > 0 {
                    raw.push(filter);
                    self.row_copy(
                        book,
                        raw,
                        line,
                        prior,
                        bits | (u128::from(code.word) << used),
                        used + code.len,
                    )?;
                    raw.pop();
                }
            }
        }
        for end_line in line..self.grid.rows.len() {
            let end = self.grid.rows[end_line].end;
            let n = end - start;
            if n > 258 || (end_line != line && prior.len == 0) {
                break;
            }
            for len in &book.lengths[n] {
                let last = start.min(book.distances.len() - 1);
                self.branches = self.branches.checked_sub(last).ok_or(LIMIT)?;
                for d in 1..=last {
                    let dist = book.distances[d];
                    let size = len.len + dist.len;
                    let word = len.word | (dist.word << len.len);
                    if dist.len == 0
                        || size <= prior.len
                        || word & ((1 << prior.len) - 1) != prior.word
                    {
                        continue;
                    }
                    let next = used + size - prior.len;
                    let candidate = bits | (u128::from(word >> prior.len) << used);
                    if next >= (self.file.len() - 4) * 8 {
                        self.check(candidate, next)?;
                        continue;
                    }
                    self.branches = self
                        .branches
                        .checked_sub(n + end - row.start)
                        .ok_or(LIMIT)?;
                    while raw.len() < end {
                        raw.push(raw[raw.len() - d]);
                    }
                    if (line..=end_line).all(|j| self.supports(j, raw)) {
                        self.row_copy(book, raw, end_line + 1, Code::default(), candidate, next)?;
                    }
                    raw.truncate(start);
                }
            }
        }
        Ok(())
    }
}

pub(crate) fn palette(data: &[u8]) -> Result<Option<Vec<u8>>, &'static str> {
    if data.get(25) != Some(&3) {
        return Ok(None);
    }
    let Some((mut search, line, _, prior)) = prepare(data) else {
        return Ok(None);
    };
    let Some((book, mut raw)) = search.copies.take() else {
        return Ok(None);
    };
    search.row_copy(&book, &mut raw, line, prior, 0, 0)?;
    search.finish()
}
