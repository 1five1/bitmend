use super::{le32, Folder, Reader};
#[derive(Clone, Copy)]
pub(super) enum Filter {
    X86(u32),
    Arm(u32),
    Delta(usize),
}

impl Filter {
    fn read(id: &[u8], props: &[u8]) -> Option<Self> {
        if let ([3], [n]) = (id, props) {
            return Some(Self::Delta(*n as usize + 1));
        }
        let start = if props.is_empty() {
            0
        } else {
            u32::from_le_bytes(props.try_into().ok()?)
        };
        match id {
            [3, 3, 1, 3] => Some(Self::X86(start)),
            [3, 3, 5, 1] if start & 3 == 0 => Some(Self::Arm(start)),
            _ => None,
        }
    }
    pub(super) fn apply(self, d: &mut [u8]) {
        match self {
            Self::Delta(dist) => {
                for i in dist..d.len() {
                    d[i] = d[i].wrapping_add(d[i - dist])
                }
            }
            Self::Arm(start) => {
                for (i, w) in d.chunks_exact_mut(4).enumerate() {
                    if w[3] == 0xeb {
                        let v = le32(w, 0).wrapping_sub(start.wrapping_add(8 + 4 * i as u32) >> 2);
                        w[..3].copy_from_slice(&v.to_le_bytes()[..3]);
                    }
                }
            }
            Self::X86(start) => {
                let mut pos = 0;
                let mut last = None;
                let mut mask = 0usize;
                let sign = |x: u8| x == 0 || x == 255;
                while pos + 5 <= d.len() {
                    if d[pos] & 254 != 232 {
                        pos += 1;
                        continue;
                    }
                    let gap = last.map_or(4, |p: usize| pos - p);
                    mask = if gap > 3 { 0 } else { (mask << (gap - 1)) & 7 };
                    last = Some(pos);
                    let shift = [0, 1, 2, 2, 3, 3, 3, 3][mask] * 8;
                    let blocked = mask != 0
                        && (matches!(mask, 3 | 5 | 6 | 7) || sign(d[pos + 4 - shift / 8]));
                    if blocked || !sign(d[pos + 4]) {
                        mask = mask * 2 + 1;
                        pos += 1;
                        continue;
                    }
                    let pc = start.wrapping_add(pos as u32 + 5);
                    let mut v = le32(d, pos + 1).wrapping_sub(pc);
                    if mask != 0 && sign((v >> (24 - shift)) as u8) {
                        v = (v ^ ((1u32 << (32 - shift)) - 1)).wrapping_sub(pc);
                    }
                    v = ((v as i32) << 7 >> 7) as u32;
                    d[pos + 1..pos + 5].copy_from_slice(&v.to_le_bytes());
                    pos += 5;
                }
            }
        }
    }
}

impl<'a> Reader<'a> {
    pub(super) fn coders(&mut self, f: &mut Folder<'a>, unsupported: &mut bool) -> Option<()> {
        let n = self.count()?;
        if !(1..=8).contains(&n) {
            return None;
        }
        let mut coders = Vec::new();
        for _ in 0..n {
            let flags = self.byte()?;
            if flags & 0xc0 != 0 {
                return None;
            }
            let id = self.take((flags & 15) as usize)?;
            if flags & 16 != 0 && (self.num()? != 1 || self.num()? != 1) {
                *unsupported = true;
                return None;
            }
            let props = if flags & 32 != 0 {
                let len = self.num()?;
                self.take(len)?
            } else {
                &[]
            };
            coders.push((id, props))
        }
        let mut next = [None; 8];
        let mut bound = [false; 8];
        for _ in 1..n {
            let i = self.num()?;
            let j = self.num()?;
            if i >= n || j >= n || bound[i] || next[j].replace(i).is_some() {
                return None;
            }
            bound[i] = true;
        }
        let mut i = bound[..n].iter().position(|&x| !x)?;
        (f.method, f.props) = coders[i];
        if !matches!(f.method, [0] | [33] | [3, 1, 1]) {
            *unsupported = true;
            return None;
        }
        for _ in 1..n {
            i = next[i]?;
            let (id, props) = coders[i];
            let Some(filter) = Filter::read(id, props) else {
                *unsupported = true;
                return None;
            };
            f.filters.push(filter);
        }
        next[i].is_none().then_some(())
    }
}
