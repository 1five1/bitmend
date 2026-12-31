use super::edges::Grid;
use super::stream::Path;

pub(super) struct Placed<'a> {
    pub grid: &'a Grid,
    pub paths: &'a [Path],
    pub canvas: &'a [Option<(u32, u32)>],
}

impl Placed<'_> {
    pub fn at(&self, pos: usize) -> Option<(&Path, usize)> {
        self.canvas.get(pos).copied().flatten().map(|(p, m)| (&self.paths[p as usize], m as usize)).filter(|(p, m)| !p.blank(*m))
    }
}
