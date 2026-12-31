use std::io::{self, Read};

const AT_ONCE: usize = 1 << 15;

pub(super) struct Feed<R> {
    inner: R,
    held: Box<[u8]>,
    at: usize,
    end: usize,
}

impl<R: Read> Feed<R> {
    pub fn new(inner: R) -> Self {
        Feed { inner, held: vec![0; AT_ONCE].into(), at: 0, end: 0 }
    }

    #[cold]
    #[inline(never)]
    fn fetch(&mut self) -> io::Result<bool> {
        self.at = 0;
        self.end = loop {
            match self.inner.read(&mut self.held) {
                Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
                other => break other?,
            }
        };
        Ok(self.end > 0)
    }

    #[inline(always)]
    pub fn eight(&self) -> Option<[u8; 8]> {
        self.held[self.at..self.end].first_chunk().copied()
    }

    #[inline(always)]
    pub fn pass(&mut self, count: usize) {
        self.at += count;
    }

    #[inline(always)]
    pub fn next_byte(&mut self) -> io::Result<Option<u8>> {
        if self.at == self.end && !self.fetch()? {
            return Ok(None);
        }
        let byte = self.held[self.at];
        self.at += 1;
        Ok(Some(byte))
    }
}
