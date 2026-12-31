#[cfg(not(target_arch = "wasm32"))]
pub(crate) use std::{fs, thread};

#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn turn() -> u32 {
    std::process::id()
}

#[cfg(target_arch = "wasm32")]
pub(crate) fn turn() -> u32 {
    0
}

#[cfg(target_arch = "wasm32")]
pub(crate) mod thread {
    pub struct Scope;

    pub struct Done<T>(T);

    impl Scope {
        pub fn spawn<T>(&self, job: impl FnOnce() -> T) -> Done<T> {
            Done(job())
        }
    }

    impl<T> Done<T> {
        pub fn join(self) -> Result<T, ()> {
            Ok(self.0)
        }
    }

    pub fn scope<T>(work: impl FnOnce(&Scope) -> T) -> T {
        work(&Scope)
    }

    pub fn available_parallelism() -> Result<std::num::NonZeroUsize, ()> {
        Err(())
    }
}

#[cfg(target_arch = "wasm32")]
pub(crate) mod fs {
    use std::io::{Error, ErrorKind, Read, Result, Seek, SeekFrom, Write};
    use std::path::Path;
    use std::time::{Duration, SystemTime, UNIX_EPOCH};

    #[link(wasm_import_module = "disk")]
    extern "C" {
        fn open(name: *const u8, len: usize) -> i32;
        fn size(file: i32) -> f64;
        fn saved(file: i32) -> f64;
        fn pull(file: i32, at: f64, to: *mut u8, len: usize) -> i32;
        fn make(name: *const u8, len: usize) -> i32;
        fn push(file: i32, at: f64, from: *const u8, len: usize);
        fn renamed(from: *const u8, from_len: usize, to: *const u8, to_len: usize) -> i32;
        fn removed(name: *const u8, len: usize) -> i32;
    }

    fn known(answer: i32) -> Result<i32> {
        if answer < 0 {
            Err(Error::new(ErrorKind::NotFound, "it is not there"))
        } else {
            Ok(answer)
        }
    }

    fn name(path: &Path) -> &[u8] {
        path.to_str().unwrap_or_default().as_bytes()
    }

    pub struct Metadata {
        len: u64,
        saved: i64,
    }

    impl Metadata {
        pub fn len(&self) -> u64 {
            self.len
        }
        pub fn modified(&self) -> Result<SystemTime> {
            let away = Duration::from_secs(self.saved.unsigned_abs());
            Ok(if self.saved < 0 { UNIX_EPOCH - away } else { UNIX_EPOCH + away })
        }
    }

    pub struct File {
        id: i32,
        at: u64,
        len: u64,
    }

    impl File {
        pub fn open(path: impl AsRef<Path>) -> Result<Self> {
            let n = name(path.as_ref());
            let id = known(unsafe { open(n.as_ptr(), n.len()) })?;
            Ok(File { id, at: 0, len: unsafe { size(id) } as u64 })
        }
        pub fn create(path: impl AsRef<Path>) -> Result<Self> {
            let n = name(path.as_ref());
            let id = known(unsafe { make(n.as_ptr(), n.len()) })?;
            Ok(File { id, at: 0, len: 0 })
        }
        pub fn metadata(&self) -> Result<Metadata> {
            Ok(Metadata { len: self.len, saved: unsafe { saved(self.id) } as i64 })
        }
        pub fn sync_all(&self) -> Result<()> {
            Ok(())
        }
    }

    impl Read for File {
        fn read(&mut self, buffer: &mut [u8]) -> Result<usize> {
            let n = (buffer.len() as u64).min(self.len.saturating_sub(self.at)).min(1 << 28) as usize;
            if n == 0 {
                return Ok(0);
            }
            let got = unsafe { pull(self.id, self.at as f64, buffer.as_mut_ptr(), n) };
            if got < 0 {
                return Err(Error::other("the browser could not read it"));
            }
            self.at += got as u64;
            Ok(got as usize)
        }
    }

    impl Write for File {
        fn write(&mut self, data: &[u8]) -> Result<usize> {
            unsafe { push(self.id, self.at as f64, data.as_ptr(), data.len()) };
            self.at += data.len() as u64;
            self.len = self.len.max(self.at);
            Ok(data.len())
        }
        fn flush(&mut self) -> Result<()> {
            Ok(())
        }
    }

    impl Seek for File {
        fn seek(&mut self, to: SeekFrom) -> Result<u64> {
            let at = match to {
                SeekFrom::Start(n) => n as i64,
                SeekFrom::End(n) => self.len as i64 + n,
                SeekFrom::Current(n) => self.at as i64 + n,
            };
            self.at = u64::try_from(at).map_err(|_| Error::new(ErrorKind::InvalidInput, "before the start"))?;
            Ok(self.at)
        }
    }

    pub fn metadata(path: impl AsRef<Path>) -> Result<Metadata> {
        File::open(path)?.metadata()
    }

    pub fn read(path: impl AsRef<Path>) -> Result<Vec<u8>> {
        let mut file = File::open(path)?;
        let mut data = vec![0; file.len as usize];
        file.read_exact(&mut data)?;
        Ok(data)
    }

    pub fn write(path: impl AsRef<Path>, data: impl AsRef<[u8]>) -> Result<()> {
        File::create(path)?.write_all(data.as_ref())
    }

    pub fn rename(from: impl AsRef<Path>, to: impl AsRef<Path>) -> Result<()> {
        let (a, b) = (name(from.as_ref()), name(to.as_ref()));
        known(unsafe { renamed(a.as_ptr(), a.len(), b.as_ptr(), b.len()) }).map(|_| ())
    }

    pub fn remove_file(path: impl AsRef<Path>) -> Result<()> {
        let n = name(path.as_ref());
        known(unsafe { removed(n.as_ptr(), n.len()) }).map(|_| ())
    }

    pub fn create_dir_all(_: impl AsRef<Path>) -> Result<()> {
        Ok(())
    }
}
