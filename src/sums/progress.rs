#[cfg(target_arch = "wasm32")]
mod place {
    use std::cell::Cell;
    use std::ops::Range;
    use std::sync::atomic::{AtomicBool, AtomicUsize};

    #[link(wasm_import_module = "disk")]
    extern "C" {
        fn progress(done: f64, whole: f64);
        fn settled(tag: u32, start: f64, end: f64) -> f64;
        fn hit(tag: u32, start: f64, end: f64, change: f64, sure: u32);
        fn swept(tag: u32, start: f64, end: f64);
    }

    thread_local! {
        static SEAT: Cell<(usize, usize)> = const { Cell::new((0, 1)) };
    }

    pub fn sit(seat: usize, seats: usize) {
        SEAT.set((seat, seats.max(1)))
    }

    pub struct Team {
        seat: usize,
        seats: usize,
        tag: u32,
        start: f64,
        end: f64,
    }

    impl Team {
        pub fn join(free: bool, tag: u32, range: &Range<usize>) -> Self {
            let (seat, seats) = if free { SEAT.get() } else { (0, 1) };
            Team { seat, seats, tag, start: range.start as f64, end: range.end as f64 }
        }
        pub fn known(&self) -> Option<Option<Option<(usize, u8)>>> {
            if self.seats == 1 {
                return None;
            }
            match unsafe { settled(self.tag, self.start, self.end) } {
                v if v >= 0. => Some(Some(Some(((v / 256.) as usize, (v % 256.) as u8)))),
                -1. => Some(Some(None)),
                -2. => Some(None),
                _ => None,
            }
        }
        pub fn mine(&self, turn: usize) -> bool {
            turn % self.seats == self.seat
        }
        pub fn tell(&self, (at, mask): (usize, u8), sure: bool) {
            if self.seats > 1 {
                unsafe { hit(self.tag, self.start, self.end, at as f64 * 256. + mask as f64, sure as u32) }
            }
        }
        pub fn swept(&self) {
            if self.seats > 1 {
                unsafe { swept(self.tag, self.start, self.end) }
            }
        }
    }

    pub fn go_on(done: usize, whole: usize) -> bool {
        unsafe { progress(done.min(whole) as f64, whole as f64) };
        true
    }

    pub fn watch(_: &AtomicUsize, _: usize, _: usize, _: &AtomicBool) {}
}

#[cfg(not(target_arch = "wasm32"))]
mod place {
    use std::io::{stderr, IsTerminal, Write};
    use std::sync::{
        atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed},
        Mutex,
    };
    use std::time::{Duration, Instant};

    pub struct Team;

    impl Team {
        pub fn join(_: bool, _: u32, _: &std::ops::Range<usize>) -> Self {
            Team
        }
        pub fn known(&self) -> Option<Option<Option<(usize, u8)>>> {
            None
        }
        pub fn mine(&self, _: usize) -> bool {
            true
        }
        pub fn tell(&self, _: (usize, u8), _: bool) {}
        pub fn swept(&self) {}
    }

    static NAME: Mutex<(String, Option<Instant>)> = Mutex::new((String::new(), None));
    static UNTIL: Mutex<Option<Instant>> = Mutex::new(None);

    pub fn start(name: &str, most: Option<Duration>) {
        *NAME.lock().unwrap_or_else(|e| e.into_inner()) = (name.into(), Some(Instant::now()));
        *UNTIL.lock().unwrap_or_else(|e| e.into_inner()) = most.map(|m| Instant::now() + m);
    }

    pub fn go_on(_: usize, _: usize) -> bool {
        UNTIL.lock().unwrap_or_else(|e| e.into_inner()).is_none_or(|end| Instant::now() < end)
    }

    pub fn bar(done: usize, whole: usize) -> String {
        const WIDE: usize = 24;
        let full = (WIDE * done.min(whole)).div_ceil(whole.max(1)).min(WIDE);
        format!("[{}{}] {:>3}%", "#".repeat(full), "-".repeat(WIDE - full), 100 * done.min(whole) / whole.max(1))
    }

    fn time(s: f64) -> String {
        match s as u64 {
            s @ 0..=89 => format!("{} s", s.max(1)),
            s @ 90..=5399 => format!("{} min", (s + 30) / 60),
            s => format!("{:.1} hours", s as f64 / 3600.),
        }
    }

    pub fn clear() {
        if stderr().is_terminal() {
            let _ = write!(stderr(), "\r\x1b[K");
        }
    }

    pub fn watch(next: &AtomicUsize, before: usize, whole: usize, over: &AtomicBool) {
        let (name, start) = NAME.lock().unwrap_or_else(|e| e.into_inner()).clone();
        let shows = stderr().is_terminal();
        let mut last = Instant::now();
        while !over.load(Relaxed) {
            std::thread::park_timeout(Duration::from_millis(20));
            if !shows || last.elapsed().as_millis() < 250 {
                continue;
            }
            last = Instant::now();
            let done = (before + next.load(Relaxed)).min(whole);
            let gone = start.map_or(0., |s| s.elapsed().as_secs_f64());
            let left = if gone > 2. && done > 0 { format!(", up to {} left", time(gone * (whole - done) as f64 / done as f64)) } else { String::new() };
            let _ = write!(stderr(), "\r\x1b[K{}  {name}  {:.1} of {:.1} million bits tried{left}", bar(done, whole), done as f64 / 1e6, whole as f64 / 1e6);
        }
        clear();
    }
}

pub(crate) use place::*;
