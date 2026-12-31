use super::aac::{frame_ok, Shape};
use super::index::{Movie, Sample, Track};
use super::nal::tiles;

#[derive(Clone, Copy, PartialEq, Debug)]
pub(super) enum Bad {
    Outside,
    Content,
    Zeros,
    Loose,
    Sound,
}

pub(super) struct Report {
    pub hard: Vec<(usize, usize, Bad)>,
    pub soft: Vec<(usize, usize, Bad)>,
    pub masked: Vec<(usize, usize, Bad)>,
    pub unchecked: Vec<String>,
}
impl Report {
    pub fn clean(&self) -> bool {
        self.hard.is_empty() && self.soft.is_empty() && self.masked.is_empty()
    }
}

pub(super) fn zero_runs(d: &[u8], from: usize, to: usize, min: usize) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut i = from;
    let to = to.min(d.len());
    while i < to {
        if d[i] != 0 {
            i += 1;
            continue;
        }
        let s = i;
        while i < to && d[i] == 0 {
            i += 1;
        }
        if i - s >= min {
            out.push((s, i));
        }
    }
    out
}

pub(super) fn zeroed(runs: &[(usize, usize)], a: usize, b: usize, min: usize) -> bool {
    let k = runs.partition_point(|r| r.1 <= a);
    runs[k..].iter().take_while(|r| r.0 < b).any(|r| r.1.min(b).saturating_sub(r.0.max(a)) >= min)
}

pub(super) fn shape_of(t: &Track) -> Option<Shape> {
    let asc = t.aac()?;
    Some(Shape {
        channels: asc.channels,
        rate: asc.rate,
        tag: 0,
    })
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub(super) enum State {
    Good,
    Bad(Bad),
}

pub(super) struct Probe<'a> {
    pub d: &'a [u8],
    pub media: &'a [(usize, usize)],
    pub runs: &'a [(usize, usize)],
}
impl Probe<'_> {
    pub fn state(&self, t: &Track, s: &Sample, at: u64) -> State {
        let Some(end) = at.checked_add(s.size as u64).filter(|&e| e <= self.d.len() as u64) else {
            return State::Bad(Bad::Outside);
        };
        let (a, b) = (at as usize, end as usize);
        let bytes = &self.d[a..b];
        if let Some((_, ls)) = t.video() {
            if zeroed(self.runs, a, b, 16) {
                return State::Bad(Bad::Zeros);
            }
            if !tiles(bytes, ls) {
                return State::Bad(Bad::Content);
            }
        } else if let Some(shape) = shape_of(t) {
            if s.size >= 4 && !frame_ok(bytes, &shape) {
                if zeroed(self.runs, a, b, 64) {
                    return State::Bad(Bad::Zeros);
                }
                return State::Bad(Bad::Sound);
            }
        }
        if !self.media.iter().any(|&(x, y)| a >= x && b <= y) {
            return State::Bad(Bad::Loose);
        }
        State::Good
    }
}

pub(super) fn media(d: &[u8], movie: &Movie, media: &[(usize, usize)], runs: &[(usize, usize)]) -> Report {
    let probe = Probe { d, media, runs };
    let mut r = Report {
        hard: Vec::new(),
        soft: Vec::new(),
        masked: Vec::new(),
        unchecked: Vec::new(),
    };
    for (ti, t) in movie.tracks.iter().enumerate() {
        if t.external {
            r.unchecked.push("a track keeps its data in another file".into());
            continue;
        }
        let mut hard = Vec::new();
        let mut soft = Vec::new();
        let mut content = 0;
        let mut sound = 0;
        for (si, s) in t.samples.iter().enumerate() {
            match probe.state(t, s, s.at) {
                State::Good => {}
                State::Bad(b @ (Bad::Outside | Bad::Zeros)) => hard.push((ti, si, b)),
                State::Bad(Bad::Content) => {
                    content += 1;
                    hard.push((ti, si, Bad::Content));
                }
                State::Bad(Bad::Sound) => {
                    sound += 1;
                    soft.push((ti, si, Bad::Sound));
                }
                State::Bad(b) => soft.push((ti, si, b)),
            }
        }
        let n = t.samples.len();
        if content > 0 && content * 2 > n && hard.iter().all(|h| h.2 == Bad::Content) {
            r.unchecked.push("the picture data is laid out in a way this cannot check".into());
            r.masked.extend(hard.iter().filter(|h| h.2 == Bad::Content));
            hard.retain(|h| h.2 != Bad::Content);
        }
        if sound > 0 && sound * 10 > n {
            r.masked.extend(soft.iter().filter(|h| h.2 == Bad::Sound));
            soft.retain(|h| h.2 != Bad::Sound);
            if hard.is_empty() {
                r.unchecked.push("the sound is coded in a way this cannot check".into());
            }
        }
        if t.video().is_none() && t.aac().is_none() && !t.samples.is_empty() {
            r.unchecked.push(format!("the {} track's content cannot be checked", String::from_utf8_lossy(&t.handler)));
        }
        r.hard.extend(hard);
        r.soft.extend(soft);
    }
    r
}
