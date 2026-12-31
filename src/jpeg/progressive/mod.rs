pub(crate) mod analysis;
pub(crate) mod decode;
mod estimate;
mod fit;
mod huffman;
pub(crate) mod layout;
mod parents;
mod predict;
mod rank;
mod rebuild;
mod search;
mod shift;
mod slip;
mod splice;
mod writer;

pub(crate) struct Dropped {
    pub scans: Vec<usize>,
    pub kept: usize,
    pub seen: usize,
    pub skipped: Vec<(usize, usize)>,
    pub ended: Vec<(usize, usize, usize, String)>,
    pub tolerant: bool,
}

impl Dropped {
    pub fn note(&self) -> String {
        let mut parts = Vec::new();
        for (scan, kept, blocks, what) in &self.ended {
            parts.push(format!("scan {scan} ({what}) keeps {kept} of {blocks} blocks"));
        }
        if !self.scans.is_empty() {
            let s: Vec<String> = self.scans.iter().map(|s| s.to_string()).collect();
            parts.push(format!("scan {} dropped", s.join(", ")));
        }
        let how = if self.tolerant { "kept up to the first error in each scan" } else { "kept up to the damage" };
        if parts.is_empty() {
            format!("the picture data was {how}")
        } else {
            format!("the picture data was {how}; detail is missing where {}", parts.join("; "))
        }
    }
}

pub(crate) struct Outcome {
    pub output: Vec<u8>,
    pub was_valid: bool,
    pub valid: bool,
    pub sure: bool,
    pub flips: Vec<(usize, u8)>,
    pub rebuilt: Option<Dropped>,
    pub symptom: Option<String>,
    pub log: Vec<String>,
}

pub(crate) fn applies(data: &[u8]) -> bool {
    layout::applies(data)
}

pub(crate) fn valid(data: &[u8]) -> bool {
    analysis::analyze(data).is_some_and(|a| a.valid())
}

pub(crate) fn repair(data: &[u8], deep: bool) -> Outcome {
    let mut out = Outcome {
        output: data.to_vec(),
        was_valid: false,
        valid: false,
        sure: true,
        flips: Vec::new(),
        rebuilt: None,
        symptom: None,
        log: Vec::new(),
    };
    let Some(a) = analysis::analyze(data) else {
        out.symptom = Some("progressive JPEG header could not be read".into());
        return out;
    };
    if a.valid() {
        out.was_valid = true;
        out.valid = true;
        if deep {
            if let Some(fixed) = search::hidden(data, a) {
                out.output = fixed;
            }
        }
        return out;
    }
    out.symptom = Some(a.describe());
    if let Some((fixed, flips, sure)) = search::exact(data, a, &mut out.log) {
        out.output = fixed;
        out.sure = sure;
        out.flips = flips;
        out.valid = true;
        return out;
    }
    if deep {
        if let Some(r) = rebuild::rebuild(data) {
            out.log.push(format!("rebuilt from {} of {} scans", r.kept, r.seen));
            out.output = r.data;
            out.valid = true;
            let ended = r.ended.into_iter().map(|e| (e.scan, e.kept, e.blocks, e.part)).collect();
            out.rebuilt = Some(Dropped { scans: r.dropped, kept: r.kept, seen: r.seen, skipped: r.skipped, ended, tolerant: r.tolerant });
        }
    }
    out
}
