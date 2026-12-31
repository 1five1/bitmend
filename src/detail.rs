use crate::mend::{Mended, Verdict};
use crate::util::json_str;

#[derive(Default, Clone)]
pub(crate) struct Detail {
    pub percent: Option<f64>,
    pub fixed: Vec<String>,
    pub lost: Vec<(String, String)>,
    pub why: String,
    pub sort: &'static str,
    pub made: Vec<[usize; 4]>,
}

pub(crate) fn percent(share: f64) -> String {
    let p = share * 100.;
    if p >= 99.95 || p == 0. {
        format!("{p:.0}%")
    } else if !(10. ..90.).contains(&p) {
        format!("{:.1}%", p.clamp(0.1, 99.9))
    } else {
        format!("{p:.0}%")
    }
}

fn some(names: &[String]) -> String {
    let mut text = names.iter().take(4).cloned().collect::<Vec<_>>().join(", ");
    if names.len() > 4 {
        text += &format!(" and {} more", names.len() - 4);
    }
    text
}

impl Detail {
    pub fn complete(m: &Mended) -> Self {
        let mut d = m.detail.clone();
        let empty = d.fixed.is_empty() && d.lost.is_empty() && d.why.is_empty();
        if empty {
            match m.verdict {
                Verdict::Proven | Verdict::Likely | Verdict::Rebuilt => d.fixed = vec![m.note.clone()],
                Verdict::Healthy => {}
                _ => d.why = m.note.clone(),
            }
        }
        if d.sort.is_empty() {
            d.sort = match m.verdict {
                Verdict::Healthy => "fine",
                Verdict::Proven => "perfect",
                Verdict::Likely => "full",
                Verdict::Rebuilt => "partly",
                Verdict::Unsure => "guess",
                Verdict::Broken => "lost",
                Verdict::Locked => "locked",
                Verdict::CannotRead | Verdict::Unknown => "unknown",
            };
        }
        d
    }

    pub fn lines(&self) -> Vec<(&'static str, String)> {
        let mut out = Vec::new();
        if !self.fixed.is_empty() {
            out.push(("fixed", some(&self.fixed)));
        }
        let mut reasons: Vec<(&str, Vec<String>)> = Vec::new();
        for (what, why) in &self.lost {
            match reasons.iter_mut().find(|r| r.0 == why) {
                Some(r) => r.1.push(what.clone()),
                None => reasons.push((why, vec![what.clone()])),
            }
        }
        for (why, what) in reasons {
            out.push(("lost", if why.is_empty() { some(&what) } else { format!("{}: {why}", some(&what)) }));
        }
        if !self.why.is_empty() {
            out.push(("why", self.why.clone()));
        }
        out
    }

    pub fn places(&self) -> String {
        let list: Vec<String> = self.made.iter().map(|b| format!("[{},{},{},{}]", b[0], b[1], b[2], b[3])).collect();
        format!("\"made\":[{}]", list.join(","))
    }

    pub fn json(&self) -> String {
        let list = |v: Vec<String>| format!("[{}]", v.join(","));
        format!(
            "\"type\":{},\"percent\":{},\"fixed\":{},\"lost\":{},\"why\":{}",
            json_str(self.sort),
            self.percent.map_or("null".into(), |p| format!("{:.1}", 100. * p)),
            list(self.fixed.iter().map(|s| json_str(s)).collect()),
            list(self.lost.iter().map(|(a, b)| format!("{{\"what\":{},\"why\":{}}}", json_str(a), json_str(b))).collect()),
            if self.why.is_empty() { "null".into() } else { json_str(&self.why) }
        )
    }
}
