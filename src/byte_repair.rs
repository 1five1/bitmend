use crate::util::json_str;

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Edit {
    pub offset: usize,
    pub remove: Vec<u8>,
    pub insert: Vec<u8>,
}

impl Edit {
    pub fn new(data: &[u8], mut offset: usize, remove: usize, insert: &[u8]) -> Option<Self> {
        let old = data.get(offset..offset.checked_add(remove)?)?;
        if old == insert {
            return None;
        }
        match (remove, insert.len()) {
            (1, 0) | (0, 1) => {
                let byte = old.first().or(insert.first())?;
                while offset > 0 && data[offset - 1] == *byte {
                    offset -= 1;
                }
            }
            (1, 1) => {}
            (2, 2) if old[0] == insert[1] && old[1] == insert[0] => {}
            _ => return None,
        }
        Some(Self {
            offset,
            remove: old.to_vec(),
            insert: insert.to_vec(),
        })
    }

    pub fn apply(&self, input: &[u8]) -> Vec<u8> {
        let end = self.offset + self.remove.len();
        debug_assert_eq!(&input[self.offset..end], self.remove);
        let mut output = Vec::with_capacity(input.len() - self.remove.len() + self.insert.len());
        output.extend_from_slice(&input[..self.offset]);
        output.extend_from_slice(&self.insert);
        output.extend_from_slice(&input[end..]);
        output
    }

    fn kind(&self, input: &[u8]) -> &'static str {
        match (self.remove.len(), self.insert.len()) {
            (0, 1) => "insert_missing_byte",
            (1, 0) if input.get(self.offset + 1) == self.remove.first() => "remove_duplicate",
            (1, 0) => "remove_extra_byte",
            (2, 2) => "swap_adjacent",
            _ => "replace_byte",
        }
    }
}

#[derive(Debug)]
pub(crate) struct Outcome {
    pub valid: bool,
    pub edit: Option<Edit>,
    pub reason: &'static str,
}
impl Outcome {
    pub fn clean() -> Self {
        Self {
            valid: true,
            edit: None,
            reason: "input already validates",
        }
    }
    pub fn skip(reason: &'static str) -> Self {
        Self {
            valid: false,
            edit: None,
            reason,
        }
    }
    pub fn corrected(edit: Edit, reason: &'static str) -> Self {
        Self {
            valid: true,
            edit: Some(edit),
            reason,
        }
    }

    pub fn describe(&self, fmt: &str, input: &[u8], json: bool) -> String {
        if json {
            let edit = self
                .edit
                .as_ref()
                .map(|e| {
                    format!(
                        "{{\"kind\":{},\"offset\":{},\"remove\":{:?},\"insert\":{:?}}}",
                        json_str(e.kind(input)),
                        e.offset,
                        e.remove,
                        e.insert
                    )
                })
                .unwrap_or_else(|| "null".into());
            format!("{{\"format\":{},\"mode\":\"byte-errors\",\"changed\":{},\"valid\":{},\"edit\":{},\"reason\":{}}}",
                json_str(fmt),self.edit.is_some(),self.valid,edit,json_str(self.reason))
        } else if let Some(e) = &self.edit {
            format!(
                "{fmt} {} at byte {} ({:?} -> {:?}) — {}",
                e.kind(input),
                e.offset,
                e.remove,
                e.insert,
                self.reason
            )
        } else {
            format!("{fmt} unchanged — {}", self.reason)
        }
    }
}

pub(crate) fn looks_like(data: &[u8], magic: &[u8]) -> bool {
    if data.starts_with(magic) {
        return true;
    }
    let n = data.iter().zip(magic).take_while(|(a, b)| a == b).count();
    let (d, m) = (&data[n..], &magic[n..]);
    d.starts_with(&m[1..])
        || d.get(1..)
            .is_some_and(|s| s.starts_with(m) || s.starts_with(&m[1..]))
        || (d.len() >= 2
            && m.len() >= 2
            && d[0] == m[1]
            && d[1] == m[0]
            && d[2..].starts_with(&m[2..]))
}
