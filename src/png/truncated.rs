use super::lost_payload::Window;

const MAX_SURVIVING: usize = 512 << 10;

pub(super) fn shifted(
    window: &Window,
    before: &[u8],
    after: &[u8],
    donor: &mut Option<Vec<u8>>,
    remaining: &mut usize,
) -> Option<()> {
    if before.len() < 3
        || after.len() < 4
        || before.len() + after.len() > MAX_SURVIVING
        || before[0] & 15 != 8
        || before[0] >> 4 > 7
        || before[1] & 32 != 0
        || u16::from_be_bytes([before[0], before[1]]) % 31 != 0
        || !matches!((before[2] >> 1) & 3, 1 | 2)
    {
        return Some(());
    }
    let tail = &after[..after.len() - 4];
    *remaining = remaining.checked_sub(14 * (before.len() + tail.len()))?;
    let mut view = Vec::with_capacity(before.len().max(tail.len()));
    for phase in 1..8 {
        let start = if phase < 3 { 3 } else { 2 };
        for region in [&before[start..], tail] {
            view.clear();
            view.extend(
                region
                    .windows(2)
                    .map(|p| p[0] >> phase | p[1] << (8 - phase)),
            );
            if !window.visit(&view, |fragment| {
                let Some(left) = remaining.checked_sub(fragment.len()) else {
                    return false;
                };
                *remaining = left;
                if let Some(previous) = donor.as_deref() {
                    previous == fragment
                } else {
                    *donor = Some(fragment.to_vec());
                    true
                }
            }) {
                return None;
            }
        }
    }
    Some(())
}
