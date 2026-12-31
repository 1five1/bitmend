use super::{broken::Power, coupled::Spatial, Block, Choice, Repairer};
use crate::jpeg::{
    bit_consensus, byte_repair, byte_restarts, edge_extension::containing_block, motifs,
};

const NS: usize = 6;
type Flip = (usize, u8);

fn color_lead(win: &Choice, rival: &Choice) -> bool {
    (0..2).all(|i| {
        win.residual[i] <= 4.
            && rival.residual[i].is_finite()
            && rival.square[i].is_finite()
            && win.residual[i] + 4. < rival.residual[i]
            && win.square[i] + 16. < rival.square[i]
    })
}

fn common_bias(before: &[Block], after: &[Block]) -> bool {
    if before.len() < 2 * NS || before.len() != after.len() {
        return false;
    }
    let offset = |j: usize| after[j][0] - before[j][0];
    let (y, cb, cr) = (offset(0), offset(4), offset(5));
    let bias = [y, y, y, y, cb, cr];
    y != 0.
        && cb != 0.
        && cr != 0.
        && before
            .iter()
            .zip(after)
            .enumerate()
            .all(|(j, (a, b))| offset(j) == bias[j % NS] && a[1..] == b[1..])
}

fn replay(r: &Repairer, (at, bit): Flip, tries: &mut i64) -> Option<Repairer> {
    if bit >= 8 || !(r.d.start..r.d.eoi?).contains(&at) {
        return None;
    }
    let mut bytes = r.data.as_ref().clone();
    if bytes[at] == 255 || bytes[at] ^ (128 >> bit) == 255 {
        return None;
    }
    bytes[at] ^= 128 >> bit;
    *tries += 1;
    let fixed = Repairer::from_shared(bytes, r.sh.clone(), false);
    (byte_repair::complete(&fixed)
        && fixed.pix.len() == r.pix.len()
        && fixed.d.iv.len() == r.d.iv.len())
    .then_some(fixed)
}

fn prefix_end(r: &Repairer, g: usize) -> Option<usize> {
    let stop = usize::try_from(r.ac_block_stop(g)).ok()?;
    let last = r.d.start + *r.raw_index().get(stop.checked_sub(1)? / 8)?;
    Some(last + 1 + usize::from(*r.data.get(last)? == 255))
}

fn stuffing_clear(r: &Repairer, site: usize, tries: &mut i64) -> Option<()> {
    let runs = motifs::restart_runs(r)?;
    let mut raw = runs.get(site)?.to_vec();
    let offset = r.d.start + runs[..site].iter().map(|run| run.len() + 2).sum::<usize>();
    let limit = prefix_end(r, r.first_conflict()?)?.checked_sub(offset)?;
    let iv = &r.d.iv[site];
    let count = (iv.m1 - iv.m0) as usize;
    if raw.len() > 1024 || limit == 0 || limit > raw.len() {
        return None;
    }
    let mut reader = byte_restarts::Interval::default();
    for p in 0..limit {
        for bit in 0..8 {
            let mask = 128 >> bit;
            if raw[p] != 255 && raw[p] ^ mask != 255 && !(p > 0 && raw[p - 1] == 255) {
                continue;
            }
            if *tries >= r.max_tries {
                return None;
            }
            *tries += 1;
            raw[p] ^= mask;
            let valid = reader.boundary(&raw, &r.sh, count) == Some(raw.len());
            raw[p] ^= mask;
            if valid {
                return None;
            }
        }
    }
    Some(())
}

fn verify(
    r: &Repairer,
    site: usize,
    options: &[Choice],
    winner: Flip,
    tries: &mut i64,
) -> Option<()> {
    if r.ns != NS
        || r.d.n > 96
        || r.d.buf.len() > 8192
        || !(2..=8).contains(&options.len())
        || tries.checked_add(options.len() as i64 + 1)? > r.max_tries
    {
        return None;
    }
    let iv = r.d.iv.get(site)?;
    let (a, z) = (iv.m0 as usize, iv.m1 as usize);
    let g = containing_block(r, winner.0, winner.1)?;
    let m = g / NS;
    let geo = r.geo();
    let (x, y) = (m % geo.mcux, m / geo.mcux);
    if g % NS != NS - 1
        || geo.blk_comp[g] != 2
        || m < a
        || m + 3 >= z
        || (x + 1) * 16 > geo.x
        || (y + 1) * 16 > geo.y
        || r.d.u_of(winner.0) * 8 + i64::from(winner.1) < r.dc_amplitude(g).0 as i64
        || bit_consensus::amplitudes(r, winner.0)? & (128 >> winner.1) != 0
    {
        return None;
    }
    let win = options.iter().find(|v| v.flip == winner)?;
    let rivals = || options.iter().filter(|v| v.flip != winner);
    if rivals().count() + 1 != options.len() || !rivals().all(|v| color_lead(win, v)) {
        return None;
    }
    stuffing_clear(r, site, tries)?;
    if tries.checked_add(options.len() as i64 + 1)? > r.max_tries {
        return None;
    }
    let fixed = replay(r, winner, tries)?;
    let tail = (z - 2) * NS..z * NS;
    if containing_block(&fixed, winner.0, winner.1)? != g
        || bit_consensus::amplitudes(&fixed, winner.0)? & (128 >> winner.1) != 0
        || fixed.d.blk_pos[g + 1] == r.d.blk_pos[g + 1]
        || fixed.d.blk_pos[tail.clone()] != r.d.blk_pos[tail.clone()]
    {
        return None;
    }
    let before = r.d.coef_array();
    let after = fixed.d.coef_array();
    if before[..g] != after[..g]
        || before[g][0] != after[g][0]
        || before[z * NS..] != after[z * NS..]
        || !common_bias(&before[tail.clone()], &after[tail])
    {
        return None;
    }

    let adjacent = [
        x.checked_sub(1).map(|_| g - NS),
        ((x + 2) * 16 <= geo.x).then(|| g + NS),
        y.checked_sub(1).map(|_| g - geo.mcux * NS),
        ((y + 2) * 16 <= geo.y).then(|| g + geo.mcux * NS),
    ];
    if adjacent.iter().flatten().count() < 3
        || !adjacent.iter().flatten().any(|&i| before[i] == after[i])
    {
        return None;
    }
    let near = adjacent.map(|i| i.map(|j| fixed.pix[j]));
    let spatial = Spatial::measure(&fixed.pix[g], &near);
    let intact = adjacent.map(|j| j.filter(|&i| before[i] == after[i]).map(|i| r.pix[i]));
    let anchor = Spatial::measure(&fixed.pix[g], &intact);
    let mut models = [Power::default(), Power::default()];
    for (i, b) in before.chunks_exact(NS).enumerate() {
        if !(a..z).contains(&i) {
            models[i % 2].add(&b[NS - 1]);
        }
    }
    if models.iter().any(|p| p.n < 6) {
        return None;
    }
    let power = models.each_ref().map(|p| p.measure(&after[g], false));
    for opt in rivals() {
        let other = replay(r, opt.flip, tries)?;
        let b = other.d.coef_array();
        if b[..g] != after[..g]
            || b[g + 1..] != after[g + 1..]
            || b[g][0] != after[g][0]
            || !spatial.leads(Spatial::measure(&other.pix[g], &near))
            || !anchor.continues(Spatial::measure(&other.pix[g], &intact))
            || (0..2).any(|i| {
                let (sum, peak) = models[i].measure(&b[g], false);
                let (energy, high) = power[i];
                high > 16. || high >= peak || energy + 4. >= sum
            })
        {
            return None;
        }
    }
    Some(())
}

pub(super) fn corroborated(
    r: &Repairer,
    site: usize,
    options: &[Choice],
    winner: Flip,
    tries: &mut i64,
) -> bool {
    verify(r, site, options, winner, tries).is_some()
}
