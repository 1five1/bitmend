use super::repair::*;
use super::scan::*;
use super::search::SearchOut;

const RASTER_REASON: &str = "one bit restores the rounding pattern of a linear grayscale gradient";

fn record(c: &Cand, mode: &str, why: String, tries: i64, round: usize) -> Step {
    Step {
        round,
        rb: Some(c.rb),
        bit: Some(c.bit),
        mode: mode.into(),
        score: c.sc(),
        accepted: true,
        why,
        tries,
        status: c.status.name().into(),
        ..Step::default()
    }
}
fn rollback(log: &mut [Step]) {
    for item in log.iter_mut().filter(|s| s.accepted) {
        item.accepted = false;
        item.rolled_back = true;
    }
}
fn append(log: &mut Vec<Step>, steps: Vec<Step>) {
    for mut step in steps {
        step.round = log.len();
        log.push(step);
    }
}

pub(super) struct Verified {
    pub bytes: Vec<u8>,
    pub flips: Vec<(usize, u8)>,
    pub why: &'static str,
}

impl Repairer {
    fn tiled_accents(&self) -> bool {
        let geo = self.geo();
        let d = &self.d;
        if geo.mcux.min(geo.mcuy) < 3
            || d.ac.is_empty()
            || d.dc
                .chunks_exact(self.ns)
                .take(d.n)
                .any(|dc| dc != &d.dc[..self.ns])
        {
            return false;
        }
        let mut varied = vec![false; d.n];
        let mut max_contrast = 0f32;
        for slot in 0..self.ns {
            let mut base = &self.pix[slot];
            let mut votes = 0;
            for tile in self.pix.chunks_exact(self.ns).take(2 * (d.n / 10) + 1) {
                if votes == 0 {
                    base = &tile[slot];
                }
                if &tile[slot] == base {
                    votes += 1;
                } else {
                    votes -= 1;
                }
            }
            let contrast = base.iter().copied().fold(f32::NEG_INFINITY, f32::max)
                - base.iter().copied().fold(f32::INFINITY, f32::min);
            max_contrast = max_contrast.max(contrast);
            let table = &self.qt[geo.blk_comp[slot]];
            if sample_conflicts(std::slice::from_ref(base), table)[0] {
                return false;
            }
            for (m, tile) in self.pix.chunks_exact(self.ns).enumerate() {
                let b = &tile[slot];
                if b == base {
                    continue;
                }
                varied[m] = true;
                let delta: Block = std::array::from_fn(|i| b[i] - base[i]);
                let max = delta.iter().map(|x| x.abs()).fold(0f32, f32::max);
                let min = delta.iter().map(|x| x.abs()).fold(f32::INFINITY, f32::min);
                if max > contrast / 8.
                    || (max - min >= 1e-3
                        && (0..64).any(|i| {
                            (delta[i] + delta[i ^ 7]).abs() >= 1e-3
                                || (delta[i] + delta[i ^ 56]).abs() >= 1e-3
                        }))
                    || sample_conflicts(std::slice::from_ref(b), table)[0]
                {
                    return false;
                }
            }
        }
        max_contrast >= 64. && varied.into_iter().filter(|&v| v).count() * 10 <= d.n
    }

    fn late_edit(&self, log: &[Step]) -> (Option<Cand>, i64) {
        let (mut pick, mut tries) = self.color_edit();
        if let Some((contrast, replicated)) = &self.compact_inputs {
            if pick.is_none() {
                let (c, n) = self.compact_edit(contrast, *replicated);
                tries += n;
                pick = c;
            }
        }
        if pick.is_none() {
            let (c, n) = self.repeated_patch();
            tries += n;
            pick = c;
        }
        if pick.is_none() && matches!(self.compact_inputs, Some((_, false))) {
            let previous: Vec<_> = log
                .iter()
                .filter(|s| s.accepted)
                .filter_map(|s| s.rb)
                .collect();
            let (c, n) = self.stationary_edit(&previous);
            tries += n;
            pick = c;
            if pick.is_none() {
                let (c, n) = self.line_motif();
                tries += n;
                pick = c;
            }
            if pick.is_none() {
                let (c, n) = self.translated_edit();
                tries += n;
                pick = c;
            }
        }
        (pick, tries)
    }

    pub fn repair(&mut self, max_rounds: usize) -> (Vec<u8>, RepairInfo) {
        let mut plane_tries = 0;
        let direct = super::plane::repair(self, max_rounds, &mut plane_tries)
            .map(|fix| {
                (
                    fix,
                    "a unique bit correction satisfies the full grayscale gradient",
                    false,
                )
            })
            .or_else(|| {
                if max_rounds < 2 || plane_tries + 2 > self.max_tries {
                    return None;
                }
                let pair = super::paired_rows::repair(self)?;
                plane_tries += 2;
                Some((
                    super::plane::Fix {
                        bytes: pair.bytes,
                        flips: pair.flips.to_vec(),
                    },
                    "independent copies and a held-out amplitude agree on two restart repairs",
                    true,
                ))
            });
        if let Some((fix, reason, first_complete)) = direct {
            self.load(fix.bytes);
            let mut rounds: Vec<_> = fix
                .flips
                .iter()
                .enumerate()
                .map(|(i, &(at, bit))| {
                    let last = i + 1 == fix.flips.len();
                    Step {
                        round: i,
                        rb: Some(at),
                        bit: Some(bit),
                        mode: if last { "valid" } else { "partial" }.into(),
                        status: if last || first_complete {
                            "valid"
                        } else {
                            "partial"
                        }
                        .into(),
                        accepted: true,
                        tries: if i == 0 { plane_tries } else { 0 },
                        why: reason.into(),
                        ..Step::default()
                    }
                })
                .collect();
            if max_rounds >= 2 && fix.flips.len() == 1 && plane_tries < self.max_tries {
                let before = plane_tries;
                if let Some(next) = super::raster::repair(self, &mut plane_tries) {
                    if next.offset != fix.flips[0].0 {
                        self.load(next.bytes);
                        rounds.push(Step {
                            round: 1,
                            rb: Some(next.offset),
                            bit: Some(next.bit),
                            mode: "valid".into(),
                            status: "valid".into(),
                            accepted: true,
                            tries: plane_tries - before,
                            why: RASTER_REASON.into(),
                            ..Step::default()
                        });
                    }
                }
            }
            return (
                self.data.as_ref().clone(),
                RepairInfo {
                    rounds,
                    tries: plane_tries,
                    valid: self.d.valid,
                },
            );
        }
        let original = self.data.clone();
        let broken = !self.d.valid;
        let mut review = None;
        let (mut rounds, mut tries) = self.repair_pass(max_rounds, false, &mut review);
        if broken {
            super::edit_vote::guard(self, &original, true, &mut rounds);
        }
        tries += plane_tries;
        if broken && max_rounds >= 2 && self.d.valid && self.max_tries > 0 {
            let mut applied = rounds.iter().filter(|s| s.accepted);
            if let (Some(step), None) = (applied.next(), applied.next()) {
                if let (Some(at), Some(bit)) = (step.rb, step.bit) {
                    if let Some((fix, reason)) = super::ac_repeat::additional(self, at, bit) {
                        self.load(fix.bytes);
                        tries += 1;
                        rounds.push(Step {
                            round: rounds.len(),
                            rb: Some(fix.offset),
                            bit: Some(fix.bit),
                            mode: "valid".into(),
                            status: "valid".into(),
                            accepted: true,
                            tries: 1,
                            why: reason.into(),
                            ..Step::default()
                        });
                    }
                }
            }
        }
        if max_rounds > 0 && self.max_tries > 0 && super::edit_vote::eligible(self) {
            let applied = rounds.iter().filter(|s| s.accepted).count();
            let mut extra = 0;
            let replace = !broken && applied != 0;
            let proposal = if replace {
                super::byte_repair::decode(&original)
                    .ok()
                    .flatten()
                    .and_then(|mut input| {
                        input.max_tries = self.max_tries;
                        super::edit_vote::recover(&mut input, &mut extra, Some(self))
                    })
            } else if applied < max_rounds.min(2) && (broken || self.first_conflict().is_some()) {
                super::edit_vote::recover(self, &mut extra, None)
            } else if !broken && applied == 0 {
                super::edit_vote::recover_hidden(self, &mut extra)
            } else {
                None
            };
            tries += extra;
            if let Some(fix) = proposal {
                if replace {
                    rollback(&mut rounds);
                }
                self.load(fix.bytes);
                rounds.push(Step {
                    round: rounds.len(),
                    rb: Some(fix.offset),
                    bit: Some(fix.bit),
                    accepted: true,
                    mode: "valid".into(),
                    status: "valid".into(),
                    tries: extra,
                    why:
                        "unique correction restores the encoded Huffman tables and sample evidence"
                            .into(),
                    ..Step::default()
                });
            }
        }
        if !broken {
            super::edit_vote::guard(self, &original, false, &mut rounds);
        }
        let applied: Vec<_> = rounds
            .iter()
            .enumerate()
            .filter(|(_, s)| s.accepted)
            .filter_map(|(i, s)| Some((i, s.rb?, s.bit?)))
            .collect();
        if broken && (1..=2).contains(&applied.len()) && self.max_tries > 0 {
            let edits: Vec<_> = applied.iter().map(|&(_, p, b)| (p, b)).collect();
            let mut extra = 0;
            let choice = match edits.as_slice() {
                &[first, second] => super::color::interval_choice::alternative(
                    &original,
                    self,
                    [first, second],
                    &mut extra,
                )
                .or_else(|| {
                    super::restart_review::alternative(&original, self, [first, second], &mut extra)
                }),
                _ => None,
            }
            .or_else(|| {
                super::restart_confidence::alternative(&original, self, &edits, &mut extra)
            });
            tries += extra;
            if let Some(fix) = choice {
                let dropped = applied.iter().find(|&&(idx, _, _)| {
                    let mut replay = original.as_ref().clone();
                    for &(j, at, bit) in &applied {
                        if j != idx {
                            replay[at] ^= 128 >> bit;
                        }
                    }
                    replay[fix.offset] ^= 128 >> fix.bit;
                    replay == fix.bytes
                });
                if let Some(&(index, _, _)) = dropped {
                    rounds[index].accepted = false;
                    rounds[index].rolled_back = true;
                    self.load(fix.bytes);
                    rounds.push(Step{
                        round:rounds.len(),rb:Some(fix.offset),bit:Some(fix.bit),accepted:true,
                        mode:"valid".into(),status:"valid".into(),
                        why:"restart alternatives checked against intact intervals and physical sample bounds".into(),
                        tries:extra,..Step::default()
                    });
                }
            }
        }
        if applied.len() >= 2 && self.d.valid && self.max_tries > 0 {
            let mut extra = 0;
            if let Some((index, bytes)) =
                super::edit_review::redundant(self, &original, &rounds, &mut extra)
            {
                rounds[index].rolled_back = true;
                rounds[index].accepted = false;
                rounds[index].why =
                    "reversed an amplitude change contradicted by intact rows and columns".into();
                self.load(bytes);
            }
            tries += extra;
        }
        let mut disputed = false;
        while self.d.valid && self.max_tries > 0 {
            let mut accepted = rounds.iter().filter(|s| s.accepted);
            let prior = match (accepted.next(), accepted.next()) {
                (None, None) if !broken && max_rounds >= 1 => None,
                (Some(step), None) if max_rounds >= 2 => {
                    let Some(previous) = step.rb.zip(step.bit) else {
                        break;
                    };
                    Some(previous)
                }
                _ => break,
            };
            let mut extra = 0;
            let proposal = self.refine(&original, broken, prior, max_rounds >= 2, None, &mut extra);
            tries += extra;
            let proposal = match proposal {
                Ok(Some(fix)) => fix,
                Ok(None) => break,
                Err(()) => {
                    disputed = true;
                    break;
                }
            };
            self.load(proposal.bytes);
            for (i, (at, bit)) in proposal.flips.into_iter().enumerate() {
                rounds.push(Step {
                    round: rounds.len(),
                    rb: Some(at),
                    bit: Some(bit),
                    mode: "valid".into(),
                    status: "valid".into(),
                    accepted: true,
                    tries: if i == 0 { extra } else { 0 },
                    why: proposal.why.into(),
                    ..Step::default()
                });
            }
        }
        if !disputed && self.d.valid && max_rounds >= 2 && self.max_tries > 0 {
            let edits: Vec<_> = rounds
                .iter()
                .filter(|s| s.accepted)
                .filter_map(|s| s.rb.zip(s.bit))
                .collect();
            if !edits.is_empty() {
                let mut extra = 0;
                let prior = match edits.as_slice() {
                    &[one] if broken => Some(one),
                    _ => None,
                };
                let repeat = prior.and_then(|p| {
                    super::broken_review::alternative(self, &original, p, &mut extra)
                });
                let screen = prior.and_then(|p| {
                    super::color::screen::alternative(self, &original, p, &mut extra)
                });
                let (drift, noisy, subsampled) = if broken {
                    (
                        super::trajectory::alternative(self, &original, &mut extra),
                        super::noisy_restart::alternative(self, &original, &edits, &mut extra),
                        None,
                    )
                } else {
                    (
                        None,
                        None,
                        super::color::resampled::revisit(self, &original, &edits, &mut extra),
                    )
                };
                let mixed = if broken {
                    super::channel_outlier::saturation::mixed::revisit(
                        self, &original, &edits, &mut extra,
                    )
                } else {
                    None
                };
                let ruled = match super::ruled::revisit(self, &original, &edits, &mut extra) {
                    Ok(candidate) => candidate,
                    Err(()) => {
                        disputed = true;
                        None
                    }
                };
                let alternate =
                    super::color::resampled::broken::revisit(self, &original, &edits, &mut extra);
                let contour = super::color::contour::revisit(self, &original, &edits, &mut extra);
                let mut alternatives = [
                    repeat, screen, drift, noisy, mixed, subsampled, ruled, alternate, contour,
                ]
                .into_iter()
                .flatten();
                if let Some(fix) = alternatives.next().filter(|_| !disputed) {
                    if alternatives.any(|other| other.bytes != fix.bytes) {
                        disputed = true;
                    } else if !self.replace_edits(&original, fix, extra, &mut rounds) {
                        disputed = true;
                    }
                }
                if !disputed && broken && self.ns == 3 {
                    let mut kept = rounds
                        .iter()
                        .filter(|t| t.accepted)
                        .filter_map(|t| t.rb.zip(t.bit));
                    if let (Some(first), None) = (kept.next(), kept.next()) {
                        let before = extra;
                        if let Some(fix) = super::channel_outlier::saturation::displaced::revisit(
                            self, &original, first, &mut extra,
                        ) {
                            let agrees = prior == Some(first)
                                || match self.refine(
                                    &original,
                                    true,
                                    Some(first),
                                    true,
                                    None,
                                    &mut extra,
                                ) {
                                    Ok(Some(other)) => other.bytes == fix.bytes,
                                    Ok(None) => true,
                                    Err(()) => false,
                                };
                            if agrees {
                                self.load(fix.bytes);
                                rounds.push(Step {
                                    round: rounds.len(),
                                    rb: Some(fix.offset),
                                    bit: Some(fix.bit),
                                    mode: "valid".into(),
                                    status: "valid".into(),
                                    accepted: true,
                                    tries: extra - before,
                                    why: super::channel_outlier::saturation::displaced::REASON
                                        .into(),
                                    ..Step::default()
                                });
                            }
                        }
                    }
                }
                tries += extra;
            }
        }
        if let Some(check) = review.filter(|check| check.unresolved(self, &rounds)) {
            rollback(&mut rounds);
            self.load(original.as_ref().clone());
            rounds.push(Step {
                round: rounds.len(),
                action: Some("unresolved physical conflict after interval repair".into()),
                ..Default::default()
            });
            if !broken
                && !disputed
                && max_rounds >= 2
                && self.max_tries > 0
                && super::ruled::retryable(self)
            {
                let mut extra = 0;
                if let Some(border) = super::ruled::border_pair(self, &mut extra) {
                    if let Ok(Some(fix)) =
                        self.refine(&original, false, None, true, Some(border), &mut extra)
                    {
                        let candidate =
                            Repairer::from_shared(fix.bytes.clone(), self.sh.clone(), false);
                        if fix.flips.len() == 2
                            && check.consistent(&candidate)
                            && candidate.first_conflict().is_none()
                            && super::byte_evidence::score(&candidate).is_some()
                        {
                            self.replace_edits(&original, fix, extra, &mut rounds);
                        }
                    }
                }
                tries += extra;
            }
        }
        let info = RepairInfo {
            rounds,
            tries,
            valid: self.d.valid,
        };
        (self.data.as_ref().clone(), info)
    }

    fn replace_edits(
        &mut self,
        original: &[u8],
        fix: Verified,
        extra: i64,
        rounds: &mut Vec<Step>,
    ) -> bool {
        if !(1..=2).contains(&fix.flips.len()) || original.len() != self.data.len() {
            return false;
        }
        let mut replay = original.to_vec();
        let mut first_valid = true;
        for (i, &(at, bit)) in fix.flips.iter().enumerate() {
            if bit > 7 || at < self.d.start || at >= self.d.eoi.unwrap_or(0) || at >= original.len()
            {
                return false;
            }
            replay[at] ^= 128 >> bit;
            if i == 0 && fix.flips.len() == 2 {
                first_valid = Repairer::from_shared(replay.clone(), self.sh.clone(), false)
                    .d
                    .valid;
            }
        }
        if replay != fix.bytes || replay == original {
            return false;
        }
        rollback(rounds);
        self.load(fix.bytes);
        for (i, (at, bit)) in fix.flips.into_iter().enumerate() {
            let state = if i == 0 && !first_valid {
                "partial"
            } else {
                "valid"
            };
            rounds.push(Step {
                round: rounds.len(),
                rb: Some(at),
                bit: Some(bit),
                mode: state.into(),
                status: state.into(),
                accepted: true,
                tries: if i == 0 { extra } else { 0 },
                why: fix.why.into(),
                ..Step::default()
            });
        }
        true
    }

    fn refine(
        &mut self,
        original: &[u8],
        broken: bool,
        prior: Option<(usize, u8)>,
        can_pair: bool,
        border: Option<Verified>,
        trials: &mut i64,
    ) -> Result<Option<Verified>, ()> {
        let mut pair = None;
        let mut edge =
            super::edge_extension::assess(self, prior.map(|p| p.0), trials, &mut pair, can_pair);
        if let (false, Some((at, bit))) = (broken, prior) {
            edge = edge
                .filter(|p| super::edge_extension::independent(self, original, at, bit, p.offset));
        }
        let mut choice =
            super::curvature::assess(self, original, prior, can_pair && prior.is_none(), trials);
        let mut local_shape = None;
        let mut period = None;
        let mut matrix = None;
        let mut repeated = None;
        let mut raster = None;
        let mut outlier = None;
        let mut harmonic = None;
        let mut contour = super::color::contour::repair(self, prior, trials);
        if prior.is_none() || broken {
            local_shape = super::local_shape::repair(self, trials);
            period = super::graphic_period::repair(self, trials);
            matrix = super::edit_review::repair(self, prior, trials);
            repeated = super::repeated_detail::repair(self, prior, trials);
            raster = super::raster::repair(self, trials);
            outlier = super::channel_outlier::repair(self, prior, trials);
            harmonic = super::harmonic::repair(self, prior, trials);
            let two = can_pair && prior.is_none();
            let grain = if prior.is_none() {
                super::grain::assess(self, two, trials)
            } else {
                None
            };
            let mut resampled = super::color::resampled::assess(self, prior, two, trials);
            if let (Some(a), Some(b)) = (&resampled, &contour) {
                if a.bytes != b.bytes && two {
                    resampled = Some(super::color::contour::combine(self, a, b, trials).ok_or(())?);
                    contour = None;
                }
            }
            for candidate in [
                grain,
                if two {
                    super::diagonal::pair(self, trials)
                } else {
                    None
                },
                if two {
                    super::ruled::strokes::pair(self, trials)
                } else {
                    None
                },
                if two && !broken {
                    super::curvature::bicubic::pair(self, trials)
                } else {
                    None
                },
                if two && !broken {
                    super::color::resampled::coupled::pair(self, trials)
                } else {
                    None
                },
                if two && !broken {
                    super::color::resampled::predictor_pair::pair(self, trials)
                } else {
                    None
                },
                if two && !broken {
                    super::color::resampled::latent::predictor::pair(self, trials)
                } else {
                    None
                },
                super::peer_detail::assess(self, prior, trials, two),
                super::color::screen::assess(self, prior, two, trials),
                resampled,
                match border {
                    Some(fix) => Some(fix),
                    None => super::ruled::assess(self, prior, two, trials)?,
                },
                super::channel_outlier::interval::assess(self, prior, two, trials),
                super::surface::chroma::assess(self, trials, two),
                super::color::linked_ac::assess(self, trials, two),
                super::color::affine::assess(self, prior.map(|p| p.0), two, trials),
            ]
            .into_iter()
            .flatten()
            {
                if candidate.flips.len() == 2 && (!can_pair || prior.is_some()) {
                    continue;
                }
                if prior.is_some_and(|p| candidate.flips.iter().any(|q| p.0 == q.0))
                    || choice
                        .as_ref()
                        .is_some_and(|old| old.bytes != candidate.bytes)
                {
                    return Err(());
                }
                choice = Some(candidate);
            }
        }
        let mut proposals = vec![
            (raster, RASTER_REASON),
            (
                super::color::continuity::repair(self, prior, broken, trials)?,
                "independent chroma estimates agree on the detail at a block boundary",
            ),
            (
                contour,
                "independent color levels and edge profiles restore a disrupted contour",
            ),
            (
                outlier,
                "independent color estimates predict the remaining detail",
            ),
            (
                harmonic,
                "periodic shading and channel relationships identify an isolated discrepancy",
            ),
            (
                matrix,
                "independent row and column fits predict the AC magnitude",
            ),
            (
                repeated,
                "matching tiles and independent crosswise detail agree on an AC amplitude",
            ),
            (
                local_shape,
                "two independent boundary projections identify an AC amplitude",
            ),
            (
                period,
                "periodic foreground geometry and repeated AC amplitudes agree",
            ),
            (
                edge,
                "edge coefficients and independent evidence support a single correction",
            ),
            (
                super::surface::repair(self, prior.map(|p| p.0), trials).filter(|fix| {
                    broken
                        || prior.is_none_or(|p| super::surface::independent(self, original, p, fix))
                }),
                "one bit restores coherent curved shading across the image",
            ),
        ];
        if let Some((at, bit)) = prior {
            proposals.push((
                super::quiet_channel::second(self, original, (at, bit), trials),
                "one quiet color channel lets the others predict the missing detail",
            ));
            proposals.push((
                super::diagonal::second(self, original, (at, bit), trials),
                "independent diagonal profiles predict a second chroma detail",
            ));
            proposals.push((
                super::smooth_patch::second(self, at, bit, trials),
                "local slopes and visible seams support a second correction across a restart",
            ));
            proposals.push((
                super::second_sign::second(self, at, bit),
                "two separate translated details agree on an AC sign",
            ));
            if broken {
                proposals.push((
                    super::grain::texture::second(self, original, (at,bit), trials),
                    "intact restart spectra and neighboring slopes agree on an isolated code correction",
                ));
            }
            if !broken {
                proposals.push((
                    super::channel_outlier::saturation::field::second(self, original, (at, bit), trials),
                    "two field estimates and the remaining color channels confirm a separate amplitude",
                ));
                proposals.push((
                    super::curvature::conditional::second(self, original, (at, bit), trials),
                    "two grayscale surface fits agree on an isolated amplitude after the code repair",
                ));
                proposals.push((
                    super::color::resampled::latent::second(self, original, (at, bit), trials),
                    "two texture estimates confirm a displaced brightness code in a separate restart",
                ));
                proposals.push((
                    super::color::resampled::covariance::second(self, original, (at, bit), trials),
                    "independent color fits and resampling uncertainty isolate the remaining sign",
                ));
                proposals.push((
                    super::color::screen::second(self, original, (at, bit), trials),
                    "the same repeated color profile predicts the earlier AC correction",
                ));
                proposals.push((
                    super::harmonic::second(self, original, (at, bit), trials),
                    "both scans independently predict the same change to periodic shading",
                ));
                proposals.push((
                    super::peer_detail::second(self, original, (at, bit), trials),
                    "both scans predict the same repeated strip at multiple brightness levels",
                ));
                proposals.push((
                    super::repeated_detail::second(self, original, (at, bit), trials),
                    "both the received and corrected scan predict the same repeated detail",
                ));
                proposals.push((
                    super::color::small_shift::second(self, original, at, bit),
                    "independent color and seam estimates agree on a small DC shift",
                ));
            }
        } else {
            proposals.extend([
                (
                    super::periodic_bit::repair(self),
                    "one bit restores a repeated tile and resolves independent damage evidence",
                ),
                (
                    super::color::linked_dc::repair(self, trials),
                    "two independent color estimates identify a predictor shift",
                ),
                (
                    super::color::drift::repair(self, None),
                    "one DC bit restores both channel relationships and spatial continuity",
                ),
                (
                    super::ac_dictionary::repair(self),
                    "one AC bit restores detail supported by matching blocks",
                ),
                (
                    super::dc_panel::repair(self, trials),
                    "repeated colors and independent spatial profiles agree on a predictor shift",
                ),
                (
                    super::axis_profile::repair(self),
                    "one DC bit restores a repeated spatial profile",
                ),
                (
                    super::color::contradiction::repair(self, trials),
                    "one AC bit resolves a physical color contradiction and improves visible edges",
                ),
            ]);
        }
        if !broken {
            proposals.push((
                super::channel_outlier::isolated::repair(self, prior, trials),
                "independent quantization estimates and edge slopes agree on an isolated amplitude",
            ));
        }
        if prior.is_none() && !broken {
            proposals.extend([
                (
                    super::ruled::line_level::repair(self, trials),
                    "intact line phases predict one quantized amplitude across the disputed row",
                ),
                (
                    super::color::contour::interior::repair(self,trials),
                    "two independent color estimates and the surrounding texture identify a code error",
                ),
                (
                    super::color::contour::visible::repair(self,trials),
                    "the visible color boundary and the replicated edge agree on an AC code",
                ),
                (
                    super::color::resampled::across::repair(self, trials),
                    "both axes and four neighboring blocks support a chroma sign change",
                ),
                (
                    super::color::resampled::contrast::repair(self, trials),
                    "restart contrasts and the local luma transition identify a predictor shift",
                ),
                (
                    super::color::overprint::repair(self, trials),
                    "both axes of a repeating pattern identify an amplitude under an isolated overprint",
                ),
            ]);
            let color = super::channel_outlier::saturation::repair(self, trials);
            let sign = color.as_ref().is_some_and(|c| {
                super::bit_consensus::amplitudes(self, c.offset)
                    .is_some_and(|m| m & (128 >> c.bit) != 0)
            });
            let block = color.as_ref().and_then(|c| {
                super::edge_extension::containing_block(self, c.offset, c.bit).map(|g| (c, g))
            });
            let dc = block.is_some_and(|(c, g)| {
                self.d.u_of(c.offset) * 8 + i64::from(c.bit) < self.dc_amplitude(g).0 as i64
            });
            let full = block.is_some_and(|(_, g)| {
                let geo = self.geo();
                geo.blk_bx[g] < geo.x / 8 && geo.blk_by[g] < geo.y / 8
            });
            let reason = if dc {
                "brightness and color return to the same trend through the next restart"
            } else if sign && full {
                "color estimates and neighboring blocks distinguish two competing signs"
            } else if sign {
                "two color estimates and opposing edge slopes identify a luma sign change"
            } else {
                "independent color fits and saturation bounds identify an isolated code error"
            };
            proposals.push((color, reason));
            proposals.push((
                super::channel_outlier::saturation::displaced::single(self, trials),
                super::channel_outlier::saturation::displaced::REASON,
            ));
        }
        for (candidate, why) in proposals {
            if let Some(c) = candidate {
                if prior.is_some_and(|p| p.0 == c.offset)
                    || choice.as_ref().is_some_and(|old| old.bytes != c.bytes)
                {
                    return Err(());
                }
                choice = Some(Verified {
                    bytes: c.bytes,
                    flips: vec![(c.offset, c.bit)],
                    why,
                });
            }
        }
        if prior.is_none() && can_pair {
            for (candidate, why) in [
                (
                    pair,
                    "two edge contradictions have a unique joint correction",
                ),
                (
                    super::smooth_patch::pair(self, trials),
                    "local slopes and visible seams identify two independent restart errors",
                ),
                (
                    super::paired_dc::repair(self),
                    "two independent restart intervals support separate predictor corrections",
                ),
            ] {
                if let Some(c) = candidate {
                    if choice.as_ref().is_some_and(|old| old.bytes != c.bytes) {
                        return Err(());
                    }
                    choice = Some(Verified {
                        bytes: c.bytes,
                        flips: c.flips.to_vec(),
                        why,
                    });
                }
            }
        }
        if choice.is_none() && !broken && prior.is_none() {
            choice = super::channel_outlier::saturation::displaced::amplitude::repair(self, trials);
        }
        if choice.is_none() && !broken && prior.is_none() && self.ns == 6 {
            choice = super::color::resampled::latent::predictor::light::single(self, trials);
        }
        let Some(result) = choice else {
            return Ok(None);
        };
        if *trials >= self.max_tries {
            return Ok(None);
        }
        let mut replay = self.data.as_ref().clone();
        for &(offset, bit) in &result.flips {
            if bit > 7 || offset < self.d.start || offset >= self.d.eoi.ok_or(())? {
                return Err(());
            }
            replay[offset] ^= 128 >> bit;
        }
        if replay == *self.data || replay != result.bytes {
            return Err(());
        }
        *trials += 1;
        Ok(Some(result))
    }

    fn repair_pass(
        &mut self,
        mut max_rounds: usize,
        after_retry: bool,
        review: &mut Option<super::changed_interval::Review>,
    ) -> (Vec<Step>, i64) {
        let original = self.data.clone();
        let invalid_input = !self.d.valid;
        let mut blocked = None;
        let mut log = Vec::new();
        let mut total = 0;
        if max_rounds > 0 && self.d.valid && self.tiled_accents() {
            max_rounds = 0;
        }
        if max_rounds > 0 && !self.d.valid {
            match self.unexpected_markers() {
                None => max_rounds = 0,
                Some(offsets) if !offsets.is_empty() => {
                    log = self.marker_edit(&offsets);
                    total = 8 * offsets.len() as i64;
                }
                _ => {}
            }
        }
        if log.is_empty() && max_rounds >= 2 {
            let (steps, tries) = self.paired_steps();
            log = steps;
            total += tries;
        }
        for rnd in log.len()..max_rounds {
            let valid = self.d.valid;
            if valid
                && self.d.ac.is_empty()
                && self.geo().blk_comp.iter().enumerate().all(|(g, &si)| {
                    let q = self.qdc[si];
                    (self.d.dc[g] as f32 * q + 0.5).abs() <= 127.5 + q / 2.
                })
            {
                break;
            }
            let (hints, bounds) = self.damage_hints();
            self.log(|| {
                format!("round {rnd}: strict-valid={valid} bounds={bounds:?} hints={hints:?}")
            });
            let SearchOut {
                mut best,
                mut mode,
                tries: mut n,
                results: mut res,
            } = if hints.is_empty() {
                SearchOut {
                    best: None,
                    mode: "none",
                    tries: 0,
                    results: vec![],
                }
            } else {
                self.search(&hints, bounds)
            };
            let (mut ok, mut why) = best
                .as_ref()
                .map(|b| self.accept(b, mode, &res))
                .unwrap_or_default();
            let staircase = best
                .as_ref()
                .filter(|_| ok && valid && !invalid_input && log.is_empty() && mode == "valid")
                .map(|c| c.id);
            if ok && valid && mode == "valid" {
                let (c, t) = self.recenter_offset(best.as_ref().unwrap(), bounds, &res);
                n += t;
                if c.is_some() {
                    best = c;
                    why = "recentered predictor step restores interrupted texture".into();
                }
                let old = self.pending_blocks.replace(2);
                let current = best.as_ref().unwrap();
                let (chosen, t) = self.chroma_tie(current);
                n += t;
                self.pending_blocks.set(old);
                if chosen.id != current.id {
                    why = chosen.why.clone();
                    best = Some(chosen);
                }
            }
            if ok && !valid && mode == "valid" {
                if let Some(c) = self.repeated_origin(best.as_ref().unwrap(), &res) {
                    if self.accept(&c, mode, &res).0 {
                        best = Some(c);
                        why = "restores a repeated block at the start of a coding slip".into();
                    }
                }
                let b = best.as_ref().unwrap();
                if b.shift != 0 && b.any_delta() {
                    let compare = res.first().is_some_and(|r| {
                        r.hint.kind == HintKind::Shift && r.pool.iter().any(|c| c.id == b.id)
                    });
                    let (mut c, extra, mut records) =
                        self.alignment_retry(Some(b), self.max_tries, false, compare);
                    n += extra;
                    if c.is_none() && hints.iter().all(|h| h.kind == HintKind::Dc) {
                        let (alt, k, r) = self.boundary_recheck(b);
                        n += k;
                        c = alt;
                        records = r;
                    }
                    if c.is_some() {
                        best = c;
                        res = records;
                        why = "restores count at the displaced row".into();
                    }
                    let b = best.as_ref().unwrap();
                    if self.suffix_color_conflict(b) {
                        if rnd == 0 && max_rounds >= 2 {
                            if b.shift > 1 {
                                let (mut pair, extra) = self.paired_steps_retry(true);
                                n += extra;
                                if !pair.is_empty() {
                                    total += n;
                                    pair[0].tries += n - extra;
                                    log = pair;
                                    break;
                                }
                            }
                            blocked = Some((b.rb, b.bit, b.g0()));
                        }
                        ok = false;
                        why = "predictor shift creates incompatible suffix colors".into();
                    }
                }
            }
            macro_rules! try_edit {
                ($guard:expr,$search:expr,$reason:expr) => {{
                    if !ok && valid && $guard {
                        let (candidate, count) = $search;
                        n += count;
                        if let Some(c) = candidate {
                            why = if $reason.is_empty() {
                                c.why.clone()
                            } else {
                                $reason.into()
                            };
                            best = Some(c);
                            ok = true;
                            mode = "valid";
                        }
                    }
                }};
            }
            try_edit!(
                mode != "ambiguous",
                (self.offset_from_range(&res), 0),
                "restores out-of-range block means"
            );
            try_edit!(
                mode != "ambiguous",
                self.short_offset(),
                "opposing signed steps at both restart edges"
            );
            try_edit!(
                hints.is_empty(),
                self.faint_shift(),
                "single DC quantum with local coding slip"
            );
            try_edit!(
                !invalid_input && mode != "ambiguous",
                self.flat_pair_shift(),
                "restores recurring levels across a flat predictor boundary"
            );
            try_edit!(true, self.isolated_block(invalid_input), "");
            try_edit!(
                mode != "ambiguous",
                (self.corroborated_offset(&res), 0),
                "two consistent DC estimates and weighted edge agreement"
            );
            try_edit!(
                mode != "ambiguous",
                self.quantized_slip(),
                "a quantized predictor jump and local coding slip"
            );
            try_edit!(
                mode == "ambiguous",
                (self.two_block_offset(&res), 0),
                "a predictor slip with texture evidence in both blocks"
            );
            try_edit!(
                mode != "ambiguous" && self.d.hdr().ri != 0,
                self.restart_slip(),
                "coherent restart shift and local texture improvement"
            );
            try_edit!(
                mode != "ambiguous",
                self.flat_level_shift(),
                "one DC quantum restores constant-block levels"
            );
            try_edit!(
                hints.is_empty(),
                self.resize_dc(),
                "impossible means and resampled boundary agreement"
            );
            try_edit!(
                mode != "ambiguous",
                (self.last_row_slip(&res), 0),
                "restores near-limit levels in the final row"
            );
            try_edit!(
                true,
                {
                    let limit = self.pending_blocks.replace(1);
                    let result = self.late_edit(&log);
                    self.pending_blocks.set(limit);
                    result
                },
                ""
            );
            if ok
                && after_retry
                && best.as_ref().is_some_and(|b| {
                    b.any_delta() && b.g_sync == Some(b.g0() + 1) && !self.restores_means(b)
                })
            {
                ok = false;
                why = "no independent evidence for a second shift".into();
            }
            try_edit!(
                invalid_input && !after_retry && log.len() == 1 && log[0].mode == "valid",
                self.repeated_dc_shift(),
                "restores repeated levels and possible sample values"
            );
            try_edit!(
                true,
                self.mixed_predictor_slip(),
                "restores a quantized predictor and the interrupted texture"
            );
            try_edit!(
                !invalid_input && log.is_empty(),
                self.repeated_levels(),
                "restores repeated color levels at a supported predictor boundary"
            );
            try_edit!(
                !invalid_input && mode != "ambiguous",
                self.plateau_shift(),
                "both incident edges identify the predictor onset"
            );
            if valid {
                let (candidate, extra) = self.mixed_range_repair(best.as_ref().filter(|_| ok));
                n += extra;
                if let Some(c) = candidate {
                    why = c.why.clone();
                    best = Some(c);
                    ok = true;
                    mode = "valid";
                }
            }
            total += n;
            let Some(best) = best else {
                log.push(Step {
                    round: rnd,
                    action: Some("no candidate".into()),
                    tries: n,
                    ..Default::default()
                });
                break;
            };
            if ok
                && valid
                && !invalid_input
                && !after_retry
                && log.is_empty()
                && super::texture_guard::veto(self, &best)
            {
                ok = false;
                why =
                    "isolated AC evidence conflicts with texture or correlated color detail".into();
            }
            if ok && valid && !invalid_input && !after_retry && log.is_empty() {
                *review = super::changed_interval::Review::new(self, &best);
                if review.as_ref().is_some_and(|check| check.veto(self)) {
                    ok = false;
                    why = "the corrected samples are physically inconsistent".into();
                }
            }
            if ok && valid && !invalid_input && !after_retry && log.is_empty() {
                let mut extra = 0;
                if super::competing_slip::veto(self, &best, &mut extra) {
                    ok = false;
                    why = "a coding slip explains more of the visible damage".into();
                }
                n += extra;
                total += extra;
            }
            if ok && valid && self.occurs_naturally(&best) {
                ok = false;
                why = "healthy parts of the picture look the same".into();
            }
            if ok && staircase == Some(best.id) && self.weak_chroma_step(&best, &res) {
                ok = false;
                why = "a small chroma step leaves most of the boundary unexplained".into();
            }
            self.log(|| {
                format!(
                    "  best: byte {} bit {} {} score {:.0} -> {} ({why})",
                    best.rb,
                    best.bit,
                    best.status.name(),
                    best.sc(),
                    if ok { "apply" } else { "stop" }
                )
            });
            let mut step = record(&best, mode, why, n, rnd);
            step.accepted = ok;
            log.push(step);
            if !ok {
                break;
            }
            let mut data = self.data.as_ref().clone();
            data[best.rb] ^= 128 >> best.bit;
            self.load(data);
            if rnd == 0
                && max_rounds >= 2
                && invalid_input
                && self.d.valid
                && self.d.iv.len() == 1
                && (best.shift != 0 || best.kind == Some(KindTag::End))
            {
                let (alternative, extra) =
                    self.competing_pair(&original, &best, &res, self.max_tries.min(16384));
                total += extra;
                log.last_mut().unwrap().tries += extra;
                if let Some((first, second, corrected)) = alternative {
                    self.load(corrected);
                    log = [first, second]
                        .iter()
                        .enumerate()
                        .map(|(i, c)| {
                            record(
                                c,
                                if c.status == Status::Valid {
                                    "valid"
                                } else {
                                    "partial"
                                },
                                "restores a valid scan without sample conflicts".into(),
                                if i == 0 { n } else { extra },
                                i,
                            )
                        })
                        .collect();
                    break;
                }
            }
        }
        if !self.d.valid && self.data != original {
            if self.partial.is_none() {
                self.partial = Some(self.data.as_ref().clone());
            }
            rollback(&mut log);
            self.load(original.as_ref().clone());
        }
        if invalid_input && self.d.valid {
            total += self.retry_after_offset(&mut log);
        }
        if max_rounds > 0 && invalid_input && !self.d.valid {
            let (fixes, n) = self.retry_failed_scan(max_rounds);
            let follow = fixes.len() == 1 && self.d.valid && max_rounds > 1;
            total += n;
            append(&mut log, fixes);
            if follow {
                let (steps, n) = self.repair_pass(1, true, &mut None);
                total += n;
                append(&mut log, steps);
            }
        }
        if invalid_input
            && self.d.valid
            && self.d.iv.len() == 1
            && max_rounds >= 2
            && log.iter().filter(|s| s.accepted).count() >= 2
            && self.first_conflict().is_some()
        {
            if let Ok(mut trial) = Self::new(original.as_ref().clone(), false) {
                trial.max_tries = self.max_tries;
                let (mut pair, used) = trial.finish_broken(2, true, false);
                total += used;
                if pair.is_empty() {
                    let (retry, extra) = trial.finish_broken(2, false, true);
                    pair = retry;
                    total += extra;
                }
                if !pair.is_empty() {
                    self.load(trial.data.as_ref().clone());
                    rollback(&mut log);
                    append(&mut log, pair);
                }
            }
        }
        if max_rounds > 0 && invalid_input && !self.d.valid {
            let (fixes, n) = self.finish_broken(max_rounds, false, false);
            total += n;
            append(&mut log, fixes);
        }
        if let Some(b) = blocked.filter(|_| !self.d.valid && self.data == original) {
            let (fixes, n) = self.predictor_before_shift(b);
            total += n;
            append(&mut log, fixes);
        }
        if max_rounds >= 2 && invalid_input && !self.d.valid && self.data == original {
            let (fixes, n) = self.provisional_pair(&log);
            total += n;
            append(&mut log, fixes);
        }
        if self.d.valid
            && !after_retry
            && log.iter().filter(|s| s.accepted).count() < max_rounds.min(2)
        {
            let (pick, n) = self.integer_offset();
            total += n;
            if let Some(c) = pick.filter(|p| {
                !log.iter()
                    .any(|s| s.accepted && s.rb == Some(p.rb) && s.bit == Some(p.bit))
            }) {
                let previous = self.data.clone();
                let mut data = previous.as_ref().clone();
                data[c.rb] ^= 128 >> c.bit;
                self.load(data);
                if self.d.valid && self.first_conflict().is_none() {
                    log.push(record(
                        &c,
                        "valid",
                        "restores recurring integer levels and a predictor boundary".into(),
                        n,
                        log.len(),
                    ));
                } else {
                    self.load(previous.as_ref().clone());
                }
            }
        }
        (log, total)
    }
}
