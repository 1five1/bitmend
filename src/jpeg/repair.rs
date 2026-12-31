use super::scan::*;
use crate::numpy::*;
use std::cell::{Cell, RefCell};
use std::rc::Rc;

pub(crate) fn asinh64(x: f64) -> f64 {
    extern "C" {
        fn asinh(x: f64) -> f64;
    }
    unsafe { asinh(x) }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    Unset,
    Valid,
    Invalid,
    Pending,
}

impl Status {
    pub fn name(self) -> &'static str {
        match self {
            Status::Unset => "none",
            Status::Valid => "valid",
            Status::Invalid => "invalid",
            Status::Pending => "pending",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KindTag {
    End,
    Err,
    Sync,
    Limit,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HintKind {
    StructMid,
    StructEnd,
    Dc,
    Marker,
    Shift,
    FurtherBack,
}

impl HintKind {
    pub fn name(self) -> &'static str {
        match self {
            HintKind::StructMid => "struct-mid",
            HintKind::StructEnd => "struct-end",
            HintKind::Dc => "dc",
            HintKind::Marker => "marker",
            HintKind::Shift => "shift",
            HintKind::FurtherBack => "further-back",
        }
    }
}

#[derive(Clone, Debug)]
pub struct Hint {
    pub m: i64,
    pub back: i64,
    pub fwd: i64,
    pub kind: HintKind,
    pub z: f64,
    pub energy: f64,
    pub cons: f64,
    pub comp: usize,
    pub level: f64,
    pub pending: i64,
    pub small_shift: bool,
    pub physical: bool,
}

#[derive(Clone, Debug)]
pub struct Cand {
    pub id: u64,
    pub rb: usize,
    pub bit: u8,
    pub status: Status,
    pub err_mcu: Option<i64>,
    pub g0: Option<i64>,
    pub g_sync: Option<i64>,
    pub shift: i64,
    pub delta: Option<Vec<i64>>,
    pub rec: Rec,
    pub score: Option<f64>,
    pub rank: Option<f64>,
    pub why: String,
    pub kind: Option<KindTag>,
    pub win: Option<usize>,
    pub packed: Vec<u8>,
}

impl Cand {
    pub(crate) fn open(&mut self) {
        if !self.packed.is_empty() {
            self.rec = Rec::unpack(&self.packed);
            self.packed = Vec::new();
        }
    }
    pub(crate) fn small_shift(&self) -> bool {
        self.shift != 0 && self.delta.as_ref().is_some_and(|ds| ds.iter().all(|d| d.abs() <= 1))
    }
    #[inline]
    pub fn g0(&self) -> i64 {
        self.g0.expect("candidate was not decoded")
    }
    #[inline]
    pub fn sc(&self) -> f64 {
        self.score.unwrap_or(f64::NAN)
    }
    #[inline]
    pub fn rk(&self) -> f64 {
        self.rank.unwrap_or(f64::NAN)
    }
    #[inline]
    pub fn any_delta(&self) -> bool {
        self.delta.as_ref().is_some_and(|d| d.iter().any(|&x| x != 0))
    }
    #[inline]
    pub fn nrec(&self) -> usize {
        self.rec.rd.len()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct IvLite {
    pub m0: i64,
    pub m1: i64,
    pub bit_end: i64,
    pub ub: i64,
    pub ue: i64,
}

pub struct Window {
    pub hint: Option<Hint>,
    pub m_lo: i64,
    pub m_hi: i64,
    pub strip: (i64, i64),
    pub r0: usize,
    pub g_lo: usize,
    pub g_hi: usize,
    pub planes: Vec<Plane>,
    pub base: f64,
    pub clipped_before: Cell<Option<bool>>,
    edge_cache: RefCell<FxMap<(usize, usize, usize, usize, usize, bool, bool, bool), f64>>,
}

#[derive(Clone, Debug)]
pub struct ResultEntry {
    pub window: usize,
    pub hint: Hint,
    pub win: (i64, i64),
    pub bytes: (usize, usize),
    pub valid: usize,
    pub pool: Vec<Cand>,
    pub more: Vec<Cand>,
    pub slips: Vec<Cand>,
    pub partial: Option<Cand>,
    pub base: f64,
    pub tries: i64,
}

#[derive(Clone, Debug, Default)]
pub struct Step {
    pub round: usize,
    pub rb: Option<usize>,
    pub bit: Option<u8>,
    pub mode: String,
    pub score: f64,
    pub accepted: bool,
    pub why: String,
    pub tries: i64,
    pub status: String,
    pub rolled_back: bool,
    pub action: Option<String>,
}

#[derive(Clone, Debug, Default)]
pub struct RepairInfo {
    pub rounds: Vec<Step>,
    pub tries: i64,
    pub valid: bool,
}

struct PatchedWords<'a> {
    base: &'a [u32],
    first: usize,
    last: usize,
    patch: [u32; 4],
}

impl Words for PatchedWords<'_> {
    #[inline(always)]
    fn word(&self, j: usize) -> u32 {
        if j >= self.first && j <= self.last {
            self.patch[j - self.first]
        } else {
            self.base[j]
        }
    }
}

struct EditedWords<'a> {
    old: &'a [u32],
    first: usize,
    after: usize,
    delta: i64,
    peeks: [u32; 5],
}

impl<'a> EditedWords<'a> {
    fn new(old: &'a [u32], buf: &[u8], changed: usize, delta: i64, replacement: &[u8]) -> Self {
        let first = changed.saturating_sub(3);
        let after = changed + replacement.len();
        let mut peeks = [0; 5];
        for (i, peek) in peeks[..after - first].iter_mut().enumerate() {
            *peek = u32::from_be_bytes(std::array::from_fn(|offset| {
                let j = first + i + offset;
                if j < changed {
                    buf[j]
                } else if j < after {
                    replacement[j - changed]
                } else {
                    buf.get((j as i64 - delta) as usize).copied().unwrap_or(0)
                }
            }));
        }
        EditedWords {
            old,
            first,
            after,
            delta,
            peeks,
        }
    }
}

impl Words for EditedWords<'_> {
    #[inline(always)]
    fn word(&self, j: usize) -> u32 {
        if j >= self.after {
            self.old[(j as i64 - self.delta) as usize]
        } else if j < self.first {
            self.old[j]
        } else {
            self.peeks[j - self.first]
        }
    }
}

pub struct Repairer {
    pub partial: Option<Vec<u8>>,
    pub sh: Rc<Shared>,
    pub d: Decoded,
    pub data: Rc<Vec<u8>>,
    pub ns: usize,
    pub qt: Vec<Block>,
    pub qdc: Vec<f32>,
    pub pix: Vec<Block>,
    pub(crate) ivl: Vec<IvLite>,
    pub(crate) tops: Option<Vec<Vec<f64>>>,
    pub(crate) dc_strength: Vec<Vec<f64>>,
    pub(crate) raw_offsets: std::cell::OnceCell<Vec<usize>>,
    pub(crate) compact_inputs: Option<(Vec<f32>, bool)>,
    pub(crate) flat_peak: Cell<Option<Option<super::predictor::FlatPeak>>>,
    pub(crate) tone: Cell<Option<bool>>,
    pub(crate) noise_cache: RefCell<Vec<(Block, f32)>>,
    pred_cache: RefCell<FxMap<usize, Vec<i64>>>,
    pub(crate) blkidx: Vec<usize>,
    pub(crate) blkpos: Vec<i64>,
    pub(crate) bogus_u: Vec<i64>,
    pub verbose: bool,
    pub max_tries: i64,
    pub(crate) pending_blocks: Cell<i64>,
    pub z_dc_min: f64,
    pub z_strong: f64,
    pub cons_min: f64,
    pub dc_gain_frac: f64,
    pub partial_frac: f64,
    next_id: Cell<u64>,
}

impl Repairer {
    pub fn new(data: Vec<u8>, verbose: bool) -> Result<Repairer, JpegError> {
        let sh = Shared::new(&data)?;
        Ok(Self::from_shared(data, sh, verbose))
    }

    pub(super) fn from_shared(data: Vec<u8>, sh: Rc<Shared>, verbose: bool) -> Self {
        let data = Rc::new(data);
        let d = Decoded::new(data.clone(), sh.clone());
        let qt = qtables(&sh);
        let qdc = qt.iter().map(|q| q[0] / 8.0).collect();
        let mut r = Repairer {
            partial: None,
            sh,
            d,
            data,
            ns: 0,
            qt,
            qdc,
            pix: Vec::new(),
            ivl: Vec::new(),
            tops: None,
            dc_strength: Vec::new(),
            raw_offsets: std::cell::OnceCell::new(),
            compact_inputs: None,
            flat_peak: Cell::new(None),
            tone: Cell::new(None),
            noise_cache: RefCell::new(Vec::new()),
            pred_cache: RefCell::new(FxMap::default()),
            blkidx: Vec::new(),
            blkpos: Vec::new(),
            bogus_u: Vec::new(),
            verbose,
            max_tries: 40000,
            pending_blocks: Cell::new(4000),
            z_dc_min: 6.0,
            z_strong: 20.0,
            cons_min: 0.5,
            dc_gain_frac: 0.2,
            partial_frac: 0.2,
            next_id: Cell::new(1),
        };
        r.install();
        r
    }

    pub(crate) fn log(&self, msg: impl FnOnce() -> String) {
        if self.verbose {
            eprintln!("{}", msg());
        }
    }

    #[inline]
    pub fn geo(&self) -> &Geometry {
        &self.sh.geo
    }

    pub fn load(&mut self, data: Vec<u8>) {
        let data = Rc::new(data);
        self.d = Decoded::new(data.clone(), self.sh.clone());
        self.data = data;
        self.install();
    }

    fn install(&mut self) {
        self.flat_peak.set(None);
        self.raw_offsets.take();
        self.compact_inputs = None;
        self.dc_strength.clear();
        self.blkidx.clear();
        self.blkpos.clear();
        self.bogus_u.clear();
        self.tops = None;
        self.tone.set(None);
        self.pred_cache.borrow_mut().clear();
        self.data = self.d.data.clone();
        let geo = &self.sh.geo;
        self.ns = geo.nslots;
        let mut pixels = self.d.coef_array();
        for (g, b) in pixels.iter_mut().enumerate() {
            *b = if self.d.known[g] {
                idct_block(b, &self.qt[geo.blk_comp[g]])
            } else {
                [0.0; 64]
            };
        }
        self.pix = pixels;
        self.ivl = self
            .d
            .iv
            .iter()
            .map(|iv| IvLite {
                m0: iv.m0,
                m1: iv.m1,
                bit_end: iv.bit_end,
                ub: iv.ub,
                ue: iv.ue,
            })
            .collect();
    }

    pub(crate) fn new_cand(&self, rb: usize, bit: u8) -> Cand {
        let id = self.next_id.get();
        self.next_id.set(id + 1);
        Cand {
            id,
            rb,
            bit,
            status: Status::Unset,
            err_mcu: None,
            g0: None,
            g_sync: None,
            shift: 0,
            delta: None,
            rec: Rec::default(),
            score: None,
            rank: None,
            why: String::new(),
            kind: None,
            win: None,
            packed: Vec::new(),
        }
    }

    pub(crate) fn preds_at(&self, g: usize) -> Vec<i64> {
        self.with_preds(g, |p| p.to_vec())
    }

    fn with_preds<T>(&self, g: usize, f: impl FnOnce(&[i64]) -> T) -> T {
        let mut cache = self.pred_cache.borrow_mut();
        f(cache.entry(g).or_insert_with(|| self.initial_preds(g)))
    }

    fn initial_preds(&self, g: usize) -> Vec<i64> {
        let ns = self.ns;
        let m = (g / ns) as i64;
        let k = self.d.interval_of_mcu(m);
        let g_iv0 = self.d.iv_mcus[k].0 as usize * ns;
        let nc = self.geo().scomp.len();
        let mut preds = vec![0i64; nc];
        let mut need = vec![true; nc];
        let mut left = nc;
        let mut j = g as i64 - 1;
        while left > 0 && j >= g_iv0 as i64 {
            let c = self.geo().blk_comp[j as usize];
            if need[c] {
                preds[c] = self.d.dc[j as usize];
                need[c] = false;
                left -= 1;
            }
            j -= 1;
        }
        preds
    }

    pub fn eval_flip(&self, rb: usize, bit: u8, strip: (i64, i64)) -> Cand {
        self.eval_record(rb, bit, strip, Rec::default())
    }

    pub(super) fn trial_flip<'a>(
        &self,
        slot: &'a mut Option<Cand>,
        rb: usize,
        bit: u8,
        strip: (i64, i64),
    ) -> &'a mut Cand {
        let mut rec = slot.take().map(|c| c.rec).unwrap_or_default();
        rec.rp.clear();
        rec.rd.clear();
        rec.ra.clear();
        slot.insert(self.eval_record(rb, bit, strip, rec))
    }

    fn eval_record(&self, rb: usize, bit: u8, strip: (i64, i64), rec: Rec) -> Cand {
        let mask = 128u8 >> bit;
        let value = self.data[rb];
        if value == 255 || value ^ mask == 255 || self.data[rb - 1] == 255 {
            return self.eval_slow(rb, bit, strip);
        }
        let u = self.d.u_of(rb);
        let mut c = self.new_cand(rb, bit);
        if u < 0 {
            c.status = Status::Invalid;
            c.why = "marker byte".into();
            return c;
        }
        c.rec = rec;
        let u = u as usize;
        let first = u.saturating_sub(3);
        let mut patch = [0u32; 4];
        for j in first..=u {
            patch[j - first] = self.d.w[j] ^ ((mask as u32) << (8 * (3 - (u - j))));
        }
        let w = PatchedWords {
            base: &self.d.w,
            first,
            last: u,
            patch,
        };
        self.decode_candidate(
            &mut c,
            &w,
            (u * 8 + bit as usize) as i64,
            FAR,
            0,
            &self.d.buf,
            Some((u, self.d.buf[u] ^ mask)),
            &self.ivl,
            strip,
            None,
            None,
        );
        c
    }

    fn eval_slow(&self, rb: usize, bit: u8, strip: (i64, i64)) -> Cand {
        let d = &self.d;
        let data = &self.data;
        let mut c = self.new_cand(rb, bit);
        let mask = 0x80u8 >> bit;
        let old = data[rb];
        let new = old ^ mask;
        let prev = data[rb - 1];
        let nxt = if rb + 1 < data.len() { data[rb + 1] } else { 0 };
        if new == 0xFF && nxt != 0x00 && nxt != 0xFF {
            c.status = Status::Invalid;
            c.why = "creates a marker".into();
            return c;
        }
        if prev == 0xFF && old == 0x00 {
            c.status = Status::Invalid;
            c.why = "breaks byte stuffing".into();
            return c;
        }
        if prev != 0xFF && nxt == 0 && (old == 0xFF || new == 0xFF) && d.bogus.is_empty() && d.eoi.is_some_and(|e| rb < e) {
            let u = d.u_of(rb);
            if u >= 0 {
                let u = u as usize;
                let delta: i64 = if old == 0xFF { 1 } else { -1 };
                let replacement: &[u8] = if delta == 1 { &[new, 0] } else { &[new] };
                let after = u + replacement.len();
                let words = EditedWords::new(&d.w, &d.buf, u, delta, replacement);
                if let Some(k) = self
                    .ivl
                    .iter()
                    .enumerate()
                    .position(|(k, iv)| d.iv[k].has_data && iv.ub <= u as i64 && (u as i64) < iv.ue)
                {
                    let mut ivs = self.ivl.clone();
                    ivs[k].ue += delta;
                    ivs[k].bit_end = 8 * ivs[k].ue;
                    let last = (ivs[k].ue - 1) as usize;
                    self.decode_candidate(
                        &mut c,
                        &words,
                        (u * 8 + bit as usize) as i64,
                        after as i64 * 8,
                        delta * 8,
                        &d.buf,
                        Some((last, (words.word(last) >> 24) as u8)),
                        &ivs,
                        strip,
                        None,
                        Some(after as i64 * 8 - 1),
                    );
                    return c;
                }
            }
        }
        let mut data2 = data.as_ref().clone();
        data2[rb] = new;
        let un2 = unstuff(&data2, d.start);
        if un2.intervals.len() != d.intervals.len() || un2.eoi.is_none() != d.eoi.is_none() {
            c.status = Status::Invalid;
            c.why = "changes marker structure".into();
            return c;
        }
        let delta = un2.buf.len() as i64 - d.buf.len() as i64;
        let mut after = rb + 2 - d.start;
        while after < un2.r2u.len() && un2.r2u[after] < 0 {
            after += 1;
        }
        let thr = if after < un2.r2u.len() { un2.r2u[after] * 8 } else { FAR };
        let mut u_before = rb as i64 - 1 - d.start as i64;
        while u_before > 0 && d.r2u[u_before as usize] < 0 {
            u_before -= 1;
        }
        let flip_bit = if u_before >= 0 { d.r2u[u_before as usize] * 8 } else { 0 };
        let ivs: Vec<IvLite> = self
            .ivl
            .iter()
            .enumerate()
            .map(|(k, iv)| {
                let (ub, ue) = un2
                    .intervals
                    .get(k)
                    .map(|&(a, b, _)| (a as i64, b as i64))
                    .unwrap_or((0, 0));
                IvLite {
                    m0: iv.m0,
                    m1: iv.m1,
                    bit_end: ue * 8,
                    ub,
                    ue,
                }
            })
            .collect();
        let bog_u: Vec<i64> = un2.bogus.iter().map(|&b| un2.r2u[b - d.start]).collect();
        c.why = "slow path".into();
        if un2.buf == d.buf {
            self.decode_candidate(
                &mut c,
                &d.w,
                flip_bit,
                thr,
                delta * 8,
                &un2.buf,
                None,
                &ivs,
                strip,
                Some(&bog_u),
                Some(thr),
            );
        } else {
            let w2 = windows32(&un2.buf);
            self.decode_candidate(
                &mut c,
                &w2,
                flip_bit,
                thr,
                delta * 8,
                &un2.buf,
                None,
                &ivs,
                strip,
                Some(&bog_u),
                Some(thr),
            );
        }
        c
    }

    #[allow(clippy::too_many_arguments)]
    fn decode_candidate<W: Words + ?Sized>(
        &self,
        c: &mut Cand,
        w: &W,
        ubit: i64,
        shift_thr: i64,
        shift_bits: i64,
        buf: &[u8],
        buf_patch: Option<(usize, u8)>,
        ivs: &[IvLite],
        strip: (i64, i64),
        bogus_u: Option<&[i64]>,
        sync_after: Option<i64>,
    ) {
        let ns = self.ns as i64;
        let bp = &self.blkpos;
        let gi = bp.partition_point(|&p| p <= ubit) as i64 - 1;
        if gi < 0 {
            c.status = Status::Invalid;
            c.why = "before first block".into();
            return;
        }
        let g0 = self.blkidx[gi as usize] as i64;
        let (m, s) = (g0 / ns, (g0 % ns) as usize);
        let k = self.d.interval_of_mcu(m);
        let iv = ivs[k];
        let (m0, m1) = (iv.m0, iv.m1);
        if g0 < m0 * ns {
            c.status = Status::Invalid;
            c.why = "flip outside interval data".into();
            return;
        }
        let bit_end = iv.bit_end;
        let bogus_u = bogus_u.unwrap_or(&self.bogus_u);
        if bogus_u.iter().any(|&b| iv.ub <= b && b < iv.ue) {
            c.status = Status::Invalid;
            c.why = "bogus marker remains".into();
            c.err_mcu = Some(m);
            return;
        }
        let mut preds = self.preds_at(g0 as usize);
        let width = self.geo().mcux as i64;
        let record_end = m1.min(((strip.1 + width - 1).div_euclid(width)) * width);
        let sync = SyncRef {
            map: &self.d.sync,
            from: sync_after.unwrap_or(ubit),
            shift_thr,
            shift_bits,
        };
        let end = decode_span(
            w,
            bp[gi as usize],
            m,
            s,
            &mut preds,
            record_end,
            m1,
            bit_end,
            &self.sh.ctx,
            &mut c.rec,
            0,
            Some(&sync),
            self.pending_blocks.get(),
            None,
        );
        c.g0 = Some(g0);
        let pad_ok = |p: i64| -> bool {
            match buf_patch {
                Some((u, b)) if (p >> 3) as usize == u => padding_ok(&[b], p & 7, bit_end - (p - (p & 7))),
                _ => padding_ok(buf, p, bit_end),
            }
        };
        match end.kind {
            Kind::End => {
                c.kind = Some(KindTag::End);
                c.err_mcu = Some(m1);
                if pad_ok(end.pos) {
                    c.status = Status::Valid;
                } else {
                    c.status = Status::Invalid;
                    c.why = "bad padding / extra data".into();
                }
            }
            Kind::Err(why) => {
                c.kind = Some(KindTag::Err);
                c.status = Status::Invalid;
                c.err_mcu = Some(end.m);
                c.why = why_str(why);
            }
            Kind::Limit => {
                c.kind = Some(KindTag::Limit);
                c.status = Status::Pending;
                c.err_mcu = Some(end.m);
            }
            Kind::Sync { mr } => {
                c.kind = Some(KindTag::Sync);
                let d = end.m - mr;
                c.shift = d;
                c.g_sync = Some(end.m * ns + end.s as i64);
                let g_ref = mr * ns + end.s as i64;
                self.with_preds(g_ref as usize, |rp| {
                    for (a, b) in preds.iter_mut().zip(rp) {
                        *a -= *b;
                    }
                });
                c.delta = Some(preds);
                let empty = Vec::new();
                let st = self.d.iv.get(k).map(|v| &v.starts).unwrap_or(&empty);
                let j_end = (m1 - d) - m0;
                if 0 <= j_end && (j_end as usize) < st.len() {
                    let mut pend = st[j_end as usize];
                    if shift_bits != 0 && pend + shift_bits >= shift_thr {
                        pend += shift_bits;
                    }
                    let ok = pad_ok(pend);
                    c.status = if ok { Status::Valid } else { Status::Invalid };
                    c.err_mcu = Some(if ok { m1 } else { m1 - 1 });
                    if !ok {
                        c.why = "synced: bad padding/extra data".into();
                    }
                } else {
                    c.status = Status::Invalid;
                    c.err_mcu = Some(m0 + (st.len() as i64 - 2).max(0) + d);
                    c.why = format!("synced (shift {d}) with failing trajectory");
                }
            }
        }
    }

    pub(crate) fn make_window(&self, hint: Option<Hint>, m_lo: i64, m_hi: i64) -> Window {
        let geo = self.geo();
        let ns = self.ns;
        let (mcux, mcuy, nmcu) = (geo.mcux as i64, geo.mcuy as i64, geo.nmcu as i64);
        let strip = ((m_lo - mcux).max(0), nmcu.min(m_hi + mcux + 2));
        let r0 = strip.0 / mcux;
        let r1 = mcuy.min((strip.1 - 1).div_euclid(mcux) + 1);
        let g_lo = (r0 * mcux) as usize * ns;
        let g_hi = (r1 * mcux) as usize * ns;
        let (planes, _) = planes_from_blocks(geo, &self.pix[g_lo..g_hi], g_lo, g_hi);
        let base = edge_cost(&planes, !self.d.valid, None, true);
        Window {
            hint,
            m_lo,
            m_hi,
            strip,
            r0: r0 as usize,
            g_lo,
            g_hi,
            planes,
            base,
            clipped_before: Cell::new(None),
            edge_cache: RefCell::new(FxMap::default()),
        }
    }

    pub(crate) fn rec_pixels(&self, c: &Cand) -> Vec<Block> {
        let g0 = c.g0() as usize;
        let n = c.nrec();
        let mut coef = vec![[0.0f32; 64]; n];
        for (i, cf) in coef.iter_mut().enumerate() {
            cf[0] = c.rec.rd[i] as f32;
        }
        for &a in &c.rec.ra {
            let gi = (a >> 17) as usize - g0;
            coef[gi][ZIGZAG[((a >> 11) & 63) as usize]] = ((a & 2047) - 1024) as f32;
        }
        let geo = self.geo();
        for (i, b) in coef.iter_mut().enumerate() {
            *b = idct_block(b, &self.qt[geo.blk_comp[g0 + i]]);
        }
        coef
    }

    pub(crate) fn changed_blocks(&self, c: &Cand, win: &Window) -> (Vec<usize>, Vec<Block>) {
        let geo = self.geo();
        let ns = self.ns;
        let (g_lo, g_hi) = (win.g_lo as i64, win.g_hi as i64);
        let g0 = c.g0();
        let k = self.d.interval_of_mcu(g0 / ns as i64);
        let g_iv_end = self.d.iv_mcus[k].1 * ns as i64;
        let mut gs: Vec<usize> = Vec::new();
        let mut px: Vec<Block> = Vec::new();
        let nrec = c.nrec() as i64;
        if nrec > 0 {
            let p = self.rec_pixels(c);
            if self.d.valid
                && c.shift == 0
                && c.g_sync.is_some()
                && g_lo <= g0
                && c.g_sync == Some(g0 + nrec)
                && c.g_sync.unwrap() <= g_hi
                && c.delta.is_some()
            {
                let g0u = g0 as usize;
                if !c.any_delta() {
                    return ((g0u..g0u + p.len()).collect(), p);
                }
                let end = g_hi.min(g_iv_end) as usize;
                let ids: Vec<usize> = (g0u..end).collect();
                let mut pixels: Vec<Block> = self.pix[g0u..end].to_vec();
                pixels[..nrec as usize].copy_from_slice(&p);
                let delta = c.delta.as_ref().unwrap();
                let offset: Vec<f32> = delta.iter().zip(&self.qdc).map(|(&d, &q)| d as f32 * q).collect();
                let gsync = c.g_sync.unwrap() as usize;
                for (i, blk) in pixels.iter_mut().enumerate().skip(nrec as usize) {
                    let o = offset[geo.blk_comp[gsync + i - nrec as usize]];
                    for v in blk.iter_mut() {
                        *v += o;
                    }
                }
                return (ids, pixels);
            }
            for (i, blk) in p.into_iter().enumerate() {
                let g = g0 + i as i64;
                if g >= g_lo && g < g_hi {
                    gs.push(g as usize);
                    px.push(blk);
                }
            }
        }
        let g_done = g0 + nrec;
        if let Some(g_sync) = c.g_sync {
            let nontrivial = c.shift != 0 || c.delta.is_none() || c.any_delta();
            let (a0, a1) = (g_sync.max(g_lo), g_iv_end.min(g_hi));
            if nontrivial && a1 > a0 {
                let off: Option<Vec<f32>> = c
                    .delta
                    .as_ref()
                    .map(|d| d.iter().zip(&self.qdc).map(|(&x, &q)| x as f32 * q).collect());
                let start = self.d.iv_mcus[k].0 * ns as i64;
                let extra =
                    if c.shift < 0 && c.status == Status::Valid && off.is_some() && a1 - c.shift * ns as i64 > g_iv_end {
                        self.overlong_pixels(k, (-c.shift) as usize)
                    } else {
                        None
                    };
                for tgt in a0..a1 {
                    let src = tgt - c.shift * ns as i64;
                    let (mut blk, known) = if src >= start && src < g_iv_end {
                        (self.pix[src as usize], self.d.known[src as usize])
                    } else if let Some(b) = extra.as_ref().and_then(|tail| tail.get((src - g_iv_end) as usize)) {
                        (*b, true)
                    } else {
                        ([0.0; 64], false)
                    };
                    if let Some(off) = &off {
                        let o = off[geo.blk_comp[tgt as usize]] * if known { 1.0 } else { 0.0 };
                        for v in blk.iter_mut() {
                            *v += o;
                        }
                    }
                    gs.push(tgt as usize);
                    px.push(blk);
                }
            }
        } else if c.status != Status::Valid {
            let (a0, a1) = (g_done.max(g_lo), g_iv_end.min(g_hi));
            if a1 > a0 {
                for g in a0..a1 {
                    gs.push(g as usize);
                    px.push([0.0; 64]);
                }
            }
        }
        (gs, px)
    }

    pub(crate) fn cost_delta(
        &self,
        win: &Window,
        gs: &[usize],
        px: &[Block],
        compare_jumps: bool,
        active: Option<&[usize]>,
        realigned: bool,
    ) -> f64 {
        if gs.is_empty() {
            return 0.0;
        }
        let geo = self.geo();
        let wide = self.d.valid || realigned;
        let limit: f32 = if wide { 144.0 } else { 128.0 };
        let mut penalize = true;
        if realigned {
            if win.clipped_before.get().is_none() {
                let lo = win.g_lo;
                let hi = (win.m_lo as usize * self.ns).max(lo);
                let mut outside = 0usize;
                for g in lo..hi {
                    let q = self.qdc[geo.blk_comp[g]];
                    let mean = self.d.dc[g] as f64 * q as f64;
                    let half = q / 2.0;
                    if mean < (-128.0f32 - half) as f64 || mean > (127.0f32 + half) as f64 {
                        outside += 1;
                    }
                }
                win.clipped_before.set(Some(outside as f64 > 0.05 * (hi - lo) as f64));
            }
            penalize = !win.clipped_before.get().unwrap();
        }
        let direct = compare_jumps || !self.d.valid;
        let mut tot = 0.0f64;
        for j in 0..active.map_or(geo.ncomp, |a| a.len()) {
            let si = active.map_or(j, |a| a[j]);
            let Some(&(_, v)) = geo.hv.get(si) else { continue };
            let row = win.r0 * v;
            let (mut y0, mut y1) = (usize::MAX, 0);
            let (mut x0, mut x1) = (usize::MAX, 0);
            for &g in gs {
                if geo.blk_comp[g] == si {
                    let y = geo.blk_by[g] - row;
                    let x = geo.blk_bx[g];
                    y0 = y0.min(y);
                    y1 = y1.max(y);
                    x0 = x0.min(x);
                    x1 = x1.max(x);
                }
            }
            if y0 == usize::MAX {
                continue;
            }
            let p = &win.planes[si];
            y0 = y0.saturating_sub(1);
            x0 = x0.saturating_sub(1);
            y1 = (y1 + 2).min(p.h / 8);
            x1 = (x1 + 2).min(p.w / 8);
            let mut patch = p.crop(y0 * 8, y1 * 8, x0 * 8, x1 * 8);
            let key = (si, y0, y1, x0, x1, direct, wide, penalize);
            let cached = win.edge_cache.borrow().get(&key).copied();
            let base = match cached {
                Some(b) => b,
                None => {
                    let b = edge_cost(std::slice::from_ref(&patch), direct, Some(limit), penalize);
                    win.edge_cache.borrow_mut().insert(key, b);
                    b
                }
            };
            for (i, &g) in gs.iter().enumerate() {
                if geo.blk_comp[g] == si {
                    patch.put_block(geo.blk_by[g] - row - y0, geo.blk_bx[g] - x0, &px[i]);
                }
            }
            tot += edge_cost(std::slice::from_ref(&patch), direct, Some(limit), penalize) - base;
        }
        tot
    }

    fn remaining_step(&self, c: &Cand, px: &[Block]) -> f64 {
        let geo = self.geo();
        let (width, ns) = (geo.mcux as i64, self.ns as i64);
        let g0 = c.g0();
        let start = width.max(g0 / ns + 1);
        let end = (g0 / ns + width).min((g0 + c.nrec() as i64) / ns);
        if end - start < 4.max(width / 2) {
            return 0.0;
        }
        let count = (end - start) as usize;
        let cur0 = (start * ns - g0) as usize;
        let abv0 = ((start - width) * ns) as usize;
        let mut penalty = 0.0f64;
        for (si, &(h, v)) in geo.hv.iter().enumerate() {
            let off = geo.slot_comp.iter().position(|&x| x == si).unwrap();
            let bot = off + (v - 1) * h;
            let mut edge = Vec::with_capacity(count * h * 8);
            let mut inner = Vec::with_capacity(count * h * 8);
            for t in 0..count {
                for hh in 0..h {
                    let cur = px.get(cur0 + t * self.ns + off + hh);
                    let abv = &self.pix[abv0 + t * self.ns + bot + hh];
                    let cur = cur.copied().unwrap_or([0.0; 64]);
                    for x in 0..8 {
                        edge.push(cur[x] - abv[56 + x]);
                        inner.push(cur[16 + x] - abv[40 + x]);
                    }
                }
            }
            let level = median32(&edge) as f64;
            if 0.0 < level.abs() && level.abs() < 1.0 {
                let mean = mean32(&edge) as f64;
                if level * mean > 0.0 && level * (median32(&inner) as f64 - level) > 0.0 {
                    continue;
                }
            }
            penalty += level.abs() * edge.len() as f64;
        }
        penalty
    }

    pub(crate) fn score(&self, c: &mut Cand, win: &Window, paired: bool) -> f64 {
        let geo = self.geo();
        let (mut gs, mut px) = self.changed_blocks(c, win);
        let mut active: Option<Vec<usize>> = None;
        if self.d.valid && c.g_sync.is_some() && c.shift == 0 && c.delta.is_some() {
            let mut changed: Vec<usize> = c
                .delta
                .as_ref()
                .unwrap()
                .iter()
                .enumerate()
                .filter(|(_, &d)| d != 0)
                .map(|(i, _)| i)
                .collect();
            for g in c.g0()..c.g_sync.unwrap() {
                changed.push(geo.blk_comp[g as usize]);
            }
            changed.sort_unstable();
            changed.dedup();
            active = Some(changed);
        }
        let realigned = c.shift != 0 && c.status == Status::Valid && !self.d.valid && !paired;
        let mut score = self.cost_delta(win, &gs, &px, false, active.as_deref(), realigned);
        if !self.d.valid
            && matches!(c.kind, Some(KindTag::Limit | KindTag::End | KindTag::Err))
            && c.g0() >= win.g_lo as i64
        {
            score += 1.5 * self.remaining_step(c, &px);
        }
        c.score = Some(score);
        let mut rank = score;
        if realigned && !win.clipped_before.get().unwrap_or(false) {
            let excess: Vec<f32> = gs
                .iter()
                .zip(&px)
                .map(|(&g, b)| {
                    let q = self.qdc[geo.blk_comp[g]];
                    let mean = sum32(b) / 64.0;
                    let e = (mean + 0.5).abs() - 127.5 - q / 2.0;
                    e.max(0.0)
                })
                .collect();
            rank += 64.0 * sum32(&excess) as f64;
        }
        if paired || c.status == Status::Valid {
            if c.shift == 0 {
                if let Some(gsync) = c.g_sync {
                    let changed = gs.partition_point(|&g| (g as i64) < gsync);
                    gs.truncate(changed);
                    px.truncate(changed);
                }
            }
            let displacement = if c.g_sync.is_some() { 1i64.max(c.shift.abs()) } else { 3 };
            let weight = 0.75f64.min(0.25 * displacement as f64);
            let old = match gs.first() {
                Some(&first) if gs.iter().enumerate().all(|(i, &g)| g == first + i) => {
                    variation(&self.pix[first..first + gs.len()])
                }
                _ => variation(&gs.iter().map(|&g| self.pix[g]).collect::<Vec<_>>()),
            };
            rank += weight * (variation(&px) - old);
            if !self.d.valid && matches!(c.status, Status::Pending | Status::Valid) && self.periodic() {
                let sel: Vec<usize> = (0..gs.len()).filter(|&i| geo.blk_comp[gs[i]] == 0).collect();
                if !sel.is_empty() {
                    let ob: Vec<Block> = sel.iter().map(|&i| self.pix[gs[i]]).collect();
                    let nb: Vec<Block> = sel.iter().map(|&i| px[i]).collect();
                    let old = tone_fit(&ob).0;
                    let new = tone_fit(&nb).0;
                    let d: Vec<f32> = new.iter().zip(&old).map(|(a, b)| a - b).collect();
                    rank += 160.0 * sum32(&d) as f64;
                }
            }
        }
        c.rank = Some(rank);
        score
    }

    pub(crate) fn periodic(&self) -> bool {
        if let Some(t) = self.tone.get() {
            return t;
        }
        let geo = self.geo();
        let ids: Vec<usize> = (0..self.pix.len())
            .filter(|&g| self.d.known[g] && geo.blk_comp[g] == 0)
            .collect();
        let mut tone = false;
        if ids.len() >= 32 {
            let nb = ids.len().min(256);
            let scale = ids.len() as f64 / nb as f64;
            let sample: Vec<Block> = (0..nb)
                .map(|b| {
                    let phase = (b as f64 * std::f64::consts::SQRT_2).rem_euclid(1.0);
                    let sel = ((b as f64 + phase) * scale) as usize;
                    self.pix[ids[sel]]
                })
                .collect();
            let (error, power) = tone_fit(&sample);
            let hits = error
                .iter()
                .zip(&power)
                .filter(|(&e, &p)| p > 6.0 && e < 0.35 * p)
                .count();
            tone = hits as f64 / nb as f64 > 0.6;
        }
        self.tone.set(Some(tone));
        tone
    }
}

pub(crate) fn why_str(w: Why) -> String {
    match w {
        Why::Code => "bad Huffman code".into(),
        Why::Overflow => "more than 64 coefficients".into(),
        Why::Eod => "ran out of data".into(),
        Why::Bogus => "bogus marker in scan".into(),
        Why::Short => "short".into(),
        Why::BitsLeft(n) => format!("{n} bits left after last MCU"),
        Why::RstSequence => "RST out of sequence".into(),
        Why::MissingData => "missing interval data".into(),
    }
}

#[inline(always)]
fn seam(a: f32, b: f32, c: f32, d: f32) -> f32 {
    ((c - b) - 0.5 * ((b - a) + (d - c))).abs()
}

fn edge_cost_plane(p: &Plane, direct: bool, limit: f32, range: bool) -> f32 {
    let (h, w) = (p.h, p.w);
    let nr = if h >= 16 { h / 8 - 1 } else { 0 };
    let nc = if w >= 16 { w / 8 - 1 } else { 0 };
    let mut tmp: Vec<f32> = Vec::with_capacity((nr * w).max(h * nc));
    let line = |y: usize| &p.d[y * w..(y + 1) * w];
    for r in 0..nr {
        let y = 8 * r;
        let (a, b, c, d) = (line(y + 6), line(y + 7), line(y + 8), line(y + 9));
        tmp.extend(a.iter().zip(b).zip(c.iter().zip(d)).map(|((&a, &b), (&c, &d))| seam(a, b, c, d)));
    }
    let mut tot = sum32(&tmp);
    let mut jump_rows = 0.0f32;
    if direct {
        tmp.clear();
        for r in 0..nr {
            let y = 8 * r;
            tmp.extend(line(y + 8).iter().zip(line(y + 7)).map(|(&c, &b)| (c - b).abs()));
        }
        jump_rows = sum32(&tmp);
    }
    tmp.clear();
    let mut jumps: Vec<f32> = Vec::with_capacity(if direct { h * nc } else { 0 });
    if nc > 0 {
        for y in 0..h {
            let row = line(y);
            tmp.extend(row[6..].chunks(8).take(nc).map(|s| seam(s[0], s[1], s[2], s[3])));
            if direct {
                jumps.extend(row[7..].chunks(8).take(nc).map(|s| (s[1] - s[0]).abs()));
            }
        }
    }
    tot += sum32(&tmp);
    if direct {
        tot = 0.5 * ((tot + jump_rows) + sum32(&jumps));
    }
    if range {
        let r: f32 = sum_by(p.d.len(), |i| (p.d[i].abs() - limit).max(0.0));
        tot += r;
    }
    tot
}

pub(crate) fn edge_cost(planes: &[Plane], direct: bool, limit: Option<f32>, range: bool) -> f64 {
    let limit = limit.unwrap_or(if direct { 128.0 } else { 144.0 });
    let mut tot = 0.0f32;
    for (i, p) in planes.iter().enumerate() {
        let t = edge_cost_plane(p, direct, limit, range);
        tot = if i == 0 { 0.0 + t } else { tot + t };
    }
    tot as f64
}

pub(crate) fn variation(blocks: &[Block]) -> f64 {
    let mut steps: Vec<f32> = Vec::with_capacity(blocks.len() * 56);
    for b in blocks {
        steps.extend(b[8..].iter().zip(&b[..56]).map(|(&low, &high)| (low - high).abs()));
    }
    let down = sum_by_cast64(steps.len(), |i| steps[i]);
    steps.clear();
    for b in blocks {
        for row in b.chunks_exact(8) {
            steps.extend(row[1..].iter().zip(&row[..7]).map(|(&right, &left)| (right - left).abs()));
        }
    }
    down + sum_by_cast64(steps.len(), |i| steps[i])
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Order {
    RowMajor,
    ColMajor,
    ColMajorRev,
    RowMajorRev,
}

fn order_index(o: Order, t: usize) -> (usize, usize) {
    match o {
        Order::RowMajor => (t / 5, t % 5),
        Order::ColMajor => (t % 8, t / 8),
        Order::ColMajorRev => (t % 8, 4 - t / 8),
        Order::RowMajorRev => (t / 5, 4 - t % 5),
    }
}

pub(crate) type Mat = [[f32; 8]; 8];

pub(crate) fn as_mat(b: &Block) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| b[i * 8 + j]))
}

pub(crate) fn transpose(b: &Block) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| b[j * 8 + i]))
}

pub(crate) fn frequency(x: &Mat, o: Order) -> (f32, f32, [[f32; 5]; 8], [[f32; 5]; 8]) {
    let mut a = [[0.0f32; 5]; 8];
    let mut b = [[0.0f32; 5]; 8];
    for i in 0..8 {
        let mut d = [0.0f32; 7];
        for j in 0..7 {
            d[j] = x[i][j + 1] - x[i][j];
        }
        for j in 0..5 {
            a[i][j] = d[j + 1];
            b[i][j] = d[j] + d[j + 2];
        }
    }
    let power: f32 = sum_by(40, |t| {
        let (i, j) = order_index(o, t);
        a[i][j] * a[i][j]
    });
    let ab: f32 = sum_by(40, |t| {
        let (i, j) = order_index(o, t);
        a[i][j] * b[i][j]
    });
    let slope = (ab / power.max(1.0)).clamp(-2.0, 2.0);
    (slope, power, a, b)
}

fn residual_energy(slope: f32, a: &[[f32; 5]; 8], b: &[[f32; 5]; 8], o: Order) -> f32 {
    sum_by(40, |t| {
        let (i, j) = order_index(o, t);
        let r = b[i][j] - slope * a[i][j];
        r * r
    })
}

pub(crate) fn tone_fit(blocks: &[Block]) -> (Vec<f32>, Vec<f32>) {
    let mut err = Vec::with_capacity(blocks.len());
    let mut pow = Vec::with_capacity(blocks.len());
    for blk in blocks {
        let h = as_mat(blk);
        let (s1, p1, a1, b1) = frequency(&h, Order::RowMajor);
        let e1 = residual_energy(s1, &a1, &b1, Order::RowMajor);
        let v = transpose(blk);
        let (s2, p2, a2, b2) = frequency(&v, Order::ColMajor);
        let e2 = residual_energy(s2, &a2, &b2, Order::ColMajor);
        err.push(((e1 + e2) / 80.0).sqrt());
        pow.push(((p1 + p2) / 80.0).sqrt());
    }
    (err, pow)
}

pub(crate) fn continuation(x: &Mat, o: Order) -> [f32; 8] {
    let k = frequency(x, o).0;
    std::array::from_fn(|i| (x[i][7] + k * (x[i][7] - x[i][6])) - (x[i][6] - x[i][5]))
}

pub(crate) fn borders(p: &Block) -> [[f32; 8]; 4] {
    let mut out = [[0.0f32; 8]; 4];
    for i in 0..8 {
        out[0][i] = p[i];
        out[1][i] = p[56 + i];
        out[2][i] = p[i * 8];
        out[3][i] = p[i * 8 + 7];
    }
    out
}
