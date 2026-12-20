//! 双端：bwamem_pair.c 的插入片段估计、mate rescue、配对与输出。

use crate::ksort;
use crate::ksw::{self, KswBuf, Local};
use crate::mathx::{c_int, erfc, hash_64, log};
use crate::opts::{self, MemOpt};
use crate::out;
use crate::refseq::RefSeq;
use crate::region::{self, Region};
use crate::sam::{self, Aln, Target};
use crate::scratch::AlignBuf;
use crate::seqio::Read;

/// mem_pestat_t：一种朝向的插入片段分布
#[derive(Clone, Copy, Default)]
pub struct InsertSize {
    pub low: i32,
    pub high: i32,
    pub failed: bool,
    pub avg: f64,
    pub std: f64,
}

const MIN_RATIO: f64 = 0.8;
const MIN_DIR_CNT: usize = 10;
const MIN_DIR_RATIO: f64 = 0.05;
const OUTLIER_BOUND: f64 = 2.0;
const MAPPING_BOUND: f64 = 3.0;
const MAX_STDDEV: f64 = 4.0;

/// mem_infer_dir：两端的相对朝向（0..4 依次为 FF、FR、RF、RR）和距离
#[inline]
fn direction(l_pac: i64, b1: i64, b2: i64) -> (usize, i64) {
    let same = (b1 >= l_pac) == (b2 >= l_pac);
    let p2 = if same { b2 } else { (l_pac << 1) - 1 - b2 }; // 换到 read 1 所在的链上
    ((if same { 0 } else { 1 }) ^ (if p2 > b1 { 0 } else { 3 }), (p2 - b1).abs())
}

/// cal_sub：与最佳命中重叠的次优得分
fn sub_score(opt: &MemOpt, r: &[Region]) -> i32 {
    for p in &r[1..] {
        if region::overlaps(opt, p, &r[0]) {
            return p.score;
        }
    }
    opt.min_seed_len * opt.a
}

/// 一条 read 的最佳比对在哪里，估计插入片段时用。没有比对或者不唯一时 `rid` 为 -1
#[derive(Clone, Copy)]
pub struct Place {
    rid: i32,
    rb: i64,
}

impl Default for Place {
    fn default() -> Place {
        Place { rid: -1, rb: 0 }
    }
}

pub fn place(opt: &MemOpt, regions: &[Region]) -> Place {
    if regions.is_empty() || sub_score(opt, regions) as f64 > MIN_RATIO * regions[0].score as f64 {
        return Place::default();
    }
    Place { rid: regions[0].rid, rb: regions[0].rb }
}

/// mem_pestat：从这一批的唯一配对估计插入片段分布。`places` 里两端交错。
pub fn estimate<I: Iterator<Item = Place>>(opt: &MemOpt, l_pac: i64, places: &mut I) -> [InsertSize; 4] {
    let mut pes = [InsertSize::default(); 4];
    let mut sizes: [Vec<u64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    while let Some(p0) = places.next() {
        let Some(p1) = places.next() else { break };
        if p0.rid < 0 || p0.rid != p1.rid {
            continue;
        }
        let (dir, size) = direction(l_pac, p0.rb, p1.rb);
        if size != 0 && size <= opt.max_ins as i64 {
            sizes[dir].push(size as u64);
        }
    }
    if out::verbose() >= 3 {
        eprintln!(
            "[M::mem_pestat] # candidate unique pairs for (FF, FR, RF, RR): ({}, {}, {}, {})",
            sizes[0].len(), sizes[1].len(), sizes[2].len(), sizes[3].len()
        );
    }
    const NAMES: [&str; 4] = ["FF", "FR", "RF", "RR"];
    for d in 0..4 {
        let r = &mut pes[d];
        let q = &mut sizes[d];
        if q.len() < MIN_DIR_CNT {
            eprintln!("[M::mem_pestat] skip orientation {} as there are not enough pairs", NAMES[d]);
            r.failed = true;
            continue;
        }
        eprintln!("[M::mem_pestat] analyzing insert size distribution for orientation {}...", NAMES[d]);
        ksort::sort_u64(q);
        let n = q.len() as f64;
        let p25 = q[(0.25 * n + 0.499) as usize] as i32;
        let p50 = q[(0.50 * n + 0.499) as usize] as i32;
        let p75 = q[(0.75 * n + 0.499) as usize] as i32;
        let spread = (p75 - p25) as f64;
        r.low = c_int(p25 as f64 - OUTLIER_BOUND * spread + 0.499).max(1);
        r.high = c_int(p75 as f64 + OUTLIER_BOUND * spread + 0.499);
        eprintln!("[M::mem_pestat] (25, 50, 75) percentile: ({p25}, {p50}, {p75})");
        eprintln!("[M::mem_pestat] low and high boundaries for computing mean and std.dev: ({}, {})", r.low, r.high);
        let (low, high) = (r.low as u64, r.high as u64);
        let mut x = 0;
        for &v in q.iter() {
            if v >= low && v <= high {
                r.avg += v as f64;
                x += 1;
            }
        }
        r.avg /= x as f64;
        for &v in q.iter() {
            if v >= low && v <= high {
                r.std += (v as f64 - r.avg) * (v as f64 - r.avg);
            }
        }
        r.std = (r.std / x as f64).sqrt();
        eprintln!("[M::mem_pestat] mean and std.dev: ({:.2}, {:.2})", r.avg, r.std);
        r.low = c_int(p25 as f64 - MAPPING_BOUND * spread + 0.499);
        r.high = c_int(p75 as f64 + MAPPING_BOUND * spread + 0.499);
        if r.low as f64 > r.avg - MAX_STDDEV * r.std {
            r.low = c_int(r.avg - MAX_STDDEV * r.std + 0.499);
        }
        if (r.high as f64) < r.avg + MAX_STDDEV * r.std {
            r.high = c_int(r.avg + MAX_STDDEV * r.std + 0.499);
        }
        r.low = r.low.max(1);
        eprintln!("[M::mem_pestat] low and high boundaries for proper pairs: ({}, {})", r.low, r.high);
    }
    let max = sizes.iter().map(|s| s.len()).max().unwrap_or(0);
    for d in 0..4 {
        if !pes[d].failed && (sizes[d].len() as f64) < max as f64 * MIN_DIR_RATIO {
            pes[d].failed = true;
            eprintln!("[M::mem_pestat] skip orientation {}", NAMES[d]);
        }
    }
    pes
}

/// 由 `a` 的位置推断出的、另一端可能所在的窗口
struct Window {
    rb: i64,
    re: i64,
    /// 另一端要不要反向互补
    is_rev: bool,
}

/// `a` 与另一端的相对方向为 r 时的窗口。太短或跨 contig 的不用找；参考序列放在 `rseq` 里。
fn window(
    opt: &MemOpt,
    refseq: &RefSeq,
    pes: &InsertSize,
    r: usize,
    a: &Region,
    l_ms: i64,
    rseq: &mut Vec<u8>,
) -> Option<Window> {
    let l_pac = refseq.l_pac;
    let is_rev = r >> 1 != r & 1;
    let is_larger = r >> 1 == 0; // 另一端的坐标是否更大
    let (low, high) = (pes.low as i64, pes.high as i64);
    let (mut rb, mut re) = if is_larger { (a.rb + low, a.rb + high) } else { (a.rb - high, a.rb - low) };
    if is_rev {
        rb -= l_ms;
    } else {
        re += l_ms;
    }
    rb = rb.max(0);
    re = re.min(l_pac << 1);
    if rb >= re {
        return None;
    }
    let (rb, re, rid) = refseq.fetch_seq(rb, (rb + re) >> 1, re, rseq);
    if a.rid != rid || re - rb < opt.min_seed_len as i64 {
        return None;
    }
    Some(Window { rb, re, is_rev })
}

/// 哪些方向上已经有与 `a` 距离合适的比对，或者不必考虑
fn settled(l_pac: i64, pes: &[InsertSize; 4], a: &Region, ma: &[Region]) -> [bool; 4] {
    let mut skip = [false; 4];
    for r in 0..4 {
        skip[r] = pes[r].failed;
    }
    for p in ma.iter() {
        let (r, dist) = direction(l_pac, a.rb, p.rb);
        if dist >= pes[r].low as i64 && dist <= pes[r].high as i64 {
            skip[r] = true;
        }
    }
    skip
}

/// 预先算好的一次比对：外层 None 表示没有预先算，内层 None 表示不用找
/// 末一项是它在 `Windows` 里的编号
type Ready = Option<Option<(Window, Local, usize)>>;

/// 一条 read 的各个区域要去找另一端的窗口
#[derive(Default)]
pub struct Plan {
    from: Vec<Region>,
    /// ready[i][r]：第 i 个区域、方向 r
    ready: Vec<[Ready; 4]>,
}

/// 一组 read 对的 mate rescue。
///
/// mem_matesw 逐个窗口地找，每找到一个都可能让后面的不必再找。这里先假定都要找，
/// 把一组里所有窗口一次比完（成批计算更快），再由 `finish_pair` 按原来的次序取用；用不上的结果就丢掉。
pub struct Rescues {
    pub plans: Vec<[Plan; 2]>,
    pub windows: Windows,
    /// 每次比对：结果放在哪里（对、端、区域、方向），窗口
    tasks: Vec<([usize; 4], Window)>,
    out: Vec<Local>,
}

/// 一组里做过的各次比对的序列，留着补算次优得分
pub struct Windows {
    /// 窗口的参考序列和要找的查询
    pool: Vec<u8>,
    /// 查询和目标在 `pool` 里的位置
    spans: Vec<[(usize, usize); 2]>,
}

/// 没有补算次优得分的区域，`csub` 是这个值减去窗口的编号
const PENDING: i32 = -2;

impl Windows {
    /// 第 i 次比对的查询和目标
    fn get(&self, i: usize) -> (&[u8], &[u8]) {
        let [query, target] = self.spans[i];
        (&self.pool[query.0..query.1], &self.pool[target.0..target.1])
    }

    /// 要用到 `csub` 以前先补算
    fn settle(&self, opt: &MemOpt, r: &mut Region, ksw: &mut KswBuf) {
        if r.csub <= PENDING {
            let (query, target) = self.get((PENDING - r.csub) as usize);
            r.csub = ksw::second_best(ksw, opt, query, target, least_sub(opt)).0;
        }
    }
}

impl Rescues {
    pub fn new() -> Rescues {
        Rescues {
            plans: Vec::new(),
            windows: Windows { pool: Vec::new(), spans: Vec::new() },
            tasks: Vec::new(),
            out: Vec::new(),
        }
    }

    pub fn clear(&mut self) {
        self.plans.clear();
        self.windows.pool.clear();
        self.windows.spans.clear();
        self.tasks.clear();
    }

    /// 加入一对
    pub fn add(
        &mut self,
        t: &Target,
        pes: &[InsertSize; 4],
        s: [&Read; 2],
        a: [&[Region]; 2],
        rseq: &mut Vec<u8>,
    ) {
        let (opt, refseq) = (t.opt, t.refseq);
        let mut plans = [Plan::default(), Plan::default()];
        if !opt.has(opts::F_NO_RESCUE) {
            for i in 0..2 {
                let least = a[i].first().map_or(0, |best| best.score - opt.pen_unpaired);
                let n = opt.max_matesw.max(0) as usize;
                plans[i].from.extend(a[i].iter().filter(|p| p.score >= least).take(n));
                let (ms, ma) = (&s[1 - i].seq[..], a[1 - i]);
                let mut queries: [Option<(usize, usize)>; 2] = [None, None];
                for (k, p) in plans[i].from.iter().enumerate() {
                    let skip = settled(refseq.l_pac, pes, p, ma);
                    let mut row = [None, None, None, None];
                    for r in 0..4 {
                        if skip[r] {
                            continue;
                        }
                        let Some(w) = window(opt, refseq, &pes[r], r, p, ms.len() as i64, rseq) else {
                            row[r] = Some(None);
                            continue;
                        };
                        let pool = &mut self.windows.pool;
                        let query = *queries[w.is_rev as usize].get_or_insert_with(|| {
                            let from = pool.len();
                            if w.is_rev {
                                pool.extend(complement_back(ms));
                            } else {
                                pool.extend_from_slice(ms);
                            }
                            (from, pool.len())
                        });
                        let from = pool.len();
                        pool.extend_from_slice(rseq);
                        self.windows.spans.push([query, (from, pool.len())]);
                        self.tasks.push(([self.plans.len(), i, k, r], w));
                    }
                    plans[i].ready.push(row);
                }
            }
        }
        self.plans.push(plans);
    }

    /// 做完所有比对
    pub fn run(&mut self, opt: &MemOpt, ksw: &mut KswBuf) {
        let pairs: Vec<(&[u8], &[u8])> = (0..self.tasks.len()).map(|i| self.windows.get(i)).collect();
        ksw::align_many(ksw, opt, &pairs, least_sub(opt), &mut self.out);
        for (id, (([pair, i, k, r], w), aln)) in self.tasks.drain(..).zip(&self.out).enumerate() {
            self.plans[pair][i].ready[k][r] = Some(Some((w, *aln, id)));
        }
    }
}

fn least_sub(opt: &MemOpt) -> i32 {
    (opt.min_seed_len * opt.a) & 0xffff
}

/// 对计划里的每个区域做 mem_matesw：推断另一端 `ms` 应在哪里，用局部比对去找，结果并入 `ma`。
fn rescue(
    opt: &MemOpt,
    refseq: &RefSeq,
    pes: &[InsertSize; 4],
    plan: &mut Plan,
    ms: &[u8],
    ma: &mut Vec<Region>,
    buf: &mut AlignBuf,
) {
    let l_pac = refseq.l_pac;
    let l_ms = ms.len() as i32;
    // 每做过一个方向就要去重一次。列表已经干净时不必从头来；None 表示还没有查过
    let mut clean = None;
    let mut order = Vec::new();
    for (a, row) in plan.from.iter().zip(plan.ready.iter_mut()) {
        let skip = settled(l_pac, pes, a, ma);
        let mut found = 0;
        for r in 0..4 {
            if skip[r] {
                continue;
            }
            let result = match row[r].take() {
                Some(result) => result,
                // 去重把原来挡住它的比对合并掉了，现在补算
                None => window(opt, refseq, &pes[r], r, a, l_ms as i64, &mut buf.rseq).map(|w| {
                    let reversed: Vec<u8> = if w.is_rev { complement_back(ms).collect() } else { Vec::new() };
                    let query = if w.is_rev { &reversed[..] } else { ms };
                    let mut out = Vec::new();
                    ksw::align_many(&mut buf.ksw, opt, &[(query, &buf.rseq)], least_sub(opt), &mut out);
                    if out[0].score2 == ksw::LATER {
                        out[0].score2 = ksw::second_best(&mut buf.ksw, opt, query, &buf.rseq, least_sub(opt)).0;
                    }
                    (w, out[0], 0)
                }),
            };
            if let Some((w, aln, id)) = result {
                if aln.score >= opt.min_seed_len && aln.qb >= 0 {
                    let mut b = Region::default();
                    b.rid = a.rid;
                    b.is_alt = a.is_alt;
                    let (tb, te) = (w.rb + aln.tb as i64, w.rb + aln.te as i64 + 1);
                    if w.is_rev {
                        (b.qb, b.qe) = (l_ms - (aln.qe + 1), l_ms - aln.qb);
                        (b.rb, b.re) = ((l_pac << 1) - te, (l_pac << 1) - tb);
                    } else {
                        (b.qb, b.qe) = (aln.qb, aln.qe + 1);
                        (b.rb, b.re) = (tb, te);
                    }
                    b.score = aln.score;
                    b.csub = if aln.score2 == ksw::LATER { PENDING - id as i32 } else { aln.score2 };
                    b.secondary = -1;
                    b.seedcov = ((b.re - b.rb).min((b.qe - b.qb) as i64) >> 1) as i32;
                    let is_clean = clean.unwrap_or_else(|| region::is_clean(opt, ma, &mut order));
                    clean = Some(is_clean && region::insert_clean(opt, ma, &b));
                    if clean == Some(false) {
                        let at = ma.iter().position(|p| p.score < b.score).unwrap_or(ma.len());
                        ma.insert(at, b);
                    }
                }
                found += 1;
            }
            if found > 0 {
                let is_clean = clean.unwrap_or_else(|| region::is_clean(opt, ma, &mut order));
                if !is_clean {
                    region::dedup(opt, None, ma);
                }
                clean = if is_clean { Some(true) } else { None };
            }
        }
    }
}

/// 反向互补
fn complement_back(seq: &[u8]) -> impl Iterator<Item = u8> + '_ {
    seq.iter().rev().map(|&c| if c < 4 { 3 - c } else { 4 })
}

/// 找到的最佳配对
struct Pairing {
    score: i32,
    sub: i32,
    n_sub: i32,
    /// 两端各自选中的区域
    z: [usize; 2],
}

/// mem_pair：在非 ALT 的区域里找得分最高的配对
fn pair(
    opt: &MemOpt,
    refseq: &RefSeq,
    pes: &[InsertSize; 4],
    a: &[&mut Vec<Region>; 2],
    n_pri: [usize; 2],
    id: i32,
) -> Option<Pairing> {
    let l_pac = refseq.l_pac;
    let mut v: Vec<(u64, u64)> = Vec::new();
    for r in 0..2 {
        for (i, e) in a[r][..n_pri[r]].iter().enumerate() {
            let is_rev = e.rb >= l_pac;
            let pos = if is_rev { (l_pac << 1) - 1 - e.rb } else { e.rb } - refseq.contigs[e.rid as usize].offset;
            v.push((
                (e.rid as u64) << 32 | pos as u64,
                (e.score as u64) << 32 | (i as u64) << 2 | (is_rev as u64) << 1 | r as u64,
            ));
        }
    }
    ksort::sort_pairs(&mut v);

    let mut u: Vec<(u64, u64)> = Vec::new();
    let mut last = [-1i64; 4]; // 每种（链，端）最近一次出现的位置
    for i in 0..v.len() {
        for r in 0..2u64 {
            let dir = (r << 1 | (v[i].1 >> 1 & 1)) as usize;
            if pes[dir].failed {
                continue;
            }
            let which = r << 1 | ((v[i].1 & 1) ^ 1);
            let mut k = last[which as usize];
            while k >= 0 {
                let vk = v[k as usize];
                if vk.1 & 3 == which {
                    let dist = v[i].0.wrapping_sub(vk.0) as i64;
                    if dist > pes[dir].high as i64 {
                        break;
                    }
                    if dist >= pes[dir].low as i64 {
                        let ns = (dist as f64 - pes[dir].avg) / pes[dir].std;
                        // .721 = 1/log(4)
                        let q = c_int(
                            ((v[i].1 >> 32) + (vk.1 >> 32)) as f64
                                + 0.721 * log(2.0 * erfc(ns.abs() * std::f64::consts::FRAC_1_SQRT_2)) * opt.a as f64
                                + 0.499,
                        )
                        .max(0);
                        let y = (k as u64) << 32 | i as u64;
                        let salt = (id << 8) as i64 as u64;
                        u.push(((q as u64) << 32 | (hash_64(y ^ salt) & 0xffffffff), y));
                    }
                }
                k -= 1;
            }
        }
        last[(v[i].1 & 3) as usize] = i as i64;
    }
    if u.is_empty() {
        return None;
    }
    ksort::sort_pairs(&mut u);
    let near = (opt.a + opt.b).max(opt.o_del + opt.e_del).max(opt.o_ins + opt.e_ins);
    let top = u[u.len() - 1];
    let mut z = [0; 2];
    for at in [top.1 >> 32, top.1 & 0xffffffff] {
        let y = v[at as usize].1;
        z[(y & 1) as usize] = (y as u32 >> 2) as usize;
    }
    let (mut sub, mut n_sub) = (0, 0);
    if u.len() > 1 {
        sub = (u[u.len() - 2].0 >> 32) as i32;
        for p in &u[..u.len() - 1] {
            if sub - ((p.0 >> 32) as i32) <= near {
                n_sub += 1;
            }
        }
    }
    Some(Pairing { score: (top.0 >> 32) as i32, sub, n_sub, z })
}

fn raw_mapq(diff: i32, a: i32) -> i32 {
    c_int(6.02 * diff as f64 / a as f64 + 0.499)
}

/// mem_sam_pe：处理一对 read，写出两端的 SAM。`plan` 是 `Rescues` 为这一对算好的
pub fn finish_pair(
    t: &Target,
    pes: &[InsertSize; 4],
    id: u64,
    s: [&Read; 2],
    mut a: [&mut Vec<Region>; 2],
    sam: [&mut Vec<u8>; 2],
    plan: &mut [Plan; 2],
    windows: &Windows,
    buf: &mut AlignBuf,
) {
    let (opt, refseq) = (t.opt, t.refseq);
    for i in 0..2 {
        rescue(opt, refseq, pes, &mut plan[i], &s[1 - i].seq, &mut *a[1 - i], buf);
    }
    let mut n_pri = [0; 2];
    for i in 0..2 {
        n_pri[i] = region::mark_primary(opt, &mut a[i][..], (id << 1 | i as u64) as i64);
    }
    if opt.has(opts::F_PRIMARY5) {
        for i in 0..2 {
            region::reorder_primary5(opt, &mut a[i][..]);
        }
    }
    // 次优得分只有主比对和选中的一对会用到；已经有一样好的次要比对时也不用
    for a in a.iter_mut() {
        for r in a.iter_mut().filter(|r| r.secondary < 0 && r.sub < r.score) {
            windows.settle(opt, r, &mut buf.ksw);
        }
    }
    let [sam0, sam1] = sam;
    if !paired(t, pes, id, s, &mut a, n_pri, windows, &mut *sam0, &mut *sam1, buf) {
        unpaired(t, pes, s, &a, n_pri, sam0, sam1, buf);
    }
    if s[0].name != s[1].name {
        out::fatal(&format!(
            "[mem_sam_pe] paired reads have different names: \"{}\", \"{}\"\n",
            String::from_utf8_lossy(s[0].name),
            String::from_utf8_lossy(s[1].name)
        ));
    }
}

/// 两端能配成一对时输出并返回 true
fn paired(
    t: &Target,
    pes: &[InsertSize; 4],
    id: u64,
    s: [&Read; 2],
    a: &mut [&mut Vec<Region>; 2],
    n_pri: [usize; 2],
    windows: &Windows,
    sam0: &mut Vec<u8>,
    sam1: &mut Vec<u8>,
    buf: &mut AlignBuf,
) -> bool {
    let (opt, refseq) = (t.opt, t.refseq);
    if opt.has(opts::F_NOPAIRING) || n_pri[0] == 0 || n_pri[1] == 0 {
        return false;
    }
    let Some(best) = pair(opt, refseq, pes, a, n_pri, id as i32) else { return false };
    if best.score <= 0 {
        return false;
    }
    // 有一端分成多段时不配对
    for i in 0..2 {
        for p in &a[i][1..n_pri[i]] {
            if p.secondary < 0 && p.score >= opt.min_out_score {
                return false;
            }
        }
    }
    let mut z = best.z;
    let mut extra_flag = 1;
    let score_un = a[0][0].score + a[1][0].score - opt.pen_unpaired;
    let sub = best.sub.max(score_un);
    let mut q_pe = raw_mapq(best.score - sub, opt.a);
    if best.n_sub > 0 {
        q_pe -= c_int(4.343 * log((best.n_sub + 1) as f64) + 0.499);
    }
    q_pe = q_pe.max(0).min(60);
    q_pe = c_int(q_pe as f64 * (1.0 - 0.5 * (a[0][0].frac_rep + a[1][0].frac_rep) as f64) + 0.499);
    let mut q_se = [0; 2];
    if best.score > score_un {
        for i in 0..2 {
            let c = &mut a[i][z[i]];
            windows.settle(opt, c, &mut buf.ksw);
            let (parent, score, csub) = (c.secondary, c.score, c.csub);
            if parent >= 0 {
                let sub = a[i][parent as usize].score;
                let c = &mut a[i][z[i]];
                c.sub = sub;
                c.secondary = -2;
            }
            let q = region::mapq_se(opt, &a[i][z[i]]);
            let q = if q > q_pe { q } else { q_pe.min(q + 40) };
            // 不超过串联重复的得分所允许的
            q_se[i] = q.min(raw_mapq(score - csub, opt.a));
        }
        extra_flag |= 2;
    } else {
        z = [0, 0];
        for i in 0..2 {
            q_se[i] = region::mapq_se(opt, &a[i][0]);
        }
    }
    // 选中的是次要比对时，主次对调
    for i in 0..2 {
        let k = a[i][z[i]].secondary_all;
        if k >= 0 && (k as usize) < n_pri[i] {
            assert!(a[i][k as usize].secondary_all < 0);
            for (j, p) in a[i].iter_mut().enumerate() {
                if p.secondary_all == k || j == k as usize {
                    p.secondary_all = z[i] as i32;
                }
            }
            a[i][z[i]].secondary_all = -1;
        }
    }
    let mut xa = [Vec::new(), Vec::new()];
    if !opt.has(opts::F_ALL) {
        for i in 0..2 {
            xa[i] = sam::alternatives(t, a[i], s[i].seq, buf);
        }
    }
    let mut list: [Vec<Aln>; 2] = [Vec::new(), Vec::new()];
    for i in 0..2 {
        let flag = 0x40 << i | extra_flag;
        let mut h = sam::to_aln(t, s[i].seq, Some(&a[i][z[i]]), buf);
        h.mapq = q_se[i] as u8;
        h.flag |= flag;
        if z[i] < xa[i].len() {
            h.xa = std::mem::take(&mut xa[i][z[i]]);
        }
        list[i].push(h);
        if n_pri[i] < a[i].len() {
            // 还有 ALT 命中
            let p = &a[i][n_pri[i]];
            if p.score < opt.min_out_score || p.secondary >= 0 || !p.is_alt {
                continue;
            }
            let mut g = sam::to_aln(t, s[i].seq, Some(p), buf);
            g.flag |= 0x800 | flag;
            if n_pri[i] < xa[i].len() {
                g.xa = std::mem::take(&mut xa[i][n_pri[i]]);
            }
            list[i].push(g);
        }
    }
    for k in 0..list[0].len() {
        sam::write_record(t, sam0, s[0], &list[0], k, Some(&list[1][0]));
    }
    for k in 0..list[1].len() {
        sam::write_record(t, sam1, s[1], &list[1], k, Some(&list[0][0]));
    }
    true
}

fn unpaired(
    t: &Target,
    pes: &[InsertSize; 4],
    s: [&Read; 2],
    a: &[&mut Vec<Region>; 2],
    n_pri: [usize; 2],
    sam0: &mut Vec<u8>,
    sam1: &mut Vec<u8>,
    buf: &mut AlignBuf,
) {
    let opt = t.opt;
    let mut h = [Aln::default(), Aln::default()];
    for i in 0..2 {
        let r = &a[i][..];
        let mut which = None;
        if !r.is_empty() {
            if r[0].score >= opt.min_out_score {
                which = Some(&r[0]);
            } else if n_pri[i] < r.len() && r[n_pri[i]].score >= opt.min_out_score {
                which = Some(&r[n_pri[i]]);
            }
        }
        h[i] = sam::to_aln(t, s[i].seq, which, buf);
    }
    let mut extra_flag = 1;
    if !opt.has(opts::F_NOPAIRING) && h[0].rid == h[1].rid && h[0].rid >= 0 {
        let (d, dist) = direction(t.refseq.l_pac, a[0][0].rb, a[1][0].rb);
        if !pes[d].failed && dist >= pes[d].low as i64 && dist <= pes[d].high as i64 {
            extra_flag |= 2;
        }
    }
    sam::write_read(t, sam0, s[0], a[0], 0x41 | extra_flag, Some(&h[1]), buf);
    sam::write_read(t, sam1, s[1], a[1], 0x81 | extra_flag, Some(&h[0]), buf);
}
