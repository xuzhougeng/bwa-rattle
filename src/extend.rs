//! 把链延伸成比对区域：bwamem.c 的 mem_flt_chained_seeds 和 mem_chain2aln。

use crate::bytes;
use crate::chain::{Chain, ChainBuf, Seed};
use crate::ksort;
use crate::ksw::{self, Extension, KswBuf};
use crate::lanes;
use crate::mathx::{c_int, log};
use crate::opts::MemOpt;
use crate::out::{self, debug, debug_bases};
use crate::overlap::Spans;
use crate::refseq::RefSeq;
use crate::region::Region;
use crate::scratch::AlignBuf;
use crate::wide;

const SHORT_EXT: i32 = 50;
const SHORT_LEN: i32 = 200;
const HSP_COEF: f32 = 1.1;
const MINSC_COEF: f32 = 5.5;
const SEEDSW_COEF: f32 = 0.05;
const MAX_BAND_TRY: i32 = 2;

/// mem_seed_sw：种子附近的局部比对得分；种子够长不必检验时为 -1
fn seed_score(opt: &MemOpt, refseq: &RefSeq, query: &[u8], s: &Seed, buf: &mut AlignBuf) -> i32 {
    if s.len >= SHORT_LEN {
        return -1;
    }
    let l_pac = refseq.l_pac;
    let qb = (s.qbeg - SHORT_EXT).max(0);
    let qe = (s.qbeg + s.len + SHORT_EXT).min(query.len() as i32);
    let end = s.rbeg + s.len as i64;
    let mid = (s.rbeg + end) >> 1;
    let mut rb = (s.rbeg - SHORT_EXT as i64).max(0);
    let mut re = (end + SHORT_EXT as i64).min(l_pac << 1);
    if rb < l_pac && l_pac < re {
        if mid < l_pac {
            re = l_pac;
        } else {
            rb = l_pac;
        }
    }
    if qe - qb >= SHORT_LEN || re - rb >= SHORT_LEN as i64 {
        return -1;
    }
    refseq.fetch_seq(rb, mid, re, &mut buf.rseq);
    ksw::local_score(&mut buf.ksw, opt, &query[qb as usize..qe as usize], &buf.rseq)
}

/// mem_flt_chained_seeds：read 较长时，去掉附近比对不起来的种子
pub fn filter_seeds(opt: &MemOpt, refseq: &RefSeq, query: &[u8], chains: &mut ChainBuf, buf: &mut AlignBuf) {
    let l_query = query.len() as i32;
    let min_l = if opt.min_chain_weight != 0 {
        (HSP_COEF * opt.min_chain_weight as f32) as f64
    } else {
        MINSC_COEF as f64 * log(l_query as f64)
    };
    let min_score = c_int(opt.a as f64 * min_l + 0.499);
    if min_l > (SEEDSW_COEF * l_query as f32) as f64 {
        return;
    }
    for c in chains.chains.iter_mut() {
        let seeds = &mut chains.seeds[c.from..c.from + c.n];
        let mut k = 0;
        for j in 0..seeds.len() {
            let mut s = seeds[j];
            s.score = seed_score(opt, refseq, query, &s, buf);
            if s.score < 0 || s.score >= min_score {
                if s.score < 0 {
                    s.score = s.len * opt.a;
                }
                seeds[k] = s;
                k += 1;
            }
        }
        c.n = k;
    }
}

/// cal_max_gap：长 qlen 的序列最多能容下多长的空位
#[inline]
fn max_gap(opt: &MemOpt, qlen: i32) -> i32 {
    let l_del = c_int((qlen * opt.a - opt.o_del) as f64 / opt.e_del as f64 + 1.0);
    let l_ins = c_int((qlen * opt.a - opt.o_ins) as f64 / opt.e_ins as f64 + 1.0);
    l_del.max(l_ins).max(1).min(opt.w << 1)
}

/// 种子是否落在某个已有区域的对角线附近
fn contained_in(opt: &MemOpt, l_query: i32, s: &Seed, regions: &[Region], spans: &Spans) -> Option<usize> {
    let (qend, rend) = (s.qbeg + s.len, s.rbeg + s.len as i64);
    let mut next = 0;
    loop {
        let i = spans.around(next, s.rbeg, rend);
        if i >= regions.len() {
            return None;
        }
        next = i + 1;
        let p = &regions[i];
        if s.qbeg < p.qb || qend > p.qe {
            continue;
        }
        if (s.len - p.seedlen0) as f64 > 0.1 * l_query as f64 {
            continue; // 这个种子可能给出更好的比对
        }
        // 先看种子前面，再看后面
        for (qd, rd) in [(s.qbeg - p.qb, s.rbeg - p.rb), (p.qe - qend, p.re - rend)] {
            let w = max_gap(opt, (qd as i64).min(rd) as i32).min(p.w) as i64;
            if qd as i64 - rd < w && rd - (qd as i64) < w {
                return Some(i);
            }
        }
    }
}

/// 已延伸过的种子中，有没有与 s 重叠但不在同一对角线上的
fn has_rival(s: &Seed, seeds: &[Seed], order: &[u64]) -> bool {
    for &o in order {
        if o == 0 {
            continue;
        }
        let t = &seeds[o as u32 as usize];
        if (t.len as f64) < s.len as f64 * 0.95 {
            continue;
        }
        let dq = (t.qbeg - s.qbeg) as i64;
        let dr = t.rbeg - s.rbeg;
        if s.qbeg <= t.qbeg && s.qbeg + s.len - t.qbeg >= s.len >> 2 && dq != dr {
            return true;
        }
        if t.qbeg <= s.qbeg && t.qbeg + t.len - s.qbeg >= s.len >> 2 && dq != dr {
            return true;
        }
    }
    false
}

/// 一次延伸要算的：查询和目标在 `seqs` 里的位置，以及参数（w 没有收窄）
#[derive(Clone, Copy)]
pub struct Want {
    pub query: usize,
    pub qlen: i32,
    pub target: usize,
    pub tlen: i32,
    pub w: i32,
    pub bonus: i32,
    pub h0: i32,
    pub give_up: i32,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    Left,
    Right,
    Done,
}

/// 延伸到了哪里，意义同 `Region` 里的
#[derive(Clone, Copy, Default)]
struct Ends {
    rb: i64,
    re: i64,
    qb: i32,
    qe: i32,
    score: i32,
    truesc: i32,
}

/// 延伸一个种子（向左、向右，带宽不够就加倍重来）。结果只取决于种子、它所在的链和查询，
/// 与别的种子延伸的结果无关，所以可以先算
#[derive(Clone, Copy)]
struct Job {
    /// 第几条链，链里按得分排的第几个
    c: usize,
    k: usize,
    s: Seed,
    a: Ends,
    aw: [i32; 2],
    side: Side,
    /// 第几次试（带宽每次加倍）、上一次的得分、向右延伸的初值
    tries: i32,
    prev: i32,
    sc0: i32,
    /// 这一轮已经交出去等结果了
    queued: bool,
    /// 下一步不能成批算：轮到它时才算
    alone: bool,
}

const NONE: usize = usize::MAX;

/// 一条链用到的参考序列：`rseq[at..at + (hi - lo)]` 是 [lo, hi)。还没有取时 at 是 NONE
#[derive(Clone, Copy)]
struct Span {
    lo: i64,
    hi: i64,
    at: usize,
}

/// 最多先算后面几条链
const AHEAD: usize = 64;

/// mem_chain2aln 拆成几步：一条 read 的各条链依次走，要延伸种子时停下，把要算的交出去，结果交回来再接着走。
/// 这样许多条 read 的延伸可以凑在一起算。种子要不要延伸，要看前面得到的区域，仍然按 C 的次序判断；
/// 后面各条链得分最高的种子多半要延伸，先算着，轮到它时直接用。先算只为凑满一批：不能成批的（查询长或得分高）
/// 逐条算没有便宜可占，用不上时就白算了，所以留到轮到它时再算。长读段的延伸大多如此。
pub struct Walk {
    l_query: i32,
    chains: Vec<Chain>,
    seeds: Vec<Seed>,
    /// 各条链的种子按得分排的次序，放在与 `seeds` 相同的位置
    orders: Vec<u64>,
    spans_of: Vec<Span>,
    rseq: Vec<u8>,
    /// 得到的比对区域
    regions: Vec<Region>,
    spans: Spans,
    /// 走到第几条链；这条链开始了没有；还有几个种子没看
    c: usize,
    started: bool,
    k: usize,
    /// 正在等的延伸
    real: usize,
    jobs: Vec<Job>,
    /// 各条链得分最高的种子先算的是哪一个
    first_job: Vec<usize>,
    /// 先算到了第几条链
    ahead: usize,
    /// jobs 里这个之前的都算完了
    live: usize,
}

impl Walk {
    pub fn new() -> Walk {
        Walk {
            l_query: 0,
            chains: Vec::new(),
            seeds: Vec::new(),
            orders: Vec::new(),
            spans_of: Vec::new(),
            rseq: Vec::new(),
            regions: Vec::new(),
            spans: Spans::new(),
            c: 0,
            started: false,
            k: 0,
            real: NONE,
            jobs: Vec::new(),
            first_job: Vec::new(),
            ahead: 0,
            live: 0,
        }
    }

    /// 从头开始延伸 `chains` 里的各条链（拿走，换回旧的空间）：先排好种子
    pub fn start(&mut self, l_query: i32, chains: &mut ChainBuf) {
        self.l_query = l_query;
        std::mem::swap(&mut self.chains, &mut chains.chains);
        std::mem::swap(&mut self.seeds, &mut chains.seeds);
        self.orders.clear();
        self.orders.resize(self.seeds.len(), 0);
        self.spans_of.clear();
        self.spans_of.resize(self.chains.len(), Span { lo: 0, hi: 0, at: NONE });
        self.rseq.clear();
        for ch in self.chains.iter() {
            let seeds = &self.seeds[ch.from..ch.from + ch.n];
            let order = &mut self.orders[ch.from..ch.from + ch.n];
            for (i, s) in seeds.iter().enumerate() {
                order[i] = (s.score as u64) << 32 | i as u64;
            }
            ksort::sort_u64(order);
        }
        self.regions = Vec::new();
        self.spans.clear();
        self.c = 0;
        self.started = false;
        self.k = 0;
        self.real = NONE;
        self.jobs.clear();
        self.first_job.clear();
        self.first_job.resize(self.chains.len(), NONE);
        self.ahead = 0;
        self.live = 0;
    }

    /// 取出第 c 条链可能用到的参考序列。种子覆盖整条 read 的不用延伸，也就不必取，所以留到要用时
    fn fetch(&mut self, opt: &MemOpt, refseq: &RefSeq, c: usize) {
        let ch = &self.chains[c];
        let seeds = &self.seeds[ch.from..ch.from + ch.n];
        let l_pac = refseq.l_pac;
        let (mut lo, mut hi) = (l_pac << 1, 0i64);
        for t in seeds {
            let rest = self.l_query - t.qbeg - t.len;
            lo = lo.min(t.rbeg - (t.qbeg + max_gap(opt, t.qbeg)) as i64);
            hi = hi.max(t.rbeg + t.len as i64 + (rest + max_gap(opt, rest)) as i64);
        }
        lo = lo.max(0);
        hi = hi.min(l_pac << 1);
        if lo < l_pac && l_pac < hi {
            if seeds[0].rbeg < l_pac {
                hi = l_pac;
            } else {
                lo = l_pac;
            }
        }
        let at = self.rseq.len();
        let (lo, hi, got) = refseq.append_fetched(lo, seeds[0].rbeg, hi, &mut self.rseq);
        assert!(got == ch.rid);
        self.spans_of[c] = Span { lo, hi, at };
    }

    /// 走完了，交出区域。少数 read 有几百条链，用过的空间很大，不留着（每个线程有许多份 Walk）
    pub fn take_regions(&mut self) -> Vec<Region> {
        if self.rseq.capacity() > 1 << 14 {
            self.rseq = Vec::new();
        }
        if self.jobs.capacity() > 64 {
            self.jobs = Vec::new();
        }
        if self.seeds.capacity() > 512 {
            (self.seeds, self.orders) = (Vec::new(), Vec::new());
        }
        if self.chains.capacity() > 128 {
            (self.chains, self.spans_of, self.first_job) = (Vec::new(), Vec::new(), Vec::new());
        }
        std::mem::take(&mut self.regions)
    }

    /// 按 C 的次序走，直到要等某个种子的延伸（返回它）或者走完（None）
    fn advance(&mut self, opt: &MemOpt, refseq: &RefSeq, l_query: i32) -> Option<usize> {
        loop {
            if self.real != NONE {
                let j = self.real;
                if self.jobs[j].side != Side::Done {
                    return Some(j);
                }
                self.finish_seed(j);
                self.real = NONE;
                continue;
            }
            if !self.started {
                if self.c == self.chains.len() {
                    return None;
                }
                debug!("* ---> Processing chain({}) <---\n", self.c);
                self.k = self.chains[self.c].n;
                self.started = true;
            }
            if self.k == 0 {
                self.c += 1;
                self.started = false;
                continue;
            }
            self.k -= 1;
            let (c, k) = (self.c, self.k);
            let ch = self.chains[c];
            let seeds = &self.seeds[ch.from..ch.from + ch.n];
            let order = &mut self.orders[ch.from..ch.from + ch.n];
            let s = seeds[order[k] as u32 as usize];
            if let Some(i) = contained_in(opt, l_query, &s, &self.regions, &self.spans) {
                let p = &self.regions[i];
                debug!(
                    "** Seed({}) [{};{},{}] is almost contained in an existing alignment [{},{}) <=> [{},{})\n",
                    k, s.len, s.qbeg, s.rbeg, p.qb, p.qe, p.rb, p.re
                );
                if !has_rival(&s, seeds, &order[k + 1..]) {
                    order[k] = 0; // 标记为没有延伸
                    continue;
                }
                debug!("** Seed({k}) might lead to a different alignment even though it is contained. Extension will be performed.\n");
            }
            if out::debugging() {
                let name = &refseq.contigs[ch.rid as usize].name;
                let mut line = format!("** ---> Extending from seed({}) [{};{},{}] @ ", k, s.len, s.qbeg, s.rbeg).into_bytes();
                line.extend_from_slice(name);
                line.extend_from_slice(b" <---\n");
                out::write(&line);
            }
            self.real = if k + 1 == ch.n && self.first_job[c] != NONE { self.first_job[c] } else { self.add_job(opt, l_query, c, k) };
        }
    }

    /// 准备延伸第 c 条链按得分排的第 k 个种子
    fn add_job(&mut self, opt: &MemOpt, l_query: i32, c: usize, k: usize) -> usize {
        let ch = self.chains[c];
        let s = self.seeds[ch.from + (self.orders[ch.from + k] as u32 as usize)];
        let mut job = Job {
            c, k, s, a: Ends::default(), aw: [opt.w, opt.w], side: Side::Left, tries: 0, prev: -1, sc0: 0, queued: false, alone: false,
        };
        if s.qbeg == 0 {
            job.a.score = s.len * opt.a;
            job.a.truesc = job.a.score;
            job.a.qb = 0;
            job.a.rb = s.rbeg;
            begin_right(&mut job, l_query);
        }
        self.jobs.push(job);
        self.jobs.len() - 1
    }

    /// 后面各条链得分最高的种子先算着
    fn speculate(&mut self, opt: &MemOpt, l_query: i32) {
        if out::debugging() {
            return;
        }
        if self.ahead <= self.c {
            self.ahead = self.c + 1;
        }
        while self.ahead < self.chains.len() && self.ahead <= self.c + AHEAD {
            let c = self.ahead;
            self.ahead += 1;
            let n = self.chains[c].n;
            if n > 0 {
                self.first_job[c] = self.add_job(opt, l_query, c, n - 1);
            }
        }
    }

    /// 第 j 次延伸留着没算，而种子已经跳过，不会再用到了
    fn dropped(&self, j: usize) -> bool {
        let job = &self.jobs[j];
        job.alone && (job.c < self.c || (job.c == self.c && job.k > self.k))
    }

    /// 第 j 次延伸下一步要算的，追加查询和目标到 `seqs`
    fn job_want(&mut self, j: usize, opt: &MemOpt, refseq: &RefSeq, query: &[u8], seqs: &mut Vec<u8>) -> Want {
        let l_query = query.len() as i32;
        let c = self.jobs[j].c;
        if self.spans_of[c].at == NONE {
            self.fetch(opt, refseq, c);
        }
        let sp = self.spans_of[c];
        let job = &mut self.jobs[j];
        let rseq = &self.rseq[sp.at..sp.at + (sp.hi - sp.lo) as usize];
        let s = job.s;
        let qf = seqs.len();
        let want = if job.side == Side::Left {
            job.aw[0] = opt.w << job.tries;
            seqs.extend_from_slice(&query[..s.qbeg as usize]);
            seqs[qf..].reverse();
            let tf = seqs.len();
            seqs.extend_from_slice(&rseq[..(s.rbeg - sp.lo) as usize]);
            seqs[tf..].reverse();
            Want {
                query: qf, qlen: s.qbeg, target: tf, tlen: (seqs.len() - tf) as i32, w: job.aw[0], bonus: opt.pen_clip5,
                h0: s.len * opt.a, give_up: give_up(job.tries, job.aw[0]),
            }
        } else {
            assert!(job.side == Side::Right);
            let qe = s.qbeg + s.len;
            let re = s.rbeg + s.len as i64 - sp.lo;
            job.aw[1] = opt.w << job.tries;
            seqs.extend_from_slice(&query[qe as usize..]);
            let tf = seqs.len();
            seqs.extend_from_slice(&rseq[re as usize..]);
            Want {
                query: qf, qlen: l_query - qe, target: tf, tlen: (seqs.len() - tf) as i32, w: job.aw[1], bonus: opt.pen_clip3,
                h0: job.sc0, give_up: give_up(job.tries, job.aw[1]),
            }
        };
        if out::debugging() {
            let (q, t) = (&seqs[want.query..want.target], &seqs[want.target..]);
            if job.side == Side::Left {
                debug_bases("*** Left ref:   ", t);
                debug_bases("*** Left query: ", q);
            } else {
                debug_bases("*** Right ref:   ", t);
                debug_bases("*** Right query: ", q);
            }
        }
        want
    }

    /// 交回第 j 次延伸算出的结果
    fn job_feed(&mut self, j: usize, opt: &MemOpt, l_query: i32, x: Extension) {
        let job = &mut self.jobs[j];
        job.queued = false;
        job.alone = false;
        let s = job.s;
        if job.side == Side::Left {
            debug!(
                "*** Left extension: prev_score={}; score={}; bandwidth={}; max_off_diagonal_dist={}\n",
                job.prev, x.score, job.aw[0], x.max_off
            );
            job.tries += 1;
            if !(x.score == job.prev || x.max_off < far(job.aw[0]) || job.tries == MAX_BAND_TRY) {
                job.prev = x.score;
                return;
            }
            let a = &mut job.a;
            a.score = x.score;
            if x.gscore <= 0 || x.gscore <= a.score - opt.pen_clip5 {
                a.qb = s.qbeg - x.qle;
                a.rb = s.rbeg - x.tle as i64;
                a.truesc = a.score;
            } else {
                // 一直延伸到查询的开头
                a.qb = 0;
                a.rb = s.rbeg - x.gtle as i64;
                a.truesc = x.gscore;
            }
            begin_right(job, l_query);
        } else {
            assert!(job.side == Side::Right);
            debug!(
                "*** Right extension: prev_score={}; score={}; bandwidth={}; max_off_diagonal_dist={}\n",
                job.prev, x.score, job.aw[1], x.max_off
            );
            job.tries += 1;
            if !(x.score == job.prev || x.max_off < far(job.aw[1]) || job.tries == MAX_BAND_TRY) {
                job.prev = x.score;
                return;
            }
            let qe = s.qbeg + s.len;
            let re = s.rbeg + s.len as i64;
            let a = &mut job.a;
            a.score = x.score;
            if x.gscore <= 0 || x.gscore <= a.score - opt.pen_clip3 {
                a.qe = qe + x.qle;
                a.re = re + x.tle as i64;
                a.truesc += a.score - job.sc0;
            } else {
                a.qe = l_query;
                a.re = re + x.gtle as i64;
                a.truesc += x.gscore - job.sc0;
            }
            job.side = Side::Done;
        }
    }

    /// 第 j 次延伸得到的区域定下来了
    fn finish_seed(&mut self, j: usize) {
        let job = &self.jobs[j];
        let (a, aw) = (&job.a, job.aw);
        let ch = &self.chains[job.c];
        debug!(
            "*** Added alignment region: [{},{}) <=> [{},{}); score={}; {{left,right}}_bandwidth={{{},{}}}\n",
            a.qb, a.qe, a.rb, a.re, a.score, aw[0], aw[1]
        );
        let mut seedcov = 0;
        for t in &self.seeds[ch.from..ch.from + ch.n] {
            if t.qbeg >= a.qb && t.qbeg + t.len <= a.qe && t.rbeg >= a.rb && t.rbeg + t.len as i64 <= a.re {
                seedcov += t.len;
            }
        }
        self.spans.push(a.rb, a.re);
        self.regions.push(Region {
            rb: a.rb, re: a.re, qb: a.qb, qe: a.qe, rid: ch.rid, score: a.score, truesc: a.truesc, w: aw[0].max(aw[1]), seedcov,
            seedlen0: job.s.len, frac_rep: ch.frac_rep, ..Region::default()
        });
    }
}

/// 向左延伸完（或者不用），开始向右
fn begin_right(job: &mut Job, l_query: i32) {
    let qe = job.s.qbeg + job.s.len;
    if qe != l_query {
        job.sc0 = job.a.score;
        job.prev = job.sc0;
        job.tries = 0;
        job.side = Side::Right;
    } else {
        job.a.qe = l_query;
        job.a.re = job.s.rbeg + job.s.len as i64;
        job.side = Side::Done;
    }
}

#[inline]
fn far(w: i32) -> i32 {
    (w >> 1) + (w >> 2)
}

/// 偏得太远就要换更宽的带重来，这一次的结果用不上，调试时才打印。这时得分已经超过初值，
/// 不会等于 prev；下一轮是最后一轮，也不再看 prev
fn give_up(tries: i32, w: i32) -> i32 {
    if tries + 1 < MAX_BAND_TRY && !out::debugging() { far(w) } else { i32::MAX }
}

/// 一条 read 的各条链逐次延伸（调试时用，输出的次序与 C 相同）
pub fn extend_read(opt: &MemOpt, refseq: &RefSeq, query: &[u8], walk: &mut Walk, ksw: &mut KswBuf, seqs: &mut Vec<u8>) {
    let l_query = query.len() as i32;
    while let Some(j) = walk.advance(opt, refseq, l_query) {
        seqs.clear();
        let x = walk.job_want(j, opt, refseq, query, seqs);
        let (q, t) = (&seqs[x.query..x.query + x.qlen as usize], &seqs[x.target..x.target + x.tlen as usize]);
        let got = ksw::extend(ksw, opt, q, t, x.w, x.bonus, x.h0, x.give_up);
        walk.job_feed(j, opt, l_query, got);
    }
}

/// 许多条 read 的延伸攒在一起成批算
pub struct Waves {
    /// 各次延伸的查询和目标
    seqs: Vec<u8>,
    asks: Vec<lanes::Ask>,
    wants: Vec<Want>,
    /// 哪份 `Walk` 的第几次延伸
    owners: Vec<(u32, u32)>,
    order: Vec<u32>,
    space: lanes::Space,
    /// 这组参数能不能成批算
    batched: bool,
}

impl Waves {
    pub fn new() -> Waves {
        Waves {
            seqs: Vec::new(),
            asks: Vec::new(),
            wants: Vec::new(),
            owners: Vec::new(),
            order: Vec::new(),
            space: lanes::Space::new(),
            batched: false,
        }
    }
}

/// 不加空位时错配不超过这么多的，先逐条侦察：多数最优路径就在主对角线上，侦察便能定下，比成批算的一道还便宜。
/// 错配再多就很少能定下，侦察的功夫多半白费
const NEAT: u32 = 8;

/// 凑不满这么多次延伸时不成批算
const FEW: usize = 16;

fn answer(x: [i32; 6]) -> Extension {
    Extension { score: x[0], qle: x[1], tle: x[2], gtle: x[3], gscore: x[4], max_off: x[5] }
}

impl Waves {
    /// 每组 read 开始以前调用
    pub fn prepare(&mut self, opt: &MemOpt) {
        self.batched = ksw::plain(opt) && lanes::suits(opt.a, opt.b, costs(opt));
    }

    /// 攒了多少次延伸
    pub fn waiting(&self) -> usize {
        self.asks.len()
    }

    /// 第 r 份 `walk` 往前走，直到走完（返回 true）或者要等攒着的延伸算出来。能马上算的就地算，要成批算的攒下。
    /// 每条 read 的各次延伸次序不变，结果与逐条算相同。
    pub fn step(&mut self, opt: &MemOpt, refseq: &RefSeq, query: &[u8], walk: &mut Walk, r: usize, ksw: &mut KswBuf) -> bool {
        let l_query = query.len() as i32;
        let Waves { seqs, asks, wants, owners, batched, .. } = self;
        let (seqs_before, asks_before) = (seqs.len(), asks.len());
        while let Some(real) = walk.advance(opt, refseq, l_query) {
            walk.speculate(opt, l_query);
            // 各个还没算完的延伸都交出下一步；不能成批的只算正等着的那一个
            let mut j = walk.live;
            while j < walk.jobs.len() {
                if walk.jobs[j].side == Side::Done || walk.jobs[j].queued || (walk.jobs[j].alone && j != real) {
                    if j == walk.live && (walk.jobs[j].side == Side::Done || walk.dropped(j)) {
                        walk.live += 1;
                    }
                    j += 1;
                    continue;
                }
                let from = seqs.len();
                let x = walk.job_want(j, opt, refseq, query, seqs);
                let (q, t) = (&seqs[x.query..x.query + x.qlen as usize], &seqs[x.target..x.target + x.tlen as usize]);
                if let Some(got) = ksw::extend_diagonal(opt, q, t, x.w, x.h0) {
                    seqs.truncate(from);
                    walk.job_feed(j, opt, l_query, got);
                    continue;
                }
                let w = ksw::narrowed(opt, x.qlen, x.w, x.bonus);
                if *batched && w >= 0 && lanes::fits(opt.a, opt.b, x.h0, x.qlen) {
                    if bytes::differences(q, t, NEAT) <= NEAT {
                        if let Some(got) = ksw::extend_straight(ksw, opt, q, t, x.w, x.bonus, x.h0) {
                            seqs.truncate(from);
                            walk.job_feed(j, opt, l_query, got);
                            continue;
                        }
                    }
                    asks.push(lanes::Ask {
                        query: x.query, qlen: x.qlen, target: x.target, tlen: x.tlen, h0: x.h0, w, bonus: x.bonus, give_up: x.give_up,
                    });
                    wants.push(x);
                    owners.push((r as u32, j as u32));
                    walk.jobs[j].queued = true;
                    j += 1;
                    continue;
                }
                if j != real {
                    seqs.truncate(from);
                    walk.jobs[j].alone = true;
                    j += 1;
                    continue;
                }
                let got = ksw::extend_rest(ksw, opt, q, t, x.w, x.bonus, x.h0, x.give_up);
                seqs.truncate(from);
                walk.job_feed(j, opt, l_query, got);
            }
            if walk.jobs[real].side != Side::Done {
                return false;
            }
        }
        // 先算着的有些还排着队，用不上了。以前排的都已经交回，所以只有这一次加在末尾的
        seqs.truncate(seqs_before);
        asks.truncate(asks_before);
        wants.truncate(asks_before);
        owners.truncate(asks_before);
        true
    }

    /// 算出攒着的延伸，结果交回各份 `walks`
    pub fn solve(&mut self, opt: &MemOpt, walks: &mut [Walk], ksw: &mut KswBuf) {
        let Waves { seqs, asks, wants, owners, order, space, .. } = self;
        let mut feed = |k: usize, got: Extension| {
            let (r, j) = (owners[k].0 as usize, owners[k].1 as usize);
            let l_query = walks[r].l_query;
            walks[r].job_feed(j, opt, l_query, got);
        };
        if asks.len() < FEW {
            for (k, x) in wants.iter().enumerate() {
                let (q, t) = (&seqs[x.query..x.query + x.qlen as usize], &seqs[x.target..x.target + x.tlen as usize]);
                feed(k, ksw::extend_rest(ksw, opt, q, t, x.w, x.bonus, x.h0, x.give_up));
            }
        } else {
            // 长度相近的放在一批
            order.clear();
            order.extend(0..asks.len() as u32);
            order.sort_unstable_by_key(|&k| asks[k as usize].qlen);
            let mut batch = [asks[0]; lanes::LANES];
            let mut got = [[0i32; 6]; lanes::LANES];
            for chunk in order.chunks(lanes::LANES) {
                for (l, &k) in chunk.iter().enumerate() {
                    batch[l] = asks[k as usize];
                }
                lanes::extend(space, seqs, &batch[..chunk.len()], opt.a, opt.b, costs(opt), &mut got[..chunk.len()]);
                for (l, &k) in chunk.iter().enumerate() {
                    feed(k as usize, answer(got[l]));
                }
            }
        }
        seqs.clear();
        asks.clear();
        wants.clear();
        owners.clear();
    }
}

fn costs(opt: &MemOpt) -> wide::Costs {
    wide::Costs { oe_del: opt.o_del + opt.e_del, e_del: opt.e_del, oe_ins: opt.o_ins + opt.e_ins, e_ins: opt.e_ins, zdrop: opt.zdrop }
}
