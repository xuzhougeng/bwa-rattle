//! 批处理：fastmap.c 的流水线与 bwamem.c 的 mem_process_seqs。

use std::sync::Mutex;
use std::time::Instant;

use crate::chain;
use crate::extend;
use crate::index::Index;
use crate::opts::{self, MemOpt};
use crate::out::{self, debug};
use crate::pair::{self, InsertSize, Place};
use crate::region::{self, Patching, Region};
use crate::sam::{self, Target};
use crate::sched;
use crate::extend::Walk;
use crate::scratch::{AlignBuf, Scratch};
use crate::seqio::{self, Batch, Read, Reader};

pub struct Job<'a> {
    pub opt: &'a MemOpt,
    pub index: &'a Index,
    pub rg_id: &'a [u8],
    pub copy_comment: bool,
    pub chunk_size: i32,
    /// `-I` 指定的插入片段分布
    pub pes: Option<[InsertSize; 4]>,
    /// `-1`：读入与计算不重叠
    pub serial: bool,
}

/// 一条 read 的中间结果与最终的 SAM 文本
#[derive(Default)]
struct Work {
    regions: Vec<Region>,
    place: Place,
    sam: Vec<u8>,
}

/// mem_align1_core 的前一半：种子连成链、筛过，准备好第 k 条 read 的 `walk`。
/// 种子已经在 `scratch.located` 里，是其中第 i 条。
fn chain_read(opt: &MemOpt, index: &Index, seq: &[u8], i: usize, scratch: &mut Scratch, k: usize) {
    let refseq = &index.refseq;
    let Scratch { located, chain: chains, align, walks, .. } = scratch;
    chain::build(opt, refseq, seq, located, i, chains);
    chain::filter(opt, chains);
    extend::filter_seeds(opt, refseq, seq, chains, align);
    if out::debugging() {
        chain::print(refseq, chains);
    }
    if walks.len() <= k {
        walks.resize_with(k + 1, Walk::new);
    }
    walks[k].start(seq.len() as i32, chains);
}

/// mem_align1_core 的后一半：延伸完的区域去重
fn finish_read(opt: &MemOpt, index: &Index, seq: &[u8], mut regions: Vec<Region>, scratch: &mut Scratch) -> Vec<Region> {
    let refseq = &index.refseq;
    let align = &mut scratch.align;
    region::dedup(opt, Some(Patching { refseq, query: seq, buf: align }), &mut regions);
    if out::debugging() {
        debug!("* {} chains remain after removing duplicated chains\n", regions.len());
        for p in regions.iter() {
            debug!("** {}, [{},{}) <=> [{},{})\n", p.score, p.qb, p.qe, p.rb, p.re);
        }
    }
    for r in regions.iter_mut() {
        r.is_alt = refseq.contigs[r.rid as usize].is_alt;
    }
    regions
}

/// 第 r 份 walk 往前走；走完了就去重，结果放进 `w`，返回 true
fn step(opt: &MemOpt, index: &Index, seq: &[u8], scratch: &mut Scratch, r: usize, w: &mut Work) -> bool {
    let Scratch { align, walks, waves, .. } = scratch;
    if !waves.step(opt, &index.refseq, seq, &mut walks[r], r, &mut align.ksw) {
        return false;
    }
    let regions = walks[r].take_regions();
    w.regions = finish_read(opt, index, seq, regions, scratch);
    w.place = pair::place(opt, &w.regions);
    true
}

/// 算出攒着的延伸，等着的各条 read 接着走。`waiting` 里是（第几份 walk，组里第几条 read）
fn solve(
    opt: &MemOpt, index: &Index, group: &[Read], scratch: &mut Scratch, work: &mut [Work], waiting: &mut Vec<(usize, usize)>, free: &mut Vec<usize>,
) {
    let Scratch { align, walks, waves, .. } = scratch;
    waves.solve(opt, walks, &mut align.ksw);
    waiting.retain(|&(r, k)| {
        let done = step(opt, index, group[k].seq, scratch, r, &mut work[k]);
        if done {
            free.push(r);
        }
        !done
    });
}

fn debug_name(before: &str, name: &[u8], after: &str) {
    if out::debugging() {
        let mut line = before.as_bytes().to_vec();
        line.extend_from_slice(name);
        line.extend_from_slice(after.as_bytes());
        out::write(&line);
    }
}

/// 找种子的一组最多多少条 read、多少碱基
const SEED_READS: usize = 256;
const SEED_BASES: usize = 40000;
/// 一起延伸的一组最多是找种子的几组那么大
const WAVE: usize = 4;
/// 攒够这么多次延伸就成批算一次
const FULL: usize = 256;

/// 把一批 read 分组，返回各组的起点和最后的终点。一组最多 `most` 条，碱基数到了 `bases` 就不再加；
/// 组太大则各线程的活不匀。`paired` 时不拆开一对
fn groups(reads: &[Read], most: usize, bases: usize, paired: bool) -> Vec<usize> {
    let mut starts = vec![0];
    let (mut n, mut size) = (0, 0);
    for (i, s) in reads.iter().enumerate() {
        if (n >= most || size >= bases) && !(paired && i & 1 == 1) {
            starts.push(i);
            (n, size) = (0, 0);
        }
        n += 1;
        size += s.seq.len();
    }
    starts.push(reads.len());
    starts
}

/// 一起延伸的各组，格式同上。组大些容易凑满一批，但各线程的活会不匀，所以随剩下的碱基数变小：
/// 不超过每个线程平均还剩的 1/32，最小是找种子的一组
fn wave_groups(reads: &[Read], threads: usize) -> Vec<usize> {
    let mut starts = vec![0];
    let mut left: usize = reads.iter().map(|s| s.seq.len()).sum();
    let limit = |left: usize| (left / (threads * 32)).clamp(SEED_BASES, WAVE * SEED_BASES);
    let (mut n, mut size, mut bases) = (0, 0, limit(left));
    for (i, s) in reads.iter().enumerate() {
        if n >= bases / (SEED_BASES / SEED_READS) || size >= bases {
            starts.push(i);
            left -= size;
            (n, size, bases) = (0, 0, limit(left));
        }
        n += 1;
        size += s.seq.len();
    }
    starts.push(reads.len());
    starts
}

/// 一条 read 的 SAM 文本写完了，接到 `to` 后面，并把 `sam` 清空留给下一条。
/// 这段文本在 C 里是以 NUL 结尾的字符串：序列里的 '-' 写成 NUL，其后的内容都不会输出。
fn hand_over(sam: &mut Vec<u8>, to: &mut Vec<u8>) {
    to.extend_from_slice(seqio::until_nul(sam));
    sam.clear();
}

/// 写完的文本缓冲，留给后面的批次用：新要来的内存第一次写时很慢
struct Spare(Mutex<Vec<Vec<u8>>>);

impl Spare {
    /// 太大的不留，免得少数长读段的缓冲一直占着内存
    const LARGEST: usize = 1 << 18;

    fn take(&self, room: usize) -> Vec<u8> {
        let mut text = self.0.lock().unwrap().pop().unwrap_or_default();
        text.reserve(room);
        text
    }

    fn give_back(&self, texts: Vec<Vec<u8>>) {
        let mut spare = self.0.lock().unwrap();
        for mut text in texts {
            if text.capacity() > 0 && text.capacity() <= Spare::LARGEST {
                text.clear();
                spare.push(text);
            }
        }
    }
}

/// 给一组 read 的 SAM 文本预留的大小
fn room(reads: &[Read]) -> usize {
    reads.iter().map(|s| s.name.len() + 2 * s.seq.len() + 160).sum()
}

/// mem_process_seqs：处理一批 read，得到各条的 SAM 文本；给了 `spare` 时可能几条的拼在一起，次序不变
fn process(job: &Job, opt: &MemOpt, reads: &[Read], done: i64, scratch: &mut [Scratch], spare: Option<&Spare>) -> Vec<Work> {
    let started = Instant::now();
    let index = job.index;
    let target = &Target { opt, refseq: &index.refseq, rg_id: job.rg_id };
    let paired = opt.has(opts::F_PE);
    let mut work: Vec<Work> = Vec::new();
    work.resize_with(reads.len(), Work::default);

    // 种子按小组找；链的延伸按大组一起走，凑满成批算的延伸
    let starts = if out::debugging() { groups(reads, SEED_READS, SEED_BASES, false) } else { wave_groups(reads, scratch.len()) };
    sched::for_each_group(scratch, &mut work, &starts, |scratch, from, w| {
        let group = &reads[from..from + w.len()];
        let seqs: Vec<&[u8]> = group.iter().map(|s| s.seq).collect();
        if out::debugging() {
            scratch.located.find(opt, &index.fm, &index.refseq, &seqs);
            // 逐条走完，调试输出的次序与 C 相同
            for (k, (s, w)) in group.iter().zip(w).enumerate() {
                let after = if !paired { "' <=====\n" } else if (from + k) & 1 == 0 { "'/1 <=====\n" } else { "'/2 <=====\n" };
                debug_name("=====> Processing read '", s.name, after);
                chain_read(opt, index, s.seq, k, scratch, 0);
                let Scratch { align, walks, .. } = scratch;
                let AlignBuf { ksw, seqs, .. } = align;
                extend::extend_read(opt, &index.refseq, s.seq, &mut walks[0], ksw, seqs);
                let regions = walks[0].take_regions();
                w.regions = finish_read(opt, index, s.seq, regions, scratch);
                w.place = pair::place(opt, &w.regions);
            }
            return;
        }
        // 每条 read 先自己往前走，多数当场就走完了；要等成批延伸的留在 `waiting` 里，攒够一批再算。
        // 走完的那份 Walk 马上给下一条用，它还在缓存里
        let small = groups(group, SEED_READS, SEED_BASES, false);
        scratch.waves.prepare(opt);
        let (mut waiting, mut free) = (Vec::new(), Vec::new());
        for ends in small.windows(2) {
            let (a, b) = (ends[0], ends[1]);
            scratch.located.find(opt, &index.fm, &index.refseq, &seqs[a..b]);
            for k in a..b {
                let r = free.pop().unwrap_or(waiting.len());
                chain_read(opt, index, group[k].seq, k - a, scratch, r);
                if step(opt, index, group[k].seq, scratch, r, &mut w[k]) {
                    free.push(r);
                } else {
                    waiting.push((r, k));
                }
                while scratch.waves.waiting() >= FULL {
                    solve(opt, index, group, scratch, w, &mut waiting, &mut free);
                }
            }
        }
        while !waiting.is_empty() {
            solve(opt, index, group, scratch, w, &mut waiting, &mut free);
        }
    });
    if paired {
        let pes = match job.pes {
            Some(pes) => pes,
            None => pair::estimate(opt, index.refseq.l_pac, &mut work.iter().map(|w| w.place)),
        };
        let pes = &pes;
        // 一组里的 mate rescue 一起算
        let starts = groups(&reads[..reads.len() & !1], 256, 40000, true);
        sched::for_each_group(scratch, &mut work, &starts, |scratch, from, w| {
            let Scratch { rescues, align, sam, .. } = scratch;
            let group = &reads[from..from + w.len()];
            rescues.clear();
            for (s, w) in group.chunks_exact(2).zip(w.chunks_exact(2)) {
                rescues.add(target, pes, [&s[0], &s[1]], [&w[0].regions, &w[1].regions], &mut align.rseq);
            }
            rescues.run(opt, &mut align.ksw);
            let mut text = spare.map(|s| s.take(room(group)));
            for (i, (s, w)) in group.chunks_exact(2).zip(w.chunks_exact_mut(2)).enumerate() {
                debug_name("=====> Finalizing read pair '", s[0].name, "' <=====\n");
                let (w0, w1) = w.split_at_mut(1);
                let (w0, w1) = (&mut w0[0], &mut w1[0]);
                let id = (done >> 1) as u64 + (from / 2 + i) as u64;
                let regions = [&mut w0.regions, &mut w1.regions];
                let [sam0, sam1] = &mut *sam;
                pair::finish_pair(target, pes, id, [&s[0], &s[1]], regions, [&mut *sam0, &mut *sam1], &mut rescues.plans[i], &rescues.windows, align);
                w0.regions = Vec::new();
                w1.regions = Vec::new();
                hand_over(sam0, text.as_mut().unwrap_or(&mut w0.sam));
                hand_over(sam1, text.as_mut().unwrap_or(&mut w1.sam));
            }
            if let (Some(text), Some(first)) = (text, w.first_mut()) {
                first.sam = text;
            }
        });
    } else {
        sched::for_each_group(scratch, &mut work, &groups(reads, 64, 10000, false), |scratch, from, w| {
            let Scratch { align, sam, .. } = scratch;
            let sam = &mut sam[0];
            let mut text = spare.map(|s| s.take(room(&reads[from..from + w.len()])));
            for (i, w) in w.iter_mut().enumerate() {
                let i = from + i;
                debug_name("=====> Finalizing read '", reads[i].name, "' <=====\n");
                region::mark_primary(opt, &mut w.regions[..], done + i as i64);
                if opt.has(opts::F_PRIMARY5) {
                    region::reorder_primary5(opt, &mut w.regions[..]);
                }
                sam::write_read(target, sam, &reads[i], &w.regions, 0, None, align);
                w.regions = Vec::new();
                hand_over(sam, text.as_mut().unwrap_or(&mut w.sam));
            }
            if let (Some(text), Some(first)) = (text, w.first_mut()) {
                first.sam = text;
            }
        });
    }
    if out::verbose() >= 3 {
        let seconds = started.elapsed().as_secs_f64();
        eprintln!("[M::mem_process_seqs] Processed {} reads in {:.3} real sec", reads.len(), seconds);
    }
    work
}

/// bseq_classify：`-p` 时，相邻同名的是一对，其余是单端
fn classify(reads: &[Read]) -> [Vec<usize>; 2] {
    let (mut single, mut paired) = (Vec::new(), Vec::new());
    let mut has_last = true;
    for i in 1..reads.len() {
        if has_last {
            if reads[i].name == reads[i - 1].name {
                paired.push(i - 1);
                paired.push(i);
                has_last = false;
            } else {
                single.push(i - 1);
            }
        } else {
            has_last = true;
        }
    }
    if has_last {
        single.push(reads.len() - 1);
    }
    [single, paired]
}

/// 计算一批，返回依次要输出的文本
fn compute(job: &Job, batch: &Batch, done: i64, scratch: &mut [Scratch], spare: &Spare) -> Vec<Vec<u8>> {
    let reads = &batch.reads()[..];
    if !job.opt.has(opts::F_SMARTPE) {
        return process(job, job.opt, reads, done, scratch, Some(spare)).into_iter().map(|w| w.sam).collect();
    }
    let groups = classify(reads);
    if out::verbose() >= 3 {
        eprintln!("[M::process] {} single-end sequences; {} paired-end sequences", groups[0].len(), groups[1].len());
    }
    let mut sam: Vec<Vec<u8>> = Vec::new();
    sam.resize_with(reads.len(), Vec::new);
    let mut done = done;
    for (ids, flag) in groups.iter().zip([0, opts::F_PE]) {
        if ids.is_empty() {
            continue;
        }
        let mut opt = *job.opt;
        opt.flag = opt.flag & !opts::F_PE | flag;
        let group: Vec<Read> = ids.iter().map(|&i| reads[i]).collect();
        for (w, &i) in process(job, &opt, &group, done, scratch, None).into_iter().zip(ids) {
            sam[i] = w.sam;
        }
        done += ids.len() as i64;
    }
    sam
}

/// 写出一批的文本，缓冲收回
fn write_out(texts: Vec<Vec<u8>>, spare: &Spare) {
    for text in texts.iter().filter(|t| !t.is_empty()) {
        out::write(text);
    }
    spare.give_back(texts);
}

/// 输入文件和读入的进度
struct Input<'a> {
    first: &'a mut Reader,
    second: Option<&'a mut Reader>,
    /// 还有几个流水线线程。C 里读到空批次（文件结束，或第一条记录就有错）的线程会退出，
    /// 但另一个线程写完手上的一批之后还会接着读，所以要读到两次空批次才算结束。
    workers: i32,
}

impl Input<'_> {
    /// 读下一批。空的表示有一个线程退出了
    fn next(&mut self, job: &Job, batch: &mut Batch) {
        seqio::read_batch(job.chunk_size, self.first, self.second.as_deref_mut(), batch);
        if batch.is_empty() {
            self.workers -= 1;
            return;
        }
        if !job.copy_comment {
            batch.drop_comments();
        }
        if out::verbose() >= 3 {
            eprintln!("[M::process] read {} sequences ({} bp)...", batch.len(), batch.bases());
        }
    }
}

/// 读入、计算、输出全部数据。与 C 一样是两条流水线：一个线程写出上一批、再读下一批，同时计算当前这一批。
pub fn run(job: &Job, first: &mut Reader, second: Option<&mut Reader>) {
    let mut scratch: Vec<Scratch> = Vec::new();
    scratch.resize_with(job.opt.n_threads as usize, Scratch::new);
    let mut input = Input { first, second, workers: if job.serial { 1 } else { 2 } };
    let spare = &Spare(Mutex::new(Vec::new()));
    let mut done = 0i64;
    let (mut batch, mut next) = (Batch::new(), Batch::new());
    // 算完还没有写出的一批
    let mut finished = Vec::new();
    loop {
        if batch.is_empty() {
            write_out(std::mem::take(&mut finished), spare);
            if input.workers == 0 {
                return;
            }
            input.next(job, &mut batch);
            continue;
        }
        next.clear();
        if input.workers == 1 {
            write_out(std::mem::take(&mut finished), spare);
            finished = compute(job, &batch, done, &mut scratch, spare);
        } else {
            let (input, next, texts) = (&mut input, &mut next, std::mem::take(&mut finished));
            out::set_writing(true);
            finished = std::thread::scope(|s| {
                let moving = s.spawn(move || {
                    write_out(texts, spare);
                    out::set_writing(false);
                    input.next(job, next);
                });
                let texts = compute(job, &batch, done, &mut scratch, spare);
                moving.join().unwrap();
                texts
            });
        }
        done += batch.len() as i64;
        std::mem::swap(&mut batch, &mut next);
        if out::debugging() {
            // 调试信息和 SAM 写在同一处，要保持先后
            write_out(std::mem::take(&mut finished), spare);
        }
    }
}
