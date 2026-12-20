//! 批处理：fastmap.c 的流水线与 bwamem.c 的 mem_process_seqs。

use std::time::Instant;

use crate::chain;
use crate::extend;
use crate::index::Index;
use crate::opts::{self, MemOpt};
use crate::out::{self, debug};
use crate::pair::{self, InsertSize};
use crate::region::{self, Patching, Region};
use crate::sam::{self, Target};
use crate::sched;
use crate::scratch::Scratch;
use crate::seqio::{self, Read, Reader};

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
    sam: Vec<u8>,
}

/// mem_align1_core：一条 read 的全部比对区域
/// 种子已经在 `scratch.located` 里，是其中第 i 条。
fn align_read(opt: &MemOpt, index: &Index, seq: &[u8], i: usize, scratch: &mut Scratch) -> Vec<Region> {
    let refseq = &index.refseq;
    let Scratch { located, chain: chains, align, .. } = scratch;
    chain::build(opt, refseq, seq, located, i, chains);
    chain::filter(opt, chains);
    extend::filter_seeds(opt, refseq, seq, chains, align);
    if out::debugging() {
        chain::print(refseq, chains);
    }
    let mut regions = Vec::new();
    for (i, c) in chains.chains.iter().enumerate() {
        debug!("* ---> Processing chain({i}) <---\n");
        let seeds = &chains.seeds[c.from..c.from + c.n];
        extend::extend_chain(opt, refseq, seq, c.rid, c.frac_rep, seeds, align, &mut regions);
    }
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

fn debug_name(before: &str, name: &[u8], after: &str) {
    if out::debugging() {
        let mut line = before.as_bytes().to_vec();
        line.extend_from_slice(name);
        line.extend_from_slice(after.as_bytes());
        out::write(&line);
    }
}

/// 把一批 read 分组，返回各组的起点和最后的终点。一组最多 `most` 条，碱基数到了 `bases` 就不再加；
/// 组太大则各线程的活不匀。`paired` 时不拆开一对
fn groups(reads: &[&Read], most: usize, bases: usize, paired: bool) -> Vec<usize> {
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

/// SAM 文本在 C 里是以 NUL 结尾的字符串：序列里的 '-' 写成 NUL，其后的内容都不会输出。
/// `join` 时把一组的文本都拼到第一条里
fn tidy(work: &mut [Work], join: bool) {
    let (first, rest) = work.split_at_mut(1);
    let first = &mut first[0].sam;
    first.truncate(seqio::until_nul(first).len());
    if join {
        first.reserve(rest.iter().map(|w| w.sam.len()).sum());
    }
    for w in rest {
        let text = seqio::until_nul(&w.sam);
        if join {
            first.extend_from_slice(text);
            w.sam = Vec::new();
        } else {
            let n = text.len();
            w.sam.truncate(n);
        }
    }
}

/// mem_process_seqs：处理一批 read，得到各条的 SAM 文本；`join` 时可能几条的拼在一起，次序不变
fn process(job: &Job, opt: &MemOpt, reads: &[&Read], done: i64, scratch: &mut [Scratch], join: bool) -> Vec<Work> {
    let started = Instant::now();
    let index = job.index;
    let target = &Target { opt, refseq: &index.refseq, rg_id: job.rg_id };
    let paired = opt.has(opts::F_PE);
    let mut work: Vec<Work> = Vec::new();
    work.resize_with(reads.len(), Work::default);

    sched::for_each_group(scratch, &mut work, &groups(reads, 256, 40000, false), |scratch, from, w| {
        let group = &reads[from..from + w.len()];
        let seqs: Vec<&[u8]> = group.iter().map(|s| &s.seq[..]).collect();
        scratch.located.find(opt, &index.fm, &index.refseq, &seqs);
        for (k, (s, w)) in group.iter().zip(w).enumerate() {
            let after = if !paired { "' <=====\n" } else if (from + k) & 1 == 0 { "'/1 <=====\n" } else { "'/2 <=====\n" };
            debug_name("=====> Processing read '", &s.name, after);
            w.regions = align_read(opt, index, &s.seq, k, scratch);
        }
    });
    if paired {
        let pes = match job.pes {
            Some(pes) => pes,
            None => pair::estimate(opt, index.refseq.l_pac, &mut work.iter().map(|w| &w.regions[..])),
        };
        let pes = &pes;
        // 一组里的 mate rescue 一起算
        let starts = groups(&reads[..reads.len() & !1], 64, 20000, true);
        sched::for_each_group(scratch, &mut work, &starts, |scratch, from, w| {
            let Scratch { rescues, align, .. } = scratch;
            let group = &reads[from..from + w.len()];
            rescues.clear();
            for (s, w) in group.chunks_exact(2).zip(w.chunks_exact(2)) {
                rescues.add(target, pes, [s[0], s[1]], [&w[0].regions, &w[1].regions], &mut align.rseq);
            }
            rescues.run(opt, &mut align.ksw);
            for (i, (s, w)) in group.chunks_exact(2).zip(w.chunks_exact_mut(2)).enumerate() {
                debug_name("=====> Finalizing read pair '", &s[0].name, "' <=====\n");
                let (w0, w1) = w.split_at_mut(1);
                let (w0, w1) = (&mut w0[0], &mut w1[0]);
                let id = (done >> 1) as u64 + (from / 2 + i) as u64;
                let regions = [&mut w0.regions, &mut w1.regions];
                let sam = [&mut w0.sam, &mut w1.sam];
                pair::finish_pair(target, pes, id, [s[0], s[1]], regions, sam, &mut rescues.plans[i], align);
                w0.regions = Vec::new();
                w1.regions = Vec::new();
            }
            if !w.is_empty() {
                tidy(w, join);
            }
        });
    } else {
        sched::for_each_group(scratch, &mut work, &groups(reads, 64, 10000, false), |scratch, from, w| {
            for (i, w) in w.iter_mut().enumerate() {
                let i = from + i;
                debug_name("=====> Finalizing read '", &reads[i].name, "' <=====\n");
                region::mark_primary(opt, &mut w.regions[..], done + i as i64);
                if opt.has(opts::F_PRIMARY5) {
                    region::reorder_primary5(opt, &mut w.regions[..]);
                }
                sam::write_read(target, &mut w.sam, reads[i], &w.regions, 0, None, &mut scratch.align);
                w.regions = Vec::new();
            }
            if !w.is_empty() {
                tidy(w, join);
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
fn compute(job: &Job, reads: &[Read], done: i64, scratch: &mut [Scratch]) -> Vec<Vec<u8>> {
    if !job.opt.has(opts::F_SMARTPE) {
        let all: Vec<&Read> = reads.iter().collect();
        return process(job, job.opt, &all, done, scratch, true).into_iter().map(|w| w.sam).collect();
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
        let group: Vec<&Read> = ids.iter().map(|&i| &reads[i]).collect();
        for (w, &i) in process(job, &opt, &group, done, scratch, false).into_iter().zip(ids) {
            sam[i] = w.sam;
        }
        done += ids.len() as i64;
    }
    sam
}

/// 写出并释放算完的一批
fn write_out(finished: Option<(Vec<Read>, Vec<Vec<u8>>)>) {
    if let Some((_, texts)) = finished {
        for text in texts.iter().filter(|t| !t.is_empty()) {
            out::write(text);
        }
    }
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
    /// 下一批。空的表示有一个线程退出了
    fn next(&mut self, job: &Job) -> Vec<Read> {
        let mut reads = seqio::read_batch(job.chunk_size, self.first, self.second.as_deref_mut());
        if reads.is_empty() {
            self.workers -= 1;
            return reads;
        }
        if !job.copy_comment {
            for r in reads.iter_mut() {
                r.comment = Vec::new();
            }
        }
        if out::verbose() >= 3 {
            let size: usize = reads.iter().map(|r| r.seq.len()).sum();
            eprintln!("[M::process] read {} sequences ({} bp)...", reads.len(), size);
        }
        reads
    }
}

/// 读入、计算、输出全部数据。与 C 一样是两条流水线：一个线程写出上一批、再读下一批，同时计算当前这一批。
pub fn run(job: &Job, first: &mut Reader, second: Option<&mut Reader>) {
    let mut scratch: Vec<Scratch> = Vec::new();
    scratch.resize_with(job.opt.n_threads as usize, Scratch::new);
    let mut input = Input { first, second, workers: if job.serial { 1 } else { 2 } };
    let mut done = 0i64;
    let mut reads = Vec::new();
    // 算完还没有写出的一批
    let mut finished = None;
    loop {
        if reads.is_empty() {
            if input.workers == 0 {
                write_out(finished);
                return;
            }
            write_out(finished.take());
            reads = input.next(job);
            continue;
        }
        let (texts, next) = if input.workers == 1 {
            write_out(finished.take());
            (compute(job, &reads, done, &mut scratch), Vec::new())
        } else {
            let (input, finished) = (&mut input, finished.take());
            out::set_writing(true);
            std::thread::scope(|s| {
                let moving = s.spawn(move || {
                    write_out(finished);
                    out::set_writing(false);
                    input.next(job)
                });
                let texts = compute(job, &reads, done, &mut scratch);
                (texts, moving.join().unwrap())
            })
        };
        done += reads.len() as i64;
        finished = Some((std::mem::replace(&mut reads, next), texts));
        if out::debugging() {
            // 调试信息和 SAM 写在同一处，要保持先后
            write_out(finished.take());
        }
    }
}
