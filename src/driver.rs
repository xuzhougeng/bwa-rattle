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
fn align_read(opt: &MemOpt, index: &Index, seq: &[u8], scratch: &mut Scratch) -> Vec<Region> {
    let refseq = &index.refseq;
    let Scratch { chain: chains, align } = scratch;
    chain::build(opt, &index.fm, refseq, seq, chains);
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

/// mem_process_seqs：处理一批 read，返回每条的 SAM 文本
fn process(job: &Job, opt: &MemOpt, reads: &[&Read], done: i64, scratch: &mut [Scratch]) -> Vec<Work> {
    let started = Instant::now();
    let index = job.index;
    let target = &Target { opt, refseq: &index.refseq, rg_id: job.rg_id };
    let paired = opt.has(opts::F_PE);
    let mut work: Vec<Work> = Vec::new();
    work.resize_with(reads.len(), Work::default);

    if paired {
        sched::for_each(scratch, &mut work, 2, |scratch, i, w| {
            for k in 0..2 {
                let s = reads[i << 1 | k];
                debug_name("=====> Processing read '", &s.name, if k == 0 { "'/1 <=====\n" } else { "'/2 <=====\n" });
                w[k].regions = align_read(opt, index, &s.seq, scratch);
            }
        });
        let pes = match job.pes {
            Some(pes) => pes,
            None => pair::estimate(opt, index.refseq.l_pac, &mut work.iter().map(|w| &w.regions[..])),
        };
        let pes = &pes;
        sched::for_each(scratch, &mut work, 2, |scratch, i, w| {
            let (s0, s1) = (reads[i << 1], reads[i << 1 | 1]);
            debug_name("=====> Finalizing read pair '", &s0.name, "' <=====\n");
            let (w0, w1) = w.split_at_mut(1);
            let (w0, w1) = (&mut w0[0], &mut w1[0]);
            let id = (done >> 1) as u64 + i as u64;
            let regions = [&mut w0.regions, &mut w1.regions];
            let sam = [&mut w0.sam, &mut w1.sam];
            pair::finish_pair(target, pes, id, [s0, s1], regions, sam, &mut scratch.align);
            w0.regions = Vec::new();
            w1.regions = Vec::new();
        });
    } else {
        sched::for_each(scratch, &mut work, 1, |scratch, i, w| {
            debug_name("=====> Processing read '", &reads[i].name, "' <=====\n");
            w[0].regions = align_read(opt, index, &reads[i].seq, scratch);
        });
        sched::for_each(scratch, &mut work, 1, |scratch, i, w| {
            debug_name("=====> Finalizing read '", &reads[i].name, "' <=====\n");
            let Work { regions, sam } = &mut w[0];
            region::mark_primary(opt, &mut regions[..], done + i as i64);
            if opt.has(opts::F_PRIMARY5) {
                region::reorder_primary5(opt, &mut regions[..]);
            }
            sam::write_read(target, sam, reads[i], regions, 0, None, &mut scratch.align);
            w[0].regions = Vec::new();
        });
    }
    if out::verbose() >= 3 {
        let seconds = started.elapsed().as_secs_f64();
        eprintln!("[M::mem_process_seqs] Processed {} reads in {:.3} real sec", reads.len(), seconds);
    }
    work
}

/// SAM 文本在 C 里是以 NUL 结尾的字符串：序列里的 '-' 写成 NUL，其后的内容都不会输出
fn write_sam(sam: &[u8]) {
    match sam.iter().position(|&c| c == 0) {
        Some(n) => out::write(&sam[..n]),
        None => out::write(sam),
    }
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

/// 计算并输出一批
fn run_batch(job: &Job, reads: &[Read], done: i64, scratch: &mut [Scratch]) {
    if !job.opt.has(opts::F_SMARTPE) {
        let all: Vec<&Read> = reads.iter().collect();
        for w in process(job, job.opt, &all, done, scratch) {
            write_sam(&w.sam);
        }
        return;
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
        for (w, &i) in process(job, &opt, &group, done, scratch).into_iter().zip(ids) {
            sam[i] = w.sam;
        }
        done += ids.len() as i64;
    }
    for s in &sam {
        write_sam(s);
    }
}

/// 输入文件和读入的进度
struct Input<'a> {
    first: &'a mut Reader,
    second: Option<&'a mut Reader>,
    /// 还有几个流水线线程在读。C 里读到空批次（文件结束，或第一条记录就有错）的线程会退出，
    /// 但另一个线程会接着读，所以要读到两次空批次才算结束。
    workers: i32,
}

impl Input<'_> {
    /// 下一批；全部结束时为空
    fn next(&mut self, job: &Job) -> Vec<Read> {
        while self.workers > 0 {
            let mut reads = seqio::read_batch(job.chunk_size, self.first, self.second.as_deref_mut());
            if reads.is_empty() {
                self.workers -= 1;
                continue;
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
            return reads;
        }
        Vec::new()
    }
}

/// 读入、计算、输出全部数据。读下一批与处理当前一批同时进行。
pub fn run(job: &Job, first: &mut Reader, second: Option<&mut Reader>) {
    let mut scratch: Vec<Scratch> = Vec::new();
    scratch.resize_with(job.opt.n_threads as usize, Scratch::new);
    let mut input = Input { first, second, workers: if job.serial { 1 } else { 2 } };
    let mut done = 0i64;
    let mut reads = input.next(job);
    while !reads.is_empty() {
        let next = if job.serial {
            run_batch(job, &reads, done, &mut scratch);
            input.next(job)
        } else {
            let input = &mut input;
            std::thread::scope(|s| {
                let reading = s.spawn(move || input.next(job));
                run_batch(job, &reads, done, &mut scratch);
                reading.join().unwrap()
            })
        };
        done += reads.len() as i64;
        reads = next;
    }
}
