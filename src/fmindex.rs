//! bwt.c：FM-index 的查询。
//!
//! .bwt 文件每 128 个碱基一块：4 个 u64 是之前各碱基的累计数，4 个 u64 存 2-bit 碱基。
//! 加载时边读边转成 `rank` 的布局。外面只用 `finder` 和 `locate`。

use std::fs::File;
use std::mem::MaybeUninit;
use std::os::unix::fs::FileExt;

use crate::hugepage;
use crate::mems::{self, Entry, Finder, Kmers};
use crate::out;
use crate::rank::{Block, Rank};
use crate::refseq::RefSeq;
use crate::sched;

pub struct FmIndex {
    rank: Rank,
    sa_shift: u32,
    sa: Vec<u64>,
    kmers: Kmers,
}

/// 起始表最多管这么多个碱基，这时占 6 MiB；再大，建表花的时间就不划算了
const MAX_KMER: usize = 9;
/// 加载时每次处理这么多个字
const CHUNK: usize = 1 << 17;

/// 从文件第 `at` 字节起读满 `to`。`slack` 是末尾允许缺的字节数（.bwt 以 u32 计长），缺的补 0
fn read_words(file: &File, at: usize, to: &mut [MaybeUninit<u64>], slack: usize) {
    let n = to.len() * 8;
    let start = to.as_mut_ptr() as *mut u8;
    let mut got = 0;
    while got < n {
        // 只交给系统调用去写，不读其中未初始化的内容。单次最多读 2 GiB
        let rest = unsafe { std::slice::from_raw_parts_mut(start.add(got), (n - got).min(1 << 30)) };
        match file.read_at(rest, (at + got) as u64) {
            Ok(0) => break,
            Ok(k) => got += k,
            Err(e) => out::fatal(&format!("[fread] {e}")),
        }
    }
    if got + slack < n {
        out::fatal("[fread] Unexpected end of file");
    }
    unsafe { std::ptr::write_bytes(start.add(got), 0, n - got) };
}

/// 换掉 `words` 的内容
fn refill(file: &File, at: usize, n: usize, slack: usize, words: &mut Vec<u64>) {
    words.clear();
    words.reserve(n);
    read_words(file, at, &mut words.spare_capacity_mut()[..n], slack);
    unsafe { words.set_len(n) };
}

/// 加载时可以分头做的一件事，带着要填的那段内存
enum Task<'a> {
    /// 从第几块起的 .bwt
    Blocks(usize, &'a mut [MaybeUninit<Block>]),
    /// .sa 里从第几个数起
    Samples(usize, &'a mut [MaybeUninit<u64>]),
}

fn open(path: &str) -> (File, usize) {
    match File::open(path) {
        Ok(file) => {
            let size = file.metadata().map(|m| m.len()).unwrap_or(0) as usize;
            (file, size)
        }
        Err(e) => out::fatal(&format!("[bwt_restore] fail to open file '{path}' : {e}")),
    }
}

fn inconsistent(what: &str) -> ! {
    eprintln!("[bwt_restore_sa] SA-BWT inconsistency: {what} is not the same. Abort!");
    std::process::abort();
}

/// 建长度为 k 的起始表
pub fn kmers(rank: &Rank, k: usize, n_threads: usize) -> Kmers {
    const PART: usize = 1024;
    let mut table = mems::singles(rank);
    for _ in 1..k {
        let n = table.len() * 4;
        let mut longer: Vec<Entry> = hugepage::with_capacity(n);
        let mut parts: Vec<_> = table.chunks(PART).zip(longer.spare_capacity_mut()[..n].chunks_mut(PART * 4)).collect();
        // 短的表不值得开线程
        let n_threads = if parts.len() < 16 { 1 } else { n_threads };
        sched::for_each(&mut vec![(); n_threads], &mut parts, 1, |_, _, part| {
            let (from, to) = &mut part[0];
            mems::lengthen(rank, from, &mut to[..]);
        });
        drop(parts);
        unsafe { longer.set_len(n) };
        table = longer;
    }
    Kmers { k, table }
}

impl FmIndex {
    pub fn load(prefix: &str, n_threads: usize) -> FmIndex {
        let (bwt, size) = open(&format!("{prefix}.bwt"));
        let mut head = Vec::new();
        refill(&bwt, 0, 5, 0, &mut head);
        let primary = head[0];
        let l2 = [0, head[1], head[2], head[3], head[4]];
        let seq_len = l2[4];
        // 查询可能读到最后一个不完整的块，补齐它
        let n_blocks = (seq_len >> 7) as usize + 1;
        let there = ((size - 40 + 7) / 8).min(n_blocks * 8);

        let (samples, _) = open(&format!("{prefix}.sa"));
        refill(&samples, 0, 7, 0, &mut head);
        if head[0] != primary {
            inconsistent("primary");
        }
        if head[6] != seq_len {
            inconsistent("seq_len");
        }
        let interval = head[5];
        let n_samples = ((seq_len + interval) / interval - 1) as usize;

        let mut rank = Rank { blocks: Vec::new(), high: Vec::new(), region: 32, primary, l2 };
        for r in 0..(seq_len >> rank.region) as usize + 1 {
            let at = r << (rank.region - 7);
            if at * 8 + 4 <= there {
                refill(&bwt, 40 + at * 64, 4, 0, &mut head);
                rank.high.push([0, head[1] + head[2] + head[3], head[2] + head[3], head[3]]);
            } else {
                rank.high.push([0, seq_len - l2[1], seq_len - l2[2], seq_len - l2[3]]);
            }
        }
        let mut blocks: Vec<Block> = hugepage::with_capacity(n_blocks * 2);
        let mut sa: Vec<u64> = hugepage::with_capacity(n_samples + 1);
        sa.push(u64::MAX);
        let mut tasks: Vec<Task> = Vec::new();
        for (i, to) in blocks.spare_capacity_mut()[..n_blocks * 2].chunks_mut(CHUNK / 4).enumerate() {
            tasks.push(Task::Blocks(i * (CHUNK / 8), to));
        }
        for (i, to) in sa.spare_capacity_mut()[..n_samples].chunks_mut(CHUNK).enumerate() {
            tasks.push(Task::Samples(i * CHUNK, to));
        }
        let mut buffers: Vec<Vec<u64>> = (0..n_threads).map(|_| Vec::new()).collect();
        sched::for_each(&mut buffers, &mut tasks, 1, |words, _, task| match &mut task[0] {
            Task::Blocks(first, to) => {
                let (from, n) = (*first * 8, to.len() * 4);
                let n_there = there.saturating_sub(from).min(n);
                let slack = if from + n_there == there { 7 } else { 0 };
                refill(&bwt, 40 + from * 8, n_there, slack, words);
                if n_there + 8 <= n {
                    // 碱基数是 128 的倍数时，文件里可能没有最后的空块
                    words.resize(n - 8, 0);
                    words.extend([l2[1], l2[2] - l2[1], l2[3] - l2[2], seq_len - l2[3], 0, 0, 0, 0]);
                }
                words.resize(n, 0);
                rank.convert(words, *first, &mut to[..]);
            }
            Task::Samples(from, to) => read_words(&samples, 56 + *from * 8, &mut to[..], 0),
        });
        drop(tasks);
        unsafe {
            blocks.set_len(n_blocks * 2);
            sa.set_len(n_samples + 1);
        }
        rank.blocks = blocks;

        // 表的大小不超过基因组的 1/4，免得建表得不偿失
        let mut k = 1;
        while k < MAX_KMER && 4u64 << (2 * (k + 1)) <= seq_len {
            k += 1;
        }
        let kmers = kmers(&rank, k, n_threads);
        FmIndex { rank, sa_shift: interval.trailing_zeros(), sa, kmers }
    }

    /// 种子搜索要用的各部分
    pub fn finder<'a>(&'a self, refseq: &'a RefSeq) -> Finder<'a> {
        Finder {
            rank: &self.rank,
            kmers: &self.kmers,
            sa: &self.sa,
            sa_shift: self.sa_shift,
            pac: &refseq.pac,
            l_pac: refseq.l_pac as u64,
        }
    }

    /// bwt_sa：把后缀数组的行号原地换成双链坐标；最高位为 1 的已经是坐标
    pub fn locate(&self, rows: &mut [u64]) {
        self.rank.locate(rows, &self.sa, self.sa_shift);
    }
}
