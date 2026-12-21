//! bwt.c：FM-index 的查询。
//!
//! .bwt 文件每 128 个碱基一块：4 个 u64 是之前各碱基的累计数，4 个 u64 存 2-bit 碱基。
//! 加载时边读边转成 `rank` 的布局。外面只用 `finder` 和 `locate`。
//!
//! .sa 每 32 行才存一个坐标，查其余的行平均要走十几步。`bwa dense-sa` 另写一个更密的 .dsa，有它就不读 .sa：
//! 8 个 u64（标记、primary、seq_len、间隔、各碱基的累计数），然后是每个采样的低 32 位，序列长到需要时再加上
//! 每个采样的高 8 位。内容就是 `rank::Samples`。

use std::fs::{self, File};
use std::io::Write as _;
use std::mem::MaybeUninit;
use std::os::unix::fs::FileExt;

use crate::hugepage;
use crate::mems::{self, Finder, Kmers, MAX_KMER};
use crate::out;
use crate::rank::{Block, Rank, Samples};
use crate::refseq::RefSeq;
use crate::sched;

pub struct FmIndex {
    rank: Rank,
    sa: Samples,
    kmers: Kmers,
}

/// .dsa 的开头
const DENSE: u64 = u64::from_le_bytes(*b"BWARTSA1");
/// 加载时每次处理这么多个字
const CHUNK: usize = 1 << 17;

/// 从文件第 `at` 字节起读满 `to`，它的元素是整数。`slack` 是末尾允许缺的字节数（.bwt 以 u32 计长），缺的补 0
pub fn read_words<T>(file: &File, at: usize, to: &mut [MaybeUninit<T>], slack: usize) {
    let n = to.len() * std::mem::size_of::<T>();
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
    Samples(usize, &'a mut [MaybeUninit<u32>], &'a mut [MaybeUninit<u8>]),
    /// .dsa 的一段，从第几个字节起
    Low(usize, &'a mut [MaybeUninit<u32>]),
    High(usize, &'a mut [MaybeUninit<u8>]),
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

/// 坐标加一最大是 seq_len，32 位放不放得下
fn needs_high(seq_len: u64) -> bool {
    seq_len >> 32 != 0
}

/// 打开 .dsa，返回文件和采样间隔的对数。没有，或者不是由这个索引生成的，就不用
fn open_dense(prefix: &str, primary: u64, l2: &[u64; 5]) -> Option<(File, u32)> {
    let path = format!("{prefix}.dsa");
    let file = File::open(&path).ok()?;
    let size = file.metadata().map(|m| m.len()).unwrap_or(0);
    let mut head = vec![0; 8];
    if size >= 64 {
        refill(&file, 0, 8, 0, &mut head);
    }
    let (seq_len, interval) = (l2[4], head[3]);
    let shift = interval.trailing_zeros();
    let same = head[..3] == [DENSE, primary, seq_len] && head[4..] == l2[1..] && interval.is_power_of_two() && shift < 32;
    if !same || size != 64 + ((seq_len >> shift) + 1) * if needs_high(seq_len) { 5 } else { 4 } {
        if out::verbose() >= 2 {
            eprintln!("[W::bwt_restore_sa] '{path}' does not belong to this index, ignored");
        }
        return None;
    }
    Some((file, shift))
}

fn inconsistent(what: &str) -> ! {
    eprintln!("[bwt_restore_sa] SA-BWT inconsistency: {what} is not the same. Abort!");
    std::process::abort();
}

/// 建长度为 k 的起始表
fn kmers(rank: &Rank, k: usize, n_threads: usize) -> Kmers {
    let mut table = mems::singles(rank);
    for _ in 2..k {
        table = longer(&table, n_threads, |from, to| mems::prepend_u64(rank, from, to));
    }
    let starts = if k == 1 {
        table.iter().map(|&row| row as u32).collect()
    } else {
        longer(&table, n_threads, |from, to| mems::prepend_u32(rank, from, to))
    };
    Kmers::new(rank, k, starts, &table, 32)
}

/// 由长为 k-1 的表做出长为 k 的：`prepend` 把一段里的每一项前面各加四种碱基，分别写到四处
fn longer<T, F>(table: &[u64], n_threads: usize, prepend: F) -> Vec<T>
where
    T: Copy + Send,
    F: Fn(&[u64], &mut [&mut [MaybeUninit<T>]; 4]) + Sync,
{
    const PART: usize = 1 << 12;
    let n = table.len();
    // 末尾还要放一项
    let mut next: Vec<T> = hugepage::with_capacity(n * 4 + 1);
    let (a, rest) = next.spare_capacity_mut()[..n * 4].split_at_mut(n);
    let (b, rest) = rest.split_at_mut(n);
    let (c, d) = rest.split_at_mut(n);
    let mut to = a.chunks_mut(PART).zip(b.chunks_mut(PART)).zip(c.chunks_mut(PART).zip(d.chunks_mut(PART)));
    let mut parts: Vec<_> = table
        .chunks(PART)
        .map(|from| {
            let ((a, b), (c, d)) = to.next().unwrap();
            (from, [a, b, c, d])
        })
        .collect();
    // 短的表不值得开线程
    let n_threads = if parts.len() < 16 { 1 } else { n_threads };
    sched::for_each(&mut vec![(); n_threads], &mut parts, 1, |_, _, part| {
        let (from, to) = &mut part[0];
        prepend(from, to);
    });
    drop(parts);
    unsafe { next.set_len(n * 4) };
    next
}

impl FmIndex {
    /// `dense` 表示有 .dsa 就用它；`longest` 是起始表的 k 的上限，要不超过种子的最短长度
    pub fn load(prefix: &str, n_threads: usize, dense: bool, longest: usize) -> FmIndex {
        let (bwt, size) = open(&format!("{prefix}.bwt"));
        let mut head = Vec::new();
        refill(&bwt, 0, 5, 0, &mut head);
        let primary = head[0];
        let l2 = [0, head[1], head[2], head[3], head[4]];
        let seq_len = l2[4];
        // 查询可能读到最后一个不完整的块，补齐它
        let n_blocks = (seq_len >> 7) as usize + 1;
        let there = ((size - 40 + 7) / 8).min(n_blocks * 8);

        let wide = needs_high(seq_len);
        let found = if dense { open_dense(prefix, primary, &l2) } else { None };
        let is_dense = found.is_some();
        let (samples, shift) = found.unwrap_or_else(|| {
            let (samples, _) = open(&format!("{prefix}.sa"));
            refill(&samples, 0, 7, 0, &mut head);
            if head[0] != primary {
                inconsistent("primary");
            }
            if head[6] != seq_len {
                inconsistent("seq_len");
            }
            (samples, head[5].trailing_zeros())
        });
        let n_samples = (seq_len >> shift) as usize + 1;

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
        let mut low: Vec<u32> = hugepage::with_capacity(n_samples);
        let mut high: Vec<u8> = hugepage::with_capacity(if wide { n_samples } else { 0 });
        let mut tasks: Vec<Task> = Vec::new();
        for (i, to) in blocks.spare_capacity_mut()[..n_blocks * 2].chunks_mut(CHUNK / 4).enumerate() {
            tasks.push(Task::Blocks(i * (CHUNK / 8), to));
        }
        let (lows, highs) = (&mut low.spare_capacity_mut()[..n_samples], &mut high.spare_capacity_mut()[..]);
        let highs = if wide { &mut highs[..n_samples] } else { &mut [] };
        if is_dense {
            for (i, to) in lows.chunks_mut(CHUNK * 2).enumerate() {
                tasks.push(Task::Low(64 + i * CHUNK * 8, to));
            }
            for (i, to) in highs.chunks_mut(CHUNK * 8).enumerate() {
                tasks.push(Task::High(64 + n_samples * 4 + i * CHUNK * 8, to));
            }
        } else {
            let mut highs = highs.chunks_mut(CHUNK);
            for (i, to) in lows.chunks_mut(CHUNK).enumerate() {
                tasks.push(Task::Samples(i * CHUNK, to, highs.next().unwrap_or(&mut [])));
            }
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
            Task::Samples(from, low, high) => {
                // 文件里没有第 0 行，前面正好是 seq_len，换成 -1
                refill(&samples, 48 + *from * 8, low.len(), 0, words);
                if *from == 0 {
                    words[0] = u64::MAX;
                }
                for (to, &at) in low.iter_mut().zip(words.iter()) {
                    to.write(at.wrapping_add(1) as u32);
                }
                for (to, &at) in high.iter_mut().zip(words.iter()) {
                    to.write((at.wrapping_add(1) >> 32) as u8);
                }
            }
            Task::Low(from, to) => read_words(&samples, *from, &mut to[..], 0),
            Task::High(from, to) => read_words(&samples, *from, &mut to[..], 0),
        });
        drop(tasks);
        unsafe {
            blocks.set_len(n_blocks * 2);
            low.set_len(n_samples);
            high.set_len(if wide { n_samples } else { 0 });
        }
        rank.blocks = blocks;

        // 去掉两个碱基以后平均还有几处，这样查一次多半就够；建表时 BWT 只顺着读一遍，不慢
        let mut k = 1;
        while k < longest.min(MAX_KMER) && 2u64 << (2 * (k - 1)) <= seq_len {
            k += 1;
        }
        let kmers = kmers(&rank, k, n_threads);
        FmIndex { rank, sa: Samples { shift, low, high }, kmers }
    }

    /// 种子搜索要用的各部分
    pub fn finder<'a>(&'a self, refseq: &'a RefSeq) -> Finder<'a> {
        Finder {
            rank: &self.rank,
            kmers: &self.kmers,
            sa: &self.sa,
            pac: &refseq.pac,
            l_pac: refseq.l_pac as u64,
        }
    }

    /// bwt_sa：把后缀数组的行号原地换成双链坐标；最高位为 1 的已经是坐标
    pub fn locate(&self, rows: &mut [u64]) {
        std::hint::black_box(self.rank.locate(rows, &self.sa));
    }

    /// 每 2^shift 行取一个采样，写成 .dsa；返回文件的字节数
    pub fn write_dense(&self, prefix: &str, shift: u32, n_threads: usize) -> std::io::Result<u64> {
        let seq_len = self.rank.l2[4];
        let n = (seq_len >> shift) as usize + 1;
        let mut low = vec![0u32; n];
        let mut high = vec![0u8; if needs_high(seq_len) { n } else { 0 }];
        const PART: usize = 1 << 14;
        let mut highs = high.chunks_mut(PART);
        let mut parts: Vec<_> = low.chunks_mut(PART).map(|low| (low, highs.next().unwrap_or(&mut []))).collect();
        let mut buffers: Vec<Vec<u64>> = (0..n_threads).map(|_| Vec::new()).collect();
        sched::for_each(&mut buffers, &mut parts, 1, |rows, i, part| {
            let (low, high) = &mut part[0];
            rows.clear();
            rows.extend((0..low.len()).map(|j| ((i * PART + j) as u64) << shift));
            self.locate(rows);
            for (to, &at) in low.iter_mut().zip(rows.iter()) {
                *to = at.wrapping_add(1) as u32;
            }
            for (to, &at) in high.iter_mut().zip(rows.iter()) {
                *to = (at.wrapping_add(1) >> 32) as u8;
            }
        });
        drop(parts);

        // 写完再改名，免得中断后留下半个文件
        let (path, unfinished) = (format!("{prefix}.dsa"), format!("{prefix}.dsa.tmp"));
        let mut file = File::create(&unfinished)?;
        let l2 = self.rank.l2;
        let head = [DENSE, self.rank.primary, seq_len, 1 << shift, l2[1], l2[2], l2[3], l2[4]];
        for x in head {
            file.write_all(&x.to_le_bytes())?;
        }
        file.write_all(unsafe { std::slice::from_raw_parts(low.as_ptr() as *const u8, n * 4) })?;
        file.write_all(&high)?;
        drop(file);
        fs::rename(&unfinished, &path)?;
        Ok(64 + n as u64 * 4 + high.len() as u64)
    }
}
