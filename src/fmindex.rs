//! bwt.c：FM-index 的查询。
//!
//! .bwt 文件每 128 个碱基一块：4 个 u64 是之前各碱基的累计数，4 个 u64 存 2-bit 碱基。
//! 加载时边读边转成 `rank` 的布局。外面只用 `set_intv`、`extend`、`locate`。

use std::fs::File;
use std::io::Read;

use crate::hugepage;
use crate::out;
use crate::rank::Rank;

/// 双向区间：x[0]、x[1] 是正向与反向互补的起点，x[2] 是大小；info 为 起点<<32 | 终点
#[derive(Clone, Copy, Default)]
pub struct Intv {
    pub x: [u64; 3],
    pub info: u64,
}

impl Intv {
    #[inline]
    pub fn qbeg(&self) -> i32 {
        (self.info >> 32) as i32
    }

    #[inline]
    pub fn qend(&self) -> i32 {
        self.info as i32
    }
}

pub struct FmIndex {
    rank: Rank,
    sa_shift: u32,
    sa: Vec<u64>,
}

/// 每次转换这么多个字
const CHUNK: usize = 1 << 17;

/// 读 n 个小端 u64，换掉 `words` 里 `from` 之后的内容。`slack` 是末尾允许缺的字节数（.bwt 以 u32 计长）。
fn read_words(file: &mut File, words: &mut Vec<u64>, from: usize, n: usize, slack: usize) {
    words.resize(from + n, 0);
    let bytes = unsafe { std::slice::from_raw_parts_mut(words[from..].as_mut_ptr() as *mut u8, n * 8) };
    let mut got = 0;
    while got < bytes.len() {
        // 单次系统调用最多读 2 GiB
        let to = bytes.len().min(got + (1 << 30));
        match file.read(&mut bytes[got..to]) {
            Ok(0) => break,
            Ok(k) => got += k,
            Err(e) => out::fatal(&format!("[fread] {e}")),
        }
    }
    if got + slack < n * 8 {
        out::fatal("[fread] Unexpected end of file");
    }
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

impl FmIndex {
    pub fn load(prefix: &str) -> FmIndex {
        let (mut file, size) = open(&format!("{prefix}.bwt"));
        let mut head = Vec::new();
        read_words(&mut file, &mut head, 0, 5, 0);
        let primary = head[0];
        let l2 = [0, head[1], head[2], head[3], head[4]];
        let seq_len = l2[4];
        // 查询可能读到最后一个不完整的块，补齐它
        let n_words = ((seq_len >> 7) as usize + 1) * 8;
        let mut rank = Rank { blocks: hugepage::with_capacity(n_words / 4), high: Vec::new(), region: 32, primary, l2 };
        let mut left = ((size - 40 + 7) / 8).min(n_words);
        let mut count = [0; 4];
        let mut words = Vec::new();
        while left > 0 {
            let n = left.min(CHUNK);
            read_words(&mut file, &mut words, 0, n, if n == left { 7 } else { 0 });
            words.resize((n + 7) / 8 * 8, 0);
            rank.append(&words, &mut count);
            left -= n;
        }
        while rank.blocks.len() < n_words / 4 {
            rank.append(&[0; 8], &mut count);
        }

        let (mut file, _) = open(&format!("{prefix}.sa"));
        read_words(&mut file, &mut head, 0, 7, 0);
        if head[0] != primary {
            inconsistent("primary");
        }
        if head[6] != seq_len {
            inconsistent("seq_len");
        }
        let interval = head[5];
        let n = ((seq_len + interval) / interval - 1) as usize;
        let mut sa = hugepage::with_capacity(n + 1);
        sa.push(u64::MAX);
        read_words(&mut file, &mut sa, 1, n, 0);

        FmIndex { rank, sa_shift: interval.trailing_zeros(), sa }
    }

    /// bwt_set_intv：单个碱基的区间
    #[inline]
    pub fn set_intv(&self, c: u8) -> Intv {
        let (c, l2) = (c as usize, &self.rank.l2);
        Intv { x: [l2[c] + 1, l2[3 - c] + 1, l2[c + 1] - l2[c]], info: 0 }
    }

    /// bwt_extend 的结果里碱基 c 的那一项：向后（BACK）或向前延伸一个碱基。
    /// 向前时 c 是互补链上的碱基。`info` 为 0。
    #[inline(always)]
    pub fn extend<const BACK: bool>(&self, ik: &Intv, c: usize) -> Intv {
        let [x0, x1, size] = ik.x;
        if BACK {
            Intv { x: self.rank.extend([x0, x1, size], c), info: 0 }
        } else {
            let [x1, x0, size] = self.rank.extend([x1, x0, size], c);
            Intv { x: [x0, x1, size], info: 0 }
        }
    }

    /// bwt_sa：把后缀数组的行号原地换成双链坐标
    pub fn locate(&self, rows: &mut [u64]) {
        self.rank.locate(rows, &self.sa, self.sa_shift);
    }
}
