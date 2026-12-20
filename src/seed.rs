//! 种子：bwt.c 的 SMEM 搜索和 bwamem.c 的 mem_collect_intv。
//!
//! 平时用 `mems` 里的快速搜索；这里照搬 C 的写法，用于它不适用的参数，也是对拍的参照。

use crate::ksort;
use crate::mems::{Finder, Intv, Rounds};
use crate::opts::MemOpt;

/// 反复使用的内存，每个线程一份；结果在 `mem` 里
pub struct SeedBuf {
    pub mem: Vec<Intv>,
    found: Vec<Intv>,
    prev: Vec<Intv>,
    curr: Vec<Intv>,
}

impl SeedBuf {
    pub fn new() -> SeedBuf {
        SeedBuf { mem: Vec::new(), found: Vec::new(), prev: Vec::new(), curr: Vec::new() }
    }
}

/// bwt_set_intv：单个碱基的区间
fn set_intv(fm: &Finder, c: u8) -> Intv {
    let (c, l2) = (c as usize, &fm.rank.l2);
    Intv { x: [l2[c] + 1, l2[3 - c] + 1, l2[c + 1] - l2[c]], info: 0 }
}

/// bwt_extend 的结果里碱基 c 的那一项：向后（BACK）或向前延伸一个碱基。
/// 向前时 c 是互补链上的碱基。`info` 为 0。
fn extend<const BACK: bool>(fm: &Finder, ik: &Intv, c: usize) -> Intv {
    let [x0, x1, size] = ik.x;
    if BACK {
        Intv { x: fm.rank.extend([x0, x1, size], c), info: 0 }
    } else {
        let [x1, x0, size] = fm.rank.extend([x1, x0, size], c);
        Intv { x: [x0, x1, size], info: 0 }
    }
}

/// bwt_smem1：经过位置 x 的所有 SMEM，放进 `found`；返回下一次该从哪里开始
fn smem(fm: &Finder, seq: &[u8], x: usize, min_intv: u64, buf: &mut SeedBuf) -> usize {
    let (found, prev, curr) = (&mut buf.found, &mut buf.prev, &mut buf.curr);
    found.clear();
    if seq[x] > 3 {
        return x + 1;
    }
    let min_intv = min_intv.max(1);
    let mut ik = set_intv(fm, seq[x]);
    ik.info = x as u64 + 1;

    // 向前延伸，记下区间大小变化处
    curr.clear();
    let mut i = x + 1;
    while i < seq.len() {
        if seq[i] < 4 {
            let ok = extend::<false>(fm, &ik, 3 - seq[i] as usize);
            if ok.x[2] != ik.x[2] {
                curr.push(ik);
                if ok.x[2] < min_intv {
                    break;
                }
            }
            ik = ok;
            ik.info = i as u64 + 1;
        } else {
            curr.push(ik);
            break;
        }
        i += 1;
    }
    if i == seq.len() {
        curr.push(ik);
    }
    curr.reverse(); // 先处理较长的匹配
    let next = curr[0].info as usize;
    std::mem::swap(prev, curr);

    // 向后延伸，延伸不下去的就是 SMEM
    let mut i = x as i64 - 1;
    while i >= -1 {
        let c = if i < 0 || seq[i as usize] > 3 { None } else { Some(seq[i as usize] as usize) };
        curr.clear();
        for p in prev.iter() {
            let ok = match c {
                Some(c) => extend::<true>(fm, p, c),
                None => Intv { x: [0; 3], info: 0 },
            };
            if ok.x[2] < min_intv {
                if curr.is_empty() && (found.is_empty() || ((i + 1) as u64) < found[found.len() - 1].info >> 32) {
                    let mut hit = *p;
                    hit.info |= ((i + 1) as u64) << 32;
                    found.push(hit);
                }
            } else if curr.is_empty() || ok.x[2] != curr[curr.len() - 1].x[2] {
                let mut longer = ok;
                longer.info = p.info;
                curr.push(longer);
            }
        }
        if curr.is_empty() {
            break;
        }
        std::mem::swap(prev, curr);
        i -= 1;
    }
    found.reverse();
    next
}

/// bwt_seed_strategy1：从 x 起第一个足够长又足够稀有的匹配
fn seed_forward(fm: &Finder, seq: &[u8], x: usize, min_len: i32, max_intv: u64, out: &mut Vec<Intv>) -> usize {
    if seq[x] > 3 {
        return x + 1;
    }
    let mut ik = set_intv(fm, seq[x]);
    for i in x + 1..seq.len() {
        if seq[i] > 3 {
            return i + 1;
        }
        ik = extend::<false>(fm, &ik, 3 - seq[i] as usize);
        if ik.x[2] < max_intv && (i - x) as i64 >= min_len as i64 {
            if ik.x[2] > 0 {
                ik.info = (x as u64) << 32 | (i as u64 + 1);
                out.push(ik);
            }
            return i + 1;
        }
    }
    seq.len()
}

/// mem_collect_intv：对每条 read 三轮找种子，按查询坐标排序，放进 `out` 的对应项
pub fn collect(opt: &MemOpt, fm: &Finder, reads: &[&[u8]], out: &mut [Vec<Intv>], buf: &mut SeedBuf) {
    if !collect_fast(opt, fm, reads, out) {
        for (seq, out) in reads.iter().zip(out.iter_mut()) {
            collect_plain(opt, fm, seq, buf);
            std::mem::swap(out, &mut buf.mem);
        }
    }
    for mem in out {
        ksort::introsort(mem, |a, b| a.info < b.info);
    }
}

/// 用 `mems` 搜索，找到的种子与 `collect_plain` 相同，次序不同。参数不适用时返回 false
pub fn collect_fast(opt: &MemOpt, fm: &Finder, reads: &[&[u8]], out: &mut [Vec<Intv>]) -> bool {
    let l2 = &fm.rank.l2;
    let rarest = (0..4).map(|c| l2[c + 1] - l2[c]).min().unwrap();
    // 快速搜索假定单个碱基总是够多
    if opt.min_seed_len < fm.kmers.k as i32 || opt.split_width < 0 || rarest <= opt.split_width as u64 {
        return false;
    }
    for mem in out.iter_mut() {
        mem.clear();
    }
    let rounds = Rounds {
        min_len: opt.min_seed_len as usize,
        split_len: ((opt.min_seed_len as f32 * opt.split_factor) as f64 + 0.499) as i32,
        split_width: opt.split_width as u64,
        max_occ: if opt.max_mem_intv > 0 { opt.max_mem_intv as i32 as i64 as u64 } else { 0 },
    };
    std::hint::black_box(fm.collect(&rounds, reads, out));
    true
}

/// 照搬 C 的三轮搜索
pub fn collect_plain(opt: &MemOpt, fm: &Finder, seq: &[u8], buf: &mut SeedBuf) {
    let min_len = opt.min_seed_len;
    let split_len = ((min_len as f32 * opt.split_factor) as f64 + 0.499) as i32;
    buf.mem.clear();

    // 第一轮：所有 SMEM
    let mut x = 0;
    while x < seq.len() {
        if seq[x] < 4 {
            x = smem(fm, seq, x, 1, buf);
            for p in buf.found.iter() {
                if p.qend() - p.qbeg() >= min_len {
                    buf.mem.push(*p);
                }
            }
        } else {
            x += 1;
        }
    }
    // 第二轮：在长而稀有的 SMEM 中间再找
    for k in 0..buf.mem.len() {
        let p = buf.mem[k];
        let (start, end) = (p.qbeg(), p.qend());
        if end - start < split_len || p.x[2] > opt.split_width as i64 as u64 {
            continue;
        }
        smem(fm, seq, ((start + end) >> 1) as usize, p.x[2] + 1, buf);
        for p in buf.found.iter() {
            if (p.qend() - p.qbeg()) as u64 >= min_len as i64 as u64 {
                buf.mem.push(*p);
            }
        }
    }
    // 第三轮：类似 LAST 的变长种子
    if opt.max_mem_intv > 0 {
        let max_intv = opt.max_mem_intv as i32 as i64 as u64;
        let mut x = 0;
        while x < seq.len() {
            if seq[x] < 4 {
                x = seed_forward(fm, seq, x, min_len, max_intv, &mut buf.mem);
            } else {
                x += 1;
            }
        }
    }
}
