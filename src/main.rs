//! `bwa mem` 的 Rattle 实现，输出与 bwa v0.7.19（0.7.19-r1273）逐字节一致。
//!
//! 模块与 C 源码的对应关系：
//!   cli       main.c、fastmap.c 的 main_mem      opts      bwamem.c 的 mem_opt_t
//!   seqio     kseq.h、kopen.c、bwa.c 的 bseq_*   inflate   zlib 的 gzread
//!   fmindex   bwt.c                              refseq    bntseq.c
//!   index     bwa.c 的索引加载                   seed      bwamem.c 的 mem_collect_intv
//!   chain     bwamem.c 的成链与过滤              btree     kbtree.h
//!   ksw       ksw.c                              extend    bwamem.c 的 mem_chain2aln
//!   region    去重、主次标记、mapQ               cigar     bwa.c 的 bwa_gen_cigar2
//!   pair      bwamem_pair.c                      sam       SAM 输出、XA
//!   sched     kthread.c                          driver    mem_process_seqs 与批处理流水线
//!   scratch   每线程的可重用内存
//!   ksort     ksort.h                            cnum      atoi/strtod/printf/kstring
//!   mathx     log/erfc                           out       标准输出、错误退出
//!   popen     libc 的 popen                      hugepage  用大页放索引
//!
//! 计算内核是没有运行时检查的 .rt 文件，布局和算法都与 C 不同，结果相同：
//!   rank      BWT 计数和后缀数组查询    mems  种子搜索，由 `fmindex` 和 `seed` 调用
//!   slim、wide  ksw_extend2    banded  ksw_global2    striped  ksw_align2，由 `ksw` 调用
//!   bases     2-bit 参考序列的解压和比较
//! 照搬 C 的写法留在 `ksw`（*_scalar）、`ksw_plain`、`seed` 和 `fmindex_plain` 里，
//! `kernel_test`（scripts/test_kernels.sh）用随机输入逐项对拍。

mod banded;
mod bases;
mod btree;
mod chain;
mod cigar;
mod cli;
mod cnum;
mod diag;
mod driver;
mod extend;
mod flock;
mod fmindex;
mod hugepage;
mod index;
mod inflate;
mod ksort;
mod ksw;
mod mathx;
mod mems;
mod opts;
mod out;
mod pair;
mod popen;
mod rank;
mod refseq;
mod region;
mod sam;
mod sched;
mod scratch;
mod seed;
mod seqio;
mod slim;
mod striped;
mod wide;

fn main() {
    let code = cli::run();
    out::finish();
    std::process::exit(code);
}
