//! 每个工作线程一份的可重用内存，免得每条 read 都重新分配。

use crate::chain::{ChainBuf, Located};
use crate::extend::{Walk, Waves};
use crate::ksw::KswBuf;
use crate::pair::Rescues;

pub struct Scratch {
    pub located: Located,
    pub chain: ChainBuf,
    pub rescues: Rescues,
    pub align: AlignBuf,
    /// 一组 read 各自延伸链的进度，和成批延伸用的内存
    pub walks: Vec<Walk>,
    pub waves: Waves,
    /// 正在写的 SAM 文本，一对 read 各一份
    pub sam: [Vec<u8>; 2],
}

pub struct AlignBuf {
    pub ksw: KswBuf,
    /// 取出的参考序列
    pub rseq: Vec<u8>,
    /// 反向的查询（cigar.rs 用）
    pub rev_query: Vec<u8>,
    /// 逐条延伸时放查询和目标
    pub seqs: Vec<u8>,
}

impl Scratch {
    pub fn new() -> Scratch {
        Scratch {
            located: Located::new(),
            chain: ChainBuf::new(),
            rescues: Rescues::new(),
            sam: [Vec::new(), Vec::new()],
            align: AlignBuf { ksw: KswBuf::new(), rseq: Vec::new(), rev_query: Vec::new(), seqs: Vec::new() },
            walks: Vec::new(),
            waves: Waves::new(),
        }
    }
}
