//! 每个工作线程一份的可重用内存，免得每条 read 都重新分配。

use crate::chain::{ChainBuf, Located};
use crate::ksw::KswBuf;
use crate::overlap::Spans;
use crate::pair::Rescues;

pub struct Scratch {
    pub located: Located,
    pub chain: ChainBuf,
    pub rescues: Rescues,
    pub align: AlignBuf,
    /// 正在写的 SAM 文本，一对 read 各一份
    pub sam: [Vec<u8>; 2],
}

pub struct AlignBuf {
    pub ksw: KswBuf,
    /// 取出的参考序列
    pub rseq: Vec<u8>,
    /// 反向的参考与查询
    pub rev_ref: Vec<u8>,
    pub rev_query: Vec<u8>,
    /// 按得分排好的种子次序
    pub order: Vec<u64>,
    /// 这条 read 已有的各个区域的范围
    pub spans: Spans,
}

impl Scratch {
    pub fn new() -> Scratch {
        Scratch {
            located: Located::new(),
            chain: ChainBuf::new(),
            rescues: Rescues::new(),
            sam: [Vec::new(), Vec::new()],
            align: AlignBuf {
                ksw: KswBuf::new(),
                rseq: Vec::new(),
                rev_ref: Vec::new(),
                rev_query: Vec::new(),
                order: Vec::new(),
                spans: Spans::new(),
            },
        }
    }
}
