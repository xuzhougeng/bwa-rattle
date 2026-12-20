//! 每个工作线程一份的可重用内存，免得每条 read 都重新分配。

use crate::chain::{ChainBuf, Located};
use crate::ksw::KswBuf;
use crate::pair::Rescues;

pub struct Scratch {
    pub located: Located,
    pub chain: ChainBuf,
    pub rescues: Rescues,
    pub align: AlignBuf,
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
}

impl Scratch {
    pub fn new() -> Scratch {
        Scratch {
            located: Located::new(),
            chain: ChainBuf::new(),
            rescues: Rescues::new(),
            align: AlignBuf {
                ksw: KswBuf::new(),
                rseq: Vec::new(),
                rev_ref: Vec::new(),
                rev_query: Vec::new(),
                order: Vec::new(),
            },
        }
    }
}
