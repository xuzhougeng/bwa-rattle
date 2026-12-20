//! 加载索引：bwa.c 的 bwa_idx_load。

use std::fs::File;

use crate::fmindex::FmIndex;
use crate::out;
use crate::refseq::RefSeq;

pub struct Index {
    pub fm: FmIndex,
    pub refseq: RefSeq,
}

/// bwa_idx_infer_prefix：优先用 `<hint>.64.*`
fn infer_prefix(hint: &str) -> Option<String> {
    for prefix in [format!("{hint}.64"), hint.to_string()] {
        if File::open(&format!("{prefix}.bwt")).is_ok() {
            return Some(prefix);
        }
    }
    None
}

impl Index {
    pub fn load(hint: &[u8], n_threads: usize) -> Option<Index> {
        let hint = String::from_utf8_lossy(hint).into_owned();
        let Some(prefix) = infer_prefix(&hint) else {
            if out::verbose() >= 1 {
                eprintln!("[E::bwa_idx_load_from_disk] fail to locate the index files");
            }
            return None;
        };
        let fm = FmIndex::load(&prefix, n_threads);
        let refseq = RefSeq::load(&prefix);
        if out::verbose() >= 3 {
            let n = refseq.contigs.iter().filter(|c| c.is_alt).count();
            eprintln!("[M::bwa_idx_load_from_disk] read {n} ALT contigs");
        }
        Some(Index { fm, refseq })
    }
}
