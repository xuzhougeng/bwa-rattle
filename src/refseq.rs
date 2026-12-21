//! bntseq.c：参考序列的 contig 表和 2-bit 压缩序列。
//!
//! 坐标约定与 bwa 相同：[0, l_pac) 是正链，[l_pac, 2*l_pac) 是反向互补链。

use std::collections::HashMap;
use std::fs::File;

use crate::bases;
use crate::cnum::{at, is_space, strtol};
use crate::fmindex;
use crate::hugepage;
use crate::out;
use crate::sched;

/// 几个线程一起读 .pac 时，一次读多少字节
const PART: usize = 1 << 20;

pub struct Contig {
    pub offset: i64,
    pub len: i32,
    pub is_alt: bool,
    pub name: Vec<u8>,
    pub anno: Vec<u8>,
}

pub struct RefSeq {
    pub l_pac: i64,
    pub contigs: Vec<Contig>,
    pub pac: Vec<u8>,
    /// 每 2^REGION 个碱基一项：这一段的起点在哪个 contig
    regions: Vec<u32>,
}

/// `RefSeq::regions` 每项管的碱基数的对数
const REGION: u32 = 16;
/// 从分段的起点往后最多逐个看这么多个 contig，再多就二分
const NEAR: usize = 4;

/// fscanf 式地读空白分隔的文本
struct Scanner<'a> {
    text: &'a [u8],
    pos: usize,
    file: &'a str,
}

impl<'a> Scanner<'a> {
    fn word(&mut self) -> &'a [u8] {
        while self.pos < self.text.len() && is_space(self.text[self.pos]) {
            self.pos += 1;
        }
        let from = self.pos;
        while self.pos < self.text.len() && !is_space(self.text[self.pos]) {
            self.pos += 1;
        }
        if from == self.pos {
            out::fatal(&format!("[bns_restore_core] Error reading {} : Unexpected end of file", self.file));
        }
        &self.text[from..self.pos]
    }

    fn number(&mut self) -> i64 {
        let word = self.word();
        let (value, end) = strtol(word, 0);
        if end != word.len() {
            out::fatal(&format!("[bns_restore_core] Parse error reading {}", self.file));
        }
        value
    }
}

fn read_text(path: &str) -> Vec<u8> {
    match std::fs::read(path) {
        Ok(text) => text,
        Err(e) => out::fatal(&format!("[bns_restore_core] fail to open file '{path}' : {e}")),
    }
}

impl RefSeq {
    /// 读 .ann、.amb、.pac，以及可能存在的 .alt
    pub fn load(prefix: &str, n_threads: usize) -> RefSeq {
        let path = format!("{prefix}.ann");
        let text = read_text(&path);
        let mut scan = Scanner { text: &text, pos: 0, file: &path };
        let l_pac = scan.number();
        let n_seqs = scan.number();
        scan.number(); // 随机种子
        let mut contigs = Vec::new();
        for _ in 0..n_seqs {
            scan.number(); // gi
            let name = scan.word().to_vec();
            let from = scan.pos;
            while at(&text, scan.pos) != b'\n' && scan.pos < text.len() {
                scan.pos += 1;
            }
            // 与 C 的 8192 字节缓冲区一致：过长的注释被截断
            let rest = &text[from..scan.pos.min(from + 8191)];
            let anno = if rest.len() > 1 && rest != b" (null)" { rest[1..].to_vec() } else { Vec::new() };
            let offset = scan.number();
            let len = scan.number() as i32;
            scan.number(); // n_ambs
            contigs.push(Contig { offset, len, is_alt: false, name, anno });
        }

        // .amb 记录参考里的 N；比对用不到，只照 bwa 检查它与 .ann 是否一致
        let path = format!("{prefix}.amb");
        let text = read_text(&path);
        let mut scan = Scanner { text: &text, pos: 0, file: &path };
        if scan.number() != l_pac || scan.number() != n_seqs {
            eprintln!("[bns_restore_core] inconsistent .ann and .amb files. Abort!");
            std::process::abort();
        }
        for _ in 0..scan.number() {
            scan.number();
            scan.number();
            scan.word();
        }

        let mut refseq = RefSeq { l_pac, contigs, pac: Vec::new(), regions: Vec::new() };
        refseq.regions = (0..=(l_pac.max(0) >> REGION)).map(|k| refseq.search(k << REGION) as u32).collect();
        refseq.load_alt(&format!("{prefix}.alt"));

        let path = format!("{prefix}.pac");
        let file = match File::open(&path) {
            Ok(file) => file,
            Err(e) => out::fatal(&format!("[bns_restore_core] fail to open file '{path}' : {e}")),
        };
        let size = (l_pac / 4 + 1) as usize;
        let mut pac: Vec<u8> = hugepage::with_capacity(size);
        let mut parts: Vec<_> = pac.spare_capacity_mut()[..size].chunks_mut(PART).enumerate().collect();
        sched::for_each(&mut vec![(); n_threads.clamp(1, parts.len())], &mut parts, 1, |_, _, part| {
            let (i, to) = &mut part[0];
            fmindex::read_words(&file, *i * PART, &mut to[..], 0);
        });
        drop(parts);
        unsafe { pac.set_len(size) };
        refseq.pac = pac;
        refseq
    }

    fn load_alt(&mut self, path: &str) {
        let Ok(text) = std::fs::read(path) else { return };
        let mut ids: HashMap<Vec<u8>, usize> = HashMap::new();
        for (i, contig) in self.contigs.iter().enumerate() {
            ids.insert(contig.name.clone(), i);
        }
        let mut i = 0;
        let mut from = 0;
        while i < text.len() {
            let c = text[i];
            if c == b'\t' || c == b'\n' || c == b'\r' {
                let name = &text[from..i];
                if at(name, 0) != b'@' {
                    if let Some(&id) = ids.get(&name.to_vec()) {
                        self.contigs[id].is_alt = true;
                    }
                }
                while i < text.len() && text[i] != b'\n' {
                    i += 1;
                }
                from = i + 1;
            } else if i - from >= 1022 {
                out::fatal("[E::bns_restore] sequence name longer than 1023 characters. Abort!");
            }
            i += 1;
        }
    }

    /// bns_depos：双链坐标换成正链坐标
    #[inline]
    pub fn depos(&self, pos: i64) -> (i64, bool) {
        if pos >= self.l_pac { ((self.l_pac << 1) - 1 - pos, true) } else { (pos, false) }
    }

    /// bns_pos2rid：正链坐标所在的 contig，即 offset 不超过 pos 的最后一个。先查分段表，从那里往后找
    pub fn pos2rid(&self, pos: i64) -> i32 {
        if pos >= self.l_pac {
            return -1;
        }
        if pos >= 0 {
            if let Some(&from) = self.regions.get((pos >> REGION) as usize) {
                let (n, mut i) = (self.contigs.len(), from as usize);
                let stop = (i + NEAR).min(n);
                while i + 1 < stop && self.contigs[i + 1].offset <= pos {
                    i += 1;
                }
                if i + 1 >= n || self.contigs[i + 1].offset > pos {
                    return i as i32;
                }
            }
        }
        self.search(pos)
    }

    /// 同上，二分查找
    fn search(&self, pos: i64) -> i32 {
        if pos >= self.l_pac {
            return -1;
        }
        let (mut left, mut mid, mut right) = (0, 0, self.contigs.len());
        while left < right {
            mid = (left + right) >> 1;
            if pos >= self.contigs[mid].offset {
                if mid == self.contigs.len() - 1 || pos < self.contigs[mid + 1].offset {
                    break;
                }
                left = mid + 1;
            } else {
                right = mid;
            }
        }
        mid as i32
    }

    /// bns_intv2rid：区间跨 contig 或跨两条链时为负
    pub fn intv2rid(&self, rb: i64, re: i64) -> i32 {
        if rb < self.l_pac && re > self.l_pac {
            return -2;
        }
        let b = self.pos2rid(self.depos(rb).0);
        let e = if rb < re { self.pos2rid(self.depos(re - 1).0) } else { b };
        if b == e { b } else { -1 }
    }

    /// bns_get_seq：取 [beg, end)，截到参考范围内；跨正反链分界时为空
    pub fn get_seq(&self, beg: i64, end: i64, seq: &mut Vec<u8>) {
        seq.clear();
        self.append_seq(beg, end, seq);
    }

    /// 同上，但追加到 `seq` 后面
    fn append_seq(&self, beg: i64, end: i64, seq: &mut Vec<u8>) {
        let (mut beg, mut end) = if end < beg { (end, beg) } else { (beg, end) };
        end = end.min(self.l_pac << 1);
        beg = beg.max(0);
        if beg < end && (beg >= self.l_pac || end <= self.l_pac) {
            assert!((self.l_pac - 1) >> 2 < self.pac.len() as i64);
            bases::unpack(&self.pac, self.l_pac as u64, beg as u64, (end - beg) as usize, seq);
        }
    }

    /// bns_fetch_seq：同上，但先截到 `mid` 所在的 contig 之内。返回实际区间和 contig 号。
    pub fn fetch_seq(&self, beg: i64, mid: i64, end: i64, seq: &mut Vec<u8>) -> (i64, i64, i32) {
        seq.clear();
        self.append_fetched(beg, mid, end, seq)
    }

    /// 同上，但追加到 `seq` 后面
    pub fn append_fetched(&self, beg: i64, mid: i64, end: i64, seq: &mut Vec<u8>) -> (i64, i64, i32) {
        let start = seq.len();
        let (beg, end) = if end < beg { (end, beg) } else { (beg, end) };
        assert!(beg <= mid && mid < end);
        let (pos, is_rev) = self.depos(mid);
        let rid = self.pos2rid(pos);
        let contig = &self.contigs[rid as usize];
        let (mut far_beg, mut far_end) = (contig.offset, contig.offset + contig.len as i64);
        if is_rev {
            (far_beg, far_end) = ((self.l_pac << 1) - far_end, (self.l_pac << 1) - far_beg);
        }
        let (beg, end) = (beg.max(far_beg), end.min(far_end));
        self.append_seq(beg, end, seq);
        assert!((seq.len() - start) as i64 == end - beg);
        (beg, end, rid)
    }
}
