//! bwa.c 的 bwa_gen_cigar2：已知两端时求全局比对、CIGAR、NM 和 MD。

use crate::bytes;
use crate::cnum::put_int;
use crate::ksw;
use crate::mathx::c_int;
use crate::opts::MemOpt;
use crate::out::{self, debug, debug_bases};
use crate::refseq::RefSeq;
use crate::scratch::AlignBuf;

/// CIGAR 用 BAM 编码：长度<<4 | 操作，操作依次为 MIDSH
pub struct Traced {
    pub score: i32,
    pub cigar: Vec<u32>,
    pub md: Vec<u8>,
    pub nm: i32,
}

/// 只求得分
pub fn score(opt: &MemOpt, refseq: &RefSeq, w: i32, query: &[u8], rb: i64, re: i64, buf: &mut AlignBuf) -> Option<i32> {
    prepare(refseq, query, rb, re, buf)?;
    Some(align(opt, w, None, buf, None))
}

/// `expected` 是估计的得分，只影响快慢
pub fn trace(
    opt: &MemOpt, refseq: &RefSeq, w: i32, expected: i32, query: &[u8], rb: i64, re: i64, buf: &mut AlignBuf,
) -> Option<Traced> {
    prepare(refseq, query, rb, re, buf)?;
    let mut cigar = Vec::new();
    let score = align(opt, w, Some(expected), buf, Some(&mut cigar));
    let (query, rseq) = (&buf.rev_query[..], &buf.rseq[..]);

    let names = if rb < refseq.l_pac { b"ACGTN" } else { b"TGCAN" };
    let mut md = Vec::new();
    let (mut x, mut y, mut same, mut mismatches, mut gaps) = (0usize, 0usize, 0i64, 0i32, 0i32);
    for (k, &c) in cigar.iter().enumerate() {
        let len = (c >> 4) as usize;
        match c & 0xf {
            0 => {
                let (q, r) = (&query[x..x + len], &rseq[y..y + len]);
                let mut start = 0;
                loop {
                    let i = bytes::mismatch(q, r, start);
                    same += (i - start) as i64;
                    if i == len {
                        break;
                    }
                    put_int(&mut md, same);
                    md.push(names[r[i] as usize]);
                    mismatches += 1;
                    same = 0;
                    start = i + 1;
                }
                x += len;
                y += len;
            }
            2 => {
                // 首尾的缺失之后会被去掉，不计入
                if k > 0 && k < cigar.len() - 1 {
                    put_int(&mut md, same);
                    md.push(b'^');
                    for i in 0..len {
                        md.push(names[rseq[y + i] as usize]);
                    }
                    same = 0;
                    gaps += len as i32;
                }
                y += len;
            }
            1 => {
                x += len;
                gaps += len as i32;
            }
            _ => {}
        }
    }
    put_int(&mut md, same);
    Some(Traced { score, cigar, md, nm: mismatches + gaps })
}

/// 取参考序列；在反向链上时两条都反过来，使空位总是靠左。查询放在 `rev_query`。
fn prepare(refseq: &RefSeq, query: &[u8], rb: i64, re: i64, buf: &mut AlignBuf) -> Option<()> {
    let l_pac = refseq.l_pac;
    if query.is_empty() || rb >= re || (rb < l_pac && re > l_pac) {
        return None;
    }
    refseq.get_seq(rb, re, &mut buf.rseq);
    if buf.rseq.len() as i64 != re - rb {
        return None;
    }
    buf.rev_query.clear();
    buf.rev_query.extend_from_slice(query);
    if rb >= l_pac {
        buf.rev_query.reverse();
        buf.rseq.reverse();
    }
    Some(())
}

fn align(opt: &MemOpt, limit: i32, expected: Option<i32>, buf: &mut AlignBuf, cigar: Option<&mut Vec<u32>>) -> i32 {
    let (query, rseq) = (&buf.rev_query[..], &buf.rseq[..]);
    let (l_query, rlen) = (query.len() as i32, rseq.len() as i32);
    if l_query == rlen && limit == 0 {
        if let Some(cigar) = cigar {
            cigar.push((l_query as u32) << 4);
        }
        // 参考序列里没有 N，所以相同的都是匹配
        let (mut score, mut start) = (0, 0);
        loop {
            let i = bytes::mismatch(query, rseq, start);
            score += (i - start) as i32 * opt.mat[0] as i32;
            if i == query.len() {
                return score;
            }
            score += opt.mat[rseq[i] as usize * 5 + query[i] as usize] as i32;
            start = i + 1;
        }
    }
    let half = ((l_query + 1) >> 1) * opt.mat[0] as i32;
    let max_ins = c_int((half - opt.o_ins) as f64 / opt.e_ins as f64 + 1.0);
    let max_del = c_int((half - opt.o_del) as f64 / opt.e_del as f64 + 1.0);
    let max_gap = max_ins.max(max_del).max(1);
    let diff = (rlen - l_query).abs();
    let w = max_gap.wrapping_add(diff).wrapping_add(1) >> 1;
    let w = w.min(limit).max(diff + 3);
    if out::debugging() {
        debug!("* Global bandwidth: {w}\n");
        debug_bases("* Global ref:   ", rseq);
        debug_bases("* Global query: ", query);
    }
    ksw::global(&mut buf.ksw, opt, query, rseq, w, expected, cigar)
}
