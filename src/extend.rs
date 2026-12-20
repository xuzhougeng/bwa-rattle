//! 把链延伸成比对区域：bwamem.c 的 mem_flt_chained_seeds 和 mem_chain2aln。

use crate::chain::{ChainBuf, Seed};
use crate::ksort;
use crate::ksw;
use crate::mathx::{c_int, log};
use crate::opts::MemOpt;
use crate::out::{self, debug, debug_bases};
use crate::overlap::Spans;
use crate::refseq::RefSeq;
use crate::region::Region;
use crate::scratch::AlignBuf;

const SHORT_EXT: i32 = 50;
const SHORT_LEN: i32 = 200;
const HSP_COEF: f32 = 1.1;
const MINSC_COEF: f32 = 5.5;
const SEEDSW_COEF: f32 = 0.05;
const MAX_BAND_TRY: i32 = 2;

/// mem_seed_sw：种子附近的局部比对得分；种子够长不必检验时为 -1
fn seed_score(opt: &MemOpt, refseq: &RefSeq, query: &[u8], s: &Seed, buf: &mut AlignBuf) -> i32 {
    if s.len >= SHORT_LEN {
        return -1;
    }
    let l_pac = refseq.l_pac;
    let qb = (s.qbeg - SHORT_EXT).max(0);
    let qe = (s.qbeg + s.len + SHORT_EXT).min(query.len() as i32);
    let end = s.rbeg + s.len as i64;
    let mid = (s.rbeg + end) >> 1;
    let mut rb = (s.rbeg - SHORT_EXT as i64).max(0);
    let mut re = (end + SHORT_EXT as i64).min(l_pac << 1);
    if rb < l_pac && l_pac < re {
        if mid < l_pac {
            re = l_pac;
        } else {
            rb = l_pac;
        }
    }
    if qe - qb >= SHORT_LEN || re - rb >= SHORT_LEN as i64 {
        return -1;
    }
    refseq.fetch_seq(rb, mid, re, &mut buf.rseq);
    ksw::local_score(&mut buf.ksw, opt, &query[qb as usize..qe as usize], &buf.rseq)
}

/// mem_flt_chained_seeds：read 较长时，去掉附近比对不起来的种子
pub fn filter_seeds(opt: &MemOpt, refseq: &RefSeq, query: &[u8], chains: &mut ChainBuf, buf: &mut AlignBuf) {
    let l_query = query.len() as i32;
    let min_l = if opt.min_chain_weight != 0 {
        (HSP_COEF * opt.min_chain_weight as f32) as f64
    } else {
        MINSC_COEF as f64 * log(l_query as f64)
    };
    let min_score = c_int(opt.a as f64 * min_l + 0.499);
    if min_l > (SEEDSW_COEF * l_query as f32) as f64 {
        return;
    }
    for c in chains.chains.iter_mut() {
        let seeds = &mut chains.seeds[c.from..c.from + c.n];
        let mut k = 0;
        for j in 0..seeds.len() {
            let mut s = seeds[j];
            s.score = seed_score(opt, refseq, query, &s, buf);
            if s.score < 0 || s.score >= min_score {
                if s.score < 0 {
                    s.score = s.len * opt.a;
                }
                seeds[k] = s;
                k += 1;
            }
        }
        c.n = k;
    }
}

/// cal_max_gap：长 qlen 的序列最多能容下多长的空位
#[inline]
fn max_gap(opt: &MemOpt, qlen: i32) -> i32 {
    let l_del = c_int((qlen * opt.a - opt.o_del) as f64 / opt.e_del as f64 + 1.0);
    let l_ins = c_int((qlen * opt.a - opt.o_ins) as f64 / opt.e_ins as f64 + 1.0);
    l_del.max(l_ins).max(1).min(opt.w << 1)
}

/// 种子是否落在某个已有区域的对角线附近
fn contained_in(opt: &MemOpt, l_query: i32, s: &Seed, regions: &[Region], spans: &Spans) -> Option<usize> {
    let (qend, rend) = (s.qbeg + s.len, s.rbeg + s.len as i64);
    let mut next = 0;
    loop {
        let i = spans.around(next, s.rbeg, rend);
        if i >= regions.len() {
            return None;
        }
        next = i + 1;
        let p = &regions[i];
        if s.qbeg < p.qb || qend > p.qe {
            continue;
        }
        if (s.len - p.seedlen0) as f64 > 0.1 * l_query as f64 {
            continue; // 这个种子可能给出更好的比对
        }
        // 先看种子前面，再看后面
        for (qd, rd) in [(s.qbeg - p.qb, s.rbeg - p.rb), (p.qe - qend, p.re - rend)] {
            let w = max_gap(opt, (qd as i64).min(rd) as i32).min(p.w) as i64;
            if qd as i64 - rd < w && rd - (qd as i64) < w {
                return Some(i);
            }
        }
    }
}

/// 已延伸过的种子中，有没有与 s 重叠但不在同一对角线上的
fn has_rival(s: &Seed, seeds: &[Seed], order: &[u64]) -> bool {
    for &o in order {
        if o == 0 {
            continue;
        }
        let t = &seeds[o as u32 as usize];
        if (t.len as f64) < s.len as f64 * 0.95 {
            continue;
        }
        let dq = (t.qbeg - s.qbeg) as i64;
        let dr = t.rbeg - s.rbeg;
        if s.qbeg <= t.qbeg && s.qbeg + s.len - t.qbeg >= s.len >> 2 && dq != dr {
            return true;
        }
        if t.qbeg <= s.qbeg && t.qbeg + t.len - s.qbeg >= s.len >> 2 && dq != dr {
            return true;
        }
    }
    false
}

/// mem_chain2aln：延伸一条链里的种子，得到的区域追加到 `regions`
pub fn extend_chain(
    opt: &MemOpt,
    refseq: &RefSeq,
    query: &[u8],
    rid: i32,
    frac_rep: f32,
    seeds: &[Seed],
    buf: &mut AlignBuf,
    regions: &mut Vec<Region>,
) {
    if seeds.is_empty() {
        return;
    }
    let l_query = query.len() as i32;
    let l_pac = refseq.l_pac;

    // 可能用到的最大参考范围
    let (mut lo, mut hi) = (l_pac << 1, 0i64);
    for t in seeds {
        let rest = l_query - t.qbeg - t.len;
        lo = lo.min(t.rbeg - (t.qbeg + max_gap(opt, t.qbeg)) as i64);
        hi = hi.max(t.rbeg + t.len as i64 + (rest + max_gap(opt, rest)) as i64);
    }
    lo = lo.max(0);
    hi = hi.min(l_pac << 1);
    if lo < l_pac && l_pac < hi {
        if seeds[0].rbeg < l_pac {
            hi = l_pac;
        } else {
            lo = l_pac;
        }
    }
    let AlignBuf { ksw, rseq, rev_ref, rev_query, order, spans } = buf;
    if regions.is_empty() {
        spans.clear();
    }
    assert!(spans.len() == regions.len());
    let (lo, hi, got) = refseq.fetch_seq(lo, seeds[0].rbeg, hi, rseq);
    assert!(got == rid);

    order.clear();
    for (i, s) in seeds.iter().enumerate() {
        order.push((s.score as u64) << 32 | i as u64);
    }
    ksort::sort_u64(order);

    for k in (0..seeds.len()).rev() {
        let s = seeds[order[k] as u32 as usize];
        if let Some(i) = contained_in(opt, l_query, &s, regions, spans) {
            let p = &regions[i];
            debug!(
                "** Seed({}) [{};{},{}] is almost contained in an existing alignment [{},{}) <=> [{},{})\n",
                k, s.len, s.qbeg, s.rbeg, p.qb, p.qe, p.rb, p.re
            );
            if !has_rival(&s, seeds, &order[k + 1..]) {
                order[k] = 0; // 标记为没有延伸
                continue;
            }
            debug!("** Seed({k}) might lead to a different alignment even though it is contained. Extension will be performed.\n");
        }

        let mut a = Region::default();
        a.rid = rid;
        let mut aw = [opt.w, opt.w];
        if out::debugging() {
            let name = &refseq.contigs[rid as usize].name;
            let mut line = format!("** ---> Extending from seed({}) [{};{},{}] @ ", k, s.len, s.qbeg, s.rbeg).into_bytes();
            line.extend_from_slice(name);
            line.extend_from_slice(b" <---\n");
            out::write(&line);
        }

        let seed_score = s.len * opt.a;
        if s.qbeg != 0 {
            // 向左延伸：两条序列都反过来
            rev_query.clear();
            rev_query.extend_from_slice(&query[..s.qbeg as usize]);
            rev_query.reverse();
            rev_ref.clear();
            rev_ref.extend_from_slice(&rseq[..(s.rbeg - lo) as usize]);
            rev_ref.reverse();
            let mut prev = -1;
            let mut i = 0;
            let x = loop {
                aw[0] = opt.w << i;
                if out::debugging() {
                    debug_bases("*** Left ref:   ", rev_ref);
                    debug_bases("*** Left query: ", rev_query);
                }
                let far = (aw[0] >> 1) + (aw[0] >> 2);
                // 偏得太远就要换更宽的带重来，这一次的结果用不上，调试时才打印。这时得分已经超过初值，
                // 不会等于 prev；下一轮是最后一轮，也不再看 prev
                let give_up = if i + 1 < MAX_BAND_TRY && !out::debugging() { far } else { i32::MAX };
                let x = ksw::extend(ksw, opt, rev_query, rev_ref, aw[0], opt.pen_clip5, seed_score, give_up);
                debug!(
                    "*** Left extension: prev_score={}; score={}; bandwidth={}; max_off_diagonal_dist={}\n",
                    prev, x.score, aw[0], x.max_off
                );
                i += 1;
                if x.score == prev || x.max_off < far || i == MAX_BAND_TRY {
                    break x;
                }
                prev = x.score;
            };
            a.score = x.score;
            if x.gscore <= 0 || x.gscore <= a.score - opt.pen_clip5 {
                a.qb = s.qbeg - x.qle;
                a.rb = s.rbeg - x.tle as i64;
                a.truesc = a.score;
            } else {
                // 一直延伸到查询的开头
                a.qb = 0;
                a.rb = s.rbeg - x.gtle as i64;
                a.truesc = x.gscore;
            }
        } else {
            a.score = seed_score;
            a.truesc = seed_score;
            a.qb = 0;
            a.rb = s.rbeg;
        }

        let qe = s.qbeg + s.len;
        if qe != l_query {
            let re = s.rbeg + s.len as i64 - lo;
            let sc0 = a.score;
            let right_query = &query[qe as usize..];
            let right_ref = &rseq[re as usize..(hi - lo) as usize];
            let mut prev = sc0;
            let mut i = 0;
            let x = loop {
                aw[1] = opt.w << i;
                if out::debugging() {
                    debug_bases("*** Right ref:   ", right_ref);
                    debug_bases("*** Right query: ", right_query);
                }
                let far = (aw[1] >> 1) + (aw[1] >> 2);
                // 偏得太远就要换更宽的带重来，这一次的结果用不上，调试时才打印。这时得分已经超过初值，
                // 不会等于 prev；下一轮是最后一轮，也不再看 prev
                let give_up = if i + 1 < MAX_BAND_TRY && !out::debugging() { far } else { i32::MAX };
                let x = ksw::extend(ksw, opt, right_query, right_ref, aw[1], opt.pen_clip3, sc0, give_up);
                debug!(
                    "*** Right extension: prev_score={}; score={}; bandwidth={}; max_off_diagonal_dist={}\n",
                    prev, x.score, aw[1], x.max_off
                );
                i += 1;
                if x.score == prev || x.max_off < far || i == MAX_BAND_TRY {
                    break x;
                }
                prev = x.score;
            };
            a.score = x.score;
            if x.gscore <= 0 || x.gscore <= a.score - opt.pen_clip3 {
                a.qe = qe + x.qle;
                a.re = lo + re + x.tle as i64;
                a.truesc += a.score - sc0;
            } else {
                a.qe = l_query;
                a.re = lo + re + x.gtle as i64;
                a.truesc += x.gscore - sc0;
            }
        } else {
            a.qe = l_query;
            a.re = s.rbeg + s.len as i64;
        }
        debug!(
            "*** Added alignment region: [{},{}) <=> [{},{}); score={}; {{left,right}}_bandwidth={{{},{}}}\n",
            a.qb, a.qe, a.rb, a.re, a.score, aw[0], aw[1]
        );

        for t in seeds {
            if t.qbeg >= a.qb && t.qbeg + t.len <= a.qe && t.rbeg >= a.rb && t.rbeg + t.len as i64 <= a.re {
                a.seedcov += t.len;
            }
        }
        a.w = aw[0].max(aw[1]);
        a.seedlen0 = s.len;
        a.frac_rep = frac_rep;
        spans.push(a.rb, a.re);
        regions.push(a);
    }
}
