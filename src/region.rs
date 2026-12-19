//! 比对区域的去重、合并、主次标记和单端 mapQ：bwamem.c 中部。

use crate::cigar;
use crate::ksort;
use crate::mathx::{c_int, hash_64, log};
use crate::opts::MemOpt;
use crate::out::{self, debug};
use crate::refseq::RefSeq;
use crate::scratch::AlignBuf;

/// mem_alnreg_t
#[derive(Clone, Copy, Default)]
pub struct Region {
    /// 参考 [rb, re)，双链坐标
    pub rb: i64,
    pub re: i64,
    /// 查询 [qb, qe)
    pub qb: i32,
    pub qe: i32,
    pub rid: i32,
    /// 局部比对得分
    pub score: i32,
    /// 这个区域实际对应的得分，可能小于 score
    pub truesc: i32,
    /// 次优得分
    pub sub: i32,
    pub alt_sc: i32,
    /// 串联重复的次优得分
    pub csub: i32,
    pub sub_n: i32,
    /// 延伸时实际用的带宽
    pub w: i32,
    pub seedcov: i32,
    /// 遮住它的区域的下标；主比对小于 0
    pub secondary: i32,
    pub secondary_all: i32,
    pub seedlen0: i32,
    pub is_alt: bool,
    pub frac_rep: f32,
    pub hash: u64,
}

const PATCH_MAX_R_BW: f32 = 0.05;
const PATCH_MIN_SC_RATIO: f32 = 0.90;
const MAPQ_COEF: f64 = 30.0;

/// 合并相邻区域时需要的序列；mate rescue 之后的去重不做合并
pub struct Patching<'a> {
    pub refseq: &'a RefSeq,
    pub query: &'a [u8],
    pub buf: &'a mut AlignBuf,
}

/// mem_patch_reg：a、b 能连成一个比对时，返回它的得分和带宽
fn patch(opt: &MemOpt, with: &mut Patching, a: &Region, b: &Region) -> Option<(i32, i32)> {
    let l_pac = with.refseq.l_pac;
    if a.rb < l_pac && b.rb >= l_pac {
        return None;
    }
    if a.qb >= b.qb || a.qe >= b.qe || a.re >= b.re {
        return None; // 不共线
    }
    let mut w = (((a.re - b.rb) - (a.qe - b.qb) as i64) as i32).abs();
    let r = (a.re - b.rb) as f64 / (b.re - a.rb) as f64 - (a.qe - b.qb) as f64 / (b.qe - a.qb) as f64;
    let r = if r > 0.0 { r } else { -r };
    if out::debugging() {
        let mut line = format!(
            "* potential hit merge between [{},{})<=>[{},{}) and [{},{})<=>[{},{}), @ ",
            a.qb, a.qe, a.rb, a.re, b.qb, b.qe, b.rb, b.re
        )
        .into_bytes();
        line.extend_from_slice(&with.refseq.contigs[a.rid as usize].name);
        line.extend_from_slice(format!("; w={}, r={}\n", w, crate::cnum::format_g4(r)).as_bytes());
        out::write(&line);
    }
    if a.re < b.rb || a.qe < b.qb {
        // 在查询或参考上没有重叠
        if w > opt.w << 1 || r >= PATCH_MAX_R_BW as f64 {
            return None;
        }
    } else if w > opt.w << 2 || r >= (PATCH_MAX_R_BW * 2.0) as f64 {
        return None;
    }
    w = (w + a.w + b.w).min(opt.w << 2);
    debug!("* test potential hit merge with global alignment; w={w}\n");
    let score = cigar::score(opt, with.refseq, w, &with.query[a.qb as usize..b.qe as usize], a.rb, b.re, with.buf)?;
    let total = (b.score + a.score) as f64;
    let q_s = c_int((b.qe - a.qb) as f64 / ((b.qe - b.qb) + (a.qe - a.qb)) as f64 * total + 0.499);
    let r_s = c_int((b.re - a.rb) as f64 / ((b.re - b.rb) + (a.re - a.rb)) as f64 * total + 0.499);
    debug!("* score={score};({q_s},{r_s})\n");
    if (score as f64 / q_s.max(r_s) as f64) < PATCH_MIN_SC_RATIO as f64 {
        return None;
    }
    if score > 0 { Some((score, w)) } else { None }
}

/// mem_sort_dedup_patch：去掉重复的区域，合并能连起来的，按得分排序
pub fn dedup(opt: &MemOpt, mut patching: Option<Patching>, a: &mut Vec<Region>) {
    if a.len() <= 1 {
        return;
    }
    let gap = opt.max_chain_gap as i64;
    ksort::introsort(a, |x, y| x.re < y.re); // 按终点排，不是起点
    for i in 1..a.len() {
        if a[i].rid != a[i - 1].rid || a[i].rb >= a[i - 1].re + gap {
            continue;
        }
        let mut j = i;
        while j > 0 {
            j -= 1;
            let (p, q) = (a[i], a[j]);
            if p.rid != q.rid || p.rb >= q.re + gap {
                break;
            }
            if q.qe == q.qb {
                continue; // 已排除
            }
            let or = q.re - p.rb;
            let oq = if q.qb < p.qb { q.qe - p.qb } else { p.qe - q.qb };
            let mr = (q.re - q.rb).min(p.re - p.rb);
            let mq = (q.qe - q.qb).min(p.qe - p.qb);
            if or as f32 > opt.mask_level_redun * mr as f32 && oq as f32 > opt.mask_level_redun * mq as f32 {
                if p.score < q.score {
                    a[i].qe = p.qb;
                    break;
                }
                a[j].qe = q.qb;
            } else if q.rb < p.rb {
                if let Some(with) = &mut patching {
                    if let Some((score, w)) = patch(opt, with, &q, &p) {
                        // 把 q 并入 p
                        let p = &mut a[i];
                        p.seedcov = p.seedcov.max(q.seedcov);
                        p.sub = p.sub.max(q.sub);
                        p.csub = p.csub.max(q.csub);
                        p.qb = q.qb;
                        p.rb = q.rb;
                        p.score = score;
                        p.truesc = score;
                        p.w = w;
                        a[j].qb = q.qe;
                    }
                }
            }
        }
    }
    a.retain(|r| r.qe > r.qb);
    ksort::introsort(a, |x, y| x.score > y.score || (x.score == y.score && (x.rb < y.rb || (x.rb == y.rb && x.qb < y.qb))));
    for i in 1..a.len() {
        if a[i].score == a[i - 1].score && a[i].rb == a[i - 1].rb && a[i].qb == a[i - 1].qb {
            a[i].qe = a[i].qb;
        }
    }
    let mut m = 1.min(a.len());
    for i in 1..a.len() {
        if a[i].qe > a[i].qb {
            a[m] = a[i];
            m += 1;
        }
    }
    a.truncate(m);
}

/// 两个区间是否有足够大的重叠
#[inline]
pub fn overlaps(opt: &MemOpt, a: &Region, b: &Region) -> bool {
    let b_max = a.qb.max(b.qb);
    let e_min = a.qe.min(b.qe);
    let min_l = (a.qe - a.qb).min(b.qe - b.qb);
    e_min > b_max && (e_min - b_max) as f32 >= min_l as f32 * opt.mask_level
}

fn mark_core(opt: &MemOpt, a: &mut [Region], z: &mut Vec<usize>) {
    let near = (opt.a + opt.b).max(opt.o_del + opt.e_del).max(opt.o_ins + opt.e_ins);
    z.clear();
    z.push(0);
    for i in 1..a.len() {
        let mut parent = None;
        for &j in z.iter() {
            if overlaps(opt, &a[j], &a[i]) {
                parent = Some(j);
                break;
            }
        }
        match parent {
            None => z.push(i),
            Some(j) => {
                let (score, is_alt) = (a[i].score, a[i].is_alt);
                let p = &mut a[j];
                if p.sub == 0 {
                    p.sub = score;
                }
                if p.score - score <= near && (p.is_alt || !is_alt) {
                    p.sub_n += 1;
                }
                a[i].secondary = j as i32;
            }
        }
    }
}

/// mem_mark_primary_se：排序并标出主次，返回非 ALT 区域的个数
pub fn mark_primary(opt: &MemOpt, a: &mut [Region], id: i64) -> usize {
    let n = a.len();
    if n == 0 {
        return 0;
    }
    let mut n_pri = 0;
    for (i, r) in a.iter_mut().enumerate() {
        r.sub = 0;
        r.alt_sc = 0;
        r.secondary = -1;
        r.secondary_all = -1;
        r.hash = hash_64(id.wrapping_add(i as i64) as u64);
        if !r.is_alt {
            n_pri += 1;
        }
    }
    ksort::introsort(a, |x, y| {
        x.score > y.score
            || (x.score == y.score && (!x.is_alt && y.is_alt || (x.is_alt == y.is_alt && x.hash < y.hash)))
    });
    let mut z: Vec<usize> = Vec::new();
    mark_core(opt, a, &mut z);
    for i in 0..n {
        a[i].secondary_all = i as i32; // 记住第一轮的名次
        if !a[i].is_alt && a[i].secondary >= 0 {
            let parent = a[a[i].secondary as usize];
            if parent.is_alt {
                a[i].alt_sc = parent.score;
            }
        }
    }
    if n_pri < n {
        if n_pri > 0 {
            ksort::introsort(a, |x, y| {
                !x.is_alt && y.is_alt
                    || (x.is_alt == y.is_alt && (x.score > y.score || (x.score == y.score && x.hash < y.hash)))
            });
        }
        let mut place = vec![0i32; n];
        for i in 0..n {
            place[a[i].secondary_all as usize] = i as i32;
        }
        for r in a.iter_mut() {
            if r.secondary >= 0 {
                r.secondary_all = place[r.secondary as usize];
                if r.is_alt {
                    r.secondary = i32::MAX;
                }
            } else {
                r.secondary_all = -1;
            }
        }
        if n_pri > 0 {
            // 只在主要组装的区域之间再标一次
            for r in a[..n_pri].iter_mut() {
                r.sub = 0;
                r.secondary = -1;
            }
            mark_core(opt, &mut a[..n_pri], &mut z);
        }
    } else {
        for r in a.iter_mut() {
            r.secondary_all = r.secondary;
        }
    }
    n_pri
}

/// mem_approx_mapq_se
pub fn mapq_se(opt: &MemOpt, a: &Region) -> i32 {
    let mut sub = if a.sub != 0 { a.sub } else { opt.min_seed_len * opt.a };
    sub = sub.max(a.csub);
    if sub >= a.score {
        return 0;
    }
    let l = ((a.qe - a.qb) as i64).max(a.re - a.rb) as i32;
    let identity = 1.0 - (l * opt.a - a.score) as f64 / (opt.a + opt.b) as f64 / l as f64;
    let mut mapq;
    if a.score == 0 {
        mapq = 0;
    } else if opt.mapq_coef_len > 0.0 {
        let mut t = if (l as f32) < opt.mapq_coef_len { 1.0 } else { opt.mapq_coef_fac as f64 / log(l as f64) };
        t *= identity * identity;
        mapq = c_int(6.02 * (a.score - sub) as f64 / opt.a as f64 * t * t + 0.499);
    } else {
        mapq = c_int(MAPQ_COEF * (1.0 - sub as f64 / a.score as f64) * log(a.seedcov as f64) + 0.499);
        if identity < 0.95 {
            mapq = c_int(mapq as f64 * identity * identity + 0.499);
        }
    }
    if a.sub_n > 0 {
        mapq = mapq.wrapping_sub(c_int(4.343 * log((a.sub_n + 1) as f64) + 0.499));
    }
    mapq = mapq.min(60).max(0);
    c_int(mapq as f64 * (1.0 - a.frac_rep as f64) + 0.499)
}

/// mem_reorder_primary5：`-5`，把查询坐标最靠前的主比对换到第一位
pub fn reorder_primary5(opt: &MemOpt, a: &mut [Region]) {
    let (mut n_pri, mut left_st, mut left_k) = (0, i32::MAX, 0usize);
    for (k, p) in a.iter().enumerate() {
        if p.secondary >= 0 || p.is_alt || p.score < opt.min_out_score {
            continue;
        }
        n_pri += 1;
        if p.qb < left_st {
            left_st = p.qb;
            left_k = k;
        }
    }
    if n_pri <= 1 {
        return;
    }
    assert!(a[0].secondary < 0);
    if left_k == 0 {
        return;
    }
    a.swap(0, left_k);
    let left = left_k as i32;
    let moved = |s: i32| if s == 0 { left } else if s == left { 0 } else { s };
    for p in a[1..].iter_mut() {
        p.secondary = moved(p.secondary);
        p.secondary_all = moved(p.secondary_all);
    }
}
