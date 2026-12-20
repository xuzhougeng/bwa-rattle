//! ksw.c：三个动态规划内核。
//!
//!   extend   ksw_extend2，从种子向外延伸，带宽加 z-drop
//!   global   ksw_global2，带宽内的全局比对，可给出 CIGAR
//!   align    ksw_align2，条带化（striped）局部比对，用于 mate rescue 和种子过滤
//!
//! 这里是接口和标量版；向量版在 `wide` 和 `striped`。输出取决于并列得分时的取舍和条带布局，
//! 向量版保证与标量版逐字段相同，由 kernel_test 随机对拍。

use std::simd::prelude::*;

use crate::banded;
use crate::diag;
use crate::flock;
use crate::mathx::c_int;
use crate::opts::MemOpt;
use crate::slim;
use crate::striped::{self, Job, Rows, Scoring};
use crate::wide;

#[derive(Clone, Copy, Default)]
struct Cell {
    h: i32,
    e: i32,
}

/// 各内核反复使用的内存，每个线程一份
pub struct KswBuf {
    cells: Vec<Cell>,
    profile: Vec<i8>,
    trace: Vec<u8>,
    wide16: Wide<i16>,
    wide32: Wide<i32>,
    /// 末尾有余量的查询序列
    codes: Vec<u8>,
    /// 末尾有余量的参考序列
    reference: Vec<u8>,
    lanes: Vec<u8>,
    lanes16: Vec<u16>,
    bytes: Rows<u8x32>,
    words: Rows<i16x16>,
    flock: flock::Space,
}

/// 向量化延伸和全局比对的两行得分和几行草稿
struct Wide<T> {
    h: Vec<T>,
    e: Vec<T>,
    a: Vec<T>,
    t: Vec<T>,
    d: Vec<T>,
}

impl<T> Wide<T> {
    fn new() -> Wide<T> {
        Wide { h: Vec::new(), e: Vec::new(), a: Vec::new(), t: Vec::new(), d: Vec::new() }
    }
}

impl KswBuf {
    pub fn new() -> KswBuf {
        KswBuf {
            cells: Vec::new(),
            profile: Vec::new(),
            trace: Vec::new(),
            wide16: Wide::new(),
            wide32: Wide::new(),
            codes: Vec::new(),
            reference: Vec::new(),
            lanes: Vec::new(),
            lanes16: Vec::new(),
            bytes: Rows::new(),
            words: Rows::new(),
            flock: flock::Space::new(),
        }
    }
}

/// 每种参考碱基一行，每行是它与整条查询的得分
fn fill_profile(profile: &mut Vec<i8>, opt: &MemOpt, query: &[u8]) {
    profile.clear();
    for k in 0..5 {
        let mut row = [0i8; 8];
        row.copy_from_slice(&opt.mat[k * 5..k * 5 + 8]);
        for &q in query {
            profile.push(row[(q & 7) as usize]);
        }
    }
}

pub struct Extension {
    pub score: i32,
    pub qle: i32,
    pub tle: i32,
    pub gtle: i32,
    pub gscore: i32,
    pub max_off: i32,
}

/// ksw_extend2。先试能用 8 位得分的几种，不行再按得分范围选向量版或标量版；
/// 结果都相同，只是 gscore 不大于 0 或者不大于 score - end_bonus 时，它和 gtle 没有意义。
/// max_off 达到 `give_up` 时，其余字段也没有意义。
pub fn extend(
    buf: &mut KswBuf,
    opt: &MemOpt,
    query: &[u8],
    target: &[u8],
    w: i32,
    end_bonus: i32,
    h0: i32,
    give_up: i32,
) -> Extension {
    if let Some(x) = extend_diagonal(opt, query, target, w, h0) {
        return x;
    }
    if let Some(x) = extend_slim(buf, opt, query, target, w, end_bonus, h0) {
        return x;
    }
    if let Some(x) = extend_diag(buf, opt, query, target, w, end_bonus, h0, give_up) {
        return x;
    }
    match extend_wide(buf, opt, query, target, w, end_bonus, h0) {
        Some(x) => x,
        None => extend_scalar(buf, opt, query, target, w, end_bonus, h0),
    }
}

/// 只沿对角线走的延伸。
///
/// 设整条查询在对角线上比全匹配少得 loss 分。别的格子至少要付一次开空位的代价，所以
/// loss 小于这个代价时，每行的最高分都严格地在对角线上，最后一列也是，于是不必算整个矩阵。
pub fn extend_diagonal(opt: &MemOpt, query: &[u8], target: &[u8], w: i32, h0: i32) -> Option<Extension> {
    let open = (opt.o_del.checked_add(opt.e_del)?).min(opt.o_ins.checked_add(opt.e_ins)?);
    let limit = if opt.zdrop > 0 { open.min(opt.zdrop) } else { open };
    let qlen = query.len();
    if h0 <= 0 || w < 0 || opt.e_del < 0 || opt.e_ins < 0 || target.len() < qlen || qlen == 0 {
        return None;
    }
    let best = max_score(opt);
    if best <= 0 || h0 as i64 + qlen as i64 * best as i64 > i32::MAX as i64 / 2 {
        return None;
    }
    let (mut h, mut loss) = (h0, 0);
    let (mut max, mut at) = (h0, 0);
    for (i, (&q, &t)) in query.iter().zip(target).enumerate() {
        let s = opt.mat[t as usize * 5 + (q & 7) as usize] as i32;
        loss += best - s;
        h += s;
        if loss >= limit || h <= 0 {
            return None;
        }
        if h > max {
            (max, at) = (h, i + 1);
        }
    }
    Some(Extension { score: max, qle: at as i32, tle: at as i32, gtle: qlen as i32, gscore: h, max_off: 0 })
}

/// 带宽过大时收窄
fn narrowed(opt: &MemOpt, qlen: i32, w: i32, end_bonus: i32) -> i32 {
    let reach = qlen.wrapping_mul(max_score(opt)).wrapping_add(end_bonus);
    let max_ins = c_int(reach.wrapping_sub(opt.o_ins) as f64 / opt.e_ins as f64 + 1.0).max(1);
    let max_del = c_int(reach.wrapping_sub(opt.o_del) as f64 / opt.e_del as f64 + 1.0).max(1);
    w.min(max_ins).min(max_del)
}

/// 只算对角线附近的延伸；参数超出范围，或者不能确定结果与完整计算相同时返回 None
pub fn extend_slim(
    buf: &mut KswBuf,
    opt: &MemOpt,
    query: &[u8],
    target: &[u8],
    w: i32,
    end_bonus: i32,
    h0: i32,
) -> Option<Extension> {
    let best = max_score(opt);
    let bias = -(opt.mat.iter().map(|&s| s as i32).min().unwrap().min(0));
    let costs = [opt.o_del, opt.e_del, opt.o_ins, opt.e_ins];
    if h0 <= 0
        || query.is_empty()
        || best <= 0
        || costs.iter().any(|&c| c < 0 || c > 100)
        || h0 as i64 + query.len() as i64 * best as i64 + bias as i64 > 255
        || narrowed(opt, query.len() as i32, w, end_bonus) < slim::REACH
    {
        return None;
    }
    let costs = wide::Costs {
        oe_del: opt.o_del + opt.e_del,
        e_del: opt.e_del,
        oe_ins: opt.o_ins + opt.e_ins,
        e_ins: opt.e_ins,
        zdrop: opt.zdrop,
    };
    buf.codes.clear();
    buf.codes.resize(slim::MARGIN, slim::PADDING);
    buf.codes.extend(query.iter().map(|&q| q & 7));
    buf.codes.resize(query.len() + 2 * slim::MARGIN, slim::PADDING);
    let r = slim::extend(&buf.codes, target, &opt.mat, costs, best, bias, h0)?;
    Some(Extension { score: r[0], qle: r[1], tle: r[2], gtle: r[3], gscore: r[4], max_off: r[5] })
}

/// 沿反对角线推进的延伸，得分用 8 位或 16 位；参数超出范围，或者不能确定结果与完整计算相同时返回 None。
/// 哪些字段可能没有意义，同 `extend`。
pub fn extend_diag(
    buf: &mut KswBuf,
    opt: &MemOpt,
    query: &[u8],
    target: &[u8],
    w: i32,
    end_bonus: i32,
    h0: i32,
    give_up: i32,
) -> Option<Extension> {
    let costs = [opt.o_del, opt.e_del, opt.o_ins, opt.e_ins];
    if h0 <= 0
        || query.is_empty()
        || opt.a < 1
        || opt.a > 4
        || opt.b < 0
        || opt.b > 16
        || costs.iter().any(|&c| c < 0 || c > 100)
        || h0 as i64 + query.len() as i64 * 4 > 1 << 29
        || target.len() > 1 << 20
    {
        return None;
    }
    let w = narrowed(opt, query.len() as i32, w, end_bonus);
    if w < 0 || w > 1000 {
        return None;
    }
    let (codes, reference) = (&mut buf.codes, &mut buf.reference);
    codes.clear();
    codes.extend(query.iter().rev());
    codes.resize(query.len() + diag::MARGIN, diag::QUERY_PAD);
    reference.clear();
    reference.extend_from_slice(target);
    reference.resize(target.len() + diag::MARGIN, diag::TARGET_PAD);
    if codes[..query.len()].iter().chain(target).any(|&c| c > 3) {
        return None;
    }
    let costs = wide::Costs {
        oe_del: opt.o_del + opt.e_del,
        e_del: opt.e_del,
        oe_ins: opt.o_ins + opt.e_ins,
        e_ins: opt.e_ins,
        zdrop: opt.zdrop,
    };
    // 带内得分相差太大时 8 位放不下，中途会放弃
    let mut r = None;
    if w <= 127 && w * costs.e_del.max(costs.e_ins) <= 127 {
        r = diag::extend_u8(&mut buf.lanes, codes, reference, opt.a, opt.b, costs, w, h0, end_bonus, give_up);
    }
    if r.is_none() {
        r = diag::extend_u16(&mut buf.lanes16, codes, reference, opt.a, opt.b, costs, w, h0, end_bonus, give_up);
    }
    let r = r?;
    Some(Extension { score: r[0], qle: r[1], tle: r[2], gtle: r[3], gscore: r[4], max_off: r[5] })
}

/// 用 16 位或 32 位车道的延伸；参数超出它们的范围时返回 None
pub fn extend_wide(
    buf: &mut KswBuf,
    opt: &MemOpt,
    query: &[u8],
    target: &[u8],
    w: i32,
    end_bonus: i32,
    h0: i32,
) -> Option<Extension> {
    let top = h0 as i64 + query.len() as i64 * max_score(opt).max(0) as i64;
    let costs = [opt.o_del, opt.e_del, opt.o_ins, opt.e_ins];
    // 2000 远大于实际的罚分；这样 16 位车道里的所有中间值都不会溢出
    if h0 <= 0 || query.is_empty() || costs.iter().any(|&c| c < 0 || c > 2000) || top > 1 << 29 || target.len() > 1 << 17 {
        return None;
    }
    let w = narrowed(opt, query.len() as i32, w, end_bonus);
    let costs = wide::Costs {
        oe_del: opt.o_del + opt.e_del,
        e_del: opt.e_del,
        oe_ins: opt.o_ins + opt.e_ins,
        e_ins: opt.e_ins,
        zdrop: opt.zdrop,
    };
    let n = query.len() + 1 + wide::PAD;
    let mut codes = std::mem::take(&mut buf.codes);
    codes.clear();
    codes.extend_from_slice(query);
    codes.resize(n, 0);
    let padded = &codes[..query.len()];
    let r = if top <= 30000 {
        let Wide { h, e, a, t, .. } = &mut buf.wide16;
        first_row(h, e, a, t, n, query.len(), h0, costs.oe_ins, costs.e_ins, |v| v as i16);
        wide::extend_i16(h, e, a, t, padded, target, &opt.mat, costs, w, h0)
    } else {
        let Wide { h, e, a, t, .. } = &mut buf.wide32;
        first_row(h, e, a, t, n, query.len(), h0, costs.oe_ins, costs.e_ins, |v| v);
        wide::extend_i32(h, e, a, t, padded, target, &opt.mat, costs, w, h0)
    };
    buf.codes = codes;
    Some(Extension { score: r[0], qle: r[1], tle: r[2], gtle: r[3], gscore: r[4], max_off: r[5] })
}

/// 第一行：开头就插入
fn first_row<T: Copy + Default>(
    h: &mut Vec<T>,
    e: &mut Vec<T>,
    a: &mut Vec<T>,
    t: &mut Vec<T>,
    n: usize,
    qlen: usize,
    h0: i32,
    oe_ins: i32,
    e_ins: i32,
    lane: impl Fn(i32) -> T,
) {
    for row in [&mut *h, &mut *e] {
        row.clear();
        row.resize(n, T::default());
    }
    for row in [a, t] {
        if row.len() < n {
            row.resize(n, T::default());
        }
    }
    h[0] = lane(h0);
    let mut left = h0 - oe_ins;
    for j in 1..qlen + 1 {
        if left <= 0 {
            break;
        }
        h[j] = lane(left);
        left -= e_ins;
    }
}

/// 逐格计算的延伸，与 C 的写法相同
pub fn extend_scalar(
    buf: &mut KswBuf,
    opt: &MemOpt,
    query: &[u8],
    target: &[u8],
    w: i32,
    end_bonus: i32,
    h0: i32,
) -> Extension {
    let (o_del, e_del, o_ins, e_ins, zdrop) = (opt.o_del, opt.e_del, opt.o_ins, opt.e_ins, opt.zdrop);
    let (oe_del, oe_ins) = (o_del + e_del, o_ins + e_ins);
    let qlen = query.len() as i32;
    if h0 <= 0 {
        eprintln!("bwa: ksw_extend2: Assertion `h0 > 0' failed.");
        std::process::abort();
    }
    fill_profile(&mut buf.profile, opt, query);
    let profile = &buf.profile[..];
    let eh = &mut buf.cells;
    eh.clear();
    eh.resize(query.len() + 1, Cell::default());
    let eh = &mut eh[..];

    // 第一行
    eh[0].h = h0;
    eh[1].h = if h0 > oe_ins { h0 - oe_ins } else { 0 };
    let mut j = 2;
    while j <= qlen as usize && eh[j - 1].h > e_ins {
        eh[j].h = eh[j - 1].h - e_ins;
        j += 1;
    }

    let w = narrowed(opt, qlen, w, end_bonus);

    let (mut max, mut max_i, mut max_j, mut max_ie, mut gscore, mut max_off) = (h0, -1i32, -1i32, -1i32, -1i32, 0i32);
    let (mut beg, mut end) = (0i32, qlen);
    for i in 0..target.len() as i32 {
        let row_at = target[i as usize] as usize * qlen as usize;
        let row = &profile[row_at..row_at + qlen as usize];
        beg = beg.max(i - w);
        end = end.min(i + w + 1).min(qlen);
        let mut h1 = if beg == 0 { (h0 - (o_del + e_del * (i + 1))).max(0) } else { 0 };
        let (mut f, mut m, mut mj) = (0i32, 0i32, -1i32);
        if beg < end {
            let cells = &mut eh[beg as usize..end as usize];
            let scores = &row[beg as usize..end as usize];
            let mut j = beg;
            for (p, &s) in cells.iter_mut().zip(scores) {
                // 此时 p = { H(i-1,j-1), E(i,j) }，f = F(i,j)，h1 = H(i,j-1)
                let mut big_m = p.h;
                let mut e = p.e;
                p.h = h1;
                // M 与 H 分开，避免出现 100M3I3D20M 这样的 CIGAR
                big_m = if big_m != 0 { big_m + s as i32 } else { 0 };
                let h = big_m.max(e).max(f);
                h1 = h;
                mj = if m > h { mj } else { j };
                m = m.max(h);
                e = (e - e_del).max((big_m - oe_del).max(0));
                p.e = e;
                f = (f - e_ins).max((big_m - oe_ins).max(0));
                j += 1;
            }
        }
        eh[end as usize] = Cell { h: h1, e: 0 };
        if beg.max(end) == qlen {
            if gscore <= h1 {
                max_ie = i;
                gscore = h1;
            }
        }
        if m == 0 {
            break;
        }
        if m > max {
            (max, max_i, max_j) = (m, i, mj);
            max_off = max_off.max((mj - i).abs());
        } else if zdrop > 0 {
            let (di, dj) = (i - max_i, mj - max_j);
            if di > dj {
                if max - m - (di - dj) * e_del > zdrop {
                    break;
                }
            } else if max - m - (dj - di) * e_ins > zdrop {
                break;
            }
        }
        // 下一行只需要算两端非零的部分
        let mut j = beg;
        while j < end && eh[j as usize].h == 0 && eh[j as usize].e == 0 {
            j += 1;
        }
        beg = j;
        j = end;
        while j >= beg && eh[j as usize].h == 0 && eh[j as usize].e == 0 {
            j -= 1;
        }
        end = (j + 2).min(qlen);
    }
    Extension { score: max, qle: max_j + 1, tle: max_i + 1, gtle: max_ie + 1, gscore, max_off }
}

const MINUS_INF: i32 = -0x40000000;

fn push_cigar(cigar: &mut Vec<u32>, op: u32, len: u32) {
    if let Some(last) = cigar.last_mut() {
        if *last & 0xf == op {
            *last += len << 4;
            return;
        }
    }
    cigar.push(len << 4 | op);
}

/// 带宽 w 内的全局比对。给了 `cigar` 就回溯并填入（原内容清空）。
pub fn global(
    buf: &mut KswBuf,
    opt: &MemOpt,
    query: &[u8],
    target: &[u8],
    w: i32,
    mut cigar: Option<&mut Vec<u32>>,
) -> i32 {
    match global_wide(buf, opt, query, target, w, cigar.as_deref_mut()) {
        Some(score) => score,
        None => global_scalar(buf, opt, query, target, w, cigar),
    }
}

/// 用 16 位或 32 位车道的全局比对；参数超出它们的范围时返回 None
pub fn global_wide(
    buf: &mut KswBuf,
    opt: &MemOpt,
    query: &[u8],
    target: &[u8],
    w: i32,
    cigar: Option<&mut Vec<u32>>,
) -> Option<i32> {
    let (qlen, tlen) = (query.len(), target.len());
    let n = qlen.max(tlen) as i64;
    let costs = [opt.o_del, opt.e_del, opt.o_ins, opt.e_ins];
    // 终点必须在带内，否则得分是负无穷
    if qlen == 0 || tlen == 0 || costs.iter().any(|&c| c < 0 || c > 2000) || n > 1 << 17 || (w as i64) < qlen.abs_diff(tlen) as i64 {
        return None;
    }
    let w = w.min(1 << 20);
    // 走得到的格子得分不低于 -low（先开一个空位，再一路错配），不高于 high
    let worst = opt.mat[..25].iter().map(|&s| -(s as i64)).max().unwrap().max(0);
    let high = n * max_score(opt) as i64;
    let low = 2 * opt.o_del.max(opt.o_ins) as i64 + (n + 2) * (worst + opt.e_del.max(opt.e_ins) as i64);
    let narrow = high + low < 19000 && costs.iter().all(|&c| c < 1000);
    if high + low > 1 << 29 {
        return None;
    }
    let traced = cigar.is_some();
    let n_col = qlen.min(2 * w as usize + 1);
    let size = if traced { n_col * tlen + wide::PAD } else { wide::PAD };
    if buf.trace.len() < size {
        buf.trace.resize(size, 0);
    }
    let costs = banded::Costs {
        oe_del: opt.o_del + opt.e_del,
        e_del: opt.e_del,
        oe_ins: opt.o_ins + opt.e_ins,
        e_ins: opt.e_ins,
    };
    buf.codes.clear();
    buf.codes.extend_from_slice(query);
    buf.codes.resize(qlen + 1 + wide::PAD, 0);
    let (codes, trace) = (&buf.codes[..qlen], &mut buf.trace[..]);
    let score = if narrow {
        let Wide { h, e, a, t, d } = &mut buf.wide16;
        first_global_row(h, e, [a, t, d], qlen, w, opt, -20000, |v| v as i16);
        if traced {
            banded::global_i16::<true>(h, e, a, t, d, trace, n_col, codes, target, &opt.mat, costs, w)
        } else {
            banded::global_i16::<false>(h, e, a, t, d, trace, n_col, codes, target, &opt.mat, costs, w)
        }
    } else {
        let Wide { h, e, a, t, d } = &mut buf.wide32;
        first_global_row(h, e, [a, t, d], qlen, w, opt, MINUS_INF, |v| v);
        if traced {
            banded::global_i32::<true>(h, e, a, t, d, trace, n_col, codes, target, &opt.mat, costs, w)
        } else {
            banded::global_i32::<false>(h, e, a, t, d, trace, n_col, codes, target, &opt.mat, costs, w)
        }
    };
    if let Some(cigar) = cigar {
        trace_back(&buf.trace, n_col, qlen as i32, tlen as i32, w, cigar);
    }
    Some(score)
}

fn first_global_row<T: Copy + Default>(
    h: &mut Vec<T>,
    e: &mut Vec<T>,
    drafts: [&mut Vec<T>; 3],
    qlen: usize,
    w: i32,
    opt: &MemOpt,
    inf: i32,
    lane: impl Fn(i32) -> T,
) {
    let n = qlen + 1 + wide::PAD;
    for row in [&mut *h, &mut *e] {
        row.clear();
        row.resize(n, lane(inf));
    }
    for row in drafts {
        if row.len() < n {
            row.resize(n, T::default());
        }
    }
    h[0] = lane(0);
    for j in 1..qlen.min(w as usize) + 1 {
        h[j] = lane(-(opt.o_ins + opt.e_ins * j as i32));
    }
}

/// 逐格计算的全局比对，与 C 的写法相同
pub fn global_scalar(buf: &mut KswBuf, opt: &MemOpt, query: &[u8], target: &[u8], w: i32, cigar: Option<&mut Vec<u32>>) -> i32 {
    let (o_del, e_del, o_ins, e_ins) = (opt.o_del, opt.e_del, opt.o_ins, opt.e_ins);
    let (oe_del, oe_ins) = (o_del + e_del, o_ins + e_ins);
    let (qlen, tlen) = (query.len() as i32, target.len() as i32);
    let n_col = (qlen as i64).min(2 * w as i64 + 1) as usize;
    fill_profile(&mut buf.profile, opt, query);
    let profile = &buf.profile[..];
    let traced = cigar.is_some();
    if traced && buf.trace.len() < n_col * target.len() {
        buf.trace.resize(n_col * target.len(), 0);
    }
    let trace = &mut buf.trace[..];

    let eh = &mut buf.cells;
    eh.clear();
    eh.push(Cell { h: 0, e: MINUS_INF });
    for j in 1..qlen + 1 {
        eh.push(Cell { h: if j <= w { -(o_ins + e_ins * j) } else { MINUS_INF }, e: MINUS_INF });
    }
    let eh = &mut eh[..];

    for i in 0..tlen {
        let row_at = target[i as usize] as usize * qlen as usize;
        let row = &profile[row_at..row_at + qlen as usize];
        let beg = if i > w { i - w } else { 0 };
        let end = (i as i64 + w as i64 + 1).min(qlen as i64) as i32;
        let mut h1 = if beg == 0 { -(o_del + e_del * (i + 1)) } else { MINUS_INF };
        let mut f = MINUS_INF;
        if beg < end {
            let cells = &mut eh[beg as usize..end as usize];
            let scores = &row[beg as usize..end as usize];
            if traced {
                let z = &mut trace[i as usize * n_col..][..(end - beg) as usize];
                for ((p, &s), z) in cells.iter_mut().zip(scores).zip(z.iter_mut()) {
                    // 方向：低 2 位是 H 的来源（0 匹配、1 缺失、2 插入），其后各 2 位给 E 和 F
                    let m = p.h + s as i32;
                    let mut e = p.e;
                    p.h = h1;
                    let mut d = if m >= e { 0u8 } else { 1 };
                    let mut h = m.max(e);
                    if h < f {
                        d = 2;
                        h = f;
                    }
                    h1 = h;
                    let t = m - oe_del;
                    e -= e_del;
                    if e > t {
                        d |= 1 << 2;
                    } else {
                        e = t;
                    }
                    p.e = e;
                    let t = m - oe_ins;
                    f -= e_ins;
                    if f > t {
                        d |= 2 << 4;
                    } else {
                        f = t;
                    }
                    *z = d;
                }
            } else {
                for (p, &s) in cells.iter_mut().zip(scores) {
                    let m = p.h + s as i32;
                    let e = p.e;
                    p.h = h1;
                    h1 = m.max(e).max(f);
                    p.e = (e - e_del).max(m - oe_del);
                    f = (f - e_ins).max(m - oe_ins);
                }
            }
        }
        eh[end as usize] = Cell { h: h1, e: MINUS_INF };
    }
    if let Some(cigar) = cigar {
        trace_back(&buf.trace, n_col, qlen, tlen, w, cigar);
    }
    buf.cells[qlen as usize].h
}

/// 沿 `trace` 记的方向从终点走回起点，得到 CIGAR
fn trace_back(trace: &[u8], n_col: usize, qlen: i32, tlen: i32, w: i32, cigar: &mut Vec<u32>) {
    cigar.clear();
    let mut which = 0u32;
    let mut i = tlen - 1;
    let mut k = (i as i64 + w as i64 + 1).min(qlen as i64) as i32 - 1;
    while i >= 0 && k >= 0 {
        let column = k - if i > w { i - w } else { 0 };
        which = (trace[i as usize * n_col + column as usize] as u32 >> (which << 1)) & 3;
        if which == 0 {
            push_cigar(cigar, 0, 1);
            i -= 1;
            k -= 1;
        } else if which == 1 {
            push_cigar(cigar, 2, 1);
            i -= 1;
        } else {
            push_cigar(cigar, 1, 1);
            k -= 1;
        }
    }
    if i >= 0 {
        push_cigar(cigar, 2, i as u32 + 1);
    }
    if k >= 0 {
        push_cigar(cigar, 1, k as u32 + 1);
    }
    cigar.reverse();
}

/// kswr_t：局部比对的终点、次优得分及其终点、起点；没有的为 -1
#[derive(Clone, Copy)]
pub struct Local {
    pub score: i32,
    pub te: i32,
    pub qe: i32,
    pub score2: i32,
    pub te2: i32,
    pub tb: i32,
    pub qb: i32,
}

pub const NO_LOCAL: Local = Local { score: 0, te: -1, qe: -1, score2: -1, te2: -1, tb: -1, qb: -1 };
/// 凑够这么多件才值得并排做
const MIN_FLOCK: usize = 14;
/// 大于任何 16 位得分，相当于不设阈值
const NEVER: i32 = 0x10000;

/// ksw_align2：对每一对（查询，目标）做局部比对，结果依次放进 `out`。`min_sub` 是记录次优得分的下限，
/// 主得分低于它时不求起点，其余字段也没有意义。
/// 查询短到得分不会超过 250 的用 8 位得分，其余用 16 位，与 mem_matesw 相同。目标里不能有 N。
pub fn align_many(buf: &mut KswBuf, opt: &MemOpt, pairs: &[(&[u8], &[u8])], min_sub: i32, out: &mut Vec<Local>) {
    out.clear();
    out.resize(pairs.len(), NO_LOCAL);
    let narrow: Vec<bool> = pairs.iter().map(|p| (p.0.len() as i32).wrapping_mul(opt.a) < 250).collect();
    let jobs: Vec<Job> = pairs.iter().map(|p| Job { query: p.0, target: p.1, end: NEVER }).collect();
    striped(buf, opt, &jobs, &narrow, min_sub, out);

    // 把两条序列到终点为止的部分反过来再比一次，终点就是原来的起点
    let again: Vec<usize> = (0..pairs.len()).filter(|&i| out[i].score >= min_sub).collect();
    let mut pool: Vec<u8> = Vec::with_capacity(again.iter().map(|&i| pairs[i].0.len() + pairs[i].1.len()).sum());
    let mut spans = Vec::with_capacity(again.len());
    for &i in &again {
        let (query, target) = pairs[i];
        let from = pool.len();
        pool.extend(query[..(out[i].qe + 1) as usize].iter().rev());
        let mid = pool.len();
        let (head, tail) = target.split_at((out[i].te + 1) as usize);
        pool.extend(head.iter().rev());
        pool.extend_from_slice(tail);
        spans.push((from, mid, pool.len()));
    }
    let jobs: Vec<Job> = again
        .iter()
        .zip(&spans)
        .map(|(&i, &(from, mid, to))| Job { query: &pool[from..mid], target: &pool[mid..to], end: out[i].score & 0xffff })
        .collect();
    let narrow: Vec<bool> = again.iter().map(|&i| narrow[i]).collect();
    let mut found = vec![NO_LOCAL; again.len()];
    striped(buf, opt, &jobs, &narrow, NEVER, &mut found);
    for (&i, rr) in again.iter().zip(&found) {
        let r = &mut out[i];
        if r.score == rr.score {
            r.tb = r.te - rr.te;
            r.qb = r.qe - rr.qe;
        }
    }
}

/// 只求局部比对的得分，用 16 位
pub fn local_score(buf: &mut KswBuf, opt: &MemOpt, query: &[u8], target: &[u8]) -> i32 {
    let mut r = [NO_LOCAL];
    striped(buf, opt, &[Job { query, target, end: NEVER }], &[false], NEVER, &mut r);
    r[0].score
}

/// 把查询长度和得分位数相同的放在一起做
fn striped(buf: &mut KswBuf, opt: &MemOpt, jobs: &[Job], narrow: &[bool], min_score: i32, out: &mut [Local]) {
    let s = Scoring {
        mat: &opt.mat,
        top: max_score(opt),
        o_del: opt.o_del,
        e_del: opt.e_del,
        o_ins: opt.o_ins,
        e_ins: opt.e_ins,
    };
    let bias = -(opt.mat[..25].iter().map(|&s| s as i32).min().unwrap().min(0));
    let costs = [opt.o_del, opt.e_del, opt.o_ins, opt.e_ins];
    let fits = opt.a >= 1 && opt.b >= 0 && opt.o_ins > 0 && costs.iter().all(|&c| c >= 0 && c <= 100);
    let flocks = |i: usize| {
        let job = &jobs[i];
        fits
            && min_score > 0
            && job.end > 0
            && narrow[i]
            && !job.query.is_empty()
            && !job.target.is_empty()
            && job.query.len() as i32 * opt.a + bias < 255
            && job.query.iter().all(|&c| c < 5)
    };
    // 能并排做的排在前面：求起点时（给了 end）按要比的行数排，其余按查询长度
    let kind = |i: usize| {
        let order = if jobs[i].end < NEVER { -jobs[i].end } else { jobs[i].query.len() as i32 };
        (!flocks(i), narrow[i], if flocks(i) { order } else { jobs[i].query.len() as i32 })
    };
    let mut order: Vec<usize> = (0..jobs.len()).collect();
    if (1..jobs.len()).any(|i| kind(i) != kind(0)) {
        order.sort_by_key(|&i| kind(i));
    }
    let (mut now, mut found): (Vec<Job>, Vec<Local>) = (Vec::new(), Vec::new());
    let mut at = 0;
    while at < order.len() {
        let first = order[at];
        // 太少时并排做不划算
        let same = |i: usize| jobs[first].end < NEVER && jobs[i].end < NEVER || jobs[i].query.len() == jobs[first].query.len();
        let mut n = 0;
        if flocks(first) {
            n = order[at..].iter().take(flock::LANES).take_while(|&&i| flocks(i) && same(i)).count();
        }
        let together = n >= MIN_FLOCK;
        if !together {
            let alike = |i: usize| jobs[i].query.len() == jobs[first].query.len() && narrow[i] == narrow[first];
            n = order[at..].iter().take_while(|&&i| alike(i)).count();
        }
        let group = &order[at..at + n];
        now.clear();
        now.extend(group.iter().map(|&i| jobs[i]));
        found.clear();
        found.resize(n, NO_LOCAL);
        if together {
            flock::local(&mut buf.flock, s, bias, &now, min_score, &mut found);
        } else if narrow[first] {
            striped::local_u8(&mut buf.bytes, s, &now, min_score, &mut found);
        } else {
            striped::local_i16(&mut buf.words, s, &now, min_score, &mut found);
        }
        for (&i, r) in group.iter().zip(&found) {
            out[i] = *r;
        }
        at += n;
    }
}

fn max_score(opt: &MemOpt) -> i32 {
    let mut best = 0i32;
    for &s in &opt.mat[..25] {
        best = best.max(s as i32);
    }
    best
}
