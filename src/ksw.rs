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
use crate::bytes;
use crate::diag;
use crate::flock;
use crate::scout::{self, Course, Scout, Strip, Verdict};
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
    pub scout: Scout,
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
            scout: Scout::new(),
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
    extend_rest(buf, opt, query, target, w, end_bonus, h0, give_up)
}

/// 同上，已知只沿对角线走的延伸不成立
pub fn extend_rest(
    buf: &mut KswBuf,
    opt: &MemOpt,
    query: &[u8],
    target: &[u8],
    w: i32,
    end_bonus: i32,
    h0: i32,
    give_up: i32,
) -> Extension {
    let over = match course(buf, opt, query, target, w, end_bonus, h0) {
        Course::Straight(x) => return along_diagonal(query, x),
        Course::Banded(over) => over,
        Course::Unknown => 0,
    };
    if let Some(x) = extend_slim(buf, opt, query, target, w, end_bonus, h0, over) {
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
    if limit <= 0 || (0..4).any(|c| opt.mat[c * 6] as i32 != best) {
        return None;
    }
    let (mut h, mut loss) = (h0, 0);
    let (mut max, mut at) = (h0, 0);
    let target = &target[..qlen];
    let mut start = 0;
    loop {
        // 一串匹配，然后一个错配
        let i = bytes::mismatch(query, target, start);
        h += (i - start) as i32 * best;
        if h > max {
            (max, at) = (h, i);
        }
        if i == qlen {
            break;
        }
        let s = opt.mat[target[i] as usize * 5 + (query[i] & 7) as usize] as i32;
        loss += best - s;
        h += s;
        if loss >= limit || h <= 0 {
            return None;
        }
        if h > max {
            (max, at) = (h, i + 1);
        }
        start = i + 1;
    }
    Some(Extension { score: max, qle: at as i32, tle: at as i32, gtle: qlen as i32, gscore: h, max_off: 0 })
}

/// 最优路径不离开主对角线时的结果
fn along_diagonal(query: &[u8], [score, end, gscore]: [i32; 3]) -> Extension {
    Extension { score, qle: end, tle: end, gtle: query.len() as i32, gscore, max_off: 0 }
}

/// 只侦察：最优路径不离开主对角线时就有结果
pub fn extend_straight(buf: &mut KswBuf, opt: &MemOpt, query: &[u8], target: &[u8], w: i32, end_bonus: i32, h0: i32) -> Option<Extension> {
    match course(buf, opt, query, target, w, end_bonus, h0) {
        Course::Straight(x) => Some(along_diagonal(query, x)),
        _ => None,
    }
}

/// 先侦察一遍，看最优路径是不是不离开主对角线，或者不会走远
pub fn course(buf: &mut KswBuf, opt: &MemOpt, query: &[u8], target: &[u8], w: i32, end_bonus: i32, h0: i32) -> Course {
    let costs = [opt.o_del, opt.e_del, opt.o_ins, opt.e_ins];
    if h0 <= 0 || w < 0 || target.len() < query.len() || costs.iter().any(|&c| c < 0 || c > 100) || h0 > 1 << 20 {
        return Course::Unknown;
    }
    // 查询比带宽长，而第一行的初值在带外还没有降到 0：C 可能读到这些初值
    let w = narrowed(opt, query.len() as i32, w, end_bonus);
    if query.len() as i32 > w + 1 && h0 as i64 - (opt.o_ins + opt.e_ins) as i64 - opt.e_ins as i64 * w as i64 > 0 {
        return Course::Unknown;
    }
    if !plain(opt) {
        return Course::Unknown;
    }
    let target = within_reach(opt, query, target, w, end_bonus);
    buf.scout.course(scout_costs(opt), query, target, h0, opt.zdrop, end_bonus)
}

/// 目标里延伸能走到的部分：带宽 `w` 使更远的行到不了
pub fn within_reach<'a>(opt: &MemOpt, query: &[u8], target: &'a [u8], w: i32, end_bonus: i32) -> &'a [u8] {
    let w = narrowed(opt, query.len() as i32, w, end_bonus);
    &target[..target.len().min(query.len() + w as usize + 1)]
}

pub fn scout_costs(opt: &MemOpt) -> scout::Costs {
    scout::Costs { a: opt.a, b: opt.b, open: opt.o_del.min(opt.o_ins), extend: opt.e_del.min(opt.e_ins) }
}

/// 得分矩阵是不是匹配 a、错配 -b、遇到 N 为 -1
pub fn plain(opt: &MemOpt) -> bool {
    opt.mat[..25].iter().enumerate().all(|(i, &s)| {
        let (x, y) = (i / 5, i % 5);
        s as i32 == if x == 4 || y == 4 { -1 } else if x == y { opt.a } else { -opt.b }
    })
}

/// 带宽过大时收窄
pub fn narrowed(opt: &MemOpt, qlen: i32, w: i32, end_bonus: i32) -> i32 {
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
    over: i32,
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
    let r = slim::extend(&buf.codes, target, &opt.mat, costs, best, bias, h0, over, end_bonus)?;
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
    expected: Option<i32>,
    mut cigar: Option<&mut Vec<u32>>,
) -> i32 {
    if let Some(near) = expected.and_then(|score| global_band(opt, query.len(), target.len(), score)) {
        // 省不了多少就不试
        if near + near / 4 + 4 < w {
            if let Some(score) = global_wide(buf, opt, query, target, near, cigar.as_deref_mut()) {
                if global_band(opt, query.len(), target.len(), score).is_some_and(|enough| enough <= near) {
                    return score;
                }
            }
        }
    }
    match global_wide(buf, opt, query, target, w, cigar.as_deref_mut()) {
        Some(score) => score,
        None => global_scalar(buf, opt, query, target, w, cigar),
    }
}

/// 得分不低于 `score` 的全局比对离主对角线最多多远。最优的比对都在带内时，回溯路上每一格选中的和并列的来路都是准确的，
/// 没选中的只会更低，所以带再宽，得分和路径也不变。
///
/// 两条序列长度差 D，走到这个范围以外 d 格的比对，两个方向的空位都有，长度至少是 d 和 D + d，匹配最多 较短的长度 - d 个。
pub fn global_band(opt: &MemOpt, qlen: usize, tlen: usize, score: i32) -> Option<i32> {
    let costs = [opt.a, opt.o_del, opt.e_del, opt.o_ins, opt.e_ins];
    if costs.iter().any(|&c| c < 0 || c > 1000) || qlen.max(tlen) > 1 << 17 || score < -(1 << 29) {
        return None;
    }
    let best = max_score(opt);
    let each = best + opt.e_del + opt.e_ins;
    if best < 0 || each < 1 {
        return None;
    }
    let longer = if tlen > qlen { opt.e_del } else { opt.e_ins };
    let diff = qlen.abs_diff(tlen) as i32;
    let spare = qlen.min(tlen) as i32 * best - opt.o_del - opt.o_ins - longer * diff - score;
    Some(diff + spare.max(0) / each)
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

/// `Local::score2` 取这个值表示还没有算，要用时调用 `second_best`
pub const LATER: i32 = -2;
pub const NO_LOCAL: Local = Local { score: 0, te: -1, qe: -1, score2: -1, te2: -1, tb: -1, qb: -1 };
/// 凑够这么多件才值得并排做
const MIN_FLOCK: usize = 14;
/// 大于任何 16 位得分，相当于不设阈值
const NEVER: i32 = 0x10000;
/// 带状比对先在强对角线两边各多做几条
const TRY: i32 = 4;
/// 并排做一组的额外开销，折合成每行多少格
const OVERHEAD: i32 = 16;

/// ksw_align2：对每一对（查询，目标）做局部比对，结果依次放进 `out`。`min_sub` 是记录次优得分的下限，
/// 主得分低于它时不求起点，其余字段也没有意义。score2 可能是 LATER，这时 te2 没有意义。
/// 查询短到得分不会超过 250 的用 8 位得分，其余用 16 位，与 mem_matesw 相同。目标里不能有 N。
pub fn align_many(buf: &mut KswBuf, opt: &MemOpt, pairs: &[(&[u8], &[u8])], min_sub: i32, out: &mut Vec<Local>) {
    out.clear();
    out.resize(pairs.len(), NO_LOCAL);
    let narrow: Vec<bool> = pairs.iter().map(|p| is_narrow(opt, p.0)).collect();
    // 先侦察，定不下来的才做动态规划
    let (mut whole, mut again) = (Vec::new(), Vec::new());
    let (mut strips, mut lines): (Vec<(usize, Strip)>, Vec<(i32, i32, i32)>) = (Vec::new(), Vec::new());
    let (costs, plain) = (scout_costs(opt), plain(opt));
    let (mut last, mut ready) = ((0, 0), false);
    for (i, &(query, target)) in pairs.iter().enumerate() {
        if last != (query.as_ptr() as usize, query.len()) {
            last = (query.as_ptr() as usize, query.len());
            // 8 位得分会饱和的也不行
            let fits = narrow[i] && query.len() as i32 * opt.a + opt.b.max(1) < 255;
            ready = plain && fits && min_sub > costs.open && costs.open <= 100 && buf.scout.prepare(costs, query);
        }
        if !ready {
            whole.push(i);
            continue;
        }
        buf.reference.clear();
        buf.reference.extend_from_slice(target);
        buf.reference.resize(target.len() + 32, 0);
        match buf.scout.probe(&buf.reference[..target.len()], min_sub) {
            Verdict::Below => {}
            Verdict::Solved(f) => {
                out[i] = Local { score: f.score, te: f.te, qe: f.qe, score2: LATER, te2: -1, tb: f.tb, qb: f.qb };
            }
            Verdict::Unsure(f) => {
                out[i] = Local { score: f.score, te: f.te, qe: f.qe, score2: LATER, ..NO_LOCAL };
                strips.extend(buf.scout.strips.iter().map(|&strip| (i, strip)));
                lines.push((f.score, buf.scout.lines.0, buf.scout.lines.1));
                again.push(i);
            }
        }
    }
    // 整件做的，次优得分一并求出
    let jobs: Vec<Job> = whole.iter().map(|&i| Job { query: pairs[i].0, target: pairs[i].1, end: NEVER }).collect();
    let some: Vec<bool> = whole.iter().map(|&i| narrow[i]).collect();
    let mut found = vec![NO_LOCAL; whole.len()];
    striped(buf, opt, &jobs, &some, min_sub, true, &mut found);
    for (&i, r) in whole.iter().zip(&found) {
        out[i] = *r;
    }
    // 只做几片对角线的。先在每片两边各多做几条，拿到的得分多半足以说明更远的不必做
    let mut todo: Vec<(usize, (i32, i32))> = Vec::new();
    for (k, &(i, strip)) in strips.iter().enumerate() {
        if let Some(far) = strip.reach(out[i].score.max(min_sub)) {
            todo.push((k, strip.widened(far.min(TRY))));
        }
    }
    let mut results = vec![NO_LOCAL; strips.len()];
    let mut turn = 0;
    while !todo.is_empty() {
        let jobs: Vec<Job> = todo.iter().map(|&(k, _)| pairs[strips[k].0]).map(|(query, target)| Job { query, target, end: NEVER }).collect();
        let bands: Vec<(i32, i32)> = todo.iter().map(|&(_, band)| band).collect();
        found.clear();
        found.resize(todo.len(), NO_LOCAL);
        banded(buf, opt, &jobs, &bands, &mut found);
        for (&(k, _), r) in todo.iter().zip(&found) {
            results[k] = *r;
            let old = &mut out[strips[k].0];
            old.score = old.score.max(r.score);
        }
        todo.clear();
        if turn == 0 {
            for (k, &(i, strip)) in strips.iter().enumerate() {
                match strip.reach(out[i].score.max(min_sub)) {
                    Some(far) if far > TRY => todo.push((k, strip.widened(far))),
                    _ => {}
                }
            }
        }
        turn += 1;
    }
    for (&i, &(score, ..)) in again.iter().zip(&lines) {
        // 没有空位的不够高
        if out[i].score > score {
            (out[i].te, out[i].qe) = (i32::MAX, i32::MAX);
        }
    }
    for (&(i, _), r) in strips.iter().zip(&results) {
        let old = &mut out[i];
        if r.score == old.score && (r.te, r.qe) < (old.te, old.qe) {
            (old.te, old.qe) = (r.te, r.qe);
        }
    }
    // 求起点也只要看这几片
    let mut hulls: Vec<Option<(i32, i32)>> = Vec::with_capacity(again.len() + whole.len());
    let mut at = 0;
    for (&i, &(score, low, high)) in again.iter().zip(&lines) {
        let goal = out[i].score;
        let mut hull = if goal == score { (low, high) } else { (i32::MAX, i32::MIN) };
        while at < strips.len() && strips[at].0 == i {
            let strip = strips[at].1;
            at += 1;
            if let Some(far) = strip.reach(goal) {
                let (low, high) = strip.widened(far);
                hull = (hull.0.min(low), hull.1.max(high));
            }
        }
        if goal >= min_sub {
            hulls.push(Some(hull));
        }
    }
    again.extend_from_slice(&whole);
    again.retain(|&i| out[i].score >= min_sub);
    hulls.resize(again.len(), None);

    // 把两条序列到终点为止的部分反过来再比一次，终点就是原来的起点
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
    let job = |k: usize| {
        let (i, (from, mid, to)) = (again[k], spans[k]);
        Job { query: &pool[from..mid], target: &pool[mid..to], end: out[i].score & 0xffff }
    };
    let mut found = vec![NO_LOCAL; again.len()];
    let near: Vec<usize> = (0..again.len()).filter(|&k| hulls[k].is_some()).collect();
    if !near.is_empty() {
        let (mut jobs, mut bands) = (Vec::with_capacity(near.len()), Vec::with_capacity(near.len()));
        for &k in &near {
            let (Job { query, target, end }, r, (low, high)) = (job(k), &out[again[k]], hulls[k].unwrap());
            jobs.push(Job { query, target: &target[..(r.te + 1) as usize], end });
            bands.push((r.te - r.qe - high, r.te - r.qe - low));
        }
        let mut some = vec![NO_LOCAL; near.len()];
        banded(buf, opt, &jobs, &bands, &mut some);
        for (&k, r) in near.iter().zip(&some) {
            found[k] = *r;
        }
    }
    // 没有限定范围的，和在终点以前没有达到原来得分的
    let rest: Vec<usize> = (0..again.len()).filter(|&k| hulls[k].is_none() || found[k].score < out[again[k]].score).collect();
    if !rest.is_empty() {
        let jobs: Vec<Job> = rest.iter().map(|&k| job(k)).collect();
        let narrow: Vec<bool> = rest.iter().map(|&k| narrow[again[k]]).collect();
        let mut some = vec![NO_LOCAL; rest.len()];
        striped(buf, opt, &jobs, &narrow, NEVER, false, &mut some);
        for (&k, r) in rest.iter().zip(&some) {
            found[k] = *r;
        }
    }
    for (&i, rr) in again.iter().zip(&found) {
        let r = &mut out[i];
        if r.score == rr.score {
            r.tb = r.te - rr.te;
            r.qb = r.qe - rr.qe;
        }
    }
}

/// 只在给出的对角线范围里做比对，求得分和终点，见 `flock::banded`。都是侦察过的，参数合用，得分用 8 位
fn banded(buf: &mut KswBuf, opt: &MemOpt, jobs: &[Job], bands: &[(i32, i32)], out: &mut [Local]) {
    let s = Scoring { mat: &opt.mat, top: max_score(opt), o_del: opt.o_del, e_del: opt.e_del, o_ins: opt.o_ins, e_ins: opt.e_ins };
    let mut order: Vec<usize> = (0..jobs.len()).collect();
    order.sort_unstable_by_key(|&i| (bands[i].1 - bands[i].0, jobs[i].query.len()));
    let (mut now, mut some, mut found): (Vec<Job>, Vec<(i32, i32)>, Vec<Local>) = (Vec::new(), Vec::new(), Vec::new());
    let mut rest = Vec::new();
    for group in order.chunks(flock::LANES) {
        // 并排做时，每行的格子数由最宽的决定；单做时一行要 查询长 / 16 个向量。让最宽的几件单做，使总数最小
        let mut together = 0;
        let mut alone: i32 = group.iter().map(|&i| jobs[i].query.len() as i32 / 16 + 2).sum();
        let mut least = alone;
        for (n, &i) in group.iter().enumerate() {
            alone -= jobs[i].query.len() as i32 / 16 + 2;
            let cost = alone + bands[i].1 - bands[i].0 + 1 + OVERHEAD;
            if cost < least {
                (least, together) = (cost, n + 1);
            }
        }
        let (group, wide) = group.split_at(together);
        rest.extend_from_slice(wide);
        if group.is_empty() {
            continue;
        }
        found.clear();
        found.resize(group.len(), NO_LOCAL);
        some.clear();
        some.extend(group.iter().map(|&i| bands[i]));
        now.clear();
        now.extend(group.iter().map(|&i| jobs[i]));
        flock::banded(&mut buf.flock, s, opt.b.max(1), &now, &some, &mut found);
        for (&i, r) in group.iter().zip(&found) {
            out[i] = *r;
        }
    }
    if rest.is_empty() {
        return;
    }
    // 单做的算带经过的各行
    now.clear();
    let from = |i: usize| bands[i].0.max(0);
    now.extend(rest.iter().map(|&i| {
        let Job { query, target, end } = jobs[i];
        let to = (bands[i].1 + query.len() as i32).min(target.len() as i32);
        Job { query, target: &target[from(i) as usize..to as usize], end }
    }));
    found.clear();
    found.resize(rest.len(), NO_LOCAL);
    striped(buf, opt, &now, &vec![true; rest.len()], 1, false, &mut found);
    for (&i, r) in rest.iter().zip(&found) {
        out[i] = *r;
        out[i].te += from(i);
    }
}

fn is_narrow(opt: &MemOpt, query: &[u8]) -> bool {
    (query.len() as i32).wrapping_mul(opt.a) < 250
}

/// 补算 `align_many` 留下的次优得分及其终点
pub fn second_best(buf: &mut KswBuf, opt: &MemOpt, query: &[u8], target: &[u8], min_sub: i32) -> (i32, i32) {
    let mut r = [NO_LOCAL];
    striped(buf, opt, &[Job { query, target, end: NEVER }], &[is_narrow(opt, query)], min_sub, true, &mut r);
    (r[0].score2, r[0].te2)
}

/// 只求局部比对的得分，用 16 位
pub fn local_score(buf: &mut KswBuf, opt: &MemOpt, query: &[u8], target: &[u8]) -> i32 {
    let mut r = [NO_LOCAL];
    striped(buf, opt, &[Job { query, target, end: NEVER }], &[false], NEVER, false, &mut r);
    r[0].score
}

/// 把查询长度和得分位数相同的放在一起做。得分低于 `min_score` 的只有得分可用；`second` 表示要不要次优得分
fn striped(buf: &mut KswBuf, opt: &MemOpt, jobs: &[Job], narrow: &[bool], min_score: i32, second: bool, out: &mut [Local]) {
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
    let recorded = if second { min_score } else { NEVER };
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
    // 能并排做的排在前面：求起点时（给了 end）按要比的行数排，其余按查询长度和行数
    let kind = |i: usize| {
        let length = jobs[i].query.len() as i32;
        let order = if jobs[i].end < NEVER { (-jobs[i].end, 0) } else { (length, jobs[i].target.len()) };
        (!flocks(i), narrow[i], if flocks(i) { order } else { (length, 0) })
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
            flock::local(&mut buf.flock, s, bias, &now, min_score, second, &mut found);
        } else if narrow[first] {
            striped::local_u8(&mut buf.bytes, s, &now, recorded, &mut found);
        } else {
            striped::local_i16(&mut buf.words, s, &now, recorded, &mut found);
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
