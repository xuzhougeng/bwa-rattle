//! ksw.c 的条带化局部比对，照搬 C 的写法。只给 kernel_test 当参照，`bwa` 用 `striped`。

use std::simd::prelude::*;

use crate::ksw::{Local, NO_LOCAL};
use crate::opts::MemOpt;

/// 大于任何 16 位得分，相当于不设阈值
const NEVER: i32 = 0x10000;

/// 查询谱和几行得分
struct Lanes<V> {
    profile: Vec<V>,
    h0: Vec<V>,
    h1: Vec<V>,
    e: Vec<V>,
    hmax: Vec<V>,
}

impl<V> Lanes<V> {
    fn new() -> Lanes<V> {
        Lanes { profile: Vec::new(), h0: Vec::new(), h1: Vec::new(), e: Vec::new(), hmax: Vec::new() }
    }
}

pub struct PlainBuf {
    bytes: Lanes<u8x16>,
    words: Lanes<i16x8>,
    best: Vec<u64>,
    rev_query: Vec<u8>,
    rev_target: Vec<u8>,
}

impl PlainBuf {
    pub fn new() -> PlainBuf {
        PlainBuf {
            bytes: Lanes::new(),
            words: Lanes::new(),
            best: Vec::new(),
            rev_query: Vec::new(),
            rev_target: Vec::new(),
        }
    }
}

fn max_score(opt: &MemOpt) -> i32 {
    opt.mat[..25].iter().map(|&s| s as i32).max().unwrap().max(0)
}

/// ksw_align2
pub fn align(buf: &mut PlainBuf, opt: &MemOpt, query: &[u8], target: &[u8], narrow: bool, min_sub: Option<i32>) -> Local {
    let striped = if narrow { striped_u8 } else { striped_i16 };
    let mut r = striped(buf, opt, query, target, min_sub.unwrap_or(NEVER), NEVER);
    if let Some(least) = min_sub {
        if r.score < least {
            return r;
        }
    }
    // 把两条序列到终点为止的部分反过来再比一次，终点就是原来的起点
    let mut rev_query = std::mem::take(&mut buf.rev_query);
    let mut rev_target = std::mem::take(&mut buf.rev_target);
    rev_query.clear();
    rev_query.extend_from_slice(&query[..(r.qe + 1) as usize]);
    rev_query.reverse();
    rev_target.clear();
    rev_target.extend_from_slice(target);
    rev_target[..(r.te + 1) as usize].reverse();
    let rr = striped(buf, opt, &rev_query, &rev_target, NEVER, r.score & 0xffff);
    buf.rev_query = rev_query;
    buf.rev_target = rev_target;
    if r.score == rr.score {
        r.tb = r.te - rr.te;
        r.qb = r.qe - rr.qe;
    }
    r
}

/// 记下每段高分区的最高点，供求次优得分
#[inline]
fn record(best: &mut Vec<u64>, score: i32, i: usize) {
    let item = (score as u64) << 32 | i as u64;
    if let Some(last) = best.last_mut() {
        if *last as i32 + 1 == i as i32 {
            if ((*last >> 32) as i32) < score {
                *last = item;
            }
            return;
        }
    }
    best.push(item);
}

/// 次优得分：离最优终点足够远的高分区里最高的
fn second_best(r: &mut Local, best: &[u64], max_score: i32) {
    if best.is_empty() {
        return;
    }
    let near = (r.score + max_score - 1) / max_score;
    let (low, high) = (r.te - near, r.te + near);
    for &b in best {
        let (e, score) = (b as i32, (b >> 32) as i32);
        if (e < low || e > high) && score > r.score2 {
            r.score2 = score;
            r.te2 = e;
        }
    }
}

/// 条带布局里第 i 个格子对应的查询位置；并列最高分取最靠前的
#[inline]
fn end_on_query(best: &mut i32, qe: &mut i32, score: i32, at: i32) {
    if score > *best {
        *best = score;
        *qe = at;
    } else if score == *best && at < *qe {
        *qe = at;
    }
}

#[inline]
fn shift_u8(v: u8x16) -> u8x16 {
    simd_swizzle!(u8x16::splat(0), v, [0, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30])
}

#[inline]
fn shift_i16(v: i16x8) -> i16x8 {
    simd_swizzle!(i16x8::splat(0), v, [0, 8, 9, 10, 11, 12, 13, 14])
}

/// _mm_subs_epu16
#[inline]
fn subs_u16(a: i16x8, b: i16x8) -> i16x8 {
    a.cast::<u16>().saturating_sub(b.cast::<u16>()).cast::<i16>()
}

/// ksw_u8
fn striped_u8(buf: &mut PlainBuf, opt: &MemOpt, query: &[u8], target: &[u8], min_score: i32, end_score: i32) -> Local {
    const P: usize = 16;
    let mut r = NO_LOCAL;
    let slen = (query.len() + P - 1) / P;
    if slen == 0 {
        return r;
    }
    let mut lowest = 127i8;
    for &s in &opt.mat[..25] {
        lowest = lowest.min(s);
    }
    let bias = (lowest as u8).wrapping_neg();
    let zero = u8x16::splat(0);

    let lanes = &mut buf.bytes;
    lanes.profile.clear();
    for a in 0..5 {
        for i in 0..slen {
            let mut v = [0u8; P];
            for k in 0..P {
                let at = i + k * slen;
                let s = if at >= query.len() { 0 } else { opt.mat[a * 5 + (query[at] & 7) as usize] };
                v[k] = (s as u8).wrapping_add(bias);
            }
            lanes.profile.push(u8x16::from_array(v));
        }
    }
    for row in [&mut lanes.h0, &mut lanes.h1, &mut lanes.e, &mut lanes.hmax] {
        row.clear();
        row.resize(slen, zero);
    }
    buf.best.clear();

    let oe_del = u8x16::splat((opt.o_del + opt.e_del) as u8);
    let e_del = u8x16::splat(opt.e_del as u8);
    let oe_ins = u8x16::splat((opt.o_ins + opt.e_ins) as u8);
    let e_ins = u8x16::splat(opt.e_ins as u8);
    let shift = u8x16::splat(bias);
    let (mut gmax, mut te) = (0i32, -1i32);
    for i in 0..target.len() {
        let row_at = target[i] as usize * slen;
        let scores = &lanes.profile[row_at..row_at + slen];
        let h0 = &lanes.h0[..slen];
        let h1 = &mut lanes.h1[..slen];
        let es = &mut lanes.e[..slen];
        let (mut f, mut max) = (zero, zero);
        let mut h = shift_u8(h0[slen - 1]);
        for j in 0..slen {
            h = h.saturating_add(scores[j]).saturating_sub(shift);
            let mut e = es[j];
            h = h.simd_max(e).simd_max(f);
            max = max.simd_max(h);
            h1[j] = h;
            e = e.saturating_sub(e_del).simd_max(h.saturating_sub(oe_del));
            es[j] = e;
            f = f.saturating_sub(e_ins).simd_max(h.saturating_sub(oe_ins));
            h = h0[j];
        }
        'lazy: for _ in 0..16 {
            f = shift_u8(f);
            for j in 0..slen {
                h = h1[j].simd_max(f);
                h1[j] = h;
                h = h.saturating_sub(oe_ins);
                f = f.saturating_sub(e_ins);
                if f.simd_le(h).all() {
                    break 'lazy;
                }
            }
        }
        let imax = max.reduce_max() as i32;
        if imax >= min_score {
            record(&mut buf.best, imax, i);
        }
        if imax > gmax {
            gmax = imax;
            te = i as i32;
            lanes.hmax.copy_from_slice(&lanes.h1);
            if gmax + bias as i32 >= 255 || gmax >= end_score {
                break;
            }
        }
        std::mem::swap(&mut lanes.h0, &mut lanes.h1);
    }
    r.score = if gmax + (bias as i32) < 255 { gmax } else { 255 };
    r.te = te;
    if r.score != 255 {
        let mut best = -1;
        for (i, v) in lanes.hmax.iter().enumerate() {
            for (k, &s) in v.to_array().iter().enumerate() {
                end_on_query(&mut best, &mut r.qe, s as i32, (i + k * slen) as i32);
            }
        }
        second_best(&mut r, &buf.best, max_score(opt));
    }
    r
}

/// ksw_i16
fn striped_i16(buf: &mut PlainBuf, opt: &MemOpt, query: &[u8], target: &[u8], min_score: i32, end_score: i32) -> Local {
    const P: usize = 8;
    let mut r = NO_LOCAL;
    let slen = (query.len() + P - 1) / P;
    if slen == 0 {
        return r;
    }
    let zero = i16x8::splat(0);

    let lanes = &mut buf.words;
    lanes.profile.clear();
    for a in 0..5 {
        for i in 0..slen {
            let mut v = [0i16; P];
            for k in 0..P {
                let at = i + k * slen;
                v[k] = if at >= query.len() { 0 } else { opt.mat[a * 5 + (query[at] & 7) as usize] as i16 };
            }
            lanes.profile.push(i16x8::from_array(v));
        }
    }
    for row in [&mut lanes.h0, &mut lanes.h1, &mut lanes.e, &mut lanes.hmax] {
        row.clear();
        row.resize(slen, zero);
    }
    buf.best.clear();

    let oe_del = i16x8::splat((opt.o_del + opt.e_del) as i16);
    let e_del = i16x8::splat(opt.e_del as i16);
    let oe_ins = i16x8::splat((opt.o_ins + opt.e_ins) as i16);
    let e_ins = i16x8::splat(opt.e_ins as i16);
    let (mut gmax, mut te) = (0i32, -1i32);
    for i in 0..target.len() {
        let row_at = target[i] as usize * slen;
        let scores = &lanes.profile[row_at..row_at + slen];
        let h0 = &lanes.h0[..slen];
        let h1 = &mut lanes.h1[..slen];
        let es = &mut lanes.e[..slen];
        let (mut f, mut max) = (zero, zero);
        let mut h = shift_i16(h0[slen - 1]);
        for j in 0..slen {
            h = h.saturating_add(scores[j]);
            let mut e = es[j];
            h = h.simd_max(e).simd_max(f);
            max = max.simd_max(h);
            h1[j] = h;
            e = subs_u16(e, e_del).simd_max(subs_u16(h, oe_del));
            es[j] = e;
            f = subs_u16(f, e_ins).simd_max(subs_u16(h, oe_ins));
            h = h0[j];
        }
        'lazy: for _ in 0..16 {
            f = shift_i16(f);
            for j in 0..slen {
                h = h1[j].simd_max(f);
                h1[j] = h;
                h = subs_u16(h, oe_ins);
                f = subs_u16(f, e_ins);
                if f.simd_le(h).all() {
                    break 'lazy;
                }
            }
        }
        let imax = max.reduce_max() as i32;
        if imax >= min_score {
            record(&mut buf.best, imax, i);
        }
        if imax > gmax {
            gmax = imax;
            te = i as i32;
            lanes.hmax.copy_from_slice(&lanes.h1);
            if gmax >= end_score {
                break;
            }
        }
        std::mem::swap(&mut lanes.h0, &mut lanes.h1);
    }
    r.score = gmax;
    r.te = te;
    let mut best = -1;
    for (i, v) in lanes.hmax.iter().enumerate() {
        for (k, &s) in v.to_array().iter().enumerate() {
            end_on_query(&mut best, &mut r.qe, s as u16 as i32, (i + k * slen) as i32);
        }
    }
    second_best(&mut r, &buf.best, max_score(opt));
    r
}
