//! 从比对区域到 SAM 文本：bwamem.c 的 mem_reg2aln、mem_aln2sam、mem_reg2sam，
//! 以及 bwamem_extra.c 的 mem_gen_alt（XA 标签）。

use crate::cigar;
use crate::cnum::put_int;
use crate::mathx::c_int;
use crate::opts::{self, MemOpt};
use crate::out::{base_char, debug};
use crate::refseq::RefSeq;
use crate::region::{self, Region};
use crate::scratch::AlignBuf;
use crate::seqio::{self, Read};

/// 输出时用到的不变信息
pub struct Target<'a> {
    pub opt: &'a MemOpt,
    pub refseq: &'a RefSeq,
    /// `-R` 给出的 read group ID，没有则为空
    pub rg_id: &'a [u8],
}

/// mem_aln_t：一条待输出的比对
#[derive(Clone, Default)]
pub struct Aln {
    pub pos: i64,
    /// 未比对上时小于 0
    pub rid: i32,
    pub flag: i32,
    pub is_rev: bool,
    pub is_alt: bool,
    pub mapq: u8,
    nm: i64,
    cigar: Vec<u32>,
    md: Vec<u8>,
    pub xa: Vec<u8>,
    score: i32,
    pub sub: i32,
    alt_sc: i32,
}

fn infer_bw(l1: i32, l2: i32, score: i32, a: i32, q: i32, r: i32) -> i32 {
    if l1 == l2 && l1 * a - score < (q + r - a) << 1 {
        return 0; // 至少要两个空位，长度才会相等
    }
    c_int((l1.min(l2) * a - score - q) as f64 / r as f64 + 2.0).max((l1 - l2).abs())
}

/// mem_reg2aln；`region` 为 None 时给出未比对的记录
pub fn to_aln(t: &Target, query: &[u8], region: Option<&Region>, buf: &mut AlignBuf) -> Aln {
    let (opt, refseq) = (t.opt, t.refseq);
    let mut a = Aln::default();
    let ar = match region {
        Some(ar) if ar.rb >= 0 && ar.re >= 0 => ar,
        _ => {
            a.rid = -1;
            a.pos = -1;
            a.flag = 0x4;
            return a;
        }
    };
    let l_query = query.len() as i32;
    let (qb, qe, rb, re) = (ar.qb, ar.qe, ar.rb, ar.re);
    let mut part = query[qb as usize..qe as usize].to_vec();
    for c in part.iter_mut() {
        *c = (*c).min(4);
    }
    if ar.secondary < 0 {
        a.mapq = region::mapq_se(opt, ar) as u8;
    } else {
        a.flag |= 0x100;
    }
    let l_ref = (re - rb) as i32;
    let w_del = infer_bw(qe - qb, l_ref, ar.truesc, opt.a, opt.o_del, opt.e_del);
    let w_ins = infer_bw(qe - qb, l_ref, ar.truesc, opt.a, opt.o_ins, opt.e_ins);
    let mut w2 = w_ins.max(w_del);
    debug!("* Band width: inferred={}, cmd_opt={}, alnreg={}\n", w2, opt.w, ar.w);
    if w2 > opt.w {
        w2 = w2.min(ar.w);
    }
    let (mut last_sc, mut tries) = (-(1 << 30), 0);
    let found = loop {
        w2 = w2.min(opt.w << 2);
        let Some(found) = cigar::trace(opt, refseq, w2, &part, rb, re, buf) else {
            panic!("[mem_reg2aln] invalid alignment region");
        };
        debug!("* Final alignment: w2={}, global_sc={}, local_sc={}\n", w2, found.score, ar.truesc);
        tries += 1;
        if found.score == last_sc || w2 == opt.w << 2 || tries >= 3 || found.score >= ar.truesc - opt.a {
            break found;
        }
        last_sc = found.score;
        w2 <<= 1;
    };
    a.nm = found.nm as i64 & 0x3fffff;
    a.md = found.md;
    let mut ops = found.cigar;
    let (mut pos, is_rev) = refseq.depos(if rb < refseq.l_pac { rb } else { re - 1 });
    a.is_rev = is_rev;
    // 去掉首尾的缺失
    if ops.len() > 0 {
        if ops[0] & 0xf == 2 {
            pos += (ops[0] >> 4) as i64;
            ops.remove(0);
        } else if ops[ops.len() - 1] & 0xf == 2 {
            ops.pop();
        }
    }
    let (mut clip5, mut clip3) = (qb, l_query - qe);
    if is_rev {
        (clip5, clip3) = (clip3, clip5);
    }
    if clip5 != 0 {
        ops.insert(0, (clip5 as u32) << 4 | 3);
    }
    if clip3 != 0 {
        ops.push((clip3 as u32) << 4 | 3);
    }
    a.cigar = ops;
    a.rid = refseq.pos2rid(pos);
    assert!(a.rid == ar.rid);
    a.pos = pos - refseq.contigs[a.rid as usize].offset;
    a.score = ar.score;
    a.sub = ar.sub.max(ar.csub);
    a.is_alt = ar.is_alt;
    a.alt_sc = ar.alt_sc;
    a
}

fn ref_len(cigar: &[u32]) -> i64 {
    let mut l = 0;
    for &c in cigar {
        if c & 0xf == 0 || c & 0xf == 2 {
            l += (c >> 4) as i64;
        }
    }
    l
}

fn put_cigar(out: &mut Vec<u8>, cigar: &[u32]) {
    for &c in cigar {
        put_int(out, (c >> 4) as i64);
        out.push(b"MIDSH"[(c & 0xf) as usize]);
    }
}

/// add_cigar：补充比对用硬剪切，主比对用软剪切
fn put_clipped_cigar(opt: &MemOpt, out: &mut Vec<u8>, cigar: &[u32], is_alt: bool, which: usize) {
    if cigar.is_empty() {
        out.push(b'*');
        return;
    }
    for &c in cigar {
        let mut op = c & 0xf;
        if !opt.has(opts::F_SOFTCLIP) && !is_alt && (op == 3 || op == 4) {
            op = if which != 0 { 4 } else { 3 };
        }
        put_int(out, (c >> 4) as i64);
        out.push(b"MIDSH"[op as usize]);
    }
}

fn put_tag(out: &mut Vec<u8>, tag: &[u8; 6], v: i64) {
    out.extend_from_slice(tag);
    put_int(out, v);
}

/// mem_aln2sam：把 list[which] 写成一行；`mate` 是配对另一端的比对
pub fn write_record(t: &Target, out: &mut Vec<u8>, s: &Read, list: &[Aln], which: usize, mate: Option<&Aln>) {
    let opt = t.opt;
    let contigs = &t.refseq.contigs;
    let p = &list[which];
    let (mut rid, mut pos, mut is_rev, mut cigar) = (p.rid, p.pos, p.is_rev, &p.cigar[..]);
    let (mut m_rid, mut m_pos, mut m_rev, mut m_cigar) = (-1, -1, false, &[][..]);
    let mut flag = p.flag;
    if p.rid < 0 {
        flag |= 0x4;
    }
    if let Some(m) = mate {
        (m_rid, m_pos, m_rev, m_cigar) = (m.rid, m.pos, m.is_rev, &m.cigar[..]);
        flag |= 0x1;
        if m.rid < 0 {
            flag |= 0x8;
        }
        // 只有一端比对上时，另一端借用它的位置
        if p.rid < 0 && m.rid >= 0 {
            (rid, pos, is_rev, cigar) = (m.rid, m.pos, m.is_rev, &[]);
        }
        if m.rid < 0 && p.rid >= 0 {
            (m_rid, m_pos, m_rev, m_cigar) = (p.rid, p.pos, p.is_rev, &[]);
        }
    }
    if is_rev {
        flag |= 0x10;
    }
    if m_rev {
        flag |= 0x20;
    }

    out.reserve(s.name.len() + 2 * s.seq.len() + 64);
    out.extend_from_slice(&s.name);
    out.push(b'\t');
    put_int(out, ((flag & 0xffff) | if flag & 0x10000 != 0 { 0x100 } else { 0 }) as i64);
    out.push(b'\t');
    if rid >= 0 {
        out.extend_from_slice(&contigs[rid as usize].name);
        out.push(b'\t');
        put_int(out, pos + 1);
        out.push(b'\t');
        put_int(out, p.mapq as i64);
        out.push(b'\t');
        put_clipped_cigar(opt, out, cigar, p.is_alt, which);
    } else {
        out.extend_from_slice(b"*\t0\t0\t*");
    }
    out.push(b'\t');

    // 配对另一端的位置和插入长度
    if m_rid >= 0 {
        if rid == m_rid {
            out.push(b'=');
        } else {
            out.extend_from_slice(&contigs[m_rid as usize].name);
        }
        out.push(b'\t');
        put_int(out, m_pos + 1);
        out.push(b'\t');
        if rid == m_rid && !m_cigar.is_empty() && !cigar.is_empty() {
            let p0 = pos + if is_rev { ref_len(cigar) - 1 } else { 0 };
            let p1 = m_pos + if m_rev { ref_len(m_cigar) - 1 } else { 0 };
            let sign = if p0 > p1 { 1 } else if p0 < p1 { -1 } else { 0 };
            put_int(out, -(p0 - p1 + sign));
        } else {
            out.push(b'0');
        }
    } else {
        out.extend_from_slice(b"*\t0\t0");
    }
    out.push(b'\t');

    // 序列与质量
    if flag & 0x100 != 0 {
        out.extend_from_slice(b"*\t*");
    } else {
        let (mut qb, mut qe) = (0usize, s.seq.len());
        if !cigar.is_empty() && which != 0 && !opt.has(opts::F_SOFTCLIP) && !p.is_alt {
            let clip = |c: u32| if c & 0xf == 3 || c & 0xf == 4 { (c >> 4) as usize } else { 0 };
            let (head, tail) = (clip(cigar[0]), clip(cigar[cigar.len() - 1]));
            if is_rev {
                qe -= head;
                qb += tail;
            } else {
                qb += head;
                qe -= tail;
            }
        }
        let bases = if qb < qe { &s.seq[qb..qe] } else { &[][..] };
        if is_rev {
            for &c in bases.iter().rev() {
                out.push(b"TGCAN\0"[c as usize]);
            }
        } else {
            for &c in bases {
                out.push(base_char(c));
            }
        }
        out.push(b'\t');
        if s.qual.is_empty() {
            out.push(b'*');
        } else if qb < qe {
            let from = out.len();
            out.extend_from_slice(&s.qual[qb..qe]);
            if is_rev {
                out[from..].reverse();
            }
        }
    }

    // 标签
    if !cigar.is_empty() {
        put_tag(out, b"\tNM:i:", p.nm);
        out.extend_from_slice(b"\tMD:Z:");
        out.extend_from_slice(&p.md);
    }
    if let Some(m) = mate {
        if !m_cigar.is_empty() {
            out.extend_from_slice(b"\tMC:Z:");
            put_clipped_cigar(opt, out, m_cigar, m.is_alt, which);
        }
        put_tag(out, b"\tMQ:i:", m.mapq as i64);
    }
    if p.score >= 0 {
        put_tag(out, b"\tAS:i:", p.score as i64);
    }
    if p.sub >= 0 {
        put_tag(out, b"\tXS:i:", p.sub as i64);
    }
    if !t.rg_id.is_empty() {
        out.extend_from_slice(b"\tRG:Z:");
        out.extend_from_slice(t.rg_id);
    }
    if flag & 0x100 == 0 {
        // 其余的主要命中
        let mut first = true;
        for (i, r) in list.iter().enumerate() {
            if i == which || r.flag & 0x100 != 0 {
                continue;
            }
            if first {
                out.extend_from_slice(b"\tSA:Z:");
                first = false;
            }
            out.extend_from_slice(&contigs[r.rid as usize].name);
            out.push(b',');
            put_int(out, r.pos + 1);
            out.extend_from_slice(if r.is_rev { b",-," } else { b",+," });
            put_cigar(out, &r.cigar);
            out.push(b',');
            put_int(out, r.mapq as i64);
            out.push(b',');
            put_int(out, r.nm);
            out.push(b';');
        }
        if p.alt_sc > 0 {
            out.extend_from_slice(format!("\tpa:f:{:.3}", p.score as f64 / p.alt_sc as f64).as_bytes());
        }
    }
    if !p.xa.is_empty() {
        out.extend_from_slice(if opt.has(opts::F_XB) { b"\tXB:Z:" } else { b"\tXA:Z:" });
        out.extend_from_slice(&p.xa);
    }
    if !s.comment.is_empty() {
        out.push(b'\t');
        out.extend_from_slice(seqio::until_nul(&s.comment));
    }
    if opt.has(opts::F_REF_HDR) && rid >= 0 && !contigs[rid as usize].anno.is_empty() {
        out.extend_from_slice(b"\tXR:Z:");
        for &c in &contigs[rid as usize].anno {
            out.push(if c == b'\t' { b' ' } else { c });
        }
    }
    out.push(b'\n');
}

/// get_pri_idx：得分足够接近时，遮住第 i 个区域的主区域
fn close_primary(opt: &MemOpt, a: &[Region], i: usize) -> Option<usize> {
    let k = a[i].secondary_all;
    if k >= 0 && a[i].score as f64 >= a[k as usize].score as f64 * opt.xa_drop_ratio as f64 {
        Some(k as usize)
    } else {
        None
    }
}

/// mem_gen_alt：每个主区域的 XA 字符串，没有的为空
pub fn alternatives(t: &Target, a: &[Region], query: &[u8], buf: &mut AlignBuf) -> Vec<Vec<u8>> {
    let opt = t.opt;
    let mut xa = vec![Vec::new(); a.len()];
    let mut count = vec![(0i32, false); a.len()];
    for i in 0..a.len() {
        if let Some(r) = close_primary(opt, a, i) {
            count[r].0 += 1;
            count[r].1 |= a[i].is_alt;
        }
    }
    for i in 0..a.len() {
        let Some(r) = close_primary(opt, a, i) else { continue };
        let (n, has_alt) = count[r];
        if n > opt.max_xa_hits_alt || (!has_alt && n > opt.max_xa_hits) {
            continue;
        }
        let aln = to_aln(t, query, Some(&a[i]), buf);
        let out = &mut xa[r];
        out.extend_from_slice(&t.refseq.contigs[aln.rid as usize].name);
        out.extend_from_slice(if aln.is_rev { b",-" } else { b",+" });
        put_int(out, aln.pos + 1);
        out.push(b',');
        put_cigar(out, &aln.cigar);
        out.push(b',');
        put_int(out, aln.nm);
        if opt.has(opts::F_XB) {
            out.push(b',');
            put_int(out, aln.score as i64);
            out.push(b',');
            put_int(out, aln.mapq as i64);
        }
        out.push(b';');
    }
    xa
}

/// mem_reg2sam：一条 read 的全部 SAM 行
pub fn write_read(
    t: &Target,
    out: &mut Vec<u8>,
    s: &Read,
    a: &[Region],
    extra_flag: i32,
    mate: Option<&Aln>,
    buf: &mut AlignBuf,
) {
    let opt = t.opt;
    let mut xa = if opt.has(opts::F_ALL) { Vec::new() } else { alternatives(t, a, &s.seq, buf) };
    let mut list: Vec<Aln> = Vec::new();
    for (k, p) in a.iter().enumerate() {
        if p.score < opt.min_out_score {
            continue;
        }
        if p.secondary >= 0 {
            if p.is_alt || !opt.has(opts::F_ALL) {
                continue;
            }
            if p.secondary < i32::MAX && (p.score as f32) < a[p.secondary as usize].score as f32 * opt.drop_ratio {
                continue;
            }
        }
        let mut q = to_aln(t, &s.seq, Some(p), buf);
        if k < xa.len() {
            q.xa = std::mem::take(&mut xa[k]);
        }
        q.flag |= extra_flag;
        if p.secondary >= 0 {
            q.sub = -1; // 次要比对不输出次优得分
        }
        if list.len() > 0 {
            if p.secondary < 0 {
                q.flag |= if opt.has(opts::F_NO_MULTI) { 0x10000 } else { 0x800 };
            }
            if !opt.has(opts::F_KEEP_SUPP_MAPQ) && !p.is_alt && q.mapq > list[0].mapq {
                q.mapq = list[0].mapq;
            }
        }
        list.push(q);
    }
    if list.is_empty() {
        let mut unmapped = to_aln(t, &s.seq, None, buf);
        unmapped.flag |= extra_flag;
        list.push(unmapped);
    }
    for k in 0..list.len() {
        write_record(t, out, s, &list, k, mate);
    }
}
