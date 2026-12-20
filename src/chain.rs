//! 成链与链的过滤：bwamem.c 的 mem_chain 和 mem_chain_flt。

use crate::btree::BTree;
use crate::fmindex::FmIndex;
use crate::ksort;
use crate::mems::{Intv, LOCATED};
use crate::opts::MemOpt;
use crate::out::{self, debug};
use crate::refseq::RefSeq;
use crate::seed::{self, SeedBuf};

#[derive(Clone, Copy, Default)]
pub struct Seed {
    pub rbeg: i64,
    pub qbeg: i32,
    pub len: i32,
    pub score: i32,
}

#[derive(Clone, Copy, Default)]
pub struct Chain {
    /// 种子是 `ChainBuf::seeds` 里从 `from` 起的 `n` 个
    pub from: usize,
    pub n: usize,
    pub rid: i32,
    pub is_alt: bool,
    pub frac_rep: f32,
    weight: i32,
    kept: i32,
    first: i32,
    qbeg: i32,
    qend: i32,
}

/// 还在增长的链。种子串在 `ChainBuf::links` 里。
struct Growing {
    first: Seed,
    last: Seed,
    head: u32,
    tail: u32,
    n: u32,
    rid: i32,
}

const END: u32 = u32::MAX;

/// 反复使用的内存，每个线程一份；结果在 `chains` 和 `seeds` 里
pub struct ChainBuf {
    pub chains: Vec<Chain>,
    pub seeds: Vec<Seed>,
    tree: BTree,
    growing: Vec<Growing>,
    links: Vec<(Seed, u32)>,
    order: Vec<u32>,
    kept: Vec<usize>,
}

impl ChainBuf {
    pub fn new() -> ChainBuf {
        ChainBuf {
            chains: Vec::new(),
            seeds: Vec::new(),
            tree: BTree::new(),
            growing: Vec::new(),
            links: Vec::new(),
            order: Vec::new(),
            kept: Vec::new(),
        }
    }
}

/// 一组 read 的种子和它们的坐标。成组查询能让各次内存等待重叠
pub struct Located {
    seeding: SeedBuf,
    mems: Vec<Vec<Intv>>,
    /// 各种子在后缀数组里的行号，随后换成坐标
    rows: Vec<u64>,
    /// 每个种子有几行
    hits: Vec<i32>,
    /// 每条 read 的 rows 和 hits 从哪里开始
    starts: Vec<(usize, usize)>,
}

impl Located {
    pub fn new() -> Located {
        Located { seeding: SeedBuf::new(), mems: Vec::new(), rows: Vec::new(), hits: Vec::new(), starts: Vec::new() }
    }

    /// 找出各条 read 的种子，并查出坐标
    pub fn find(&mut self, opt: &MemOpt, fm: &FmIndex, refseq: &RefSeq, reads: &[&[u8]]) {
        if self.mems.len() < reads.len() {
            self.mems.resize_with(reads.len(), Vec::new);
        }
        let mems = &mut self.mems[..reads.len()];
        seed::collect(opt, &fm.finder(refseq), reads, mems, &mut self.seeding);
        self.rows.clear();
        self.hits.clear();
        self.starts.clear();
        let max_occ = opt.max_occ as i64 as u64;
        for (mem, seq) in mems.iter_mut().zip(reads) {
            if (seq.len() as i64) < opt.min_seed_len as i64 {
                mem.clear();
            }
            self.starts.push((self.rows.len(), self.hits.len()));
            for p in mem.iter() {
                if p.x[1] == LOCATED {
                    self.rows.push(p.x[0] | 1 << 63);
                    self.hits.push(1);
                    continue;
                }
                // 太多的只取 max_occ 个，均匀分布
                let step = if p.x[2] > max_occ { (p.x[2] / max_occ) as i32 as i64 } else { 1 };
                let (mut k, mut count) = (0i64, 0);
                while (k as u64) < p.x[2] && count < opt.max_occ {
                    self.rows.push(p.x[0] + k as u64);
                    k += step;
                    count += 1;
                }
                self.hits.push(count);
            }
        }
        fm.locate(&mut self.rows);
    }
}

/// test_and_merge：种子能并入这条链就并入并返回 true
fn merge(opt: &MemOpt, l_pac: i64, c: &mut Growing, p: &Seed, rid: i32, links: &mut Vec<(Seed, u32)>) -> bool {
    if rid != c.rid {
        return false;
    }
    let (first, last) = (&c.first, &c.last);
    let qend = last.qbeg + last.len;
    let rend = last.rbeg + last.len as i64;
    if p.qbeg >= first.qbeg && p.qbeg + p.len <= qend && p.rbeg >= first.rbeg && p.rbeg + p.len as i64 <= rend {
        return true; // 已被包含
    }
    if (last.rbeg < l_pac || first.rbeg < l_pac) && p.rbeg >= l_pac {
        return false; // 不在同一条链上
    }
    let x = (p.qbeg - last.qbeg) as i64;
    let y = p.rbeg - last.rbeg;
    let (w, gap) = (opt.w as i64, opt.max_chain_gap as i64);
    if y >= 0 && x - y <= w && y - x <= w && x - (last.len as i64) < gap && y - (last.len as i64) < gap {
        let id = links.len() as u32;
        links.push((*p, END));
        links[c.tail as usize].1 = id;
        c.tail = id;
        c.last = *p;
        c.n += 1;
        return true;
    }
    false
}

/// mem_chain：用 `found` 里第 i 条 read 的种子成链
pub fn build(opt: &MemOpt, refseq: &RefSeq, seq: &[u8], found: &Located, i: usize, buf: &mut ChainBuf) {
    buf.chains.clear();
    buf.seeds.clear();
    if (seq.len() as i64) < opt.min_seed_len as i64 {
        return;
    }
    let mem = &found.mems[i][..];
    buf.tree.clear();
    buf.growing.clear();
    buf.links.clear();
    let max_occ = opt.max_occ as i64 as u64;

    // 重复种子覆盖的长度
    let (mut b, mut e, mut l_rep) = (0, 0, 0);
    for p in mem {
        if p.x[2] <= max_occ {
            continue;
        }
        let (sb, se) = (p.qbeg(), p.qend());
        if sb > e {
            l_rep += e - b;
            (b, e) = (sb, se);
        } else {
            e = e.max(se);
        }
    }
    l_rep += e - b;

    let (mut at, hits) = found.starts[i];
    for (p, &count) in mem.iter().zip(&found.hits[hits..]) {
        let len = p.qend() - p.qbeg();
        for &rbeg in &found.rows[at..at + count as usize] {
            let rbeg = rbeg as i64;
            let rid = refseq.intv2rid(rbeg, rbeg + len as i64);
            if rid < 0 {
                continue; // 跨 contig 或跨正反链
            }
            let s = Seed { rbeg, qbeg: p.qbeg(), len, score: len };
            if let Some(id) = buf.tree.lower(rbeg) {
                if merge(opt, refseq.l_pac, &mut buf.growing[id as usize], &s, rid, &mut buf.links) {
                    continue;
                }
            }
            let link = buf.links.len() as u32;
            buf.links.push((s, END));
            buf.tree.insert(rbeg, buf.growing.len() as u32);
            buf.growing.push(Growing { first: s, last: s, head: link, tail: link, n: 1, rid });
        }
        at += count as usize;
    }

    let frac_rep = l_rep as f32 / seq.len() as f32;
    buf.tree.in_order(&mut buf.order);
    for &id in buf.order.iter() {
        let g = &buf.growing[id as usize];
        let from = buf.seeds.len();
        let mut at = g.head;
        while at != END {
            let (s, next) = buf.links[at as usize];
            buf.seeds.push(s);
            at = next;
        }
        buf.chains.push(Chain {
            from,
            n: g.n as usize,
            rid: g.rid,
            is_alt: refseq.contigs[g.rid as usize].is_alt,
            frac_rep,
            weight: 0,
            kept: 0,
            first: -1,
            qbeg: g.first.qbeg,
            qend: g.last.qbeg + g.last.len,
        });
    }
    debug!("* fraction of repetitive seeds: {:.3}\n", frac_rep as f64);
}

/// mem_chain_weight：种子在查询和参考上覆盖的长度，取较小者
fn weight(seeds: &[Seed]) -> i32 {
    let (mut on_query, mut end) = (0i64, 0i64);
    for s in seeds {
        let (beg, stop) = (s.qbeg as i64, (s.qbeg + s.len) as i64);
        if beg >= end {
            on_query += s.len as i64;
        } else if stop > end {
            on_query += stop - end;
        }
        end = end.max(stop);
    }
    let (mut on_ref, mut end) = (0i64, 0i64);
    for s in seeds {
        let (beg, stop) = (s.rbeg, s.rbeg + s.len as i64);
        if beg >= end {
            on_ref += s.len as i64;
        } else if stop > end {
            on_ref += stop - end;
        }
        end = end.max(stop);
    }
    on_query.min(on_ref).min((1 << 30) - 1) as i32
}

/// mem_chain_flt：丢掉被更重的链遮住的链
pub fn filter(opt: &MemOpt, buf: &mut ChainBuf) {
    let seeds = &buf.seeds;
    let a = &mut buf.chains;
    for c in a.iter_mut() {
        // C 里这个字段是 29 位
        c.weight = weight(&seeds[c.from..c.from + c.n]) & 0x1fffffff;
    }
    a.retain(|c| c.weight >= opt.min_chain_weight);
    if a.is_empty() {
        return;
    }
    ksort::introsort(a, |x, y| x.weight > y.weight);

    let kept = &mut buf.kept;
    kept.clear();
    kept.push(0);
    a[0].kept = 3;
    for i in 1..a.len() {
        let mut large_overlap = false;
        let mut shadowed = false;
        let ci = a[i];
        for k in 0..kept.len() {
            let cj = &mut a[kept[k]];
            let b_max = cj.qbeg.max(ci.qbeg);
            let e_min = cj.qend.min(ci.qend);
            if e_min > b_max && (!cj.is_alt || ci.is_alt) {
                let min_l = (ci.qend - ci.qbeg).min(cj.qend - cj.qbeg);
                if (e_min - b_max) as f32 >= min_l as f32 * opt.mask_level && min_l < opt.max_chain_gap {
                    large_overlap = true;
                    if cj.first < 0 {
                        cj.first = i as i32; // 留下第一条被遮住的，mapQ 会更准
                    }
                    if (ci.weight as f32) < cj.weight as f32 * opt.drop_ratio
                        && cj.weight - ci.weight >= opt.min_seed_len << 1
                    {
                        shadowed = true;
                        break;
                    }
                }
            }
        }
        if !shadowed {
            kept.push(i);
            a[i].kept = if large_overlap { 2 } else { 3 };
        }
    }
    for k in 0..kept.len() {
        let first = a[kept[k]].first;
        if first >= 0 {
            a[first as usize].kept = 1;
        }
    }
    // 次要链最多延伸 max_chain_extend 条
    let (mut i, mut n) = (0, 0);
    while i < a.len() {
        if a[i].kept != 0 && a[i].kept != 3 {
            n += 1;
            if n >= opt.max_chain_extend {
                break;
            }
        }
        i += 1;
    }
    while i < a.len() {
        if a[i].kept < 3 {
            a[i].kept = 0;
        }
        i += 1;
    }
    a.retain(|c| c.kept != 0);
}

/// mem_print_chain
pub fn print(refseq: &RefSeq, buf: &ChainBuf) {
    for (i, c) in buf.chains.iter().enumerate() {
        let seeds = &buf.seeds[c.from..c.from + c.n];
        let mut line = format!("* Found CHAIN({}): n={}; weight={}", i, c.n, weight(seeds)).into_bytes();
        let contig = &refseq.contigs[c.rid as usize];
        for s in seeds {
            let (mut pos, is_rev) = refseq.depos(s.rbeg);
            if is_rev {
                pos -= s.len as i64 - 1;
            }
            line.extend_from_slice(format!("\t{};{};{},{}(", s.score, s.len, s.qbeg, s.rbeg).as_bytes());
            line.extend_from_slice(&contig.name);
            line.extend_from_slice(format!(":{}{})", if is_rev { '-' } else { '+' }, pos - contig.offset + 1).as_bytes());
        }
        line.push(b'\n');
        out::write(&line);
    }
}
