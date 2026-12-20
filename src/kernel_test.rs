//! 随机对拍：优化过的内核与照搬 C 的参照实现逐字段比较。
//!
//! 这是另一个程序的入口，不影响 `bwa`。构建并运行：scripts/test_kernels.sh [轮数] [种子]

mod banded;
mod bases;
mod btree;
mod bytes;
mod diag;
mod flock;
mod fmindex_plain;
mod ksw;
mod ksw_plain;
mod ksort;
mod mathx;
mod mems;
mod opts;
mod rank;
mod seed;
mod scout;
mod shelf;
mod slim;
mod striped;
mod wide;

use btree::BTree;
use fmindex_plain::Plain;
use ksw::{Extension, KswBuf, Local};
use scout::Course;
use ksw_plain::PlainBuf;
use opts::MemOpt;
use mems::{Finder, Intv, Kmers, LOCATED};
use rank::{Rank, Samples};
use seed::SeedBuf;
use shelf::Shelf;

/// splitmix64
pub struct Rng(u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    /// [lo, hi] 中的一个数
    pub fn range(&mut self, lo: i32, hi: i32) -> i32 {
        lo + self.below((hi - lo + 1) as usize) as i32
    }

    pub fn pick<T: Copy>(&mut self, from: &[T]) -> T {
        from[self.below(from.len())]
    }
}

/// 各预设的罚分，以及随机的
fn options(rng: &mut Rng) -> (&'static str, MemOpt) {
    let mut opt = MemOpt::new();
    let name = match rng.below(6) {
        0 | 1 => "default",
        2 => {
            // ont2d 与 pacbio 的罚分相同
            (opt.b, opt.o_del, opt.o_ins, opt.e_del, opt.e_ins) = (1, 1, 1, 1, 1);
            (opt.pen_clip5, opt.pen_clip3) = (0, 0);
            "ont2d/pacbio"
        }
        3 => {
            (opt.b, opt.o_del, opt.o_ins) = (9, 16, 16);
            "intractg"
        }
        _ => {
            opt.a = rng.pick(&[1, 1, 2, 3, 5, 40, 127]);
            opt.b = rng.range(0, 12);
            (opt.o_del, opt.o_ins) = (rng.range(0, 20), rng.range(0, 20));
            (opt.e_del, opt.e_ins) = (rng.range(0, 4), rng.range(0, 4));
            (opt.pen_clip5, opt.pen_clip3) = (rng.range(0, 20), rng.range(0, 20));
            opt.zdrop = rng.pick(&[0, 1, 5, 20, 100, 400]);
            "random"
        }
    };
    opt.mat = opts::score_matrix(opt.a, opt.b);
    (name, opt)
}

/// 查询，以及由它突变而来的目标；出错率从 0 到很高，有的半路才开始高，有的带串联重复
fn sequences(rng: &mut Rng, max_len: usize) -> (Vec<u8>, Vec<u8>) {
    let n = 1 + rng.below(max_len);
    let alphabet = if rng.below(4) == 0 { 1 + rng.below(3) } else { 4 };
    let mut query: Vec<u8> = (0..n).map(|_| rng.below(alphabet) as u8).collect();
    if rng.below(4) == 0 {
        // 有些位置与前一个周期相同
        let period = 1 + rng.below(60);
        for i in period..n {
            if rng.below(12) != 0 {
                query[i] = query[i - period];
            }
        }
    }
    let before = rng.pick(&[0, 3, 10, 50, 150, 400, 1000]);
    let change = if rng.below(3) == 0 { rng.below(n) } else { n };
    let after = rng.pick(&[0, 400, 1000, 1000]);
    let mut target = Vec::new();
    for (i, &q) in query.iter().enumerate() {
        let rate = if i < change { before } else { after };
        if rng.below(1000) >= rate {
            target.push(q);
            continue;
        }
        match rng.below(8) {
            0 => {}
            1 => {
                for _ in 0..1 + rng.below(30) {
                    target.push(rng.below(4) as u8);
                }
            }
            2 => target.push(4),
            _ => target.push(rng.below(4) as u8),
        }
    }
    for _ in 0..rng.below(120) {
        target.push(rng.below(4) as u8);
    }
    if rng.below(8) == 0 {
        target.truncate(rng.below(target.len() + 1));
    }
    if rng.below(8) == 0 {
        let cut = rng.below(target.len() + 1).min(60);
        target.drain(..cut);
    }
    if rng.below(6) == 0 {
        for _ in 0..1 + rng.below(3) {
            let at = rng.below(n);
            query[at] = rng.pick(&[4, 4, 5]);
        }
    }
    (query, target)
}

fn fields(x: &Extension) -> [i32; 6] {
    [x.score, x.qle, x.tle, x.gtle, x.gscore, x.max_off]
}

fn fail(what: &str, round: usize, detail: String) -> ! {
    println!("FAIL {what}, round {round}\n{detail}");
    std::process::exit(1);
}

/// `course` 管得了的输入：短查询，目标有富余，罚分在它的范围里；目标里还插着查询别处的拷贝
fn scouted(rng: &mut Rng) -> (&'static str, MemOpt, Vec<u8>, Vec<u8>) {
    let mut opt = MemOpt::new();
    if rng.below(3) == 0 {
        opt.b = rng.range(2, 5);
        (opt.o_del, opt.o_ins) = (rng.range(opt.b, 12), rng.range(opt.b, 12));
        (opt.e_del, opt.e_ins) = (rng.range(1, 3), rng.range(1, 3));
        opt.zdrop = rng.pick(&[0, 10, 30, 100]);
    }
    opt.mat = opts::score_matrix(opt.a, opt.b);
    let max_len = rng.pick(&[60, 150, 250]);
    let (mut query, mut target) = sequences(rng, max_len);
    for c in query.iter_mut().chain(target.iter_mut()) {
        *c &= 3;
    }
    for _ in 0..rng.below(3) {
        let from = rng.below(query.len());
        let copy = query[from..(from + rng.below(80)).min(query.len())].to_vec();
        let at = rng.below(target.len() + 1);
        if rng.below(2) == 0 {
            let end = (at + copy.len()).min(target.len());
            target.splice(at..end, copy);
        } else {
            target.splice(at..at, copy);
        }
    }
    let room = query.len() + rng.below(120);
    while target.len() < room {
        target.push(rng.below(4) as u8);
    }
    ("scouted", opt, query, target)
}

/// `focus`：只用 `scouted` 的输入
fn test_extend(rng: &mut Rng, rounds: usize, focus: bool) {
    let mut buf = KswBuf::new();
    let mut fresh = KswBuf::new();
    let (mut diagonal, mut straight, mut slim, mut diag, mut wide, mut wide32) = (0, 0, 0, 0, 0, 0);
    let (mut banded, mut near) = (0, 0);
    for round in 0..rounds {
        let (name, opt, query, target) = if focus {
            scouted(rng)
        } else {
            let (name, opt) = options(rng);
            if opt.e_del == 0 && opt.e_ins == 0 && rng.below(8) != 0 {
                continue;
            }
            let max_len = rng.pick(&[8, 40, 150, 150, 300, 1500]);
            let (query, target) = sequences(rng, max_len);
            (name, opt, query, target)
        };
        let w = if focus { rng.pick(&[20, 60, 100, 100, 100, 200]) } else { rng.pick(&[0, 1, 5, 20, 100, 100, 200, 400]) };
        let bonus = rng.pick(&[0, 5, 5, 100]);
        let h0 = match rng.below(10) {
            0 => rng.range(1, 5),
            1 => rng.range(20000, 40000),
            _ => rng.range(10, 200),
        };
        let give_up = rng.pick(&[1, 10, 75, i32::MAX, i32::MAX]);
        let want = fields(&ksw::extend_scalar(&mut fresh, &opt, &query, &target, w, bonus, h0));
        let describe = |got: [i32; 6]| {
            format!(
                "{name} a={} b={} o={},{} e={},{} zdrop={} w={w} bonus={bonus} h0={h0}\nquery  {query:?}\ntarget {target:?}\nwant {want:?}\ngot  {got:?}",
                opt.a, opt.b, opt.o_del, opt.o_ins, opt.e_del, opt.e_ins, opt.zdrop
            )
        };
        if let Some(x) = ksw::extend_diagonal(&opt, &query, &target, w, h0) {
            diagonal += 1;
            if fields(&x) != want {
                fail("extend_diagonal", round, describe(fields(&x)));
            }
        }
        if let Some(x) = ksw::extend_slim(&mut buf, &opt, &query, &target, w, bonus, h0, 0) {
            slim += 1;
            if fields(&x) != want {
                fail("extend_slim", round, describe(fields(&x)));
            }
        }
        let (mut on, mut close) = (None, None);
        match ksw::course(&mut buf, &opt, &query, &target, w, bonus, h0) {
            Course::Straight([score, end, gscore]) => {
                on = Some(Extension { score, qle: end, tle: end, gtle: query.len() as i32, gscore, max_off: 0 });
            }
            Course::Banded(over) => {
                banded += 1;
                close = ksw::extend_slim(&mut buf, &opt, &query, &target, w, bonus, h0, over);
            }
            Course::Unknown => {}
        }
        let found = [
            ("course", on),
            ("extend_slim after course", close),
            ("extend_diag", ksw::extend_diag(&mut buf, &opt, &query, &target, w, bonus, h0, give_up)),
        ];
        straight += found[0].1.is_some() as usize;
        near += found[1].1.is_some() as usize;
        diag += found[2].1.is_some() as usize;
        for (which, x) in found {
            let Some(x) = x else { continue };
            let (mut want, mut got) = (want, fields(&x));
            for x in [&mut want, &mut got] {
                if x[4] <= 0 || x[4] <= x[0] - bonus {
                    (x[3], x[4]) = (0, 0);
                }
                if x[5] >= give_up {
                    *x = [0; 6];
                }
            }
            if got != want {
                fail(which, round, describe(got));
            }
        }
        if let Some(x) = ksw::extend_wide(&mut buf, &opt, &query, &target, w, bonus, h0) {
            wide += 1;
            wide32 += (h0 + query.len() as i32 * opt.a > 30000) as usize;
            if fields(&x) != want {
                fail("extend_wide", round, describe(fields(&x)));
            }
        }
    }
    println!("extend: {rounds} rounds, {diagonal} by the diagonal, {straight} proved to stay on it, {slim} near it, {near} of {banded} in a proved band, {diag} by antidiagonals, {wide} by vectors ({wide32} of 32 bits){}", if focus { " (focused)" } else { "" });
}

/// 排好的数组与 B 树：键有重复或者很多时也要一样
fn test_shelf(rng: &mut Rng, rounds: usize) {
    let (mut shelf, mut tree) = (Shelf::new(), BTree::new());
    let (mut got, mut want) = (Vec::new(), Vec::new());
    for round in 0..rounds {
        shelf.clear();
        tree.clear();
        let n = rng.pick(&[3, 20, 200, 200, 3000]);
        let range = rng.pick(&[10, 1000, 1 << 40, 1 << 40]);
        let mut value = 0;
        for _ in 0..rng.below(n) {
            let key = rng.below(range) as i64;
            if shelf.lower(key) != tree.lower(key) {
                fail("shelf", round, format!("lower({key}) after {value} keys"));
            }
            if rng.below(3) != 0 {
                shelf.insert(key, value);
                tree.insert(key, value);
                value += 1;
            }
        }
        shelf.in_order(&mut got);
        tree.in_order(&mut want);
        if got != want {
            fail("shelf", round, format!("order of {value} keys"));
        }
    }
    println!("shelf: {rounds} rounds");
}

fn test_global(rng: &mut Rng, rounds: usize) {
    let (mut buf, mut fresh) = (KswBuf::new(), KswBuf::new());
    let (mut wide, mut traced) = (0, 0);
    for round in 0..rounds {
        let (name, opt) = options(rng);
        let max_len = rng.pick(&[8, 40, 150, 300, 1500, 6000]);
        if max_len > 1000 && rng.below(8) != 0 {
            continue;
        }
        let (query, target) = sequences(rng, max_len);
        let diff = query.len().abs_diff(target.len()) as i32;
        let w = diff + rng.pick(&[0, 1, 3, 3, 10, 50, 100, 400]);
        let trace = rng.below(4) != 0;
        let (mut want, mut got) = (Vec::new(), Vec::new());
        let score = ksw::global_scalar(&mut fresh, &opt, &query, &target, w, trace.then_some(&mut want));
        // 估计的得分准不准都不该影响结果
        let expected = score.wrapping_add(rng.pick(&[0, 0, 0, -10, -50, 10, 1000]));
        let mut near = Vec::new();
        let again = ksw::global(&mut buf, &opt, &query, &target, w, Some(expected), trace.then_some(&mut near));
        if again != score || near != want {
            fail("global", round, format!("{name} a={} b={} o={},{} e={},{} w={w} expected={expected}\nquery  {query:?}\ntarget {target:?}\nwant {score} {want:?}\ngot  {again} {near:?}", opt.a, opt.b, opt.o_del, opt.o_ins, opt.e_del, opt.e_ins));
        }
        if let Some(x) = ksw::global_wide(&mut buf, &opt, &query, &target, w, trace.then_some(&mut got)) {
            wide += 1;
            traced += trace as usize;
            if x != score || got != want {
                fail(
                    "global_wide",
                    round,
                    format!(
                        "{name} a={} b={} o={},{} e={},{} w={w} trace={trace}\nquery  {query:?}\ntarget {target:?}\nwant {score} {want:?}\ngot  {x} {got:?}",
                        opt.a, opt.b, opt.o_del, opt.o_ins, opt.e_del, opt.e_ins
                    ),
                );
            }
        }
    }
    println!("global: {wide} by vectors, {traced} with CIGAR");
}

fn locals(x: &Local) -> [i32; 7] {
    [x.score, x.te, x.qe, x.score2, x.te2, x.tb, x.qb]
}

fn test_align(rng: &mut Rng, rounds: usize) {
    let (mut buf, mut plain) = (KswBuf::new(), PlainBuf::new());
    let mut out = Vec::new();
    let (mut pairs, mut bytes, mut solved) = (0, 0, 0);
    for round in 0..rounds {
        let (name, opt) = options(rng);
        let max_len = rng.pick(&[8, 40, 150, 150, 300]);
        let (mut query, _) = sequences(rng, max_len);
        if rng.below(4) == 0 {
            // 串联重复，命中很多
            let unit = 1 + rng.below(60);
            for i in unit..query.len() {
                if rng.below(20) > 0 {
                    query[i] = query[i - unit];
                }
            }
        }
        // 目标：查询的几份突变拷贝，夹在随机序列里
        let mut targets: Vec<Vec<u8>> = Vec::new();
        for _ in 0..rng.pick(&[1, 3, 6, 12, 40]) {
            let mut t: Vec<u8> = (0..rng.below(300)).map(|_| rng.below(4) as u8).collect();
            for _ in 0..rng.below(3) {
                let rate = rng.pick(&[0, 10, 50, 200]);
                for &q in &query {
                    match if rng.below(1000) < rate { rng.below(6) } else { 9 } {
                        0 => {}
                        1 => t.extend((0..1 + rng.below(12)).map(|k| (k % 4) as u8)),
                        9 if q < 4 => t.push(q),
                        _ => t.push(rng.below(4) as u8),
                    }
                }
                for _ in 0..rng.below(200) {
                    t.push(rng.below(4) as u8);
                }
            }
            targets.push(t);
        }
        let min_sub = if rng.below(4) == 0 { 0 } else { rng.range(1, 40) * opt.a };
        // 查询各不相同，有时长度也不同
        let queries: Vec<Vec<u8>> = targets
            .iter()
            .map(|_| {
                let mut q = query.clone();
                for _ in 0..rng.below(4) {
                    let at = rng.below(q.len());
                    q[at] = rng.below(5) as u8;
                }
                if rng.below(6) == 0 {
                    q.truncate(1 + rng.below(query.len()));
                }
                q
            })
            .collect();
        let jobs: Vec<(&[u8], &[u8])> = queries.iter().zip(&targets).map(|(q, t)| (&q[..], &t[..])).collect();
        ksw::align_many(&mut buf, &opt, &jobs, min_sub, &mut out);
        for (&(query, t), got) in jobs.iter().zip(&out) {
            let narrow = query.len() as i32 * opt.a < 250;
            pairs += 1;
            bytes += narrow as usize;
            let want = locals(&ksw_plain::align(&mut plain, &opt, query, t, narrow, Some(min_sub)));
            let mut got = locals(got);
            if got[3] == ksw::LATER {
                solved += 1;
                (got[3], got[4]) = ksw::second_best(&mut buf, &opt, query, t, min_sub);
            }
            if want[0] < min_sub && got[0] < min_sub {
                got = want; // 低于下限时各项都没有意义
            }
            if round % 2 == 0 && ksw::local_score(&mut buf, &opt, query, t) != ksw_plain::align(&mut plain, &opt, query, t, false, None).score {
                got = [-9; 7];
            }
            if got != want {
                fail(
                    "align_many",
                    round,
                    format!(
                        "{name} a={} b={} o={},{} e={},{} narrow={narrow} min_sub={min_sub:?}\nquery  {query:?}\ntarget {t:?}\nwant {want:?}\ngot  {got:?}",
                        opt.a, opt.b, opt.o_del, opt.o_ins, opt.e_del, opt.e_ins
                    ),
                );
            }
        }
    }
    println!("align: {pairs} pairs, {bytes} of 8 bits, {solved} without dynamic programming");
}

/// 给随机序列及其反向互补建索引，格式同 `bwa index` 写出的
/// 返回索引和正链的 2-bit 序列、长度
fn index(rng: &mut Rng) -> (Plain, Vec<u8>, usize) {
    let n = 1 + rng.below(1500);
    let alphabet = 1 + rng.below(4);
    let mut text: Vec<u8> = (0..n).map(|_| rng.below(alphabet) as u8).collect();
    if rng.below(3) == 0 {
        // 大段重复
        let unit = 1 + rng.below(n.min(200));
        for i in unit..n {
            text[i] = text[i - unit];
        }
    }
    let l_pac = n;
    let mut pac = vec![0u8; n / 4 + 1];
    for i in 0..n {
        pac[i / 4] |= text[i] << ((3 - i % 4) * 2);
    }
    for i in (0..n).rev() {
        text.push(3 - text[i]);
    }
    let n = text.len();
    let mut rows: Vec<usize> = (0..n + 1).collect();
    rows.sort_by(|&a, &b| text[a..].cmp(&text[b..]));
    let mut l2 = [0u64; 5];
    for &c in &text {
        l2[c as usize + 1] += 1;
    }
    for c in 1..5 {
        l2[c] += l2[c - 1];
    }
    let primary = rows.iter().position(|&at| at == 0).unwrap() as u64;
    let mut blocks = vec![0u64; (n / 128 + 1) * 8];
    let mut count = [0u64; 4];
    for (i, at) in rows.iter().filter(|&&at| at != 0).enumerate() {
        if i % 128 == 0 {
            blocks[i / 128 * 8..i / 128 * 8 + 4].copy_from_slice(&count);
        }
        let c = text[at - 1] as u64;
        count[c as usize] += 1;
        // 文件里是 u32 序列，每个 u32 从高位起放 16 个碱基
        let word = &mut blocks[i / 128 * 8 + 4 + i % 128 / 32];
        *word |= (c << ((31 - i % 32) * 2)).rotate_left(32);
    }
    if n % 128 == 0 {
        blocks[n / 128 * 8..n / 128 * 8 + 4].copy_from_slice(&count);
    }
    let sa_shift = rng.below(6) as u32;
    let mut sa: Vec<u64> = rows.iter().step_by(1 << sa_shift).map(|&at| at as u64).collect();
    sa[0] = u64::MAX;
    (Plain { primary, l2, seq_len: n as u64, blocks, sa_shift, sa }, pac, l_pac)
}

fn compare_seeds(opt: &MemOpt, fm: &Finder, plain: &Plain, reads: &[Vec<u8>], round: usize) -> usize {
    let sorted = |mem: &[Intv]| {
        let mut all: Vec<[u64; 3]> = mem
            .iter()
            .map(|p| [p.info, p.x[2], if p.x[1] == LOCATED { p.x[0] } else { plain.sa(p.x[0]) }])
            .collect();
        all.sort();
        all
    };
    let mut buf = SeedBuf::new();
    let slices: Vec<&[u8]> = reads.iter().map(|r| &r[..]).collect();
    let mut out: Vec<Vec<Intv>> = vec![Vec::new(); reads.len()];
    if !seed::collect_fast(opt, fm, &slices, &mut out) {
        return 0;
    }
    let mut seen = 0;
    for (seq, out) in reads.iter().zip(&out) {
        // C 在 mem_chain 里先排除了短于 min_seed_len 的 read
        if seq.len() < opt.min_seed_len as usize {
            continue;
        }
        seed::collect_plain(opt, fm, seq, &mut buf);
        let (want, got) = (sorted(&buf.mem), sorted(out));
        seen += want.len();
        if got != want {
            fail(
                "seeds",
                round,
                format!(
                    "k={} r={} s={} y={} kmer={} primary={} l2={:?}\nquery {seq:?}\nwant {want:?}\ngot  {got:?}",
                    opt.min_seed_len, opt.split_factor, opt.split_width, opt.max_mem_intv, fm.kmers.k, plain.primary, plain.l2
                ),
            );
        }
    }
    seen
}

/// 分成随意的几段转换
fn convert(rng: &mut Rng, plain: &Plain, region: u32) -> Rank {
    // 各分区起点之前的累计数
    let mut high = Vec::new();
    let mut count = [0u64; 4];
    for i in 0..plain.blocks.len() * 16 {
        if i % (1 << region.min(20)) == 0 && (i >> region) == high.len() {
            high.push(count);
        }
        let word = plain.blocks[i / 128 * 8 + 4 + i % 128 / 32].rotate_left(32);
        let c = (word >> ((31 - i % 32) * 2) & 3) as usize;
        for at_least in 1..c + 1 {
            count[at_least] += 1;
        }
    }
    let mut rank = Rank { blocks: Vec::new(), high, region, primary: plain.primary, l2: plain.l2 };
    let n = plain.blocks.len() / 8;
    let mut blocks = Vec::with_capacity(n * 2);
    let mut from = 0;
    while from < n {
        let to = from + 1 + rng.below(n - from);
        rank.convert(&plain.blocks[from * 8..to * 8], from, &mut blocks.spare_capacity_mut()[..(to - from) * 2]);
        unsafe { blocks.set_len(to * 2) };
        from = to;
    }
    rank.blocks = blocks;
    rank
}

fn kmers(rank: &Rank, k: usize, shift: u32) -> Kmers {
    let mut table = mems::singles(rank);
    let mut starts: Vec<u32> = table.iter().map(|&row| row as u32).collect();
    let mut shorter = Vec::new();
    for _ in 1..k {
        let n = table.len();
        let (mut wide, mut narrow) = (Vec::with_capacity(n * 4), Vec::with_capacity(n * 4));
        let (a, rest) = wide.spare_capacity_mut()[..n * 4].split_at_mut(n);
        let (b, rest) = rest.split_at_mut(n);
        let (c, d) = rest.split_at_mut(n);
        mems::prepend_u64(rank, &table, &mut [a, b, c, d]);
        let (a, rest) = narrow.spare_capacity_mut()[..n * 4].split_at_mut(n);
        let (b, rest) = rest.split_at_mut(n);
        let (c, d) = rest.split_at_mut(n);
        mems::prepend_u32(rank, &table, &mut [a, b, c, d]);
        unsafe {
            wide.set_len(n * 4);
            narrow.set_len(n * 4);
        }
        shorter = table;
        (table, starts) = (wide, narrow);
    }
    Kmers::new(rank, k, starts, &shorter, shift)
}

fn test_rank(rng: &mut Rng, rounds: usize) {
    let (mut extends, mut locates, mut seeds_seen) = (0, 0, 0);
    for round in 0..rounds {
        let (plain, pac, l_pac) = index(rng);
        let region = rng.pick(&[6, 7, 9, 32]);
        let rank = convert(rng, &plain, region);
        for _ in 0..200 {
            let c = rng.below(4);
            let mut x = [plain.l2[c] + 1, plain.l2[3 - c] + 1, plain.l2[c + 1] - plain.l2[c]];
            while x[2] > 0 {
                let (c, back) = (rng.below(4), rng.below(2) == 0);
                let want = plain.extend(x, back)[c];
                let got = if back {
                    rank.extend(x, c)
                } else {
                    let [x1, x0, size] = rank.extend([x[1], x[0], x[2]], c);
                    [x0, x1, size]
                };
                extends += 1;
                if got != want {
                    fail("Rank::extend", round, format!("region={region} {x:?} c={c} back={back}: want {want:?}, got {got:?}"));
                }
                x = want;
            }
        }
        let mut rows: Vec<u64> = (0..rng.below(300)).map(|_| rng.below(plain.seq_len as usize + 1) as u64).collect();
        let want: Vec<u64> = rows.iter().map(|&k| plain.sa(k)).collect();
        let samples = Samples {
            shift: plain.sa_shift,
            low: plain.sa.iter().map(|&p| p.wrapping_add(1) as u32).collect(),
            high: if rng.below(2) == 0 { vec![0; plain.sa.len()] } else { Vec::new() },
        };
        let asked = rows.clone();
        rank.locate(&mut rows, &samples);
        locates += rows.len();
        if rows != want {
            fail("Rank::locate", round, format!("region={region} {asked:?}\nwant {want:?}\ngot  {rows:?}"));
        }

        // 种子搜索：两种写法找到的集合应当相同
        let kmers = kmers(&rank, 1 + rng.below(6), rng.pick(&[32, 32, 10, 6]));
        let fm = Finder { rank: &rank, kmers: &kmers, sa: &samples, pac: &pac, l_pac: l_pac as u64 };
        let rarest = (0..4).map(|c| plain.l2[c + 1] - plain.l2[c]).min().unwrap();
        if rarest == 0 {
            continue;
        }
        for _ in 0..4 {
            let mut opt = MemOpt::new();
            opt.min_seed_len = kmers.k as i32 + rng.below(20) as i32;
            opt.split_factor = rng.pick(&[1.0, 1.5, 10.0, 0.2]);
            opt.split_width = rng.below(rarest.min(12) as usize) as i32;
            opt.max_mem_intv = rng.pick(&[0, 1, 5, 20, 1000]);
            let mut reads: Vec<Vec<u8>> = Vec::new();
            for _ in 0..rng.below(70) {
                // 参考的几段拼起来，夹着错误和 N
                let mut seq = Vec::new();
                for _ in 0..1 + rng.below(4) {
                    let (from, len) = (rng.below(2 * l_pac), rng.below(150));
                    for p in from..(from + len).min(2 * l_pac) {
                        let forward = if p < l_pac { p } else { 2 * l_pac - 1 - p };
                        let c = pac[forward / 4] >> ((3 - forward % 4) * 2) & 3;
                        let c = if p < l_pac { c } else { 3 - c };
                        match rng.below(120) {
                            0 => seq.push(rng.pick(&[4, 4, 5])),
                            1 | 2 | 3 => seq.push(rng.below(4) as u8),
                            4 => {}
                            _ => seq.push(c),
                        }
                    }
                }
                reads.push(seq);
            }
            seeds_seen += compare_seeds(&opt, &fm, &plain, &reads, round);
        }
    }
    println!("rank: {rounds} indexes, {extends} extensions, {locates} suffix array lookups, {seeds_seen} seeds");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let number = |i: usize, default: u64| args.get(i).and_then(|s| s.parse().ok()).unwrap_or(default);
    let (rounds, seed) = (number(1, 100000) as usize, number(2, 1));
    let mut rng = Rng(seed);
    test_extend(&mut rng, rounds, false);
    test_extend(&mut rng, rounds, true);
    test_shelf(&mut rng, rounds / 50);
    test_global(&mut rng, rounds / 2);
    test_align(&mut rng, rounds / 4);
    test_rank(&mut rng, rounds / 100 + 1);
    println!("all passed (seed {seed})");
}
