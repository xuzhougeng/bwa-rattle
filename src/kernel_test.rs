//! 随机对拍：优化过的内核与照搬 C 的参照实现逐字段比较。
//!
//! 这是另一个程序的入口，不影响 `bwa`。构建并运行：scripts/test_kernels.sh [轮数] [种子] [big]
//! 加上 big 时只测坐标和行号超过 2^32 的情形，要 6 GB 内存

mod banded;
mod bases;
mod btree;
mod bytes;
mod diag;
mod flock;
mod fmindex_plain;
mod ksw;
mod lanes;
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

/// 走开又回来的目标：几处空位，多半一插一缺、隔着几个到十几个碱基，两段之间又几乎全都匹配，
/// 使“绕开主对角线一段再回来”的得分与不绕开的相差很小。`near_end` 使它们集中在查询末尾，否则到处都有。
fn braid(rng: &mut Rng, query: &[u8], near_end: bool) -> Vec<u8> {
    let n = query.len();
    let rate = rng.pick(&[0, 0, 5, 20, 60, 150]);
    let pairs = 1 + rng.below(if near_end { 2 } else { 4 });
    let wide = rng.below(6) == 0;
    let room = if near_end { n.min(45) } else { n };
    let mut at: Vec<(usize, i32)> = Vec::new();
    for _ in 0..pairs {
        let mut size = if wide { rng.range(8, 24) } else { rng.pick(&[1, 1, 1, 1, 2, 2, 3, 5]) };
        if rng.below(2) == 0 {
            size = -size;
        }
        let first = n - room + rng.below(room);
        at.push((first, size));
        // 多数时候正好回到原来的对角线，有时多走或少走一点，有时不回来
        let back = match rng.below(8) {
            0 => continue,
            1 => -size + rng.range(-2, 2),
            _ => -size,
        };
        at.push((first + 3 + rng.below(if wide { 40 } else { 16 }), back));
    }
    let mut target = Vec::new();
    let mut skip = 0;
    for (i, &q) in query.iter().enumerate() {
        for &(_, size) in at.iter().filter(|g| g.0 == i) {
            for _ in 0..size {
                target.push(rng.below(4) as u8);
            }
            skip += (-size).max(0);
        }
        if skip > 0 {
            skip -= 1;
        } else if rng.below(1000) < rate {
            target.push(rng.below(4) as u8);
        } else {
            target.push(q);
        }
    }
    target
}

/// 接连几次走开几格又回来，每两次之间匹配十几个，最后走到远处：主对角线的得分一路下降，而绕着走的不断上升
fn ladder(rng: &mut Rng, query: &[u8]) -> Vec<u8> {
    let n = query.len();
    let (step, aside) = (rng.range(8, 20) as usize, rng.range(2, 7) as usize);
    let mut target = Vec::new();
    let mut at = rng.below(6).min(n);
    target.extend_from_slice(&query[..at]);
    for _ in 0..2 + rng.below(6) {
        if at + aside + step + 1 >= n {
            break;
        }
        if rng.below(2) == 0 {
            // 先插入一个，再缺失一个
            target.push(rng.below(4) as u8);
            target.extend_from_slice(&query[at..at + aside]);
            at += aside + 1;
        } else {
            target.extend_from_slice(&query[at + 1..at + 1 + aside]);
            at += aside + 1;
            target.push(rng.below(4) as u8);
        }
        target.extend_from_slice(&query[at..at + step]);
        at += step;
    }
    let far = rng.range(15, 22) as usize;
    if rng.below(2) == 0 {
        target.extend((0..far).map(|_| rng.below(4) as u8));
    } else {
        at = (at + far).min(n);
    }
    target.extend_from_slice(&query[at..]);
    target
}

/// `braid` 或 `ladder` 的查询和目标，罚分多数是默认的
fn braided(rng: &mut Rng) -> (&'static str, MemOpt, Vec<u8>, Vec<u8>) {
    let mut opt = MemOpt::new();
    if rng.below(3) == 0 {
        (opt.a, opt.b) = rng.pick(&[(1, 2), (1, 3), (1, 4), (1, 5), (2, 4), (2, 8)]);
        (opt.o_del, opt.o_ins) = (rng.range(opt.b.max(opt.a * 4), 14), rng.range(opt.b.max(opt.a * 4), 14));
        (opt.e_del, opt.e_ins) = (rng.range(1, 3), rng.range(1, 3));
        opt.zdrop = rng.pick(&[0, 10, 30, 100]);
    }
    opt.mat = opts::score_matrix(opt.a, opt.b);
    let n = rng.pick(&[12, 20, 30, 60, 130, 250]).min(250 / opt.a as usize);
    let n = n - rng.below(n / 2);
    let letters = if rng.below(5) == 0 { 2 } else { 4 };
    let query: Vec<u8> = (0..n).map(|_| rng.below(letters) as u8).collect();
    let near_end = rng.below(3) != 0;
    let mut target = if rng.below(6) == 0 { ladder(rng, &query) } else { braid(rng, &query, near_end) };
    for _ in 0..20 + rng.below(100) {
        target.push(rng.below(4) as u8);
    }
    ("braided", opt, query, target)
}

/// 直接检验 `Course::Banded` 说的话：逐格算出走出过主对角线两边各 15 格的路径的最高分，与它的上界比。
/// 只看最后的结果不容易发现上界偏小，因为还要碰巧影响到结果。
fn check_banded(opt: &MemOpt, query: &[u8], target: &[u8], bonus: i32, h0: i32, over: i32, reach: i32) -> Option<String> {
    let n = query.len();
    let live = |x: i32, cost: i32| (x - cost).max(0);
    let (oe_del, oe_ins) = (opt.o_del + opt.e_del, opt.o_ins + opt.e_ins);
    // 最远走到过哪里：带内、带外、`reach` 以外。各算一份；h[k][j + 1] 是上一行第 j 列
    let zone = |i: i32, j: i32| {
        let d = (i - j).abs();
        if d > reach.max(15) { 2 } else if d > 15 { 1 } else { 0 }
    };
    let mut h = vec![[0; 3]; n + 1];
    let mut e = vec![[0; 3]; n + 1];
    h[0][0] = h0;
    for j in 0..n {
        h[j + 1][zone(-1, j as i32)] = live(h0, oe_ins + opt.e_ins * j as i32);
    }
    let (mut main, mut top) = (h0, h0);
    let mut last = [0; 3];
    for (i, &t) in target.iter().enumerate() {
        if i < n {
            main = if main > 0 { main + opt.mat[t as usize * 5 + query[i] as usize] as i32 } else { 0 };
            top = top.max(main);
        }
        let mut above = h[0];
        h[0] = [0; 3];
        h[0][zone(i as i32, -1)] = live(h0, oe_del + opt.e_del * i as i32);
        let mut f = [0; 3];
        let mut most = h[0];
        for j in 0..n {
            let s = opt.mat[t as usize * 5 + query[j] as usize] as i32;
            let mut m = above.map(|x| if x > 0 { (x + s).max(0) } else { 0 });
            let mut gap = e[j];
            let z = zone(i as i32, j as i32);
            for x in [&mut m, &mut gap, &mut f] {
                for k in 0..z {
                    x[z] = x[z].max(x[k]);
                    x[k] = 0;
                }
            }
            above = h[j + 1];
            for k in 0..3 {
                h[j + 1][k] = m[k].max(gap[k]).max(f[k]);
                e[j][k] = live(gap[k], opt.e_del).max(live(m[k], oe_del));
                f[k] = live(f[k], opt.e_ins).max(live(m[k], oe_ins));
                most[k] = most[k].max(h[j + 1][k]);
            }
        }
        for k in 0..3 {
            last[k] = last[k].max(h[n][k]);
        }
        if most[1] > 0 && most[1] > top + over || most[2] > 0 && most[2] >= top {
            return Some(format!("row {i}: {most:?} by zone, {top} on the diagonal, over {over}, reach {reach}"));
        }
    }
    if last[2] > 0 && last[2] > (top - bonus).max(main - 1) {
        return Some(format!("last column: {last:?} by zone, {main} on the diagonal, best {top}, reach {reach}"));
    }
    None
}

#[derive(Clone, Copy, PartialEq)]
enum Inputs {
    Any,
    Scouted,
    Braided,
}

fn test_extend(rng: &mut Rng, rounds: usize, inputs: Inputs) {
    let focus = inputs != Inputs::Any;
    let mut buf = KswBuf::new();
    let mut fresh = KswBuf::new();
    let (mut diagonal, mut straight, mut slim, mut diag, mut wide, mut wide32) = (0, 0, 0, 0, 0, 0);
    let (mut banded, mut near) = (0, 0);
    for round in 0..rounds {
        let (name, opt, query, target) = if inputs == Inputs::Scouted {
            scouted(rng)
        } else if inputs == Inputs::Braided {
            braided(rng)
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
                if let Some(why) = check_banded(&opt, &query, ksw::within_reach(&opt, &query, &target, w, bonus), bonus, h0, over, buf.scout.reach) {
                    fail("the bound of course", round, format!("{why}\n{}", describe([0; 6])));
                }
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
    println!("extend: {rounds} rounds, {diagonal} by the diagonal, {straight} proved to stay on it, {slim} near it, {near} of {banded} in a proved band, {diag} by antidiagonals, {wide} by vectors ({wide32} of 32 bits){}", match inputs {
        Inputs::Any => "",
        Inputs::Scouted => " (scouted)",
        Inputs::Braided => " (braided)",
    });
}

/// 成批延伸：一批里各道的查询、目标、h0、带宽、bonus 都不同，罚分相同
/// 照 C 的 ksw_extend2 算到它自己停下，返回第 `after` 行以后算过的格子的最高分（没有是 0）。w 已经收窄过
fn later_cells(opt: &MemOpt, query: &[u8], target: &[u8], w: i32, h0: i32, after: i32) -> i32 {
    let (e_del, oe_del, e_ins, oe_ins) = (opt.e_del, opt.o_del + opt.e_del, opt.e_ins, opt.o_ins + opt.e_ins);
    let qlen = query.len() as i32;
    let score = |i: usize, j: usize| opt.mat[target[i] as usize * 5 + query[j] as usize] as i32;
    let (mut eh_h, mut eh_e) = (vec![0i32; query.len() + 1], vec![0i32; query.len() + 1]);
    eh_h[0] = h0;
    eh_h[1] = if h0 > oe_ins { h0 - oe_ins } else { 0 };
    let mut j = 2;
    while j <= query.len() && eh_h[j - 1] > e_ins {
        eh_h[j] = eh_h[j - 1] - e_ins;
        j += 1;
    }
    let (mut max, mut max_i, mut max_j) = (h0, -1i32, -1i32);
    let (mut beg, mut end) = (0i32, qlen);
    let mut later = 0;
    for i in 0..target.len() as i32 {
        beg = beg.max(i - w);
        end = end.min(i + w + 1).min(qlen);
        let mut h1 = if beg == 0 { (h0 - (oe_del + e_del * i)).max(0) } else { 0 };
        let (mut f, mut m, mut mj) = (0i32, 0i32, -1i32);
        let mut j = beg;
        while j < end {
            let ju = j as usize;
            let (mut big_m, mut e) = (eh_h[ju], eh_e[ju]);
            eh_h[ju] = h1;
            big_m = if big_m != 0 { big_m + score(i as usize, ju) } else { 0 };
            let h = big_m.max(e).max(f);
            h1 = h;
            if i > after {
                later = later.max(h);
            }
            mj = if m > h { mj } else { j };
            m = m.max(h);
            e = (e - e_del).max((big_m - oe_del).max(0));
            eh_e[ju] = e;
            f = (f - e_ins).max((big_m - oe_ins).max(0));
            j += 1;
        }
        eh_h[end as usize] = h1;
        eh_e[end as usize] = 0;
        if m == 0 {
            break;
        }
        if m > max {
            (max, max_i, max_j) = (m, i, mj);
        } else if opt.zdrop > 0 {
            let (di, dj) = (i - max_i, mj - max_j);
            let lost = if di > dj { (di - dj) * e_del } else { (dj - di) * e_ins };
            if max - m - lost > opt.zdrop {
                break;
            }
        }
        let mut j = beg;
        while j < end && eh_h[j as usize] == 0 && eh_e[j as usize] == 0 {
            j += 1;
        }
        beg = j;
        j = end;
        while j >= beg && eh_h[j as usize] == 0 && eh_e[j as usize] == 0 {
            j -= 1;
        }
        end = (j + 2).min(qlen);
    }
    later
}

/// 以后的格子恰好达到上界、而上界由第一行没被覆盖的初值给出的例子（a = 1；随机输入里很少见，
/// 是照 C 逐格算、按 lanes 的停法挑出来的）。每行：b o_del e_del o_ins e_ins zdrop w h0 bonus 查询 目标
const STALE_CASES: &str = "\
100 11 2 4 0 100 3 114 0 22301233100113103301 0023013112210202313000301
100 5 4 0 0 100 2 99 0 011011101010101111111111 111010111000000011101101011001111011011
100 8 5 1 0 100 3 106 0 02210012012110201010022020212010222 1010012020110020001221010110102122121112102211010100200200001002101012021012
100 6 11 2 0 100 2 103 0 23120003323231021333 11200020021320023330012212000333130101013122002120200031230310221
100 0 10 4 0 0 2 121 0 1001101110010101001111110000 010110101000111110010001000111101110011010000100100100000011
100 4 1 1 2 0 1 140 0 002202 211220002002121222212012120112202
100 10 6 3 1 0 5 103 0 0121331321132201 02332220001201021000002100033320310031122222
100 5 3 4 0 0 1 119 0 10110101101100000101 0011001100000101001001000111010101100000101111101011
100 6 9 2 0 100 3 116 0 1010002022122212100002010 1201100020101002101010012220012212112022110210001022022010210120022221122111
100 4 5 2 1 0 1 143 0 100021 332012120221200021103
100 0 9 2 1 0 1 148 0 000223 1310303332300303032003222321321301221132031001112210100321122332030
100 6 9 0 0 0 5 98 0 10112011110200220111 22212210122112001020111212012020210202120012110110100120001202120021
100 11 11 4 2 100 5 123 0 01103222311 3111201032223112012
100 7 10 3 2 0 3 110 0 202100211 1110111202210211200102112100112020122210002121010
100 1 8 0 0 0 2 121 0 00001111111001101100000001 011110101111001111001110101110110111111001111011011001011100001011101
100 9 3 2 0 0 2 113 0 00210110313 30232110313130030023022322133023221323313033332031113020012332233021030
100 6 4 2 0 100 3 106 0 20110211020111110100002221022000 0120200021211010022201210110201012
100 9 6 2 1 0 1 141 0 11111020211 20010202110022200
50 6 9 1 0 0 2 143 0 101010011010111011110111101011111100 00111101110000000111010111111000100100100100111110101010101001
100 9 12 1 0 0 8 106 0 33111121333203 03101131111213332033202322213022221000300032300010000001120
50 1 2 1 0 0 1 179 0 1212021221010011001 00120000221221221112122111200120002222011010112210210
100 7 7 3 1 20 2 107 0 110011111101 110111001101101101110010000111100100111110110001101101001111100001100101
100 1 7 3 0 0 2 118 0 1012002200210121101102121010222110022 1221202201220101102121010222110022202122202122002120222210
100 11 6 0 1 0 2 108 0 12221121 01200211101222212022
100 5 12 0 0 0 8 105 0 0333113322033132 222113002022213211312210233300310012012210203002310
100 2 12 2 2 0 3 117 0 1330323222 020322232001102123120211133023110233222022200101131323010000013013
100 11 5 2 0 100 2 120 0 21201202011222212221 0121220100211101121112112102202101011100
100 6 2 3 1 0 1 146 0 102012 231223032333231310233103002130312221
100 10 7 2 0 0 3 137 0 001101211221200 2100102020010101102120110210220102221021010222120122202121100101111
50 12 4 1 0 0 1 150 0 21210120112102002100020 21112101201121020021000202100202001220100221120011101012021220212222100220020200110121220
100 12 6 3 0 0 8 88 0 1122211022102120021120002202202221 022000121111100021102210212002112000220220222122
100 9 11 4 1 0 5 115 0 3300020323010030011011033 23212230100300110110330020
100 5 1 2 0 0 1 113 0 111010001111101 1100000101001111101000011001100001010100011110000001010111111111111111100001100011111
50 12 9 3 0 0 2 168 0 21233123030020132132031 1003211333303002013213203103
50 9 7 2 0 0 2 167 0 20222102212200012112120101 0211100202110202122000121121201011100110002120211202001221010112012010011110101022200112212001110
100 8 5 2 0 0 3 109 0 21110022220022221 022222200121212100111022000001201022020
100 11 9 0 1 0 8 126 0 20121100000000 331000030223112111303120111121202301230113230220301032202200231102122222021
100 6 12 0 1 0 2 121 0 2212021111211111200222020 20010110222111112002220201102100221221022002010122
100 3 9 3 1 0 8 104 0 23212131210111331213121120211202031320 100011133121312112021120203132010022101301320123131331000022303031203031301212210
100 12 8 2 1 0 3 120 0 1110110001 000010011110111110001010001100001
100 2 9 1 1 0 5 113 0 310022220000101311230302023121 133302123012123030202312113301101231313123022000212210113332313112302113033003122
100 10 1 2 0 0 3 96 0 102000001212011000120 10001212011000120021222001212122002
100 0 6 1 2 0 8 115 0 210212022222201022001101212001100 0000000100012220102200110121200110011121010121001221120121221210201001101101000101010011201020010210102
100 7 1 2 0 100 2 101 0 1212220100102100111012211020 101120221012211111012202201201
100 12 8 2 0 0 1 117 0 0321223300 3212200300
100 3 11 3 0 0 2 106 0 011000111100101110101000010 1101000010011110011111100011010110001001100100011110
100 10 7 1 2 0 1 137 0 2113133 232033300023003
100 7 9 4 1 0 1 139 0 112100 200200021211112011110122220220110210211002202
100 6 8 3 1 100 8 125 0 1101221122101 000111002110
100 5 5 0 0 0 2 104 0 20211220011122101021 02121121021010020211212222121122100112002110020011111220101202210212112222021000
50 12 11 0 0 0 3 146 0 30132020012013112000003202221 122113030003202202001201311200000320222120132130331111103102023331031202120013232122103
100 9 11 2 0 0 1 128 0 00111010101101111101 00011110100011001011100001101001011100000000010110011110110111000100110001110101
100 10 2 1 0 0 8 98 0 02233001222202030310021212200122221100 10222332133320303212222210232002011132
100 2 7 3 0 100 8 118 0 22111011221022220222 000000201011221022220222011212011121221112121102212111121021000221111101220212220200222012
100 8 8 1 1 100 1 115 0 1111101 100101011101101111110000000101000110111001001100010101010011011000001
100 2 10 3 0 100 5 112 0 0301011112 13320232131
50 12 5 4 0 0 1 156 0 10011000101100101001000001010 111000011110110110001011001010010000010101111100000110100110100100101110010011
100 8 9 3 2 0 3 124 0 112121110100 0021110100121102200201
50 9 1 3 0 100 1 139 0 0101011001110000101000000000 10110111011010001111101100011101000111011110001010100100010110101001011110011000
100 12 2 3 0 0 5 118 0 32233031302123122222221202 10331301331300223201203303033033020000321033
100 10 9 3 0 0 1 118 0 000011 011011010001100111001110010111111111001001101001111111001
100 7 2 0 0 0 2 125 0 00100201120222010111011001210 100120121220120020112022201011101100121001101011102122210101210000112021010121100010002200110
100 10 10 4 2 100 3 92 0 131012100332020001213202313123101133 1123233202120001213202313123101133200302210230110020123011331032213101233300
100 11 10 2 0 0 2 121 0 11000002 00222020210212111";

/// 跑上面的例子，返回上界由第一行初值给出、且恰好达到的次数
fn stale_cases(fresh: &mut KswBuf, space: &mut lanes::Space) -> usize {
    let mut tight = 0;
    for (n, line) in STALE_CASES.lines().enumerate() {
        let f: Vec<&str> = line.split(' ').collect();
        let num = |k: usize| f[k].parse::<i32>().unwrap();
        let mut opt = MemOpt::new();
        opt.a = 1;
        (opt.b, opt.o_del, opt.e_del, opt.o_ins, opt.e_ins, opt.zdrop) = (num(0), num(1), num(2), num(3), num(4), num(5));
        opt.mat = opts::score_matrix(opt.a, opt.b);
        let (w, h0, bonus) = (num(6), num(7), num(8));
        let query: Vec<u8> = f[9].bytes().map(|c| c - b'0').collect();
        let target: Vec<u8> = f[10].bytes().map(|c| c - b'0').collect();
        let costs = wide::Costs { oe_del: opt.o_del + opt.e_del, e_del: opt.e_del, oe_ins: opt.o_ins + opt.e_ins, e_ins: opt.e_ins, zdrop: opt.zdrop };
        assert!(lanes::suits(opt.a, opt.b, costs) && lanes::fits(opt.a, opt.b, h0, query.len() as i32));
        let qlen = query.len() as i32;
        let ask = lanes::Ask {
            query: 0, qlen, target: query.len(), tlen: target.len() as i32, h0, w: ksw::narrowed(&opt, qlen, w, bonus), bonus, give_up: i32::MAX,
        };
        let mut seqs = query.clone();
        seqs.extend_from_slice(&target);
        let mut got = [[0i32; 6]; 1];
        lanes::extend(space, &seqs, &[ask], opt.a, opt.b, costs, &mut got);
        let mut want = fields(&ksw::extend_scalar(fresh, &opt, &query, &target, w, bonus, h0));
        let mut x = got[0];
        for x in [&mut want, &mut x] {
            if x[4] <= 0 || x[4] <= x[0] - bonus {
                (x[3], x[4]) = (0, 0);
            }
        }
        let (stop_i, most, term) = space.quiet[0];
        let later = if stop_i >= 0 { later_cells(&opt, &query, &target, ask.w, h0, stop_i) } else { -1 };
        if x != want || later > most {
            fail("lanes stale cases", n, format!("{line}\nwant {want:?}\ngot  {x:?}\nstopped after row {stop_i} with bound {most}, later cells {later}"));
        }
        tight += (stop_i >= 0 && later == most && term == 2) as usize;
    }
    tight
}

fn test_lanes(rng: &mut Rng, rounds: usize) {
    let mut fresh = KswBuf::new();
    let mut space = lanes::Space::new();
    let (mut batches, mut lanes_done, mut with_n) = (0usize, 0usize, 0usize);
    // 因上界提前停的道数，其中以后的格子恰好达到上界的
    let (mut quiet, mut tight) = (0usize, [0usize; 3]);
    let fixed = stale_cases(&mut fresh, &mut space);
    println!("lanes: {fixed} of {} fixed cases reach the bound given by row -1", STALE_CASES.lines().count());
    let mut round = 0;
    while round < rounds {
        let kind = rng.below(6);
        let (_, mut opt) = options(rng);
        if kind == 2 || kind == 3 {
            opt = if kind == 2 { scouted(rng).1 } else { braided(rng).1 };
        }
        // 第一行的初值在带外留得久：插入便宜，缺失贵，带窄，h0 大
        let stale = kind >= 4;
        // 错配罚得重：带的右端常是 0，被截掉以后再长回来，就会读到第一行的初值
        let harsh = stale && rng.below(4) != 0;
        if stale {
            opt.a = 1;
            opt.b = if harsh { rng.pick(&[10, 20, 50, 100, 150]) } else { rng.range(1, 6) };
            (opt.o_ins, opt.e_ins) = (rng.range(0, 4), rng.range(0, if harsh { 3 } else { 1 }));
            (opt.o_del, opt.e_del) = (rng.range(0, 12), rng.range(1, 12));
            opt.zdrop = rng.pick(&[0, 0, 20, 100]);
            opt.mat = opts::score_matrix(opt.a, opt.b);
        }
        let costs = wide::Costs { oe_del: opt.o_del + opt.e_del, e_del: opt.e_del, oe_ins: opt.o_ins + opt.e_ins, e_ins: opt.e_ins, zdrop: opt.zdrop };
        if !lanes::suits(opt.a, opt.b, costs) || !ksw::plain(&opt) {
            continue;
        }
        let longest = ((255 - opt.b - 1) / opt.a).min(lanes::LONGEST) as usize;
        let n = rng.pick(&[1, 5, 32, 32, 32]);
        let (mut seqs, mut asks, mut wants) = (Vec::new(), Vec::new(), Vec::new());
        let mut lane = 0;
        while lane < n {
            round += 1;
            let (mut query, mut target) = match if harsh { 6 } else if stale { 4 + rng.below(2) } else { rng.below(4) } {
                6 => {
                    let letters = rng.range(1, 4) as usize;
                    let len = rng.range(2, 60) as usize;
                    let query: Vec<u8> = (0..len).map(|_| rng.below(letters) as u8).collect();
                    let mut target: Vec<u8> = (0..rng.range(1, 80)).map(|_| rng.below(letters) as u8).collect();
                    if rng.below(2) == 0 {
                        // 中间插一段查询的后半
                        let at = rng.below(target.len().min(20) + 1);
                        let from = rng.below(len);
                        target.splice(at..at, query[from..].iter().copied());
                    }
                    (query, target)
                }
                0 => { let max_len = rng.pick(&[8, 40, 150, 150, 250]); sequences(rng, max_len) }
                1 => { let x = scouted(rng); (x.2, x.3) }
                2 => { let x = braided(rng); (x.2, x.3) }
                4 => sequences(rng, 120),
                5 => {
                    // 一段对不上的，然后对得上
                    let len = rng.range(10, 200) as usize;
                    let query: Vec<u8> = (0..len).map(|_| rng.below(4) as u8).collect();
                    let skip = rng.below(len);
                    let mut target: Vec<u8> = (0..rng.below(40)).map(|_| rng.below(4) as u8).collect();
                    target.extend(query[skip..].iter().map(|&c| if rng.below(20) == 0 { rng.below(4) as u8 } else { c }));
                    (query, target)
                }
                _ => {
                    // 几乎一路匹配，后面接着一段随机的
                    let len = rng.range(1, 250) as usize;
                    let query: Vec<u8> = (0..len).map(|_| rng.below(4) as u8).collect();
                    let mut target: Vec<u8> = query.iter().map(|&c| if rng.below(30) == 0 { rng.below(4) as u8 } else { c }).collect();
                    target.truncate(rng.below(len + 1).max(len / 2));
                    for _ in 0..rng.below(150) { target.push(rng.below(4) as u8); }
                    (query, target)
                }
            };
            query.truncate(longest);
            if query.is_empty() {
                continue;
            }
            for c in query.iter_mut().chain(target.iter_mut()) {
                if *c > 4 { *c = 4; }
            }
            let qlen = query.len() as i32;
            let room = 255 - opt.b - opt.a * qlen;
            if room < 1 {
                continue;
            }
            let h0 = match rng.below(6) { 0 => rng.range(1, room.min(5)), 1 => room, _ => rng.range(1, room.min(200)) };
            let w = rng.pick(&[0, 1, 5, 16, 20, 60, 100, 100, 100, 200]);
            let (h0, w) = if stale { (room - rng.below(3) as i32 * rng.below(20) as i32, rng.pick(&[0, 1, 2, 3, 3, 5, 8, 12])) } else { (h0, w) };
            let h0 = h0.max(1);
            let bonus = if harsh { rng.pick(&[0, 0, 1000]) } else { rng.pick(&[0, 5, 5, 100]) };
            let give_up = rng.pick(&[1, 10, 75, i32::MAX, i32::MAX]);
            let want = fields(&ksw::extend_scalar(&mut fresh, &opt, &query, &target, w, bonus, h0));
            asks.push(lanes::Ask {
                query: seqs.len(), qlen, target: seqs.len() + query.len(), tlen: target.len() as i32,
                h0, w: ksw::narrowed(&opt, qlen, w, bonus), bonus, give_up,
            });
            seqs.extend_from_slice(&query);
            seqs.extend_from_slice(&target);
            wants.push((want, query, target, w));
            lane += 1;
        }
        let mut got = vec![[0i32; 6]; asks.len()];
        lanes::extend(&mut space, &seqs, &asks, opt.a, opt.b, costs, &mut got);
        batches += 1;
        with_n += seqs.iter().any(|&c| c > 3) as usize;
        for (k, (want, query, target, w)) in wants.iter().enumerate() {
            let s = asks[k];
            let (mut want, mut x) = (*want, got[k]);
            for x in [&mut want, &mut x] {
                if x[4] <= 0 || x[4] <= x[0] - s.bonus {
                    (x[3], x[4]) = (0, 0);
                }
                if x[5] >= s.give_up {
                    *x = [0; 6];
                }
            }
            lanes_done += 1;
            // 直接检验上界：C 在停下的那一行以后算的格子都不超过它
            let (stop_i, most, term) = space.quiet[k];
            if stop_i >= 0 {
                quiet += 1;
                let later = later_cells(&opt, query, target, s.w, s.h0, stop_i);
                if later == most {
                    tight[term as usize] += 1;
                }
                if later > most {
                    fail("lanes bound", round, format!(
                        "lane {k}: stopped after row {stop_i} with bound {most}, but a later cell has {later}\nquery  {query:?}\ntarget {target:?} w={} h0={}",
                        s.w, s.h0
                    ));
                }
            }
            if x != want {
                fail("lanes::extend", round, format!(
                    "lane {k} of {}: a={} b={} o={},{} e={},{} zdrop={} w={w} bonus={} h0={} give_up={}\nquery  {query:?}\ntarget {target:?}\nwant {want:?}\ngot  {x:?}",
                    asks.len(), opt.a, opt.b, opt.o_del, opt.o_ins, opt.e_del, opt.e_ins, opt.zdrop, s.bonus, s.h0, s.give_up
                ));
            }
        }
    }
    println!("lanes: {batches} batches, {lanes_done} extensions, {with_n} batches with N; {quiet} stopped by the bound, of them reached it {} {} {} (by row cells, column -1, row -1)", tight[0], tight[1], tight[2]);
}

/// 计时：从文件读出真实的延伸，逐条算与成批算（只用于测量）
fn bench_lanes(path: &str, chunk: usize, all: bool, key: u64) {
    let text = std::fs::read_to_string(path).unwrap();
    let opt = MemOpt::new();
    let costs = wide::Costs { oe_del: opt.o_del + opt.e_del, e_del: opt.e_del, oe_ins: opt.o_ins + opt.e_ins, e_ins: opt.e_ins, zdrop: opt.zdrop };
    let mut seqs = Vec::new();
    let mut asks = Vec::new();
    let mut straight = Vec::new();
    let mut raw_w = Vec::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split(' ').collect();
        let num = |k: usize| f[k].parse::<i32>().unwrap();
        let (q, t) = (f[8].as_bytes(), f[9].as_bytes());
        let qlen = num(2);
        asks.push(lanes::Ask { query: seqs.len(), qlen, target: seqs.len() + q.len(), tlen: num(3), h0: num(4), w: ksw::narrowed(&opt, qlen, num(5), num(6)), bonus: num(6), give_up: num(7) });
        seqs.extend(q.iter().map(|&c| c - b'0'));
        seqs.extend(t.iter().map(|&c| c - b'0'));
        straight.push(num(1) == 1);
        raw_w.push(num(5));
    }
    let mut buf = KswBuf::new();
    let mut old = vec![[0i32; 6]; asks.len()];
    let started = std::time::Instant::now();
    for (k, s) in asks.iter().enumerate() {
        let q = &seqs[s.query..s.query + s.qlen as usize];
        let t = &seqs[s.target..s.target + s.tlen as usize];
        old[k] = fields(&ksw::extend(&mut buf, &opt, q, t, raw_w[k], s.bonus, s.h0, s.give_up));
    }
    let t_old = started.elapsed().as_secs_f64();
    let started = std::time::Instant::now();
    let mut straight_time = 0.0;
    for (k, s) in asks.iter().enumerate() {
        if !straight[k] { continue; }
        let q = &seqs[s.query..s.query + s.qlen as usize];
        let t = &seqs[s.target..s.target + s.tlen as usize];
        let _ = ksw::course(&mut buf, &opt, q, t, raw_w[k], s.bonus, s.h0);
    }
    straight_time += started.elapsed().as_secs_f64();
    let started = std::time::Instant::now();
    for (k, s) in asks.iter().enumerate() {
        if straight[k] { continue; }
        let q = &seqs[s.query..s.query + s.qlen as usize];
        let t = &seqs[s.target..s.target + s.tlen as usize];
        let _ = ksw::course(&mut buf, &opt, q, t, raw_w[k], s.bonus, s.h0);
    }
    println!("course on the others {:.3}s", started.elapsed().as_secs_f64());
    let mut space = lanes::Space::new();
    let mut new = vec![[0i32; 6]; asks.len()];
    let (mut batches, mut lanes_used, mut skipped) = (0usize, 0usize, 0usize);
    let started = std::time::Instant::now();
    let mut from = 0;
    let mut order: Vec<usize> = Vec::new();
    let mut group = Vec::new();
    let mut got = [[0i32; 6]; 32];
    while from < asks.len() {
        let to = (from + chunk).min(asks.len());
        order.clear();
        for k in from..to {
            let s = asks[k];
            if (all || !straight[k]) && lanes::fits(opt.a, opt.b, s.h0, s.qlen) && seqs[s.query..s.query + s.qlen as usize].iter().all(|&c| c <= 4) {
                order.push(k);
            } else if all || !straight[k] {
                skipped += 1;
            }
        }
        match key {
            0 => order.sort_by_key(|&k| asks[k].qlen),
            1 => order.sort_by_key(|&k| (asks[k].qlen / 8, asks[k].h0)),
            2 => order.sort_by_key(|&k| (asks[k].qlen / 16, asks[k].h0)),
            3 => order.sort_by_key(|&k| asks[k].qlen.min(2 * asks[k].h0)),
            4 => order.sort_by_key(|&k| (asks[k].qlen.min(2 * asks[k].h0) / 8, asks[k].qlen)),
            _ => order.sort_by_key(|&k| asks[k].qlen + asks[k].h0),
        }
        for part in order.chunks(32) {
            group.clear();
            group.extend(part.iter().map(|&k| asks[k]));
            lanes::extend(&mut space, &seqs, &group, opt.a, opt.b, costs, &mut got);
            for (x, &k) in part.iter().enumerate() {
                new[k] = got[x];
            }
            batches += 1;
            lanes_used += part.len();
        }
        from = to;
    }
    let t_new = started.elapsed().as_secs_f64();
    let mut differ = 0;
    for k in 0..asks.len() {
        if !(all || !straight[k]) { continue; }
        let (mut a, mut b) = (old[k], new[k]);
        for x in [&mut a, &mut b] {
            if x[4] <= 0 || x[4] <= x[0] - asks[k].bonus { (x[3], x[4]) = (0, 0); }
            if x[5] >= asks[k].give_up { *x = [0; 6]; }
        }
        if a != b && lanes::fits(opt.a, opt.b, asks[k].h0, asks[k].qlen) { differ += 1; }
    }
    println!("lane cells {} vector cells {} (x32 = {:.1}% full) rows {} lane rows {}", space.lane_cells, space.vector_cells, 100.0 * space.lane_cells as f64 / (32.0 * space.vector_cells as f64), space.rows, space.lane_rows);
    println!("bench {path}: {} asks, {} straight; old all {t_old:.3}s (course on straight ones {straight_time:.3}s); batched {} in {batches} batches: {t_new:.3}s, {skipped} not batched, {differ} differ", asks.len(), straight.iter().filter(|&&x| x).count(), lanes_used);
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

/// 走出过主对角线两边各 `near` 格的全局比对最高多少分；没有则是很小的数
fn best_beyond(opt: &MemOpt, query: &[u8], target: &[u8], near: i32) -> i32 {
    const NONE: i32 = -(1 << 28);
    let n = query.len();
    let zone = |i: usize, j: usize| ((i as i32 - j as i32).abs() > near) as usize;
    // 到过带外的和没有到过的各一份，每份是 M、E、F 三种状态里的最高分
    let mut h = vec![[NONE; 2]; n + 1];
    let mut e = vec![[NONE; 2]; n + 1];
    h[0][0] = 0;
    for j in 1..=n {
        h[j][zone(0, j)] = -(opt.o_ins + opt.e_ins * j as i32);
    }
    for (i, &t) in target.iter().enumerate() {
        let mut above = h[0];
        h[0] = [NONE; 2];
        h[0][zone(i + 1, 0)] = -(opt.o_del + opt.e_del * (i as i32 + 1));
        e[0] = h[0];
        let mut f = [NONE; 2];
        for j in 1..=n {
            let s = opt.mat[t as usize * 5 + (query[j - 1] & 7) as usize] as i32;
            let mut now = [NONE; 2];
            for k in 0..2 {
                e[j][k] = (e[j][k] - opt.e_del).max(h[j][k] - opt.o_del - opt.e_del).max(NONE);
                f[k] = (f[k] - opt.e_ins).max(h[j - 1][k] - opt.o_ins - opt.e_ins).max(NONE);
                now[k] = (above[k] + s).max(NONE);
            }
            if zone(i + 1, j) == 1 {
                for x in [&mut now, &mut e[j], &mut f] {
                    *x = [NONE, x[0].max(x[1])];
                }
            }
            above = h[j];
            h[j] = [now[0].max(e[j][0]).max(f[0]), now[1].max(e[j][1]).max(f[1])];
        }
    }
    h[n][1]
}

fn test_global(rng: &mut Rng, rounds: usize) {
    let (mut buf, mut fresh) = (KswBuf::new(), KswBuf::new());
    let (mut wide, mut traced, mut bounds) = (0, 0, 0);
    for round in 0..rounds {
        let (name, opt) = options(rng);
        let max_len = rng.pick(&[8, 40, 150, 300, 1500, 6000]);
        if max_len > 1000 && rng.below(8) != 0 {
            continue;
        }
        let (mut query, mut target) = sequences(rng, max_len);
        if max_len <= 300 && rng.below(2) == 0 {
            query.iter_mut().for_each(|c| *c &= 3);
            let near_end = rng.below(2) == 0;
            target = braid(rng, &query, near_end);
            if rng.below(2) == 0 {
                query.reverse();
                target.reverse();
            }
        }
        let diff = query.len().abs_diff(target.len()) as i32;
        let w = diff + rng.pick(&[0, 1, 3, 3, 10, 50, 100, 400]);
        let trace = rng.below(4) != 0;
        let (mut want, mut got) = (Vec::new(), Vec::new());
        let score = ksw::global_scalar(&mut fresh, &opt, &query, &target, w, trace.then_some(&mut want));
        // 直接检验带宽的上界：够得着这个得分的比对都在带内
        if query.len() <= 300 {
            if let Some(near) = ksw::global_band(&opt, query.len(), target.len(), score) {
                let beyond = best_beyond(&opt, &query, &target, near);
                bounds += 1;
                if beyond >= score {
                    fail("global_band", round, format!("{name} a={} b={} o={},{} e={},{}: {beyond} beyond {near}, score {score}\nquery  {query:?}\ntarget {target:?}", opt.a, opt.b, opt.o_del, opt.o_ins, opt.e_del, opt.e_ins));
                }
            }
        }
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
    println!("global: {wide} by vectors, {traced} with CIGAR, {bounds} bounds checked");
}

fn locals(x: &Local) -> [i32; 7] {
    [x.score, x.te, x.qe, x.score2, x.te2, x.tb, x.qb]
}

/// 直接检验 `Scout::probe`：有空位、又走出过 `bands` 各条对角线范围（按 i - j 计）的局部比对最高多少分
fn best_off_strips(opt: &MemOpt, query: &[u8], target: &[u8], bands: &[(i32, i32)]) -> i32 {
    let n = query.len();
    let covered: Vec<bool> = (0..n + target.len()).map(|k| bands.iter().any(|b| (b.0..=b.1).contains(&(k as i32 - n as i32)))).collect();
    // 四份：没有空位的（走出过、没走出过），有空位的（走出过、没走出过）
    let mut h = vec![[0; 4]; n + 1];
    let mut e = vec![[0; 4]; n + 1];
    let mut best = 0;
    let opened = |x: [i32; 4], cost: i32| [0, 0, x[0].max(x[2]) - cost, x[1].max(x[3]) - cost];
    for (i, &t) in target.iter().enumerate() {
        let mut above = [0; 4];
        let mut f = [0; 4];
        for j in 1..=n {
            let s = opt.mat[t as usize * 5 + query[j - 1] as usize] as i32;
            let mut now = above.map(|x| if x > 0 { (x + s).max(0) } else { 0 });
            now[1] = now[1].max(s); // 从这里开始
            let (up, left) = (opened(h[j], opt.o_del + opt.e_del), opened(h[j - 1], opt.o_ins + opt.e_ins));
            for k in 0..4 {
                e[j][k] = (e[j][k] - opt.e_del).max(up[k]).max(0);
                f[k] = (f[k] - opt.e_ins).max(left[k]).max(0);
            }
            if !covered[i + 1 + n - j] {
                for x in [&mut now, &mut e[j], &mut f] {
                    *x = [x[0].max(x[1]), 0, x[2].max(x[3]), 0];
                }
            }
            above = h[j];
            for k in 0..4 {
                h[j][k] = now[k].max(e[j][k]).max(f[k]);
            }
            best = best.max(h[j][2]);
        }
    }
    best
}

fn check_probe(buf: &mut KswBuf, opt: &MemOpt, query: &[u8], target: &[u8], least: i32, score: i32) -> Option<String> {
    let costs = ksw::scout_costs(opt);
    if !ksw::plain(opt) || least <= costs.open || costs.open > 100 || query.len() as i32 * opt.a + opt.b.max(1) >= 255 || !buf.scout.prepare(costs, query) {
        return None;
    }
    let mut padded = target.to_vec();
    padded.resize(target.len() + 32, 0);
    buf.scout.probe(&padded[..target.len()], least);
    let goal = score.max(least);
    let bands: Vec<(i32, i32)> = buf.scout.strips.iter().filter_map(|s| s.reach(goal).map(|far| s.widened(far))).collect();
    let off = best_off_strips(opt, query, target, &bands);
    if off >= goal { Some(format!("{off} off {bands:?}, goal {goal}")) } else { Some(String::new()) }
}

fn test_align(rng: &mut Rng, rounds: usize) {
    let (mut buf, mut plain) = (KswBuf::new(), PlainBuf::new());
    let mut out = Vec::new();
    let (mut pairs, mut bytes, mut solved, mut bounds) = (0, 0, 0, 0);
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
                if rng.below(2) == 0 && query.iter().all(|&q| q < 4) {
                    let near_end = rng.below(2) == 0;
                    let copy = braid(rng, &query, near_end);
                    t.extend(copy);
                    continue;
                }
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
            match check_probe(&mut buf, &opt, query, t, min_sub, want[0]) {
                None => {}
                Some(why) if why.is_empty() => bounds += 1,
                Some(why) => fail("the strips of probe", round, format!("{name} a={} b={} o={},{} e={},{} min_sub={min_sub}: {why}\nquery  {query:?}\ntarget {t:?}", opt.a, opt.b, opt.o_del, opt.o_ins, opt.e_del, opt.e_ins)),
            }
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
    println!("align: {pairs} pairs, {bytes} of 8 bits, {solved} scouted, {bounds} bounds checked");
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
        // 坐标整体加上一个数，检查 2^32 以上的部分和进位
        let shifted = (rng.next() >> rng.pick(&[25, 31, 32])).wrapping_sub(rng.below(3000) as u64) & ((1 << 39) - 1);
        let mut moved = rows.clone();
        let stored = |p: u64| p.wrapping_add(1) + shifted;
        let far = Samples {
            shift: plain.sa_shift,
            low: plain.sa.iter().map(|&p| stored(p) as u32).collect(),
            high: plain.sa.iter().map(|&p| (stored(p) >> 32) as u8).collect(),
        };
        rank.locate(&mut moved, &far);
        if !moved.iter().zip(&want).all(|(&got, &want)| got == want.wrapping_add(shifted)) {
            fail("Rank::locate", round, format!("region={region} {rows:?}\nwant {want:?}\n + {shifted}\ngot  {moved:?}"));
        }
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

/// 随机的 BWT，长度超过 2^32。`common` 是占大多数的碱基，让累计数也超过 2^32。
/// 它不对应任何文本，但计数、延伸、往前走一步和起始表的推导都不需要这一点
fn big_index(rng: &mut Rng, common: u64) -> Plain {
    let n = (1u64 << 32) + 200_000_000 + rng.below(1000) as u64;
    let n_blocks = (n >> 7) as usize + 1;
    let mut blocks: Vec<u64> = Vec::with_capacity(n_blocks * 8);
    let mut count = [0u64; 4];
    let same = common.wrapping_mul(0x5555555555555555);
    for b in 0..n_blocks {
        blocks.extend_from_slice(&count);
        for w in 0..4u64 {
            // 每个碱基有 1/32 的机会换成随机的
            let pick = rng.next() & rng.next() & rng.next() & rng.next() & rng.next() & 0x5555555555555555;
            let mut x = (same & !(pick * 3)) | (rng.next() & (pick * 3));
            let first = (b as u64) * 128 + w * 32;
            let left = n.saturating_sub(first).min(32);
            if left < 32 {
                x = if left == 0 { 0 } else { x & (u64::MAX << (64 - 2 * left)) };
            }
            blocks.push(x.rotate_left(32));
            let (hi, lo) = (x >> 1 & 0x5555555555555555, x & 0x5555555555555555);
            count[1] += (lo & !hi).count_ones() as u64;
            count[2] += (hi & !lo).count_ones() as u64;
            count[3] += (hi & lo).count_ones() as u64;
            count[0] += left - ((hi | lo).count_ones() as u64).min(left);
        }
    }
    let l2 = [0, count[0], count[0] + count[1], count[0] + count[1] + count[2], n];
    let primary = if rng.below(2) == 0 { (1 << 32) + rng.below(1 << 27) as u64 } else { 1 + rng.below(1 << 31) as u64 };
    Plain { primary, l2, seq_len: n, blocks, sa_shift: 0, sa: Vec::new() }
}

/// 行号超过 2^32：分区确实是 2^32，`Block` 里的 u32 会用到接近满
fn test_big_rank(rng: &mut Rng, rounds: usize, common: u64) {
    let plain = big_index(rng, common);
    let n_blocks = plain.blocks.len() / 8;
    let mut high = Vec::new();
    for r in 0..(plain.seq_len >> 32) as usize + 1 {
        let w = &plain.blocks[(r << 25) * 8..];
        high.push([0, w[1] + w[2] + w[3], w[2] + w[3], w[3]]);
    }
    let mut rank = Rank { blocks: Vec::new(), high, region: 32, primary: plain.primary, l2: plain.l2 };
    let mut blocks = Vec::with_capacity(n_blocks * 2);
    rank.convert(&plain.blocks, 0, &mut blocks.spare_capacity_mut()[..n_blocks * 2]);
    unsafe { blocks.set_len(n_blocks * 2) };
    rank.blocks = blocks;
    let fullest = rank.blocks.iter().map(|b| b.ge[1].max(b.ge[2]).max(b.ge[3])).max().unwrap();

    // 查询多放在几个边界附近
    let n = plain.seq_len;
    let spots = [1, 1 << 31, 1 << 32, plain.primary, plain.l2[1], plain.l2[2], plain.l2[3], n, n / 2];
    let mut row = |rng: &mut Rng| {
        let near = rng.pick(&spots) + rng.below(400) as u64;
        let k = if rng.below(3) == 0 { 1 + rng.next() % n } else { near.saturating_sub(200) };
        k.max(1).min(n)
    };
    for round in 0..rounds {
        let (a, b) = (row(rng), row(rng));
        let x = [a.min(b), row(rng), a.max(b) - a.min(b) + 1];
        let c = rng.below(4);
        let (want, got) = (plain.extend(x, true), rank.extend(x, c));
        if got != want[c] || rank.extend_all(x) != want {
            fail("Rank::extend", round, format!("primary={} l2={:?} {x:?} c={c}: want {want:?}, got {got:?}", plain.primary, plain.l2));
        }
        let (want, got) = (plain.inv_psi(a), rank.back(a));
        if got != want {
            fail("Rank::back", round, format!("primary={} l2={:?} {a}: want {want}, got {got}", plain.primary, plain.l2));
        }
    }
    let k = 6;
    let kmers = kmers(&rank, k, 32);
    let mut regular = 0;
    for code in 0..1usize << (2 * k) {
        let c = code & 3;
        let mut x = [plain.l2[c] + 1, plain.l2[3 - c] + 1, plain.l2[c + 1] - plain.l2[c]];
        for i in 1..k {
            x = plain.extend(x, true)[code >> (2 * i) & 3];
        }
        if kmers.start(code) != x[0] || (kmers.regular(code) && kmers.size(code, 0) != x[2]) {
            fail("Kmers", code, format!("primary={} l2={:?}: want {x:?}, got {} {}", plain.primary, plain.l2, kmers.start(code), kmers.size(code, 0)));
        }
        regular += kmers.regular(code) as usize;
    }
    println!("big rank: {n} rows, primary {}, l2 {:?}, largest u32 count {fullest}, wraps {:?}, {rounds} rounds, {regular} regular k-mers",
        plain.primary, plain.l2, kmers.wraps);
}

/// 参考序列的坐标超过 2^32：只填用得到的几处，其余是没有碰过的全 0 内存
fn test_big_bases(rng: &mut Rng, rounds: usize) {
    let l_pac = (1u64 << 32) + 1_000_000 + rng.below(8) as u64;
    let mut pac = vec![0u8; (l_pac / 4 + 1) as usize];
    let spots: Vec<u64> = [0, 1 << 31, 1 << 32, l_pac, 2 * l_pac - (1 << 32), 2 * l_pac - (1 << 33), 2 * l_pac - (1 << 31), 1 << 33, 2 * l_pac].to_vec();
    for &p in &spots {
        let p = if p < l_pac { p } else { (2 * l_pac).saturating_sub(1 + p) };
        for at in (p / 4).saturating_sub(300)..(p / 4 + 300).min(l_pac / 4) {
            pac[at as usize] = rng.next() as u8;
        }
    }
    let base = |p: u64| {
        let forward = if p < l_pac { p } else { 2 * l_pac - 1 - p };
        let c = pac[(forward / 4) as usize] >> ((3 - forward % 4) * 2) & 3;
        if p < l_pac { c } else { 3 - c }
    };
    let mut got = Vec::new();
    for round in 0..rounds {
        let at = (rng.pick(&spots) + rng.below(800) as u64).saturating_sub(400).min(2 * l_pac - 1);
        let side = if at < l_pac { l_pac } else { 2 * l_pac };
        let n = (rng.below(400) as u64).min(side - at);
        let want: Vec<u8> = (at..at + n).map(|p| base(p)).collect();
        got.clear();
        bases::unpack(&pac, l_pac, at, n as usize, &mut got);
        if got != want || bases::base(pac.as_ptr(), l_pac, at) != base(at) {
            fail("bases::unpack", round, format!("l_pac={l_pac} at={at} n={n}\nwant {want:?}\ngot  {got:?}"));
        }
        // 可以越过两条链的分界，但不超过末尾
        let n = (rng.below(400) as u64).min(2 * l_pac - at) as usize;
        let mut query: Vec<u8> = (at..at + n as u64).map(|p| base(p)).collect();
        if n > 0 && rng.below(4) > 0 {
            let k = rng.below(n);
            query[k] = rng.pick(&[0, 1, 2, 3, 4]);
        }
        query.extend_from_slice(&[0, 1, 2, 3]);
        let want = (0..query.len()).take_while(|&i| at + (i as u64) < 2 * l_pac && query[i] == base(at + i as u64)).count();
        let got = bases::common(&pac, l_pac, at, &query, 0);
        if got != want {
            fail("bases::common", round, format!("l_pac={l_pac} at={at} want {want}, got {got}"));
        }
    }
    println!("big bases: l_pac {l_pac}, {rounds} rounds");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let number = |i: usize, default: u64| args.get(i).and_then(|s| s.parse().ok()).unwrap_or(default);
    let (rounds, seed) = (number(1, 100000) as usize, number(2, 1));
    let mut rng = Rng(seed);
    if args.get(3).map_or(false, |s| s == "bench") {
        bench_lanes(&args[4], rounds, args.get(5).map_or(false, |s| s == "all"), seed);
        return;
    }
    if args.get(3).map_or(false, |s| s == "lanes") {
        test_lanes(&mut rng, rounds);
        println!("all passed (seed {seed}, lanes)");
        return;
    }
    if args.get(3).map_or(false, |s| s == "big") {
        test_big_bases(&mut rng, rounds);
        test_big_rank(&mut rng, rounds, 3);
        test_big_rank(&mut rng, rounds, 0);
        println!("all passed (seed {seed}, big)");
        return;
    }
    test_extend(&mut rng, rounds, Inputs::Any);
    test_extend(&mut rng, rounds, Inputs::Scouted);
    test_extend(&mut rng, rounds, Inputs::Braided);
    test_lanes(&mut rng, rounds);
    test_shelf(&mut rng, rounds / 50);
    test_global(&mut rng, rounds / 2);
    test_align(&mut rng, rounds / 4);
    test_rank(&mut rng, rounds / 100 + 1);
    println!("all passed (seed {seed})");
}
