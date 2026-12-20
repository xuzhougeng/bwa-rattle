//! 命令行：main.c 的分派与 @PG 行，fastmap.c 的 main_mem。

use std::fs::File;
use std::io::Read as _;
use std::time::Instant;

use crate::cnum::{at, atof, atoi, atol, is_digit, is_punct, strtod, strtol};
use crate::driver::{self, Job};
use crate::fmindex::FmIndex;
use crate::index::{self, Index};
use crate::mathx::{c_int, log};
use crate::opts::{self, MemOpt};
use crate::out;
use crate::pair::InsertSize;
use crate::refseq::RefSeq;
use crate::seqio;

const VERSION: &str = "0.7.19-r1273";

pub fn run() -> i32 {
    let started = Instant::now();
    let mut args: Vec<Vec<u8>> = Vec::new();
    let mut given = std::env::args();
    while let Some(arg) = given.next_bytes() {
        args.push(arg.to_vec());
    }
    if args.len() < 2 {
        return usage();
    }
    if args[1] == b"dense-sa" {
        return dense_sa(&args[2..]);
    }
    if args[1] != b"mem" {
        eprintln!("[main] unrecognized command '{}' (only 'mem' and 'dense-sa' are implemented)", text(&args[1]));
        return 1;
    }
    let mut pg = format!("@PG\tID:bwa\tPN:bwa\tVN:{VERSION}\tCL:").into_bytes();
    pg.extend_from_slice(&args.join(&b' '));
    let code = mem(&args[2..], &pg);
    out::finish();
    if code == 0 {
        eprintln!("[main] Version: {VERSION}");
        eprintln!("[main] CMD: {}", text(&args.join(&b' ')));
        eprintln!("[main] Real time: {:.3} sec", started.elapsed().as_secs_f64());
    }
    code
}

fn text(s: &[u8]) -> String {
    String::from_utf8_lossy(s).into_owned()
}

fn usage() -> i32 {
    eprintln!("\nProgram: bwa (alignment via Burrows-Wheeler transformation), Rattle implementation");
    eprintln!("Version: {VERSION}\n");
    eprintln!("Usage:   bwa <command> [options]\n");
    eprintln!("Command: mem           BWA-MEM algorithm");
    eprintln!("         dense-sa      write <idxbase>.dsa, a denser suffix array that makes 'mem' faster\n");
    1
}

/// 只有 Rattle 版才有的命令：从已有的索引生成更密的后缀数组采样。`mem` 有它就用，输出不变
fn dense_sa(args: &[Vec<u8>]) -> i32 {
    let started = Instant::now();
    let (mut interval, mut n_threads) = (8, 1);
    let mut getopt = GetOpt::new(args, b"i:t:");
    while let Some((c, arg)) = getopt.next() {
        match c {
            b'i' => interval = atoi(arg),
            b't' => n_threads = atoi(arg).max(1),
            _ => return 1,
        }
    }
    if getopt.positional.len() != 1 || interval < 1 || interval > 1 << 20 || !(interval as u32).is_power_of_two() {
        eprintln!("\nUsage:   bwa dense-sa [-i INT] [-t INT] <idxbase>\n");
        eprintln!("Options: -i INT        keep one of every INT suffix array entries, a power of 2 [8]");
        eprintln!("         -t INT        number of threads [1]\n");
        return 1;
    }
    let Some(prefix) = index::locate(getopt.positional[0]) else { return 1 };
    let fm = FmIndex::load(&prefix, n_threads as usize, false, 1);
    match fm.write_dense(&prefix, interval.trailing_zeros(), n_threads as usize) {
        Ok(size) => {
            eprintln!("[main] wrote {size} bytes to {prefix}.dsa in {:.3} sec", started.elapsed().as_secs_f64());
            0
        }
        Err(e) => {
            eprintln!("[main] fail to write '{prefix}.dsa': {e}");
            1
        }
    }
}

const OPTIONS: &[u8] = b"51qpaMCSPVYjuk:c:v:s:r:t:R:A:B:O:E:U:w:L:d:T:Q:D:m:I:N:o:f:W:x:G:h:y:K:X:H:F:z:";

/// GNU getopt：选项可以出现在位置参数之后，`--` 之后全是位置参数
struct GetOpt<'a> {
    args: &'a [Vec<u8>],
    /// 认识的选项，带参数的后面跟冒号
    options: &'static [u8],
    next: usize,
    /// 正在解析的那一串短选项里的位置，0 表示没有
    within: usize,
    positional: Vec<&'a [u8]>,
}

impl<'a> GetOpt<'a> {
    fn new(args: &'a [Vec<u8>], options: &'static [u8]) -> GetOpt<'a> {
        GetOpt { args, options, next: 0, within: 0, positional: Vec::new() }
    }

    /// 下一个选项及其参数；出错时选项为 '?'
    fn next(&mut self) -> Option<(u8, &'a [u8])> {
        if self.within == 0 {
            loop {
                if self.next >= self.args.len() {
                    return None;
                }
                let arg = &self.args[self.next][..];
                if arg == b"--" {
                    for rest in &self.args[self.next + 1..] {
                        self.positional.push(&rest[..]);
                    }
                    self.next = self.args.len();
                    return None;
                }
                if arg.len() > 1 && arg[0] == b'-' {
                    self.within = 1;
                    break;
                }
                self.positional.push(arg);
                self.next += 1;
            }
        }
        let arg = &self.args[self.next][..];
        let c = arg[self.within];
        self.within += 1;
        let known = if c == b':' { None } else { self.options.iter().position(|&o| o == c) };
        let takes_value = match known {
            Some(i) => at(self.options, i + 1) == b':',
            None => false,
        };
        let mut value = &[][..];
        if takes_value && self.within < arg.len() {
            value = &arg[self.within..];
            self.within = arg.len();
        }
        let detached = takes_value && value.is_empty();
        if self.within >= arg.len() {
            self.within = 0;
            self.next += 1;
        }
        if known.is_none() {
            eprintln!("bwa: invalid option -- '{}'", c as char);
            return Some((b'?', value));
        }
        if detached {
            if self.next >= self.args.len() {
                eprintln!("bwa: option requires an argument -- '{}'", c as char);
                return Some((b'?', value));
            }
            value = &self.args[self.next][..];
            self.next += 1;
        }
        Some((c, value))
    }
}

/// 哪些选项由命令行给出，预设和 `-A` 的缩放不应覆盖它们
#[derive(Default)]
struct Given {
    a: bool,
    b: bool,
    min_out_score: bool,
    o_del: bool,
    e_del: bool,
    o_ins: bool,
    e_ins: bool,
    zdrop: bool,
    clip5: bool,
    clip3: bool,
    unpaired: bool,
    split_factor: bool,
    min_chain_weight: bool,
    min_seed_len: bool,
}

/// `INT[,INT]`，中间可以是任何标点；省略时第二个等于第一个
fn int_pair(s: &[u8]) -> (i32, i32) {
    let (first, p) = strtol(s, 0);
    let mut second = first;
    if is_punct(at(s, p)) && is_digit(at(s, p + 1)) {
        second = strtol(s, p + 1).0;
    }
    (first as i32, second as i32)
}

/// `-I FLOAT[,FLOAT[,INT[,INT]]]`
fn insert_size(s: &[u8]) -> [InsertSize; 4] {
    let mut pes = [InsertSize { failed: true, ..InsertSize::default() }; 4];
    let r = &mut pes[1];
    r.failed = false;
    let mut p;
    (r.avg, p) = strtod(s, 0);
    r.std = r.avg * 0.1;
    let another = |p: usize| is_punct(at(s, p)) && is_digit(at(s, p + 1));
    if another(p) {
        (r.std, p) = strtod(s, p + 1);
    }
    r.high = c_int(r.avg + 4.0 * r.std + 0.499);
    r.low = c_int(r.avg - 4.0 * r.std + 0.499).max(1);
    if another(p) {
        let (v, end) = strtod(s, p + 1);
        r.high = c_int(v + 0.499);
        p = end;
    }
    if another(p) {
        r.low = c_int(strtod(s, p + 1).0 + 0.499);
    }
    if out::verbose() >= 3 {
        eprintln!(
            "[M::main_mem] mean insert size: {:.3}, stddev: {:.3}, max: {}, min: {}",
            r.avg, r.std, r.high, r.low
        );
    }
    pes
}

fn find(s: &[u8], what: &[u8]) -> Option<usize> {
    if s.len() < what.len() {
        return None;
    }
    (0..s.len() - what.len() + 1).find(|&i| &s[i..i + what.len()] == what)
}

/// bwa_escape：`\t`、`\n`、`\r`、`\\`；其他转义整个丢掉
fn unescape(s: &[u8]) -> Vec<u8> {
    let mut t = Vec::new();
    let mut i = 0;
    while i < s.len() {
        if s[i] == b'\\' {
            i += 1;
            match at(s, i) {
                b't' => t.push(b'\t'),
                b'n' => t.push(b'\n'),
                b'r' => t.push(b'\r'),
                b'\\' => t.push(b'\\'),
                _ => {}
            }
        } else {
            t.push(s[i]);
        }
        i += 1;
    }
    t
}

/// bwa_set_rg：检查 `-R`，返回转义后的整行和 ID
fn read_group(s: &[u8]) -> Result<(Vec<u8>, Vec<u8>), &'static str> {
    if !s.starts_with(b"@RG") {
        return Err("the read group line is not started with @RG");
    }
    if s.contains(&b'\t') {
        return Err("the read group line contained literal <tab> characters -- replace with escaped tabs: \\t");
    }
    let line = unescape(s);
    let Some(p) = find(&line, b"\tID:") else {
        return Err("no ID within the read group line");
    };
    let rest = &line[p + 4..];
    let end = rest.iter().position(|&c| c == b'\t' || c == b'\n').unwrap_or(rest.len());
    if end + 1 > 256 {
        return Err("@RG:ID is longer than 255 characters");
    }
    let id = rest[..end].to_vec();
    Ok((line, id))
}

/// bwa_insert_header
fn insert_header(line: &[u8], header: &mut Option<Vec<u8>>) {
    if at(line, 0) != b'@' {
        return;
    }
    let line = unescape(line);
    match header {
        Some(header) => {
            header.push(b'\n');
            header.extend_from_slice(&line);
        }
        None => *header = Some(line),
    }
}

/// `-H`：以 @ 开头的是内容，否则是文件名；打不开的文件忽略
fn add_header(arg: &[u8], header: &mut Option<Vec<u8>>) {
    if at(arg, 0) == b'@' {
        insert_header(arg, header);
        return;
    }
    let Ok(mut file) = File::open(&text(arg)) else { return };
    let mut content = Vec::new();
    if file.read_to_end(&mut content).is_err() {
        return;
    }
    let mut rest = &content[..];
    while !rest.is_empty() {
        let end = match rest.iter().position(|&c| c == b'\n') {
            Some(end) if end < 0xfffe => end,
            _ => {
                eprintln!("bwa: main_mem: Assertion `buf[i-1] == '\\n'' failed.");
                std::process::abort();
            }
        };
        insert_header(&rest[..end], header);
        rest = &rest[end + 1..];
    }
}

/// 头部里以 `tag` 开头的行数
fn count_lines(header: &[u8], tag: &[u8]) -> usize {
    header.split(|&c| c == b'\n').filter(|line| line.starts_with(tag)).count()
}

/// bwa_print_sam_hdr
fn print_header(refseq: &RefSeq, header: &Option<Vec<u8>>, pg: &[u8]) {
    let mut s: Vec<u8> = Vec::new();
    let (mut n_hd, mut n_sq) = (0, 0);
    if let Some(header) = header {
        n_hd = count_lines(header, b"@HD\t");
        n_sq = count_lines(header, b"@SQ\t");
    }
    if n_hd == 0 {
        s.extend_from_slice(b"@HD\tVN:1.5\tSO:unsorted\tGO:query\n");
    } else if out::verbose() >= 2 {
        eprintln!("[W::bwa_print_sam_hdr] please don't include @HD with option -H. Continue anyway.");
    }
    if n_sq == 0 {
        for c in &refseq.contigs {
            s.extend_from_slice(b"@SQ\tSN:");
            s.extend_from_slice(&c.name);
            s.extend_from_slice(format!("\tLN:{}", c.len).as_bytes());
            s.extend_from_slice(if c.is_alt { b"\tAH:*\n" } else { b"\n" });
        }
    } else if n_sq != refseq.contigs.len() && out::verbose() >= 2 {
        eprintln!(
            "[W::bwa_print_sam_hdr] {} @SQ lines provided with -H; {} sequences in the index. Continue anyway.",
            n_sq,
            refseq.contigs.len()
        );
    }
    if let Some(header) = header {
        s.extend_from_slice(header);
        s.push(b'\n');
    }
    s.extend_from_slice(pg);
    s.push(b'\n');
    out::write(&s);
}

/// update_a：改了匹配得分时，没有另外指定的罚分按比例放大
fn scale(opt: &mut MemOpt, given: &Given) {
    let a = opt.a;
    for (given, v) in [
        (given.b, &mut opt.b),
        (given.min_out_score, &mut opt.min_out_score),
        (given.o_del, &mut opt.o_del),
        (given.e_del, &mut opt.e_del),
        (given.o_ins, &mut opt.o_ins),
        (given.e_ins, &mut opt.e_ins),
        (given.zdrop, &mut opt.zdrop),
        (given.clip5, &mut opt.pen_clip5),
        (given.clip3, &mut opt.pen_clip3),
        (given.unpaired, &mut opt.pen_unpaired),
    ] {
        if !given {
            *v = v.wrapping_mul(a);
        }
    }
}

/// `-x`
fn preset(opt: &mut MemOpt, given: &Given, mode: &[u8]) -> bool {
    let (gap_open, gap_ext, b, clip, split, weight, seed) = if mode == b"intractg" {
        (16, opt.e_del, 9, 5, opt.split_factor, opt.min_chain_weight, opt.min_seed_len)
    } else if mode == b"pacbio" || mode == b"pbref" {
        (1, 1, 1, 0, 10.0, 40, 17)
    } else if mode == b"ont2d" {
        (1, 1, 1, 0, 10.0, 20, 14)
    } else {
        eprintln!("[E::main_mem] unknown read type '{}'", text(mode));
        return false;
    };
    let keeps_ext = mode == b"intractg";
    for (given, v, to) in [
        (given.o_del, &mut opt.o_del, gap_open),
        (given.o_ins, &mut opt.o_ins, gap_open),
        (given.e_del || keeps_ext, &mut opt.e_del, gap_ext),
        (given.e_ins || keeps_ext, &mut opt.e_ins, gap_ext),
        (given.b, &mut opt.b, b),
        (given.clip5, &mut opt.pen_clip5, clip),
        (given.clip3, &mut opt.pen_clip3, clip),
        (given.min_chain_weight, &mut opt.min_chain_weight, weight),
        (given.min_seed_len, &mut opt.min_seed_len, seed),
    ] {
        if !given {
            *v = to;
        }
    }
    if !given.split_factor {
        opt.split_factor = split;
    }
    true
}

/// main_mem
fn mem(args: &[Vec<u8>], pg: &[u8]) -> i32 {
    let mut opt = MemOpt::new();
    let mut given = Given::default();
    let mut fixed_chunk_size = -1;
    let (mut ignore_alt, mut serial, mut copy_comment) = (false, false, false);
    let mut mode: Option<&[u8]> = None;
    let mut group: Option<(Vec<u8>, Vec<u8>)> = None;
    let mut header: Option<Vec<u8>> = None;
    let mut pes = None;

    let mut getopt = GetOpt::new(args, OPTIONS);
    while let Some((c, arg)) = getopt.next() {
        match c {
            b'k' => (opt.min_seed_len, given.min_seed_len) = (atoi(arg), true),
            b'1' => serial = true,
            b'x' => mode = Some(arg),
            b'w' => opt.w = atoi(arg),
            b'A' => (opt.a, given.a) = (atoi(arg), true),
            b'B' => (opt.b, given.b) = (atoi(arg), true),
            b'T' => (opt.min_out_score, given.min_out_score) = (atoi(arg), true),
            b'U' => (opt.pen_unpaired, given.unpaired) = (atoi(arg), true),
            b't' => opt.n_threads = atoi(arg).max(1),
            b'P' => opt.flag |= opts::F_NOPAIRING,
            b'a' => opt.flag |= opts::F_ALL,
            b'p' => opt.flag |= opts::F_PE | opts::F_SMARTPE,
            b'M' => opt.flag |= opts::F_NO_MULTI,
            b'S' => opt.flag |= opts::F_NO_RESCUE,
            b'Y' => opt.flag |= opts::F_SOFTCLIP,
            b'V' => opt.flag |= opts::F_REF_HDR,
            b'5' => opt.flag |= opts::F_PRIMARY5 | opts::F_KEEP_SUPP_MAPQ,
            b'q' => opt.flag |= opts::F_KEEP_SUPP_MAPQ,
            b'u' => opt.flag |= opts::F_XB,
            b'c' => opt.max_occ = atoi(arg),
            b'd' => (opt.zdrop, given.zdrop) = (atoi(arg), true),
            b'v' => out::set_verbose(atoi(arg)),
            b'j' => ignore_alt = true,
            b'r' => (opt.split_factor, given.split_factor) = (atof(arg) as f32, true),
            b'D' => opt.drop_ratio = atof(arg) as f32,
            b'm' => opt.max_matesw = atoi(arg),
            b's' => opt.split_width = atoi(arg),
            b'G' => opt.max_chain_gap = atoi(arg),
            b'N' => opt.max_chain_extend = atoi(arg),
            b'o' | b'f' => out::redirect(arg),
            b'W' => (opt.min_chain_weight, given.min_chain_weight) = (atoi(arg), true),
            b'y' => opt.max_mem_intv = atol(arg) as u64,
            b'C' => copy_comment = true,
            b'K' => fixed_chunk_size = atoi(arg),
            b'X' => opt.mask_level = atof(arg) as f32,
            b'F' => {}
            b'h' => (opt.max_xa_hits, opt.max_xa_hits_alt) = int_pair(arg),
            b'z' => opt.xa_drop_ratio = atof(arg) as f32,
            b'Q' => {
                opt.mapq_coef_len = atoi(arg) as f32;
                opt.mapq_coef_fac = if opt.mapq_coef_len > 0.0 { c_int(log(opt.mapq_coef_len as f64)) } else { 0 };
            }
            b'O' => {
                (given.o_del, given.o_ins) = (true, true);
                (opt.o_del, opt.o_ins) = int_pair(arg);
            }
            b'E' => {
                (given.e_del, given.e_ins) = (true, true);
                (opt.e_del, opt.e_ins) = int_pair(arg);
            }
            b'L' => {
                (given.clip5, given.clip3) = (true, true);
                (opt.pen_clip5, opt.pen_clip3) = int_pair(arg);
            }
            b'R' => match read_group(arg) {
                Ok(found) => group = Some(found),
                Err(why) => {
                    if out::verbose() >= 1 {
                        eprintln!("[E::bwa_set_rg] {why}");
                    }
                    return 1;
                }
            },
            b'H' => add_header(arg, &mut header),
            b'I' => pes = Some(insert_size(arg)),
            _ => return 1,
        }
    }
    let positional = getopt.positional;
    let mut rg_id = Vec::new();
    if let Some((line, id)) = group {
        insert_header(&line, &mut header);
        rg_id = id;
    }
    if positional.len() < 2 || positional.len() > 3 {
        mem_usage(&opt);
        return 1;
    }
    match mode {
        Some(mode) => {
            if !preset(&mut opt, &given, mode) {
                return 1;
            }
        }
        None => {
            if given.a {
                scale(&mut opt, &given);
            }
        }
    }
    opt.mat = opts::score_matrix(opt.a, opt.b);

    let Some(mut index) = Index::load(positional[0], opt.n_threads as usize, opt.min_seed_len) else { return 1 };
    if ignore_alt {
        for c in index.refseq.contigs.iter_mut() {
            c.is_alt = false;
        }
    }
    let cannot_open = |path: &[u8]| {
        if out::verbose() >= 1 {
            eprintln!("[E::main_mem] fail to open file `{}'.", text(path));
        }
        1
    };
    let Some(mut first) = seqio::open(positional[1]) else { return cannot_open(positional[1]) };
    let mut second = None;
    if positional.len() == 3 {
        if opt.has(opts::F_PE) {
            if out::verbose() >= 2 {
                eprintln!("[W::main_mem] when '-p' is in use, the second query file is ignored.");
            }
        } else {
            let Some(reader) = seqio::open(positional[2]) else { return cannot_open(positional[2]) };
            second = Some(reader);
            opt.flag |= opts::F_PE;
        }
    }
    print_header(&index.refseq, &header, pg);
    let chunk_size =
        if fixed_chunk_size > 0 { fixed_chunk_size } else { opt.chunk_size.wrapping_mul(opt.n_threads) };
    let job = Job { opt: &opt, index: &index, rg_id: &rg_id, copy_comment, chunk_size, pes, serial };
    driver::run(&job, &mut first, second.as_mut());
    if first.truncated() || second.is_some_and(|r| r.truncated()) {
        out::fatal("[gzclose] buffer error");
    }
    0
}

fn mem_usage(o: &MemOpt) {
    eprint!(
        "
Usage: bwa mem [options] <idxbase> <in1.fq> [in2.fq]

Algorithm options:

       -t INT        number of threads [{}]
       -k INT        minimum seed length [{}]
       -w INT        band width for banded alignment [{}]
       -d INT        off-diagonal X-dropoff [{}]
       -r FLOAT      look for internal seeds inside a seed longer than {{-k}} * FLOAT [{}]
       -y INT        seed occurrence for the 3rd round seeding [{}]
       -c INT        skip seeds with more than INT occurrences [{}]
       -D FLOAT      drop chains shorter than FLOAT fraction of the longest overlapping chain [{:.2}]
       -W INT        discard a chain if seeded bases shorter than INT [0]
       -m INT        perform at most INT rounds of mate rescues for each read [{}]
       -S            skip mate rescue
       -P            skip pairing; mate rescue performed unless -S also in use
",
        o.n_threads, o.min_seed_len, o.w, o.zdrop, o.split_factor, o.max_mem_intv, o.max_occ, o.drop_ratio, o.max_matesw
    );
    eprint!(
        "
Scoring options:

       -A INT        score for a sequence match, which scales options -TdBOELU unless overridden [{}]
       -B INT        penalty for a mismatch [{}]
       -O INT[,INT]  gap open penalties for deletions and insertions [{},{}]
       -E INT[,INT]  gap extension penalty; a gap of size k cost '{{-O}} + {{-E}}*k' [{},{}]
       -L INT[,INT]  penalty for 5'- and 3'-end clipping [{},{}]
       -U INT        penalty for an unpaired read pair [{}]

       -x STR        read type. Setting -x changes multiple parameters unless overridden [null]
                     pacbio: -k17 -W40 -r10 -A1 -B1 -O1 -E1 -L0  (PacBio reads to ref)
                     ont2d: -k14 -W20 -r10 -A1 -B1 -O1 -E1 -L0  (Oxford Nanopore 2D-reads to ref)
                     intractg: -B9 -O16 -L5  (intra-species contigs to ref)
",
        o.a, o.b, o.o_del, o.o_ins, o.e_del, o.e_ins, o.pen_clip5, o.pen_clip3, o.pen_unpaired
    );
    eprint!(
        "
Input/output options:

       -p            smart pairing (ignoring in2.fq)
       -R STR        read group header line such as '@RG\\tID:foo\\tSM:bar' [null]
       -H STR/FILE   insert STR to header if it starts with @; or insert lines in FILE [null]
       -o FILE       sam file to output results to [stdout]
       -j            treat ALT contigs as part of the primary assembly (i.e. ignore <idxbase>.alt file)
       -5            for split alignment, take the alignment with the smallest query (not genomic) coordinate as primary
       -q            don't modify mapQ of supplementary alignments
       -K INT        process INT input bases in each batch regardless of nThreads (for reproducibility) []

       -v INT        verbosity level: 1=error, 2=warning, 3=message, 4+=debugging [{}]
       -T INT        minimum score to output [{}]
       -h INT[,INT]  if there are <INT hits with score >{:.2}% of the max score, output all in XA [{},{}]
                     A second value may be given for alternate sequences.
       -z FLOAT      The fraction of the max score to use with -h [{:.6}].
       -a            output all alignments for SE or unpaired PE
       -C            append FASTA/FASTQ comment to SAM output
       -V            output the reference FASTA header in the XR tag
       -Y            use soft clipping for supplementary alignments
       -M            mark shorter split hits as secondary

       -I FLOAT[,FLOAT[,INT[,INT]]]
                     specify the mean, standard deviation (10% of the mean if absent), max
                     (4 sigma from the mean if absent) and min of the insert size distribution.
                     FR orientation only. [inferred]
       -u            output XB instead of XA; XB is XA with the alignment score and mapping quality added.

Note: Please read the man page for detailed description of the command line and options.

",
        out::verbose(), o.min_out_score, o.xa_drop_ratio as f64 * 100.0, o.max_xa_hits, o.max_xa_hits_alt, o.xa_drop_ratio
    );
}
