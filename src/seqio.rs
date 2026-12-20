//! FASTA/FASTQ 输入：kseq.h 的解析规则，加上 bwa.c 的 bseq_read。

use std::fs::File;
use std::os::fd::FromRawFd;

use crate::cnum::{is_digit, is_space};
use crate::inflate::Source;
use crate::out;
use crate::popen;

/// 一条 read。`seq` 是碱基编码：ACGT 为 0..3，'-' 为 5，其余为 4。
pub struct Read {
    pub name: Vec<u8>,
    pub comment: Vec<u8>,
    pub seq: Vec<u8>,
    /// FASTA 没有质量，为空
    pub qual: Vec<u8>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Until {
    Space,
    Line,
}

pub struct Reader {
    source: Source,
    buf: Vec<u8>,
    pos: usize,
    eof: bool,
    /// 上一次读时已经读掉的记录开头字符，0 表示没有
    last_char: u8,
    encode: [u8; 256],
}

/// kopen：`-` 是标准输入，`<命令` 是命令的输出，其余是文件
pub fn open(path: &[u8]) -> Option<Reader> {
    let start = path.iter().position(|&c| !is_space(c)).unwrap_or(path.len());
    let file = if path == b"-" {
        unsafe { File::from_raw_fd(0) }
    } else if start < path.len() && path[start] == b'<' {
        popen::read_from(&path[start + 1..])?
    } else {
        File::open(&String::from_utf8_lossy(path).into_owned()).ok()?
    };
    let mut encode = [4u8; 256];
    // nst_nt4_table；值小于 4 的字节会被当作已经编码过的碱基
    for (c, code) in [(b'A', 0), (b'C', 1), (b'G', 2), (b'T', 3)] {
        encode[c as usize] = code;
        encode[(c | 32) as usize] = code;
        encode[code as usize] = code;
    }
    encode[b'-' as usize] = 5;
    Some(Reader { source: Source::new(file), buf: Vec::new(), pos: 0, eof: false, last_char: 0, encode })
}

impl Reader {
    /// 缓冲区用完时再读一段；没有更多数据时返回 false
    #[inline]
    fn more(&mut self) -> bool {
        if self.pos < self.buf.len() {
            return true;
        }
        if self.eof {
            return false;
        }
        self.pos = 0;
        if let Err(e) = self.source.read(&mut self.buf) {
            out::fatal(&format!("[gzread] {e}"));
        }
        self.eof = self.buf.is_empty();
        !self.eof
    }

    #[inline]
    fn getc(&mut self) -> Option<u8> {
        if !self.more() {
            return None;
        }
        self.pos += 1;
        Some(self.buf[self.pos - 1])
    }

    /// ks_getuntil2：读到分隔符为止，追加到 `s`。没有任何数据时返回 None，
    /// 否则返回停在哪个分隔符上（到文件末尾为 0）。
    fn until(&mut self, what: Until, s: &mut Vec<u8>) -> Option<u8> {
        if !self.more() {
            return None;
        }
        let mut stop = 0;
        while self.more() {
            let rest = &self.buf[self.pos..];
            let found = match what {
                Until::Line => rest.iter().position(|&c| c == b'\n'),
                Until::Space => rest.iter().position(|&c| is_space(c)),
            };
            match found {
                Some(n) => {
                    s.extend_from_slice(&rest[..n]);
                    stop = rest[n];
                    self.pos += n + 1;
                    break;
                }
                None => {
                    s.extend_from_slice(rest);
                    self.pos = self.buf.len();
                }
            }
        }
        if what == Until::Line && s.len() > 1 && s[s.len() - 1] == b'\r' {
            s.pop();
        }
        Some(stop)
    }

    /// kseq_read：文件结束或质量长度与序列不符时返回 None
    fn next(&mut self) -> Option<Read> {
        if self.last_char == 0 {
            loop {
                let c = self.getc()?;
                if c == b'>' || c == b'@' {
                    self.last_char = c;
                    break;
                }
            }
        }
        let mut read = Read { name: Vec::new(), comment: Vec::new(), seq: Vec::new(), qual: Vec::new() };
        let stop = self.until(Until::Space, &mut read.name)?;
        if stop != b'\n' {
            self.until(Until::Line, &mut read.comment);
        }
        let mut has_qual = false;
        while let Some(c) = self.getc() {
            if c == b'\n' {
                continue;
            }
            if c == b'>' || c == b'@' {
                self.last_char = c;
                break;
            }
            if c == b'+' {
                has_qual = true;
                break;
            }
            read.seq.push(c);
            self.until(Until::Line, &mut read.seq);
        }
        if has_qual {
            loop {
                if self.getc()? == b'\n' {
                    break;
                }
            }
            read.qual.reserve(read.seq.len() + 1);
            while self.until(Until::Line, &mut read.qual).is_some() && read.qual.len() < read.seq.len() {}
            self.last_char = 0;
            if read.qual.len() != read.seq.len() {
                return None;
            }
        }
        // trim_readno：去掉 /1、/2
        let n = read.name.len();
        if n > 2 && read.name[n - 2] == b'/' && is_digit(read.name[n - 1]) {
            read.name.truncate(n - 2);
        }
        // 名字以后都当 C 字符串用
        let n = until_nul(&read.name).len();
        read.name.truncate(n);
        for c in read.seq.iter_mut() {
            *c = self.encode[*c as usize];
        }
        Some(read)
    }

    /// 输入是否在 gzip 流的中途断掉
    pub fn truncated(&self) -> bool {
        self.source.truncated
    }
}

/// C 字符串：到第一个 NUL 为止
pub fn until_nul(s: &[u8]) -> &[u8] {
    &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())]
}

/// bseq_read：读一批，总碱基数达到 `chunk_size` 为止；有第二个文件时两端交错存放
pub fn read_batch(chunk_size: i32, first: &mut Reader, mut second: Option<&mut Reader>) -> Vec<Read> {
    let mut reads = Vec::new();
    let mut size = 0i32;
    while let Some(r1) = first.next() {
        let mut r2 = None;
        if let Some(second) = &mut second {
            r2 = second.next();
            if r2.is_none() {
                eprintln!("[W::bseq_read] the 2nd file has fewer sequences.");
                break;
            }
        }
        size = size.wrapping_add(r1.seq.len() as i32);
        reads.push(r1);
        if let Some(r2) = r2 {
            size = size.wrapping_add(r2.seq.len() as i32);
            reads.push(r2);
        }
        if size >= chunk_size && reads.len() & 1 == 0 {
            break;
        }
    }
    if size == 0 {
        if let Some(second) = second {
            if second.next().is_some() {
                eprintln!("[W::bseq_read] the 1st file has fewer sequences.");
            }
        }
    }
    reads
}
