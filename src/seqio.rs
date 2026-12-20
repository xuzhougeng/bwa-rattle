//! FASTA/FASTQ 输入：kseq.h 的解析规则，加上 bwa.c 的 bseq_read。

use std::fs::File;
use std::os::fd::FromRawFd;

use crate::bytes;
use crate::cnum::{is_digit, is_space};
use crate::inflate::Source;
use crate::out;
use crate::popen;

/// 一条 read。`seq` 是碱基编码：ACGT 为 0..3，'-' 为 5，其余为 4。
#[derive(Clone, Copy)]
pub struct Read<'a> {
    pub name: &'a [u8],
    pub comment: &'a [u8],
    pub seq: &'a [u8],
    /// FASTA 没有质量，为空
    pub qual: &'a [u8],
}

/// 一条 read 在 `Batch::text` 里的位置：名字、注释、序列、质量依次存放
struct Span {
    name: usize,
    name_len: usize,
    comment: usize,
    comment_len: usize,
    seq: usize,
    qual: usize,
    end: usize,
}

/// 一批 read。内容都在一块内存里，用完接着装下一批
pub struct Batch {
    text: Vec<u8>,
    spans: Vec<Span>,
}

impl Batch {
    pub fn new() -> Batch {
        Batch { text: Vec::new(), spans: Vec::new() }
    }

    pub fn len(&self) -> usize {
        self.spans.len()
    }

    pub fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }

    pub fn clear(&mut self) {
        self.text.clear();
        self.spans.clear();
    }

    /// 最后一条的碱基数
    fn last_len(&self) -> i32 {
        self.spans.last().map_or(0, |s| (s.qual - s.seq) as i32)
    }

    /// 去掉最后一条
    fn pop(&mut self) {
        if let Some(last) = self.spans.pop() {
            self.text.truncate(last.name);
        }
    }

    pub fn reads(&self) -> Vec<Read<'_>> {
        let text = &self.text[..];
        let read = |s: &Span| Read {
            name: &text[s.name..s.name + s.name_len],
            comment: &text[s.comment..s.comment + s.comment_len],
            seq: &text[s.seq..s.qual],
            qual: &text[s.qual..s.end],
        };
        self.spans.iter().map(read).collect()
    }

    /// 总碱基数
    pub fn bases(&self) -> usize {
        self.spans.iter().map(|s| s.qual - s.seq).sum()
    }

    pub fn drop_comments(&mut self) {
        for s in self.spans.iter_mut() {
            s.comment_len = 0;
        }
    }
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
    Some(Reader { source: Source::new(file), buf: Vec::new(), pos: 0, eof: false, last_char: 0 })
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

    /// ks_getuntil2：读到分隔符为止，追加到 `s`，这一项是从 `from` 开始的。没有任何数据时返回 None，
    /// 否则返回停在哪个分隔符上（到文件末尾为 0）。
    fn until(&mut self, what: Until, s: &mut Vec<u8>, from: usize) -> Option<u8> {
        if !self.more() {
            return None;
        }
        let mut stop = 0;
        while self.more() {
            let rest = &self.buf[self.pos..];
            let found = match what {
                Until::Line => bytes::find(rest, b'\n'),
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
        if what == Until::Line && s.len() - from > 1 && s[s.len() - 1] == b'\r' {
            s.pop();
        }
        Some(stop)
    }

    /// 读一条，加到 `batch` 里；文件结束或记录有错时返回 false
    fn next(&mut self, batch: &mut Batch) -> bool {
        let start = batch.text.len();
        match self.parse(&mut batch.text) {
            Some(span) => {
                batch.spans.push(span);
                true
            }
            None => {
                batch.text.truncate(start);
                false
            }
        }
    }

    /// kseq_read：文件结束或质量长度与序列不符时返回 None
    fn parse(&mut self, text: &mut Vec<u8>) -> Option<Span> {
        if self.last_char == 0 {
            loop {
                let c = self.getc()?;
                if c == b'>' || c == b'@' {
                    self.last_char = c;
                    break;
                }
            }
        }
        let name = text.len();
        let stop = self.until(Until::Space, text, name)?;
        let comment = text.len();
        if stop != b'\n' {
            self.until(Until::Line, text, comment);
        }
        let seq = text.len();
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
            text.push(c);
            self.until(Until::Line, text, seq);
        }
        let qual = text.len();
        let len = qual - seq;
        if has_qual {
            loop {
                if self.getc()? == b'\n' {
                    break;
                }
            }
            while self.until(Until::Line, text, qual).is_some() && text.len() - qual < len {}
            self.last_char = 0;
            if text.len() - qual != len {
                return None;
            }
        }
        // trim_readno：去掉 /1、/2
        let mut shown = &text[name..comment];
        let n = shown.len();
        if n > 2 && shown[n - 2] == b'/' && is_digit(shown[n - 1]) {
            shown = &shown[..n - 2];
        }
        // 名字以后都当 C 字符串用
        let name_len = until_nul(shown).len();
        bytes::encode(&mut text[seq..qual]);
        Some(Span { name, name_len, comment, comment_len: seq - comment, seq, qual, end: text.len() })
    }

    /// 输入是否在 gzip 流的中途断掉
    pub fn truncated(&self) -> bool {
        self.source.truncated
    }
}

/// C 字符串：到第一个 NUL 为止
pub fn until_nul(s: &[u8]) -> &[u8] {
    &s[..bytes::find(s, 0).unwrap_or(s.len())]
}

/// bseq_read：读一批放进 `batch`，总碱基数达到 `chunk_size` 为止；有第二个文件时两端交错存放
pub fn read_batch(chunk_size: i32, first: &mut Reader, mut second: Option<&mut Reader>, batch: &mut Batch) {
    batch.clear();
    if batch.text.capacity() == 0 {
        // 省去边读边长时的搬动；没有用到的部分不占物理内存
        batch.text.reserve((chunk_size.max(0) as usize).min(1 << 25) / 2 * 5);
    }
    let mut size = 0i32;
    while first.next(batch) {
        size = size.wrapping_add(batch.last_len());
        if let Some(second) = &mut second {
            if !second.next(batch) {
                eprintln!("[W::bseq_read] the 2nd file has fewer sequences.");
                size = size.wrapping_sub(batch.last_len());
                batch.pop();
                break;
            }
            size = size.wrapping_add(batch.last_len());
        }
        if size >= chunk_size && batch.len() & 1 == 0 {
            break;
        }
    }
    if size == 0 {
        if let Some(second) = second {
            if second.next(&mut Batch::new()) {
                eprintln!("[W::bseq_read] the 1st file has fewer sequences.");
            }
        }
    }
}
