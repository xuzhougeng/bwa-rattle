//! 读输入文件，gzip 自动解压，语义同 zlib 的 gzread：
//! 不以 gzip 魔数开头的原样读出；多个成员依次解开；成员之后的其他数据忽略；
//! 在中途截断时给出已解开的部分，并留下 `truncated` 标记（zlib 到 gzclose 才报错）。

use std::fs::File;
use std::io::Read;

const IN_SIZE: usize = 1 << 17;
const WINDOW: usize = 1 << 15;
/// 每次解压到输出积累了这么多为止
const OUT_STEP: usize = 1 << 17;
/// kseq.h 的缓冲区大小
const CHUNK: usize = 1 << 14;

/// 解码表：下标是接下来的 `bits` 位，内容是 符号<<4 | 码长；0 表示没有这个码
struct Codes {
    bits: u32,
    table: Vec<u16>,
}

enum State {
    /// 还没看过文件开头
    Start,
    /// 一个成员结束之后
    Between,
    Plain,
    /// 在 deflate 流里，下一个是块头
    Block,
    Stored(usize),
    Compressed,
    End,
}

pub struct Source {
    file: File,
    input: Vec<u8>,
    pos: usize,
    len: usize,
    at_eof: bool,
    bits: u64,
    n_bits: u32,
    state: State,
    last_block: bool,
    literals: Codes,
    distances: Codes,
    crc_table: Vec<u32>,
    crc: u32,
    total: u32,
    /// 已解开的数据，其中前 `given` 字节已经交出，留着供回指
    out: Vec<u8>,
    given: usize,
    /// 解压因何中断；要等 `out` 交完才轮到它
    stopped: Option<Stop>,
    pub truncated: bool,
}

/// 解压过程中断的原因
enum Stop {
    Truncated,
    Invalid(&'static str),
    Io(std::io::Error),
}

type Step<T> = Result<T, Stop>;

const LENGTH_BASE: [u16; 29] =
    [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258];
const LENGTH_BITS: [u8; 29] = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0];
const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145,
    8193, 12289, 16385, 24577,
];
const DIST_BITS: [u8; 30] =
    [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13];
const CODE_ORDER: [usize; 19] = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];

/// 由码长建表。允许不完整的码只有一个的情形（zlib 也允许）。
fn build_codes(lengths: &[u8]) -> Step<Codes> {
    let mut count = [0u32; 16];
    for &l in lengths {
        count[l as usize] += 1;
    }
    count[0] = 0;
    let bits = (1..16).rev().find(|&l| count[l as usize] != 0).unwrap_or(0) as u32;
    if bits == 0 {
        return Ok(Codes { bits: 1, table: vec![0; 2] });
    }
    let mut left = 1i32;
    let mut next = [0u32; 16];
    let mut code = 0;
    for l in 1..16 {
        left = (left << 1) - count[l] as i32;
        if left < 0 {
            return Err(Stop::Invalid("over-subscribed code"));
        }
        code = (code + count[l - 1]) << 1;
        next[l] = code;
    }
    if left > 0 && bits != 1 {
        return Err(Stop::Invalid("incomplete code"));
    }
    let mut table = vec![0u16; 1 << bits];
    for (symbol, &l) in lengths.iter().enumerate() {
        if l == 0 {
            continue;
        }
        let code = next[l as usize];
        next[l as usize] += 1;
        // 码在流里是高位在前，而位缓冲区低位在前
        let mut at = (code.reverse_bits() >> (32 - l as u32)) as usize;
        while at < table.len() {
            table[at] = (symbol as u16) << 4 | l as u16;
            at += 1 << l;
        }
    }
    Ok(Codes { bits, table })
}

fn crc_tables() -> Vec<u32> {
    let mut t = vec![0u32; 8 * 256];
    for i in 0..256 {
        let mut c = i as u32;
        for _ in 0..8 {
            c = if c & 1 != 0 { c >> 1 ^ 0xedb88320 } else { c >> 1 };
        }
        t[i] = c;
    }
    for i in 256..8 * 256 {
        t[i] = t[i - 256] >> 8 ^ t[(t[i - 256] & 0xff) as usize];
    }
    t
}

fn update_crc(t: &[u32], mut c: u32, data: &[u8]) -> u32 {
    c = !c;
    let (words, rest) = data.split_at(data.len() & !7);
    for w in words.chunks_exact(8) {
        let lo = c ^ (w[0] as u32 | (w[1] as u32) << 8 | (w[2] as u32) << 16 | (w[3] as u32) << 24);
        c = t[7 * 256 + (lo & 0xff) as usize]
            ^ t[6 * 256 + (lo >> 8 & 0xff) as usize]
            ^ t[5 * 256 + (lo >> 16 & 0xff) as usize]
            ^ t[4 * 256 + (lo >> 24) as usize]
            ^ t[3 * 256 + w[4] as usize]
            ^ t[2 * 256 + w[5] as usize]
            ^ t[256 + w[6] as usize]
            ^ t[w[7] as usize];
    }
    for &b in rest {
        c = c >> 8 ^ t[((c ^ b as u32) & 0xff) as usize];
    }
    !c
}

impl Source {
    pub fn new(file: File) -> Source {
        let empty = || Codes { bits: 1, table: vec![0; 2] };
        Source {
            file,
            input: vec![0; IN_SIZE],
            pos: 0,
            len: 0,
            at_eof: false,
            bits: 0,
            n_bits: 0,
            state: State::Start,
            last_block: false,
            literals: empty(),
            distances: empty(),
            crc_table: Vec::new(),
            crc: 0,
            total: 0,
            out: Vec::new(),
            given: 0,
            stopped: None,
            truncated: false,
        }
    }

    /// 读出下一段数据，替换 `buf` 的内容；读完后为空。
    ///
    /// bwa 每次向 gzread 要 CHUNK 字节，错误和截断在哪一次被发现，决定了之前的数据是否有效、
    /// 提前停止读入时是否报错。所以这里也只给出整数个 CHUNK，凑不满时才处理 `stopped`。
    pub fn read(&mut self, buf: &mut Vec<u8>) -> Result<(), String> {
        buf.clear();
        loop {
            let ready = self.out.len() - self.given;
            if ready >= CHUNK {
                buf.extend_from_slice(&self.out[self.given..self.given + ready / CHUNK * CHUNK]);
                break;
            }
            if let State::End = self.state {
                match &self.stopped {
                    None => {}
                    Some(Stop::Truncated) => self.truncated = true,
                    Some(Stop::Invalid(what)) => return Err(what.to_string()),
                    Some(Stop::Io(e)) => return Err(format!("{e}")),
                }
                buf.extend_from_slice(&self.out[self.given..]);
                break;
            }
            // 丢掉已交出且不会再被回指的部分
            let used = self.given.min(self.out.len().saturating_sub(WINDOW));
            self.out.copy_within(used.., 0);
            self.out.truncate(self.out.len() - used);
            self.given -= used;
            if let Err(stop) = self.inflate(self.out.len() + OUT_STEP) {
                self.stopped = Some(stop);
                self.state = State::End;
            }
        }
        self.given += buf.len();
        Ok(())
    }

    /// 再读一些压缩数据；到文件末尾返回 false
    fn fill(&mut self) -> Step<bool> {
        if self.at_eof {
            return Ok(false);
        }
        // 留着刚读过的 8 字节：它们可能还在位缓冲区里，`header` 会退回去
        let used = self.pos.saturating_sub(8);
        self.input.copy_within(used..self.len, 0);
        self.len -= used;
        self.pos -= used;
        let n = self.file.read(&mut self.input[self.len..]).map_err(Stop::Io)?;
        self.len += n;
        self.at_eof = n == 0;
        Ok(n > 0)
    }

    /// 尽量把位缓冲区补到 56 位以上
    #[inline]
    fn refill(&mut self) -> Step<()> {
        while self.n_bits <= 56 {
            if self.pos == self.len && !self.fill()? {
                break;
            }
            self.bits |= (self.input[self.pos] as u64) << self.n_bits;
            self.pos += 1;
            self.n_bits += 8;
        }
        Ok(())
    }

    #[inline]
    fn take(&mut self, n: u32) -> Step<u32> {
        if self.n_bits < n {
            self.refill()?;
            if self.n_bits < n {
                return Err(Stop::Truncated);
            }
        }
        let v = self.bits as u32 & ((1u64 << n) - 1) as u32;
        self.bits >>= n;
        self.n_bits -= n;
        Ok(v)
    }

    fn byte(&mut self) -> Step<u32> {
        self.take(8)
    }

    #[inline]
    fn accept(&mut self, entry: u16) -> Step<usize> {
        let l = (entry & 15) as u32;
        if l == 0 {
            // 只有空表和仅含一个码的表才有空格，看一位就知道
            return Err(if self.n_bits == 0 { Stop::Truncated } else { Stop::Invalid("invalid code") });
        }
        if l > self.n_bits {
            return Err(Stop::Truncated);
        }
        self.bits >>= l;
        self.n_bits -= l;
        Ok((entry >> 4) as usize)
    }

    /// 解压，直到 `out` 至少有 `target` 字节、一个成员结束或者没有更多数据
    fn inflate(&mut self, target: usize) -> Step<()> {
        loop {
            match self.state {
                State::Start | State::Between => {
                    let started = !matches!(self.state, State::Start);
                    self.header(started)?;
                }
                State::Block => {
                    if self.last_block {
                        return self.trailer();
                    }
                    self.block_header()?;
                }
                State::Stored(left) => {
                    if left == 0 {
                        self.state = State::Block;
                        continue;
                    }
                    if self.out.len() >= target {
                        return Ok(());
                    }
                    if self.n_bits > 0 {
                        // 块头之后位缓冲区里剩的都是整字节
                        let b = self.byte()? as u8;
                        self.out.push(b);
                        self.account(self.out.len() - 1);
                        self.state = State::Stored(left - 1);
                        continue;
                    }
                    if self.pos == self.len && !self.fill()? {
                        return Err(Stop::Truncated);
                    }
                    let n = left.min(self.len - self.pos);
                    self.out.extend_from_slice(&self.input[self.pos..self.pos + n]);
                    self.account(self.out.len() - n);
                    self.pos += n;
                    self.state = State::Stored(left - n);
                }
                State::Compressed => {
                    if self.out.len() >= target {
                        return Ok(());
                    }
                    let from = self.out.len();
                    let stopped = self.symbols(target);
                    self.account(from);
                    if stopped? {
                        self.state = State::Block;
                    }
                }
                State::Plain => {
                    if self.out.len() >= target {
                        return Ok(());
                    }
                    if self.pos == self.len && !self.fill()? {
                        self.state = State::End;
                        return Ok(());
                    }
                    self.out.extend_from_slice(&self.input[self.pos..self.len]);
                    self.pos = self.len;
                }
                State::End => return Ok(()),
            }
        }
    }

    /// 把 out[from..] 计入校验和与长度
    fn account(&mut self, from: usize) {
        self.crc = update_crc(&self.crc_table, self.crc, &self.out[from..]);
        self.total = self.total.wrapping_add((self.out.len() - from) as u32);
    }

    /// 解出一串符号；到块尾返回 true，输出够了返回 false
    fn symbols(&mut self, target: usize) -> Step<bool> {
        let literals = std::mem::take(&mut self.literals.table);
        let distances = std::mem::take(&mut self.distances.table);
        let result = self.decode(&literals, &distances, target);
        self.literals.table = literals;
        self.distances.table = distances;
        result
    }

    fn decode(&mut self, literals: &[u16], distances: &[u16], target: usize) -> Step<bool> {
        let literal_mask = (1usize << self.literals.bits) - 1;
        let distance_mask = (1usize << self.distances.bits) - 1;
        while self.out.len() < target {
            if self.n_bits < 48 {
                self.refill()?;
            }
            let symbol = self.accept(literals[self.bits as usize & literal_mask])?;
            if symbol < 256 {
                self.out.push(symbol as u8);
                continue;
            }
            if symbol == 256 {
                return Ok(true);
            }
            let i = symbol - 257;
            if i >= 29 {
                return Err(Stop::Invalid("invalid literal/length code"));
            }
            let length = LENGTH_BASE[i] as usize + self.take(LENGTH_BITS[i] as u32)? as usize;
            let j = self.accept(distances[self.bits as usize & distance_mask])?;
            if j >= 30 {
                return Err(Stop::Invalid("invalid distance code"));
            }
            let distance = DIST_BASE[j] as usize + self.take(DIST_BITS[j] as u32)? as usize;
            let end = self.out.len();
            if distance > end {
                return Err(Stop::Invalid("invalid distance too far back"));
            }
            let from = end - distance;
            if distance >= length {
                self.out.extend_from_within(from..from + length);
            } else {
                for k in 0..length {
                    let b = self.out[from + k];
                    self.out.push(b);
                }
            }
        }
        Ok(false)
    }

    /// 成员的开头。没有更多成员时转到 End，文件根本不是 gzip 时转到 Plain。
    fn header(&mut self, started: bool) -> Step<()> {
        // 上一个成员之后，把位缓冲区里没用到的字节退回去
        self.pos -= (self.n_bits / 8) as usize;
        self.bits = 0;
        self.n_bits = 0;
        while self.len - self.pos < 2 && self.fill()? {}
        let is_gzip = self.len - self.pos >= 2 && self.input[self.pos] == 31 && self.input[self.pos + 1] == 139;
        if !is_gzip {
            self.state = if started { State::End } else { State::Plain };
            return Ok(());
        }
        if self.crc_table.is_empty() {
            self.crc_table = crc_tables();
        }
        // 读过的头部，留着算校验和
        let mut head = Vec::new();
        self.copy(2, &mut head)?;
        self.copy(2, &mut head)?;
        if head[2] != 8 {
            return Err(Stop::Invalid("unknown compression method"));
        }
        let flags = head[3];
        if flags & 0xe0 != 0 {
            return Err(Stop::Invalid("unknown header flags set"));
        }
        self.copy(6, &mut head)?; // 时间、XFL、OS
        if flags & 4 != 0 {
            let at = head.len();
            self.copy(2, &mut head)?;
            let len = head[at] as usize | (head[at + 1] as usize) << 8;
            self.copy(len, &mut head)?;
        }
        for flag in [8, 16] {
            if flags & flag != 0 {
                loop {
                    self.copy(1, &mut head)?;
                    if head[head.len() - 1] == 0 {
                        break;
                    }
                }
            }
        }
        if flags & 2 != 0 && self.take(16)? != update_crc(&self.crc_table, 0, &head) & 0xffff {
            return Err(Stop::Invalid("header crc mismatch"));
        }
        self.crc = 0;
        self.total = 0;
        self.last_block = false;
        self.state = State::Block;
        Ok(())
    }

    /// 再读 n 个字节，接到 `to` 后面
    fn copy(&mut self, n: usize, to: &mut Vec<u8>) -> Step<()> {
        for _ in 0..n {
            let b = self.byte()?;
            to.push(b as u8);
        }
        Ok(())
    }

    fn trailer(&mut self) -> Step<()> {
        self.take(self.n_bits % 8)?;
        // 读到一项就核对一项：后面截断了，前面的错也要先报
        let crc = self.take(16)? | self.take(16)? << 16;
        if crc != self.crc {
            return Err(Stop::Invalid("incorrect data check"));
        }
        let total = self.take(16)? | self.take(16)? << 16;
        if total != self.total {
            return Err(Stop::Invalid("incorrect length check"));
        }
        self.state = State::Between;
        Ok(())
    }

    fn block_header(&mut self) -> Step<()> {
        self.last_block = self.take(1)? == 1;
        match self.take(2)? {
            0 => {
                self.take(self.n_bits % 8)?;
                let len = self.take(16)?;
                if self.take(16)? != len ^ 0xffff {
                    return Err(Stop::Invalid("invalid stored block lengths"));
                }
                self.state = State::Stored(len as usize);
            }
            1 => {
                let mut lengths = [8u8; 288];
                lengths[144..256].fill(9);
                lengths[256..280].fill(7);
                self.literals = build_codes(&lengths)?;
                self.distances = build_codes(&[5; 32])?;
                self.state = State::Compressed;
            }
            2 => {
                let n_literal = self.take(5)? as usize + 257;
                let n_distance = self.take(5)? as usize + 1;
                let n_code = self.take(4)? as usize + 4;
                if n_literal > 286 || n_distance > 30 {
                    return Err(Stop::Invalid("too many length or distance symbols"));
                }
                let mut lengths = [0u8; 19];
                for &at in &CODE_ORDER[..n_code] {
                    lengths[at] = self.take(3)? as u8;
                }
                let codes = build_codes(&lengths)?;
                let mask = (1usize << codes.bits) - 1;
                let mut lengths = [0u8; 320];
                let n = n_literal + n_distance;
                let mut i = 0;
                while i < n {
                    self.refill()?;
                    let symbol = self.accept(codes.table[self.bits as usize & mask])?;
                    if symbol < 16 {
                        lengths[i] = symbol as u8;
                        i += 1;
                        continue;
                    }
                    let (value, repeat) = match symbol {
                        16 => {
                            let more = self.take(2)?;
                            if i == 0 {
                                return Err(Stop::Invalid("invalid bit length repeat"));
                            }
                            (lengths[i - 1], 3 + more)
                        }
                        17 => (0, 3 + self.take(3)?),
                        _ => (0, 11 + self.take(7)?),
                    };
                    let end = i + repeat as usize;
                    if end > n {
                        return Err(Stop::Invalid("invalid bit length repeat"));
                    }
                    lengths[i..end].fill(value);
                    i = end;
                }
                if lengths[256] == 0 {
                    return Err(Stop::Invalid("invalid code -- missing end-of-block"));
                }
                self.literals = build_codes(&lengths[..n_literal])?;
                self.distances = build_codes(&lengths[n_literal..n])?;
                self.state = State::Compressed;
            }
            _ => return Err(Stop::Invalid("invalid block type")),
        }
        Ok(())
    }
}
