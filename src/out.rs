//! 标准输出（可被 -o 改到文件）、`-v 4` 的调试信息和错误退出。
//!
//! SAM 和 `-v 4` 的调试信息都写往标准输出，共用一个缓冲区以保持先后次序。

use std::fs::File;
use std::io::Write;
use std::os::fd::FromRawFd;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicI32, Ordering};

struct Sink {
    file: Option<File>,
    buf: Vec<u8>,
}

static SINK: Mutex<Sink> = Mutex::new(Sink { file: None, buf: Vec::new() });
static VERBOSE: AtomicI32 = AtomicI32::new(3);

const FLUSH_AT: usize = 1 << 20;
/// 这么大的一段直接写出，不再拷进缓冲区
const DIRECT: usize = 1 << 14;

pub fn verbose() -> i32 {
    VERBOSE.load(Ordering::Relaxed)
}

pub fn set_verbose(level: i32) {
    VERBOSE.store(level, Ordering::Relaxed);
}

/// 是否往标准输出打调试信息（`-v 4` 及以上）
#[inline]
pub fn debugging() -> bool {
    verbose() >= 4
}

impl Sink {
    fn flush(&mut self) {
        let buf = std::mem::take(&mut self.buf);
        self.put(&buf);
        self.buf = buf;
        self.buf.clear();
    }

    fn put(&mut self, bytes: &[u8]) {
        if bytes.is_empty() {
            return;
        }
        let file = self.file.get_or_insert_with(|| unsafe { File::from_raw_fd(1) });
        if let Err(e) = file.write_all(bytes) {
            eprintln!("[fputs] {e}");
            std::process::exit(1);
        }
    }
}

pub fn write(bytes: &[u8]) {
    let mut sink = SINK.lock().unwrap();
    if bytes.len() >= DIRECT {
        sink.flush();
        sink.put(bytes);
        return;
    }
    sink.buf.extend_from_slice(bytes);
    if sink.buf.len() >= FLUSH_AT {
        sink.flush();
    }
}

pub fn finish() {
    SINK.lock().unwrap().flush();
}

/// `-o`：之后的输出都写到这个文件
pub fn redirect(path: &[u8]) {
    let name = String::from_utf8_lossy(path).into_owned();
    match File::create(&name) {
        Ok(file) => {
            let mut sink = SINK.lock().unwrap();
            sink.flush();
            sink.file = Some(file);
        }
        Err(e) => fatal(&format!("[main_mem] fail to open file '{name}' : {e}")),
    }
}

/// 另一个线程是否正在写出上一批
static WRITING: AtomicBool = AtomicBool::new(false);

pub fn set_writing(on: bool) {
    WRITING.store(on, Ordering::Release);
}

/// 对应 C 的 err_fatal：报错，写完缓冲区，以 1 退出。前面各批的输出不能丢，要等它们写完
pub fn fatal(message: &str) -> ! {
    while WRITING.load(Ordering::Acquire) {
        std::thread::yield_now();
    }
    eprintln!("{message}");
    finish();
    std::process::exit(1);
}

/// 碱基编码对应的字符。编码 5 来自输入里的 '-'，C 代码会取到 "ACGTN" 结尾的 NUL。
pub fn base_char(code: u8) -> u8 {
    b"ACGTN\0"[code as usize]
}

/// 调试信息里的一行序列：前缀、碱基、换行
pub fn debug_bases(label: &str, bases: &[u8]) {
    let mut line = label.as_bytes().to_vec();
    for &b in bases {
        line.push(base_char(b));
    }
    line.push(b'\n');
    write(&line);
}

/// 调试信息：只在 `-v 4` 时求值并输出
macro_rules! debug {
    ($($arg:tt)*) => {
        if crate::out::debugging() {
            crate::out::write(format!($($arg)*).as_bytes());
        }
    };
}
pub(crate) use debug;
