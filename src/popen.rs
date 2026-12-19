//! 输入参数写成 `<命令` 时，从命令的输出读（kopen.c 的 KO_PIPE）。
//!
//! Rattle 的标准库不能启动进程，所以这里调用 libc 的 popen。

use std::ffi::{c_char, c_int, c_void};
use std::fs::File;
use std::os::fd::FromRawFd;

use crate::cnum::{is_punct, is_space};

unsafe extern "C" {
    fn popen(command: *const c_char, mode: *const c_char) -> *mut c_void;
    fn fileno(stream: *mut c_void) -> c_int;
}

/// bwa 在命令里有特殊标点时交给 shell，否则按空白切开直接执行。
/// 后一种情形在这里也经过 shell，但给每个词加上引号，效果相同。
fn shell_command(command: &[u8]) -> Vec<u8> {
    let needs_shell = command.iter().any(|&c| is_punct(c) && !b"._-:".contains(&c));
    if needs_shell {
        return command.to_vec();
    }
    let mut line = b"exec".to_vec();
    for word in command.split(|&c| is_space(c)).filter(|w| !w.is_empty()) {
        line.extend_from_slice(b" '");
        line.extend_from_slice(word);
        line.push(b'\'');
    }
    line
}

/// 启动命令，返回接着它标准输出的管道
pub fn read_from(command: &[u8]) -> Option<File> {
    let mut line = shell_command(command);
    line.push(0);
    unsafe {
        let stream = popen(line.as_ptr() as *const c_char, b"r\0".as_ptr() as *const c_char);
        if stream.is_null() {
            return None;
        }
        Some(File::from_raw_fd(fileno(stream)))
    }
}
