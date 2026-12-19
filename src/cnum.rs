//! C 的数字解析与输出：atoi、strtol、strtod、isspace 一族，以及 kstring.h 的 kputw。

pub fn is_space(c: u8) -> bool {
    c == b' ' || (c >= 9 && c <= 13)
}

pub fn is_digit(c: u8) -> bool {
    c >= b'0' && c <= b'9'
}

pub fn is_punct(c: u8) -> bool {
    c > 32 && c < 127 && !is_digit(c) && !((c | 32) >= b'a' && (c | 32) <= b'z')
}

/// 越过末尾时给 0，相当于读到字符串结尾的 NUL
pub fn at(s: &[u8], i: usize) -> u8 {
    if i < s.len() { s[i] } else { 0 }
}

/// 十进制 `strtol`，返回值和停下的位置；溢出时饱和
pub fn strtol(s: &[u8], start: usize) -> (i64, usize) {
    let mut i = start;
    while is_space(at(s, i)) {
        i += 1;
    }
    let negative = at(s, i) == b'-';
    if negative || at(s, i) == b'+' {
        i += 1;
    }
    if !is_digit(at(s, i)) {
        return (0, start);
    }
    let mut v = 0i64;
    while is_digit(at(s, i)) {
        let d = (s[i] - b'0') as i64;
        // 用负数累加，这样 i64::MIN 也能表示
        v = v.saturating_mul(10).saturating_sub(d);
        i += 1;
    }
    if negative { (v, i) } else { (if v == i64::MIN { i64::MAX } else { -v }, i) }
}

pub fn atol(s: &[u8]) -> i64 {
    strtol(s, 0).0
}

pub fn atoi(s: &[u8]) -> i32 {
    atol(s) as i32
}

/// `strtod`：十进制、inf 和 nan；不支持十六进制浮点
pub fn strtod(s: &[u8], start: usize) -> (f64, usize) {
    let mut i = start;
    while is_space(at(s, i)) {
        i += 1;
    }
    let from = i;
    let negative = at(s, i) == b'-';
    if negative || at(s, i) == b'+' {
        i += 1;
    }
    for (word, value) in [(&b"infinity"[..], f64::INFINITY), (&b"inf"[..], f64::INFINITY), (&b"nan"[..], f64::NAN)] {
        if s.len() >= i + word.len() && s[i..i + word.len()].eq_ignore_ascii_case(word) {
            return (if negative { -value } else { value }, i + word.len());
        }
    }
    let digits = i;
    while is_digit(at(s, i)) {
        i += 1;
    }
    let mut count = i - digits;
    if at(s, i) == b'.' {
        let dot = i;
        i += 1;
        while is_digit(at(s, i)) {
            i += 1;
        }
        count += i - dot - 1;
    }
    if count == 0 {
        return (0.0, start);
    }
    if at(s, i) | 32 == b'e' {
        let mut j = i + 1;
        if at(s, j) == b'-' || at(s, j) == b'+' {
            j += 1;
        }
        if is_digit(at(s, j)) {
            while is_digit(at(s, j)) {
                j += 1;
            }
            i = j;
        }
    }
    let text = String::from_utf8_lossy(&s[from..i]).into_owned();
    (text.parse::<f64>().unwrap_or(0.0), i)
}

pub fn atof(s: &[u8]) -> f64 {
    strtod(s, 0).0
}

/// kputw / kputl
pub fn put_int(out: &mut Vec<u8>, v: i64) {
    if v >= 0 && v < 10 {
        out.push(b'0' + v as u8);
        return;
    }
    let mut buf = [0u8; 20];
    let mut n = 20;
    let mut x = v.unsigned_abs();
    while x > 0 {
        n -= 1;
        buf[n] = b'0' + (x % 10) as u8;
        x /= 10;
    }
    if v < 0 {
        out.push(b'-');
    }
    out.extend_from_slice(&buf[n..]);
}

/// printf 的 `%.4g`
pub fn format_g4(v: f64) -> String {
    if !v.is_finite() {
        return if v.is_nan() { "-nan".to_string() } else if v > 0.0 { "inf".to_string() } else { "-inf".to_string() };
    }
    if v == 0.0 {
        return if v.is_sign_negative() { "-0".to_string() } else { "0".to_string() };
    }
    let e = format!("{:.3e}", v);
    let cut = e.find('e').unwrap();
    let x: i32 = e[cut + 1..].parse().unwrap();
    let trim = |s: &str| -> String {
        if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() }
    };
    if x < -4 || x >= 4 {
        let sign = if x < 0 { '-' } else { '+' };
        format!("{}e{}{:02}", trim(&e[..cut]), sign, x.abs())
    } else {
        trim(&format!("{:.*}", (3 - x) as usize, v))
    }
}
