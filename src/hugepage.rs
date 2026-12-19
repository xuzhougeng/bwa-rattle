//! 让内核用大页（2 MiB）放索引。
//!
//! 查询在索引里随机跳，用 4 KiB 的页时几乎每次都还要多一次页表查询。许多系统默认只给
//! 明确要求的内存用大页，所以在填充之前先说一声；办不到也不影响结果。

use std::ffi::{c_int, c_void};

unsafe extern "C" {
    fn madvise(addr: *mut c_void, length: usize, advice: c_int) -> c_int;
}

/// Linux 的 MADV_HUGEPAGE
const HUGE: c_int = 14;
const PAGE: usize = 4096;
const HUGE_PAGE: usize = 2 << 20;

/// 容量为 n 的空向量，够大时建议用大页
pub fn with_capacity<T>(n: usize) -> Vec<T> {
    let v: Vec<T> = Vec::with_capacity(n);
    let (start, size) = (v.as_ptr() as usize, n * std::mem::size_of::<T>());
    let first = (start + PAGE - 1) / PAGE * PAGE;
    let end = (start + size) / PAGE * PAGE;
    if size >= 2 * HUGE_PAGE {
        unsafe { madvise(first as *mut c_void, end - first, HUGE) };
    }
    v
}
