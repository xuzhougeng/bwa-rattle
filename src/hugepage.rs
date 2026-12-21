//! 让内核用大页（2 MiB）放索引。
//!
//! 查询在索引里随机跳，用 4 KiB 的页时几乎每次都还要多一次页表查询。许多系统默认只给
//! 明确要求的内存用大页，所以在填充之前先说一声；办不到也不影响结果。
//!
//! 没有现成的 2 MiB 空闲块时，内核会当场搬动别的页来凑，一次几十毫秒到两秒，内存碎的时候多半还凑不成：
//! 人类基因组的索引有两千多块，加载曾经因此多花 4 到 7 秒，之后的计算也会被后台的搬动卡住。
//! 所以先看有没有现成的，再一块一块地要，一旦要不到就不再要，其余用普通的页。
//!
//! Rattle 的分配器也会要大页：它每次向系统要 2 MiB 时都要，计算时因此会卡住。见 `settle`。

use std::ffi::{c_int, c_uchar, c_ulong, c_void};
use std::sync::atomic::{AtomicBool, Ordering};

unsafe extern "C" {
    fn madvise(addr: *mut c_void, length: usize, advice: c_int) -> c_int;
    fn mincore(addr: *mut c_void, length: usize, vec: *mut c_uchar) -> c_int;
    fn prctl(option: c_int, a: c_ulong, b: c_ulong, c: c_ulong, d: c_ulong) -> c_int;
}

/// Linux 的 MADV_HUGEPAGE 和 MADV_NOHUGEPAGE
const HUGE: c_int = 14;
const NO_HUGE: c_int = 15;
/// Linux 的 PR_SET_THP_DISABLE
const DISABLE: c_int = 41;
const PAGE: usize = 4096;
const HUGE_PAGE: usize = 2 << 20;

/// 计算时分配器要用的大页数，宁可多算
const SPARE: usize = 256;

static GIVEN_UP: AtomicBool = AtomicBool::new(false);

/// 系统里现成的空闲大页数
fn ready() -> usize {
    std::fs::read_to_string("/proc/buddyinfo").map_or(0, |text| count(&text))
}

/// 一行是一个内存区：`Node 0, zone Normal` 之后依次是 4 KiB、8 KiB、16 KiB……的空闲块数，2 MiB 是第 9 个。
/// DMA 区是留给老设备的，不算
fn count(buddyinfo: &str) -> usize {
    let mut n = 0;
    for line in buddyinfo.lines() {
        let mut words = line.split_ascii_whitespace().skip(3);
        if words.next() == Some("DMA") {
            continue;
        }
        for (order, free) in words.enumerate().skip(9) {
            n += free.parse::<usize>().unwrap_or(0) << (order - 9);
        }
    }
    n
}

/// 给 `at` 起的 2 MiB 要一个大页。这块内存必须已分配、对齐，而且还没有内容
unsafe fn ask(at: usize) -> bool {
    let mut present = 0;
    unsafe {
        madvise(at as *mut c_void, HUGE_PAGE, HUGE);
        // 第一次写时内核才真正分配；只写了第一页，第二页也有了，就是大页
        *std::hint::black_box(at as *mut u8) = 0;
        if mincore((at + PAGE) as *mut c_void, PAGE, &mut present) == 0 && present & 1 == 1 {
            return true;
        }
        // 撤回，不让内核在后台接着凑
        madvise(at as *mut c_void, HUGE_PAGE, NO_HUGE);
    }
    false
}

/// 容量为 n 的空向量，够大时尽量用大页
pub fn with_capacity<T>(n: usize) -> Vec<T> {
    let mut v: Vec<T> = Vec::with_capacity(n);
    let end = v.as_mut_ptr() as usize + n * std::mem::size_of::<T>();
    let first = (v.as_mut_ptr() as usize).next_multiple_of(HUGE_PAGE);
    if first + HUGE_PAGE > end || GIVEN_UP.load(Ordering::Relaxed) {
        return v;
    }
    for i in 0..ready().min((end - first) / HUGE_PAGE) {
        if !unsafe { ask(first + i * HUGE_PAGE) } {
            GIVEN_UP.store(true, Ordering::Relaxed);
            break;
        }
    }
    v
}

/// 索引都放好以后调用：现成的大页不够分配器用，就让这个进程不再要。已经拿到的不受影响
pub fn settle() {
    if GIVEN_UP.load(Ordering::Relaxed) || ready() < SPARE {
        unsafe { prctl(DISABLE, 1, 0, 0, 0) };
    }
}
