//! 线程调度：把一批任务分给若干线程（kthread.c 的 kt_for）。

use std::sync::atomic::{AtomicUsize, Ordering};

struct Items<T>(*mut T);
unsafe impl<T: Send> Send for Items<T> {}
unsafe impl<T: Send> Sync for Items<T> {}

/// 把 `items` 每 `step` 个分为一组，对第 i 组调用 `work(线程自己的 scratch, i, 组)`。
/// 线程数是 `scratch` 的长度。每组只交给一个线程，完成的次序不定。
pub fn for_each<S, T, F>(scratch: &mut [S], items: &mut [T], step: usize, work: F)
where
    S: Send,
    T: Send,
    F: Fn(&mut S, usize, &mut [T]) + Sync,
{
    let n = items.len() / step;
    if scratch.len() == 1 {
        for (i, group) in items.chunks_exact_mut(step).enumerate() {
            work(&mut scratch[0], i, group);
        }
        return;
    }
    let next = AtomicUsize::new(0);
    let base = Items(items.as_mut_ptr());
    let (next, base, work) = (&next, &base, &work);
    std::thread::scope(|s| {
        for own in scratch.iter_mut() {
            s.spawn(move || {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    // 每个 i 只被取走一次，各组互不重叠
                    let group = unsafe { std::slice::from_raw_parts_mut(base.0.add(i * step), step) };
                    work(own, i, group);
                }
            });
        }
    });
}
