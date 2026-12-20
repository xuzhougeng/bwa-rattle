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
    run(scratch, items, n, |i| (i * step, (i + 1) * step), |own, i, _, group| work(own, i, group));
}

/// 同上，但各组大小不一：第 i 组是 [starts[i], starts[i+1])。传给 `work` 的是组的起点
pub fn for_each_group<S, T, F>(scratch: &mut [S], items: &mut [T], starts: &[usize], work: F)
where
    S: Send,
    T: Send,
    F: Fn(&mut S, usize, &mut [T]) + Sync,
{
    assert!(starts.windows(2).all(|w| w[0] <= w[1]) && starts[starts.len() - 1] <= items.len());
    run(scratch, items, starts.len() - 1, |i| (starts[i], starts[i + 1]), |own, _, from, group| work(own, from, group));
}

/// `range(i)` 是第 i 组的范围，各组互不重叠且都在 `items` 之内
fn run<S, T, R, F>(scratch: &mut [S], items: &mut [T], n: usize, range: R, work: F)
where
    S: Send,
    T: Send,
    R: Fn(usize) -> (usize, usize) + Sync,
    F: Fn(&mut S, usize, usize, &mut [T]) + Sync,
{
    if scratch.len() == 1 {
        for i in 0..n {
            let (from, to) = range(i);
            work(&mut scratch[0], i, from, &mut items[from..to]);
        }
        return;
    }
    let next = AtomicUsize::new(0);
    let base = Items(items.as_mut_ptr());
    let (next, base, range, work) = (&next, &base, &range, &work);
    std::thread::scope(|s| {
        for own in scratch.iter_mut() {
            s.spawn(move || {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    // 每个 i 只被取走一次，各组互不重叠
                    let (from, to) = range(i);
                    let group = unsafe { std::slice::from_raw_parts_mut(base.0.add(from), to - from) };
                    work(own, i, from, group);
                }
            });
        }
    });
}
