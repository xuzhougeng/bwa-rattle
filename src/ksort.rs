//! ksort.h 的 introsort。它不稳定，并列元素的最终次序取决于具体的交换过程，
//! 而这个次序会影响输出，所以逐步照搬，不能换成标准库的排序。

fn insertsort<T: Copy, F: Fn(&T, &T) -> bool>(a: &mut [T], lt: &F) {
    for i in 1..a.len() {
        let mut j = i;
        while j > 0 && lt(&a[j], &a[j - 1]) {
            a.swap(j, j - 1);
            j -= 1;
        }
    }
}

fn combsort<T: Copy, F: Fn(&T, &T) -> bool>(a: &mut [T], lt: &F) {
    const SHRINK: f64 = 1.2473309501039786540366528676643;
    let n = a.len();
    let mut gap = n;
    loop {
        if gap > 2 {
            gap = (gap as f64 / SHRINK) as usize;
            if gap == 9 || gap == 10 {
                gap = 11;
            }
        }
        let mut swapped = false;
        for i in 0..n - gap {
            let j = i + gap;
            if lt(&a[j], &a[i]) {
                a.swap(i, j);
                swapped = true;
            }
        }
        if !(swapped || gap > 2) {
            break;
        }
    }
    if gap != 1 {
        insertsort(a, lt);
    }
}

/// 同 introsort，但只挪动取出的键和下标，最后再一次排好；元素大时快得多，最终次序相同
pub fn introsort_by<T: Copy, K: Copy>(a: &mut [T], key: impl Fn(&T) -> K, lt: impl Fn(&K, &K) -> bool) {
    let mut keys: Vec<(K, u32)> = a.iter().enumerate().map(|(i, x)| (key(x), i as u32)).collect();
    introsort(&mut keys, |x, y| lt(&x.0, &y.0));
    if keys.iter().enumerate().any(|(i, k)| k.1 as usize != i) {
        let old = a.to_vec();
        for (to, k) in a.iter_mut().zip(&keys) {
            *to = old[k.1 as usize];
        }
    }
}

pub fn introsort<T: Copy, F: Fn(&T, &T) -> bool>(a: &mut [T], lt: F) {
    let n = a.len();
    if n < 2 {
        return;
    }
    if n == 2 {
        if lt(&a[1], &a[0]) {
            a.swap(0, 1);
        }
        return;
    }
    let mut d = 2i32;
    while (1usize << d) < n {
        d += 1;
    }
    let mut stack: Vec<(isize, isize, i32)> = Vec::new();
    let mut s = 0isize;
    let mut t = n as isize - 1;
    d <<= 1;
    loop {
        if s < t {
            d -= 1;
            if d == 0 {
                combsort(&mut a[s as usize..t as usize + 1], &lt);
                t = s;
                continue;
            }
            let mut i = s;
            let mut j = t;
            let mut k = i + ((j - i) >> 1) + 1;
            if lt(&a[k as usize], &a[i as usize]) {
                if lt(&a[k as usize], &a[j as usize]) {
                    k = j;
                }
            } else {
                k = if lt(&a[j as usize], &a[i as usize]) { i } else { j };
            }
            let rp = a[k as usize];
            if k != t {
                a.swap(k as usize, t as usize);
            }
            loop {
                i += 1;
                while lt(&a[i as usize], &rp) {
                    i += 1;
                }
                j -= 1;
                while i <= j && lt(&rp, &a[j as usize]) {
                    j -= 1;
                }
                if j <= i {
                    break;
                }
                a.swap(i as usize, j as usize);
            }
            a.swap(i as usize, t as usize);
            if i - s > t - i {
                if i - s > 16 {
                    stack.push((s, i - 1, d));
                }
                s = if t - i > 16 { i + 1 } else { t };
            } else {
                if t - i > 16 {
                    stack.push((i + 1, t, d));
                }
                t = if i - s > 16 { i - 1 } else { s };
            }
        } else {
            match stack.pop() {
                None => {
                    insertsort(a, &lt);
                    return;
                }
                Some((l, r, depth)) => {
                    s = l;
                    t = r;
                    d = depth;
                }
            }
        }
    }
}

/// `ks_introsort_64`
pub fn sort_u64(a: &mut [u64]) {
    introsort(a, |x, y| *x < *y);
}

/// `ks_introsort_128`，先比 x 再比 y
pub fn sort_pairs(a: &mut [(u64, u64)]) {
    introsort(a, |p, q| p.0 < q.0 || (p.0 == q.0 && p.1 < q.1));
}
