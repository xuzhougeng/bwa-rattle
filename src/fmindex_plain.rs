//! bwt.c 的查询照搬 C 的写法，直接用 .bwt 文件的布局。只给 kernel_test 当参照，`bwa` 不用它。
//!
//! 每 128 个碱基一块：4 个 u64 是之前各碱基的累计数，后面 4 个 u64 存 2-bit 碱基。

pub struct Plain {
    pub primary: u64,
    pub l2: [u64; 5],
    pub seq_len: u64,
    pub blocks: Vec<u64>,
    pub sa_shift: u32,
    pub sa: Vec<u64>,
}

const ODD: u64 = 0x5555555555555555;

impl Plain {
    /// 第 k 个碱基所在的字，首个碱基在最高位
    #[inline]
    fn word(&self, block: usize, i: usize) -> u64 {
        self.blocks[block + 4 + i].rotate_left(32)
    }

    /// bwt_occ4：BWT 的 [0, k] 中四种碱基各有多少；k 为 -1 时全 0
    #[inline]
    fn occ4(&self, k: u64) -> [u64; 4] {
        if k == u64::MAX {
            return [0; 4];
        }
        let k = k - (k >= self.primary) as u64;
        let block = (k >> 7) as usize * 8;
        let words: &[u64; 8] = self.blocks[block..block + 8].try_into().unwrap();
        let within = (k & 127) as usize;
        let last = within >> 5;
        let mut count = [0u32; 4];
        for i in 0..last + 1 {
            let y = words[4 + i].rotate_left(32);
            let valid = if i == last { ODD & !((1u64 << ((!k & 31) << 1)) - 1) } else { ODD };
            let (hi, lo) = ((y >> 1) & valid, y & valid);
            count[1] += (lo & !hi).count_ones();
            count[2] += (hi & !lo).count_ones();
            count[3] += (hi & lo).count_ones();
        }
        count[0] = within as u32 + 1 - count[1] - count[2] - count[3];
        [
            words[0] + count[0] as u64,
            words[1] + count[1] as u64,
            words[2] + count[2] as u64,
            words[3] + count[3] as u64,
        ]
    }

    /// bwt_occ
    fn occ(&self, k: u64, c: usize) -> u64 {
        if k == self.seq_len {
            return self.l2[c + 1] - self.l2[c];
        }
        if k == u64::MAX {
            return 0;
        }
        let k = k - (k >= self.primary) as u64;
        let block = (k >> 7) as usize * 8;
        let last = ((k & 127) >> 5) as usize;
        let mut n = self.blocks[block + c];
        let hi_flip = if c & 2 != 0 { 0 } else { u64::MAX };
        let lo_flip = if c & 1 != 0 { 0 } else { u64::MAX };
        for i in 0..last + 1 {
            let y = self.word(block, i);
            let valid = if i == last { ODD & !((1u64 << ((!k & 31) << 1)) - 1) } else { ODD };
            n += (((y ^ hi_flip) >> 1) & (y ^ lo_flip) & valid).count_ones() as u64;
        }
        n
    }

    /// bwt_invPsi
    pub fn inv_psi(&self, k: u64) -> u64 {
        if k == self.primary {
            return 0;
        }
        let x = k - (k > self.primary) as u64;
        let y = self.word((x >> 7) as usize * 8, ((x & 127) >> 5) as usize);
        let c = ((y >> ((!x & 31) << 1)) & 3) as usize;
        self.l2[c] + self.occ(k, c)
    }

    /// bwt_sa：后缀数组第 k 项，即双链坐标
    pub fn sa(&self, k: u64) -> u64 {
        let mask = (1u64 << self.sa_shift) - 1;
        let (mut k, mut steps) = (k, 0u64);
        while k & mask != 0 {
            steps += 1;
            k = self.inv_psi(k);
        }
        steps.wrapping_add(self.sa[(k >> self.sa_shift) as usize])
    }

    /// bwt_extend：向后（is_back）或向前延伸一个碱基，给出四种碱基各自的区间
    #[inline]
    pub fn extend(&self, x: [u64; 3], is_back: bool) -> [[u64; 3]; 4] {
        let (a, b) = if is_back { (0, 1) } else { (1, 0) };
        let start = x[a];
        let tk = self.occ4(start - 1);
        let tl = self.occ4(start - 1 + x[2]);
        let mut ok = [[0u64; 3]; 4];
        for i in 0..4 {
            ok[i][a] = self.l2[i] + 1 + tk[i];
            ok[i][2] = tl[i] - tk[i];
        }
        let crosses = start <= self.primary && start + x[2] - 1 >= self.primary;
        ok[3][b] = x[b] + crosses as u64;
        ok[2][b] = ok[3][b] + ok[3][2];
        ok[1][b] = ok[2][b] + ok[2][2];
        ok[0][b] = ok[1][b] + ok[1][2];
        ok
    }
}
