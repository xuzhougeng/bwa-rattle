//! kbtree.h 里成链用到的部分：插入、找前驱、中序遍历。
//!
//! 键允许重复，而重复键的先后次序取决于树的形状，会影响输出，所以阶数与 C 相同
//!（KB_DEFAULT_SIZE 为 512，mem_chain_t 为 40 字节，得 t = 5，每个节点最多 9 个键）。

const T: usize = 5;
const MAX_KEYS: usize = 2 * T - 1;

#[derive(Clone, Copy)]
struct Node {
    n: usize,
    internal: bool,
    /// 键和它对应的值
    keys: [(i64, u32); MAX_KEYS],
    children: [u32; MAX_KEYS + 1],
}

const EMPTY: Node = Node { n: 0, internal: false, keys: [(0, 0); MAX_KEYS], children: [0; MAX_KEYS + 1] };

/// 节点都放在一个数组里，`clear` 之后可以重复使用
pub struct BTree {
    nodes: Vec<Node>,
    root: usize,
}

/// __kb_getp_aux：键在节点中的位置，以及那里的键是否与它相等
#[inline]
fn locate(x: &Node, key: i64) -> (isize, bool) {
    if x.n == 0 {
        return (-1, false);
    }
    let (mut begin, mut end) = (0, x.n);
    while begin < end {
        let mid = (begin + end) >> 1;
        if x.keys[mid].0 < key {
            begin = mid + 1;
        } else {
            end = mid;
        }
    }
    if begin == x.n {
        (x.n as isize - 1, false)
    } else if key < x.keys[begin].0 {
        (begin as isize - 1, false)
    } else {
        (begin as isize, true)
    }
}

impl BTree {
    pub fn new() -> BTree {
        BTree { nodes: vec![EMPTY], root: 0 }
    }

    pub fn clear(&mut self) {
        self.nodes.clear();
        self.nodes.push(EMPTY);
        self.root = 0;
    }

    /// kb_intervalp 的 lower：键不大于 `key` 的最近一项的值
    pub fn lower(&self, key: i64) -> Option<u32> {
        let mut best = None;
        let mut x = &self.nodes[self.root];
        loop {
            let (i, equal) = locate(x, key);
            if i >= 0 {
                best = Some(x.keys[i as usize].1);
                if equal {
                    return best;
                }
            }
            if !x.internal {
                return best;
            }
            x = &self.nodes[x.children[(i + 1) as usize] as usize];
        }
    }

    /// 把 x 的第 i 个孩子 y 一分为二
    fn split(&mut self, x: usize, i: usize, y: usize) {
        let mut z = EMPTY;
        let z_id = self.nodes.len() as u32;
        let node = &mut self.nodes[y];
        z.internal = node.internal;
        z.n = T - 1;
        for k in 0..T - 1 {
            z.keys[k] = node.keys[k + T];
        }
        for k in 0..T {
            z.children[k] = node.children[k + T];
        }
        node.n = T - 1;
        let middle = node.keys[T - 1];
        self.nodes.push(z);

        let node = &mut self.nodes[x];
        let mut k = node.n;
        while k > i {
            node.children[k + 1] = node.children[k];
            node.keys[k] = node.keys[k - 1];
            k -= 1;
        }
        node.children[i + 1] = z_id;
        node.keys[i] = middle;
        node.n += 1;
    }

    pub fn insert(&mut self, key: i64, value: u32) {
        if self.nodes[self.root].n == MAX_KEYS {
            let mut s = EMPTY;
            s.internal = true;
            s.children[0] = self.root as u32;
            let old = self.root;
            self.root = self.nodes.len();
            self.nodes.push(s);
            self.split(self.root, 0, old);
        }
        let mut x = self.root;
        loop {
            let mut i = (locate(&self.nodes[x], key).0 + 1) as usize;
            if !self.nodes[x].internal {
                let node = &mut self.nodes[x];
                let mut k = node.n;
                while k > i {
                    node.keys[k] = node.keys[k - 1];
                    k -= 1;
                }
                node.keys[i] = (key, value);
                node.n += 1;
                return;
            }
            let child = self.nodes[x].children[i] as usize;
            if self.nodes[child].n == MAX_KEYS {
                self.split(x, i, child);
                if key > self.nodes[x].keys[i].0 {
                    i += 1;
                }
            }
            x = self.nodes[x].children[i] as usize;
        }
    }

    /// 中序遍历得到的值
    pub fn in_order(&self, out: &mut Vec<u32>) {
        out.clear();
        self.walk(self.root, out);
    }

    fn walk(&self, x: usize, out: &mut Vec<u32>) {
        let node = &self.nodes[x];
        for i in 0..node.n {
            if node.internal {
                self.walk(node.children[i] as usize, out);
            }
            out.push(node.keys[i].1);
        }
        if node.internal {
            self.walk(node.children[node.n] as usize, out);
        }
    }
}
