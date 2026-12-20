# 证明试点：一条剪枝规则不改变结果

双端比对的 mate rescue 会对每个窗口做一次局部比对，得分低于 `min_seed_len` 就丢掉。
这里用 Rattle 的契约证明：在下面的前提下，不做比对就能断定得分不够。
这个 crate 自成一体，比对程序没有用它。

## 命题

记 `M = a·(k − 1)`。如果

- `M ≤ b`，`M ≤ o_del + e_del`，`M ≤ o_ins + e_ins`；
- 两条序列没有公共的 k 长串（只算全由 ACGT 组成的）；

那么最优局部得分不超过 `M · (两条序列里 N 的总数 + 1)`。没有 N 时就是 `a·(k − 1)`。

每遇到一个 N，连续匹配会断开，但只扣 1 分，所以上界要为每个 N 多留一份 `M`。

契约在 [`src/lib.rt`](src/lib.rt) 的 `bounded_score`。`can_skip` 是它的可执行版本：
检查参数、数 N、找公共 k 长串，返回 `true` 就保证得分低于门槛。它只要求两种空位的开口加延伸各自不超出 `u32`。

## 文件

| 文件 | 内容 |
|---|---|
| `src/lib.rt` | 标量局部比对、`bounded_score`、`can_skip` |
| `specs/Lib.antt` | 得分的定义和命题用到的词，审阅时要读的就是它和契约 |
| `proofs/Bound.antt` | 数学部分：不变量 `H ≤ a·r + M·u`，`E, F ≤ M·u` |
| `proofs/Rows.antt` | 行长和数值范围，用来排除溢出 |
| `proofs/Search.antt` | 查找不会漏掉公共串 |
| `proofs/Invariants.antt`、`proofs/Lib.antt` | 循环不变量，和默认策略证不出的目标 |
| `demo/` | 从标准输入读序列对的小程序，用来和 bwa 的 `ksw_align2` 对拍 |

## 检查

```bash
proofs-pilot/check.sh
```

构建退出码为 0 才算证明被接受。`check.sh dev` 只列出没证的目标，用于改证明时，不下结论。

## 没有证明的

- bwa 的 C 代码，以及 `src/` 里的任何向量内核，等于这里的 `score`。这一点只对拍过。
- 这条规则在真实数据上有用。实测没有用：标准参数下 k 只能到 5，
  测试用的 chr21 和 E. coli 双端数据里，没有一个窗口找不到公共的 5 长串。
