# bwa-rattle

用 Rattle 重新实现 `bwa mem`，要求 stdout 与 bwa v0.7.19（`0.7.19-r1273`）逐字节一致。
实现在 `src/`，入口 `src/main.rs` 的开头有模块与 C 源码的对照表；基准与验收设施不依赖 Rattle。

## 从零跑通

需要 bash、git、make、C 编译器、zlib 头文件、gzip、curl 或 wget；`ref/bwa` 是 lh3/bwa 的克隆（含 tag）。

```bash
scripts/build_ref_bwa.sh     # 基准 bwa → build/ref-bwa/bwa，编译信息在同目录 BUILD_INFO.txt
scripts/fetch_data.sh        # 下载 λ、E. coli、hg38 chr21，校验 sha256（-n：离线）
scripts/make_reads.sh        # 合成多 contig 参考和全部 reads，核对 corpus.sha256
scripts/make_golden.sh       # 建索引，生成标准答案 golden/
scripts/build_rattle.sh      # Rattle 实现 → build/bwa-rattle/bwa（--dev：不优化，→ build/bwa-rattle-dev/bwa）
scripts/test_kernels.sh      # 随机对拍：优化过的计算内核与照搬 C 的实现
scripts/compare.sh build/bwa-rattle/bwa     # 逐字节比较；-q 只跑最小语料
scripts/bench.sh build/ref-bwa/bwa build/bwa-rattle/bwa
scripts/build_ref_bwa_mem2.sh -i    # 可选：计时对照用的 bwa-mem2 和它的索引，用法见 bench.sh 开头
scripts/build_ref_bwa_mem3.sh       # 可选：计时对照用的 bwa-mem3，共用 bwa-mem2 的索引
scripts/selftest.sh          # 验收设施自身的检查
```

`build_rattle.sh` 只能在 x86-64 Linux 上运行，需要已构建好的 Rattle 编译器和标准库（默认在 `/data/bwa-rattle`，
用环境变量 `RATTLE_HOME` 改），以及带静态 libc 的 C 编译器（输入写成 `<命令` 时要调用 libc 的 `popen`，索引用大页要调用 `madvise`）。
其余脚本不需要 Rattle。

每个脚本开头有完整用法。`compare.sh` 退出码：0 全过，1 有失败，2 环境或用法错误。

## 基准速度

Rattle 实现要超过的数字：基准 bwa v0.7.19 在 `tests/bench.tsv` 四个用例上的耗时。

| 用例 | 数据 | 1 线程 | 8 线程 | 峰值内存（1 / 8 线程） |
|---|---|---|---|---|
| `eco_pe150` | E. coli，20 万对 150 bp | 22.54 s | 3.41 s | 98 / 101 MB |
| `h21_pe150` | chr21，10 万对 150 bp | 59.56 s | 7.45 s | 175 / 178 MB |
| `h21_se250` | chr21，2 万条 250 bp 单端 | 12.43 s | 1.63 s | 114 / 115 MB |
| `h21_ont` | chr21，200 条长读段，`-x ont2d` | 69.36 s | 14.62 s | 103 / 148 MB |

测量条件（2026-12-19）：`scripts/bench.sh -t "1 8" -r 3 -m build/ref-bwa/bwa`，取 3 次里最快的墙钟时间；
Xeon Platinum 8163 2.5 GHz（12 核 24 线程），Linux 5.4 x86-64；gcc 9.4，上游 Makefile 的 `-g -Wall -Wno-unused-function -O3`，SSE2；
机器上另有常驻服务，测量前 1 分钟负载 1.29。换机器后数字不可直接比较，要在同一台机器上重测两边。

## 目录

| 路径 | 内容 |
|---|---|
| `tests/cases.tsv` | 用例清单，比较与标准答案的唯一来源 |
| `tests/bench.tsv` | 计时用例 |
| `tests/etc/` | `-H` 用的头文件、`.alt` 文件 |
| `tests/manifests/` | 语料、索引、标准答案的 sha256；后两者按平台分文件 |
| `tools/runcase.c` | 固定 argv[0] 启动程序、限时、记录耗时与内存 |
| `tools/simtool.c` | 纯整数运算的 reads 模拟器，跨平台结果相同 |
| `data/ build/ golden/ work/` | 生成物，不进 git |

## 约定

- **argv 一致**：所有程序都由 `runcase` 以 argv[0]=`bwa` 启动，在临时目录里用相对路径运行，所以 `@PG` 行与候选程序的名字和位置无关。
- **比较范围**：stdout 全文、退出码、`-o`/`-f` 写出的文件。stderr 只存档。
- **`-v 4`**：bwa 会往 stdout 打调试信息，对应 `debug` 标签的 3 个用例；不打算复刻时用 `compare.sh -x debug` 跳过。
- **标准答案以 x86-64 Linux + gcc 为准**。换平台后比较两份清单即可看出差异：
  `diff tests/manifests/golden.Linux-x86_64.sha256 tests/manifests/golden.Darwin-arm64.sha256`
- **加用例**：在 `cases.tsv` 加一行，再跑 `make_golden.sh`（只补缺的）。改语料要 `make_reads.sh -u` 更新清单。
