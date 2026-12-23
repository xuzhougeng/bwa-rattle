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
scripts/fuzz.sh build/bwa-rattle/bwa        # 随机模拟成批的 reads，再逐字节比较；-s 换种子，-c 批数
scripts/bench.sh build/ref-bwa/bwa build/bwa-rattle/bwa
scripts/build_ref_bwa_mem2.sh -i    # 可选：计时对照用的 bwa-mem2 和它的索引，用法见 bench.sh 开头
scripts/build_ref_bwa_mem3.sh       # 可选：计时对照用的 bwa-mem3，共用 bwa-mem2 的索引
scripts/build_ref_minibwa.sh -i     # 可选：计时对照用的 minibwa 和它的索引；算法不同，输出本来就不一样
scripts/selftest.sh          # 验收设施自身的检查
```

`build_rattle.sh` 只能在 x86-64 Linux 上运行，需要已构建好的 Rattle 编译器和标准库（默认在 `/data/bwa-rattle`，
用环境变量 `RATTLE_HOME` 改），以及带静态 libc 的 C 编译器（输入写成 `<命令` 时要调用 libc 的 `popen`，索引用大页要调用 `madvise` 等）。
其余脚本不需要 Rattle。

每个脚本开头有完整用法。`compare.sh` 退出码：0 全过，1 有失败，2 环境或用法错误。

## 速度

`tests/bench.tsv` 四个用例的墙钟时间，单位秒，写成“1 线程 / 8 线程”。每个程序用自己格式的索引（bwa-mem2 和 bwa-mem3 共用一份）；计时时顺便核对了“本实现”两列的输出与 bwa 相同。

| 用例 | 数据 | bwa 0.7.19 | bwa-mem2 2.3 | bwa-mem3 0.19.0 | 本实现 | 本实现 + `.dsa` |
|---|---|---|---|---|---|---|
| `eco_pe150` | E. coli，20 万对 150 bp | 22.56 / 3.33 | 19.87 / 3.69 | 3.33 / 0.56 | 3.70 / 0.62 | 3.15 / 0.55 |
| `h21_pe150` | chr21，10 万对 150 bp | 59.41 / 7.46 | 32.17 / 5.42 | 6.03 / 0.93 | 9.80 / 1.42 | 7.77 / 1.17 |
| `h21_se250` | chr21，2 万条 250 bp 单端 | 12.50 / 1.62 | 8.95 / 2.31 | 1.32 / 0.29 | 1.97 / 0.33 | 1.57 / 0.29 |
| `h21_ont` | chr21，200 条长读段，`-x ont2d` | 69.41 / 14.65 | 78.12 / 78.22 | 13.49 / 7.73 | 11.05 / 2.51 | 10.64 / 2.47 |

峰值内存，单位 MB，同样是“1 线程 / 8 线程”：

| 用例 | bwa 0.7.19 | bwa-mem2 2.3 | bwa-mem3 0.19.0 | 本实现 | 本实现 + `.dsa` |
|---|---|---|---|---|---|
| `eco_pe150` | 98 / 100 | 126 / 151 | 245 / 589 | 170 / 213 | 174 / 212 |
| `h21_pe150` | 174 / 178 | 427 / 473 | 451 / 813 | 277 / 383 | 310 / 411 |
| `h21_se250` | 114 / 115 | 328 / 384 | 350 / 669 | 151 / 196 | 184 / 229 |
| `h21_ont` | 103 / 148 | 1094 / 1094 | 572 / 833 | 147 / 229 | 181 / 278 |

怎么读这张表：

- 对 bwa 和 bwa-mem2，四个用例、两种线程数都更快。
- 对 bwa-mem3：E. coli 短读段带 `.dsa` 时略快，不带时略慢；chr21 短读段更慢，单线程带 `.dsa` 时慢约 1.2–1.3 倍，不带时慢约 1.5–1.6 倍；长读段更快，单线程用时少约两成，8 线程约为它的三分之一。
- `.dsa` 是可选的更密后缀数组，见下一节；不带它的那一列用的是与 bwa 完全相同的索引文件。
- 8 线程的短读段用例只跑 0.3–1.5 秒，百分之几的差别不可靠。人类全基因组的结果见后面“人类全基因组”一节。
- 已知退步：`eco_pe150` 比成批延伸之前的版本（91be3d4，单线程 3.53 秒）慢约 5%，原因还没查。提交 e7803fd 和 4647299 的长读段单线程慢约三成，之后已修复，表里是修复后的数字。

测量条件（2026-12-22，修复长读段退步之后的版本）：`scripts/bench.sh -t "1 8" -r 3 -m`，五个程序在同一用例内交替运行，取 3 次里最快的墙钟时间，开始前 1 分钟负载 2.36（上一组计时刚结束）；
Xeon Platinum 8163 2.5 GHz（12 核 24 线程，有 AVX-512 但没有 VBMI），Linux 5.4 x86-64，机器上另有常驻服务。
bwa 用 gcc 9.4 和上游 Makefile 的 `-O3`（SSE2）；bwa-mem2 和 bwa-mem3 按 `scripts/build_ref_bwa_mem2.sh`、`scripts/build_ref_bwa_mem3.sh` 构建，用的是它们的 AVX-512BW 版本；
本实现用 `rattle build -O3`，Rattle 编译器在这台机器上只生成 AVX2 代码。换机器后数字不可直接比较，要在同一台机器上重测各方。

## 更密的后缀数组（可选）

`.sa` 每 32 行存一个坐标，查一个种子的坐标平均要走约 31 步。Rattle 版可以从已有的 `.bwt` 和 `.sa` 生成一份更密的：

```bash
build/bwa-rattle/bwa dense-sa data/idx/chr21      # 写 data/idx/chr21.dsa；-i 间隔（默认 8，1 为完整），-t 线程数
```

`mem` 启动时发现 `<idxbase>.dsa` 就用，没有或与索引不符（这时有警告）则用 `.sa`，输出相同。
间隔为 8 时文件约是参考长度的 1.2 倍（chr21 47 MB，单线程约 10 秒生成；E. coli 4.6 MB，0.4 秒）。基准 bwa 不认识也不受影响。

## 人类全基因组（可选）

需要约 60 GB 磁盘。先自备 GRCh38 no-alt analysis set 和 bwa 建的索引（放法见 `scripts/make_hg38.sh` 开头），然后：

```bash
scripts/make_hg38.sh         # 模拟 reads，核对 hg38.sha256；准备 bwa-mem2/bwa-mem3、minibwa 的索引和 .dsa
DATA_DIR=data-hg38 scripts/bench.sh -f tests/hg38.tsv -g -L -e build/ref-bwa/bwa build/bwa-rattle/bwa build/bwa-rattle/bwa==data-hg38/idx-dsa
```

- bwa-mem2 自己给人类基因组建索引要几十 GB 内存。`scripts/convert_index.sh` 改从 bwa 的索引转换，结果逐字节相同（`-c` 自检）。
- `-g` 让同一时刻只有一个程序加载索引，并在可用内存过低时结束它；`-L` 分开报告加载和比对的时间；`-e` 评估准确率。
- 准确率：reads 由 `simtool sim -T` 生成，名字里有真实位置。主比对的序列和链都对，且与真实区间的交集超过并集的 10%，才算正确
  （与 minimap2 的 `paftools.js mapeval` 默认标准相同），对所有程序用同一标准。`simtool eval` 按 MAPQ 从高到低列出已比对数和错误数。

### 结果

墙钟时间，单位秒，写成“1 线程 / 8 线程”。计时时核对了“本实现”两列的输出与 bwa 相同。

| 用例 | 数据 | bwa 0.7.19 | bwa-mem2 2.3 | bwa-mem3 0.19.0 | minibwa 0.7 | 本实现 | 本实现 + `.dsa` |
|---|---|---|---|---|---|---|---|
| `hg_pe150` | 100 万对 150 bp | 1160.5 / 142.1 | 545.2 / 79.1 | 152.5 / 30.9 | 212.7 / 42.1 | 230.4 / 31.4 | 179.5 / 25.3 |
| `hg_se250` | 20 万条 250 bp 单端 | 265.0 / 35.2 | 132.4 / 28.7 | 50.3 / 16.0 | 62.2 / 20.5 | 50.9 / 7.4 | 41.7 / 6.5 |
| `hg_ont` | 2000 条长读段，`-x ont2d` | 407.5 / 54.5 | 458.6 / 138.9 | 108.1 / 32.7 | — | 92.9 / 12.9 | 79.2 / 11.4 |

去掉加载索引之后的比对时间（墙钟时间减去只比对一条 read 时的墙钟时间），同样是“1 线程 / 8 线程”：

| 用例 | bwa | bwa-mem2 | bwa-mem3 | minibwa | 本实现 | 本实现 + `.dsa` |
|---|---|---|---|---|---|---|
| `hg_pe150` | 1157.0 / 138.5 | 531.8 / 61.5 | 127.9 / 18.5 | 197.3 / 27.7 | 225.2 / 30.1 | 172.9 / 23.6 |
| `hg_se250` | 261.4 / 31.6 | 115.1 / 15.0 | 26.6 / 3.9 | 46.7 / 7.0 | 45.6 / 6.2 | 35.1 / 4.8 |
| `hg_ont` | 403.9 / 50.9 | 445.4 / 125.7 | 82.6 / 20.2 | — | 87.6 / 11.5 | 72.4 / 9.8 |

`hg_pe150` 的加载时间（秒，1 线程 / 8 线程）和 8 线程峰值内存（MB）：

| | bwa | bwa-mem2 | bwa-mem3 | minibwa | 本实现 | 本实现 + `.dsa` |
|---|---|---|---|---|---|---|
| 加载 | 3.5 / 3.6 | 13.4 / 17.6 | 24.6 / 12.4 | 15.4 / 14.4 | 5.3 / 1.3 | 6.6 / 1.7 |
| 峰值内存 | 6381 | 18972 | 11474 | 8742 | 6548 | 9314 |

怎么读这几张表：

- 对 bwa 和 bwa-mem2，三个用例、两种线程数都更快。
- 对 bwa-mem3，短读段的比对本身它更快：比“本实现 + `.dsa`”单线程快约 1.3–1.4 倍，8 线程快约 1.2–1.3 倍。长读段带 `.dsa` 时本实现更快；不带时单线程比对慢约 6%，8 线程更快。
  8 线程墙钟时间带 `.dsa` 时本实现都领先（不带时 `hg_pe150` 基本持平），短读段靠的是加载：bwa-mem3 用多个线程加载索引也要约 12 秒。reads 多到几亿对时加载可以忽略，那时短读段 bwa-mem3 更快。
- minibwa 的算法不同，输出本来就和 bwa 不一样。比对时间上，带 `.dsa` 时本实现双端快约 1.1–1.2 倍、单端快约 1.3–1.5 倍；不带 `.dsa` 时双端慢约 9–14%，单端相当或略快。它不用于这类长读段，没有跑 `hg_ont`。
- 准确率：bwa、bwa-mem2、bwa-mem3 和本实现的评估结果完全相同。minibwa 的 MAPQ 刻度不同，总错误数略多：
  `hg_pe150` 200 万条 reads 中 35008 条对 32705 条，`hg_se250` 20 万条中 4108 条对 4038 条。

测量条件（2026-12-22）：`hg_pe150` 和 `hg_se250` 用提交 4647299 测，`hg_ont` 用修复长读段退步之后的版本测；带 `.dsa` 对比过，这两版的短读段用时相差不到 1%。
`scripts/bench.sh -f tests/hg38.tsv -g -L -e -m`，8 线程取 3 次里最快的，1 线程只跑 1 次；
`-g` 让程序依次运行而不交替。机器、编译器同上一节，bwa-mem2 和 bwa-mem3 用转换来的索引，minibwa 用 `index -l` 建的索引。
有五个加载时间受页缓存影响明显偏高（bwa-mem2 的 `hg_pe150` 1 线程和 `hg_ont` 两种线程数，本实现 + `.dsa` 的 `hg_pe150` 和 `hg_se250` 1 线程），
另外单独重跑 2–5 次取最短，表里的加载和比对时间用重跑的值。单线程只跑了 1 次，几个百分点的差别不可靠。

## 致谢

算法和行为都来自 [lh3/bwa](https://github.com/lh3/bwa)（GPLv3）。提速时读过 [bwa-mem2](https://github.com/bwa-mem2/bwa-mem2) 和
bwa-mem3（都是 MIT 许可）的源码和更新记录，从后者得到几个想法：mate rescue 先数短词命中再决定算哪一段、次优得分用到时才算、
更密的后缀数组；推导和代码是另写的。计时对照里的 bwa-mem3 能用 AVX-512，Rattle 编译器在测试机上只能生成 AVX2 代码。

## 目录

| 路径 | 内容 |
|---|---|
| `tests/cases.tsv` | 用例清单，比较与标准答案的唯一来源 |
| `tests/bench.tsv`、`tests/hg38.tsv` | 计时用例 |
| `tests/etc/` | `-H` 用的头文件、`.alt` 文件、出过错的 reads |
| `tests/manifests/` | 语料、索引、标准答案的 sha256；后两者按平台分文件 |
| `tools/runcase.c` | 固定 argv[0] 启动程序、限时、记录耗时与内存 |
| `tools/simtool.c` | 纯整数运算的 reads 模拟器，跨平台结果相同；按真实位置评估准确率 |
| `tools/bwt2mem2.c` | 把 bwa 的索引转换成 bwa-mem2/bwa-mem3 的格式 |
| `data/ data-hg38/ build/ golden/ work/` | 生成物，不进 git |

## 约定

- **argv 一致**：所有程序都由 `runcase` 以 argv[0]=`bwa` 启动，在临时目录里用相对路径运行，所以 `@PG` 行与候选程序的名字和位置无关。
- **比较范围**：stdout 全文、退出码、`-o`/`-f` 写出的文件。stderr 只存档。
- **`-v 4`**：bwa 会往 stdout 打调试信息，对应 `debug` 标签的 3 个用例；不打算复刻时用 `compare.sh -x debug` 跳过。
- **标准答案以 x86-64 Linux + gcc 为准**。换平台后比较两份清单即可看出差异：
  `diff tests/manifests/golden.Linux-x86_64.sha256 tests/manifests/golden.Darwin-arm64.sha256`
- **改计算内核**：省掉部分计算的捷径都靠一个上界。`test_kernels.sh` 除了比结果，还直接算出上界所说的那类路径的最高分来核对；
  新加捷径时照样加一项，然后用 `fuzz.sh` 跑足够多的 reads。只比结果不够：有过一个错误，几万对 reads 才碰到一次。
- **加用例**：在 `cases.tsv` 加一行，再跑 `make_golden.sh`（只补缺的）。改语料要 `make_reads.sh -u` 更新清单。
