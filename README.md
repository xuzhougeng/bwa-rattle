# bwa-rattle

用 Rattle 重新实现 `bwa mem`，要求 stdout 与 bwa v0.7.19（`0.7.19-r1273`）逐字节一致。
目前仓库里只有基准与验收设施，不依赖 Rattle。

## 从零跑通

需要 bash、git、make、C 编译器、zlib 头文件、gzip、curl 或 wget；`ref/bwa` 是 lh3/bwa 的克隆（含 tag）。

```bash
scripts/build_ref_bwa.sh     # 基准 bwa → build/ref-bwa/bwa，编译信息在同目录 BUILD_INFO.txt
scripts/fetch_data.sh        # 下载 λ、E. coli、hg38 chr21，校验 sha256（-n：离线）
scripts/make_reads.sh        # 合成多 contig 参考和全部 reads，核对 corpus.sha256
scripts/make_golden.sh       # 建索引，生成标准答案 golden/
scripts/compare.sh ./候选     # 逐字节比较；-q 只跑最小语料
scripts/bench.sh build/ref-bwa/bwa ./候选
scripts/selftest.sh          # 验收设施自身的检查
```

每个脚本开头有完整用法。`compare.sh` 退出码：0 全过，1 有失败，2 环境或用法错误。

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
