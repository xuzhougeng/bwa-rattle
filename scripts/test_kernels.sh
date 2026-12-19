#!/usr/bin/env bash
# 随机对拍：优化过的内核与逐格照搬 C 的实现逐字段比较。需在 x86-64 Linux 上运行，不需要语料。
#
# 用法: scripts/test_kernels.sh [轮数] [种子]     默认 100000 轮、种子 1
# 环境变量同 build_rattle.sh。退出码 0 表示全部一致。
set -eu
. "$(dirname "$0")/lib.sh"
case ${1:-} in -*) sed -n '2,5s/^# \{0,1\}//p' "$0"; exit 2;; esac
"$ROOT/scripts/build_rattle.sh" --kernel-test
"$BUILD_DIR/kernel-test/kernel-test" "$@"
