#!/usr/bin/env bash
# 带证明地构建本目录：proofs-pilot/check.sh [build|dev]
#   build  全部证明从头检查，成功才算数（默认）
#   dev    只重查改动，列出没证完的目标，不下结论
# 环境变量 RATTLE_HOME 同 scripts/build_rattle.sh；第一次还要先证标准库，约需五分钟和 10 GiB 内存。
set -euo pipefail
home=${RATTLE_HOME:-/data/bwa-rattle}
root=$(cd "$(dirname "$0")/.." && pwd)
[ -f "$home/env.sh" ] && . "$home/env.sh"
cd "$home/rattle/rattle"
case ${1:-build} in
  build) exec nice -n 19 bazel build "--package_path=%workspace%:$root" //proofs-pilot:rescue_bound //proofs-pilot/demo:demo ;;
  dev) shift; exec nice -n 19 bazel run "--package_path=%workspace%:$root" //proofs-pilot:rescue_bound.dev -- "$@" ;;
  *) echo "usage: $0 [build|dev]" >&2; exit 2 ;;
esac
