#!/usr/bin/env bash
# 从 ref/bwa 的某个 tag 导出源码并编译；绝不触碰 ref/bwa 工作区。
#
# 用法: scripts/build_ref_bwa.sh [-t TAG] [-o 输出目录] [-c 编译器] [-f 附加CFLAGS] [-e SED表达式 -p 文件]
#   默认 TAG=v0.7.19，输出 build/ref-bwa/{src/,bwa,BUILD_INFO.txt}。
#   -e/-p 在导出的源码副本上对“文件”做一次 sed 替换，用来造“故意改错”的候选（selftest.sh 用）。
#
# 编译选项沿用上游 Makefile（-g -Wall -Wno-unused-function -O3）。
# 在 arm64 上另加 -ffp-contract=off：否则编译器会把 a*b+c 融合成 FMA，
# MAPQ 和插入片段统计里的 double 运算可能与 x86-64 不同。x86-64 上不加任何选项。
set -eu
. "$(dirname "$0")/lib.sh"

tag=$BWA_TAG; out=; cc=${CC:-}; extra=; expr=; pfile=
while getopts t:o:c:f:e:p:h opt; do
	case $opt in
		t) tag=$OPTARG;; o) out=$OPTARG;; c) cc=$OPTARG;; f) extra=$OPTARG;;
		e) expr=$OPTARG;; p) pfile=$OPTARG;;
		*) sed -n '2,10s/^# \{0,1\}//p' "$0"; exit 2;;
	esac
done
[ -n "$out" ] || out=$BUILD_DIR/ref-bwa
src_repo=$ROOT/ref/bwa
[ -d "$src_repo/.git" ] || die "missing $src_repo (git clone https://github.com/lh3/bwa ref/bwa)"
commit=$(git -C "$src_repo" rev-parse "refs/tags/$tag^{commit}") || die "no tag $tag in ref/bwa"
if [ "$tag" = "$BWA_TAG" ] && [ "$commit" != "$BWA_COMMIT" ]; then
	die "tag $tag resolves to $commit, expected $BWA_COMMIT"
fi
if [ -z "$cc" ]; then
	if command -v gcc >/dev/null 2>&1; then cc=gcc; else cc=cc; fi # 上游默认 gcc
fi

cflags="-g -Wall -Wno-unused-function -O3"
case $(uname -m) in arm64|aarch64) cflags="$cflags -ffp-contract=off";; esac
[ -z "$extra" ] || cflags="$cflags $extra"

rm -rf "${out:?}/src"; rm -f "${out:?}/bwa" "${out:?}/BUILD_INFO.txt"
mkdir -p "$out/src"
git -C "$src_repo" archive --format=tar "$tag" | tar -xf - -C "$out/src"
if [ -n "$expr" ]; then
	sed -e "$expr" "$out/src/$pfile" >"$out/patched.tmp"
	if cmp -s "$out/patched.tmp" "$out/src/$pfile"; then die "sed expression changed nothing in $pfile"; fi
	mv "$out/patched.tmp" "$out/src/$pfile"
fi

if ! make -C "$out/src" -j "$(ncpu)" CC="$cc" CFLAGS="$cflags" bwa >"$out/build.log" 2>&1; then
	tail -30 "$out/build.log" >&2; die "build failed, see $out/build.log"
fi
cp "$out/src/bwa" "$out/bwa"
{
	echo "tag:       $tag"
	echo "commit:    $commit"
	echo "version:   $("$out/bwa" 2>&1 | sed -n 's/^Version: //p')"
	echo "patch:     ${expr:-none}${pfile:+  ($pfile)}"
	echo "platform:  $(uname -srm)"
	echo "compiler:  $cc: $("$cc" --version 2>/dev/null | head -1)"
	echo "cflags:    $cflags"
	echo "dflags:    -DHAVE_PTHREAD -DUSE_MALLOC_WRAPPERS (upstream Makefile)"
	echo "simd:      $(echo | "$cc" $cflags -dM -E - 2>/dev/null | awk '/__SSE2__ /{s="SSE2"} /__ARM_NEON /{s="NEON"} END{print s? s : "scalar"}')"
	echo "sha256:    $(sha256_file "$out/bwa")"
} >"$out/BUILD_INFO.txt"
cat "$out/BUILD_INFO.txt"
