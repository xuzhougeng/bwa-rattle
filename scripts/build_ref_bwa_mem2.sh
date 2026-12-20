#!/usr/bin/env bash
# 编译 bwa-mem2，给计时当对照。只用于比速度，它的输出不参与逐字节验收。
#
# 用法: scripts/build_ref_bwa_mem2.sh [-t TAG] [-o 输出目录] [-c C++编译器] [-i]
#   默认 TAG=v2.3（官方最新发布），输出 build/ref-bwa-mem2/{src/,bwa-mem2*,BUILD_INFO.txt}。
#   -i   同时给 tests/bench.tsv 用到的参考建索引，放在 data/idx-mem2/
#        （它与 bwa 的索引有同名文件而内容不同，不能放在一起）。已有的不重建。
#
# 需要 x86-64、g++、zlib 头文件，以及 ref/bwa-mem2：
#   git clone --recurse-submodules https://github.com/bwa-mem2/bwa-mem2 ref/bwa-mem2
# 编译选项全部沿用上游 Makefile：同一份源码按 SSE4.1 … AVX-512BW 各编译一次，
# `bwa-mem2` 本身只是启动器，按 CPU 换成其中最快的那个。计时时直接运行具体的版本，免得弄不清用了哪个。
set -eu
. "$(dirname "$0")/lib.sh"

tag=v2.3; out=; cxx=${CXX:-g++}; index=0
while getopts t:o:c:ih opt; do
	case $opt in
		t) tag=$OPTARG;; o) out=$OPTARG;; c) cxx=$OPTARG;; i) index=1;;
		*) sed -n '2,13s/^# \{0,1\}//p' "$0"; exit 2;;
	esac
done
[ -n "$out" ] || out=$BUILD_DIR/ref-bwa-mem2
repo=$ROOT/ref/bwa-mem2
lib=ext/safestringlib
[ -d "$repo/.git" ] && [ -e "$repo/$lib/.git" ] ||
	die "missing $repo (git clone --recurse-submodules https://github.com/bwa-mem2/bwa-mem2 ref/bwa-mem2)"
commit=$(git -C "$repo" rev-parse "refs/tags/$tag^{commit}") || die "no tag $tag in ref/bwa-mem2"
case $tag in
	v2.3) want=7aa5ff6c3330490e5629ab9b7327683d2dce02d6;;
	v2.2.1) want=bf3d376e95f4321b0d37a27d7ff1c77da4d289ff;;
	*) want=$commit;;
esac
[ "$commit" = "$want" ] || die "tag $tag resolves to $commit, expected $want"
lib_commit=$(git -C "$repo" rev-parse "$commit:$lib")

rm -rf "${out:?}/src"; rm -f "${out:?}"/bwa-mem2* "${out:?}/BUILD_INFO.txt"
mkdir -p "$out/src/$lib"
git -C "$repo" archive --format=tar "$commit" | tar -xf - -C "$out/src"
git -C "$repo/$lib" archive --format=tar "$lib_commit" | tar -xf - -C "$out/src/$lib"
jobs=$(ncpu); [ "$jobs" -le 8 ] || jobs=8
if ! make -C "$out/src" -j "$jobs" CXX="$cxx" multi >"$out/build.log" 2>&1; then
	tail -30 "$out/build.log" >&2; die "build failed, see $out/build.log"
fi
cp "$out"/src/bwa-mem2 "$out"/src/bwa-mem2.* "$out/"
{
	echo "tag:       $tag"
	echo "commit:    $commit"
	echo "submodule: $lib $lib_commit"
	echo "version:   $("$out/bwa-mem2" version 2>/dev/null | tail -1)"
	echo "platform:  $(uname -srm)"
	echo "compiler:  $cxx: $("$cxx" --version 2>/dev/null | head -1)"
	echo "cxxflags:  upstream Makefile, per version:"
	for v in sse41 sse42 avx avx2 avx512bw; do
		echo "  $v: $(grep -e ' src/bwamem\.cpp ' "$out/build.log" | awk -v v=$v '
			{ a = /-mavx512bw/ ? "avx512bw" : /-mavx2/ ? "avx2" : /-mavx/ ? "avx" : /-msse4.2/ ? "sse42" : "sse41" } a == v { print; exit }' |
			sed -e 's/^[^ ]* -c //' -e 's/ src\/bwamem\.cpp .*//')"
	done
	echo "launches:  $("$out/bwa-mem2" version 2>&1 >/dev/null | sed -n 's/.*Launching executable ".*\/\(.*\)".*/\1/p' | tail -1) on this CPU"
	for f in "$out"/bwa-mem2*; do echo "sha256:    $(sha256_file "$f")  $(basename "$f")"; done
} >"$out/BUILD_INFO.txt"
cat "$out/BUILD_INFO.txt"

[ $index = 1 ] || exit 0
mkdir -p "$DATA_DIR/idx-mem2"
for r in $(grep -v '^#' "$TESTS_DIR/bench.tsv" | grep -o 'idx/[A-Za-z0-9_]*' | sort -u | sed 's/idx\///'); do
	p=$DATA_DIR/idx-mem2/$r
	if [ -f "$p.done" ]; then continue; fi
	note "indexing $r"
	"$out/bwa-mem2" index -p "$p" "$DATA_DIR/ref/$r.fa" >"$p.log" 2>&1 || die "index failed: $p.log"
	: >"$p.done"
done
