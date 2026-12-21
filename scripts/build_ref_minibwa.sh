#!/usr/bin/env bash
# 编译 minibwa，给计时和准确率当对照。它的算法与 bwa mem 不同，输出本来就不一样，不参与逐字节验收。
#
# 用法: scripts/build_ref_minibwa.sh [-t TAG] [-o 输出目录] [-i] [-l 参考.fa 索引前缀]
#   默认 TAG=v0.7（2026-08-06 发布），输出 build/ref-minibwa/{src/,minibwa,BUILD_INFO.txt}。
#   -i   同时给 tests/bench.tsv 用到的参考建索引，放在 data/idx-minibwa/。已有的不重建。
#   -l   用低内存算法（minibwa index -l）给一个参考建索引。默认算法要 18 倍参考长度的内存，人类约 56 GB；
#        低内存算法只能用一个线程，但建出的索引相同。
#
# 需要 gcc、zlib 头文件，以及 ref/minibwa：
#   git clone https://github.com/lh3/minibwa ref/minibwa
# 编译选项全部沿用上游 Makefile（x86-64 上是 -O3 -msse4.2 -mpopcnt，它没有 AVX2 或 AVX-512 的版本）。
#
# 计时用 `minibwa map`，全部默认参数，只给 -t。另有一个 `minibwa mem`，是同一套算法配上 bwa mem 的命令行，
# 它自己的帮助里注明 not recommended：-K、-A、-B、-O、-E、-x 等都被忽略，并且总是多写一个 MD 标签。
# map 每批读 100 Mbp（-K 的默认值）。它不支持错误多的长读段，所以不用来跑 ONT 的用例。
set -eu
. "$(dirname "$0")/lib.sh"

tag=v0.7; out=; index=0; low=0
while getopts t:o:ilh opt; do
	case $opt in
		t) tag=$OPTARG;; o) out=$OPTARG;; i) index=1;; l) low=1;;
		*) sed -n '2,18s/^# \{0,1\}//p' "$0"; exit 2;;
	esac
done
shift $((OPTIND - 1))
[ -n "$out" ] || out=$BUILD_DIR/ref-minibwa
if [ $low = 1 ]; then
	[ $# = 2 ] || { sed -n '2,18s/^# \{0,1\}//p' "$0"; exit 2; }
	[ -x "$out/minibwa" ] || die "no $out/minibwa; run scripts/build_ref_minibwa.sh first"
	exec "$out/minibwa" index -l "$1" "$2"
fi

repo=$ROOT/ref/minibwa
[ -d "$repo/.git" ] || die "missing $repo (git clone https://github.com/lh3/minibwa ref/minibwa)"
commit=$(git -C "$repo" rev-parse "refs/tags/$tag^{commit}") || die "no tag $tag in ref/minibwa"
case $tag in
	v0.7) want=d6d9f87d300908622306382cbe17d5ffd2879d2f;;
	*) want=$commit;;
esac
[ "$commit" = "$want" ] || die "tag $tag resolves to $commit, expected $want"

rm -rf "${out:?}/src"; rm -f "${out:?}/minibwa" "${out:?}/BUILD_INFO.txt"
mkdir -p "$out/src"
git -C "$repo" archive --format=tar "$commit" | tar -xf - -C "$out/src"
jobs=$(ncpu); [ "$jobs" -le 8 ] || jobs=8
if ! make -C "$out/src" -j "$jobs" >"$out/build.log" 2>&1; then
	tail -30 "$out/build.log" >&2; die "build failed, see $out/build.log"
fi
cp "$out/src/minibwa" "$out/"
{
	echo "tag:       $tag"
	echo "commit:    $commit"
	echo "version:   $("$out/minibwa" version)"
	echo "platform:  $(uname -srm)"
	echo "compiler:  $(gcc --version | head -1)"
	echo "cflags:    $(sed -n 's/^gcc -c \(.*\) align\.c -o align\.o$/\1/p' "$out/build.log")"
	echo "sha256:    $(sha256_file "$out/minibwa")"
} >"$out/BUILD_INFO.txt"
cat "$out/BUILD_INFO.txt"

[ $index = 1 ] || exit 0
mkdir -p "$DATA_DIR/idx-minibwa"
for r in $(grep -v '^#' "$TESTS_DIR/bench.tsv" | grep -o 'idx/[A-Za-z0-9_]*' | sort -u | sed 's/idx\///'); do
	p=$DATA_DIR/idx-minibwa/$r
	if [ -f "$p.done" ]; then continue; fi
	note "indexing $r"
	"$out/minibwa" index -t "$jobs" "$DATA_DIR/ref/$r.fa" "$p" >"$p.log" 2>&1 || die "index failed: $p.log"
	: >"$p.done"
done
