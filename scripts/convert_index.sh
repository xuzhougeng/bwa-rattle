#!/usr/bin/env bash
# 把 bwa 的索引换成 bwa-mem2 / bwa-mem3 的格式（tools/bwt2mem2.c），免去它们建索引要的几十 GB 内存。
#
# 用法: scripts/convert_index.sh [-t 线程数] [-u] [-l] 索引名前缀 输出目录
#       scripts/convert_index.sh -c [轮数]
#   -u   不写 .0123（只给 bwa-mem3 用时可省，bwa-mem2 必须有）
#   -l   .ann .amb .pac 用硬链接，默认复制一份（两家的内容相同）
#   -c   自检：与 bwa-mem2 自己建的索引逐字节比较。先比 data/idx-mem2 里已有的，
#        再随机造小参考，两边各建一次来比（默认 50 轮，每轮约 2 秒）。需要先运行 build_ref_bwa.sh 和 build_ref_bwa_mem2.sh -i
# 例: scripts/convert_index.sh -t 8 data-hg38/idx/hg38 data-hg38/idx-mem2
set -eu
. "$(dirname "$0")/lib.sh"

threads=4; unpacked=; link=0; check=0
while getopts t:ulch opt; do
	case $opt in
		t) threads=$OPTARG;; u) unpacked=-u;; l) link=1;; c) check=1;;
		*) sed -n '2,11s/^# \{0,1\}//p' "$0"; exit 2;;
	esac
done
shift $((OPTIND - 1))
build_tools

convert() { # 前缀 输出目录
	local x name; name=$(basename "$1")
	mkdir -p "$2"
	"$TOOLS_BIN/bwt2mem2" -t "$threads" $unpacked "$1" "$2/$name"
	for x in ann amb pac; do
		rm -f "${2:?}/$name.$x"
		if [ $link = 1 ]; then ln "$1.$x" "$2/$name.$x"; else cp "$1.$x" "$2/$name.$x"; fi
	done
}
same() { # 前缀甲 前缀乙
	local x
	for x in bwt.2bit.64 0123 ann amb pac; do cmp "$1.$x" "$2.$x" || die "not the same as bwa-mem2 index: $2.$x"; done
}

if [ $check = 0 ]; then
	[ $# = 2 ] || { sed -n '2,11s/^# \{0,1\}//p' "$0"; exit 2; }
	convert "$1" "$2"
	exit 0
fi

rounds=${1:-50}; unpacked=
mem2=$BUILD_DIR/ref-bwa-mem2/bwa-mem2.avx2
[ -x "$REF_BWA" ] && [ -x "$mem2" ] || die "run scripts/build_ref_bwa.sh and scripts/build_ref_bwa_mem2.sh first"
d=$(mktemp -d "$WORK_DIR/convert.XXXXXX"); trap 'rm -rf "${d:?}"' EXIT
n=0
for f in "$DATA_DIR"/idx-mem2/*.done; do
	[ -f "$f" ] || continue
	r=$(basename "$f" .done)
	convert "$DATA_DIR/idx/$r" "$d" 2>/dev/null
	same "$DATA_DIR/idx-mem2/$r" "$d/$r"; rm -f "${d:?}/$r".*
	note "$r: same"; n=$((n + 1))
done
[ $n -gt 0 ] || die "no index in $DATA_DIR/idx-mem2; run scripts/build_ref_bwa_mem2.sh -i"
i=0
while [ $i -lt "$rounds" ]; do
	i=$((i + 1))
	# 1 到 4 条序列，长度 1 到约 600，字母表大小不一，夹着 N
	awk -v seed=$i 'BEGIN {
		srand(seed); n = 1 + int(rand() * 4); kinds = 1 + int(rand() * 4)
		for (c = 1; c <= n; c++) {
			print ">c" c; len = 1 + int(rand() * (rand() < 0.5 ? 20 : 600)); s = ""
			for (k = 0; k < len; k++) s = s (rand() < 0.02 ? "N" : substr("ACGT", 1 + int(rand() * kinds), 1))
			print s
		}
		print ">last"; print "ACGTTGCA"
	}' >"$d/r.fa"
	"$REF_BWA" index -p "$d/a" "$d/r.fa" >/dev/null 2>&1 || die "bwa index failed in round $i"
	"$mem2" index -p "$d/b" "$d/r.fa" >/dev/null 2>&1 || die "bwa-mem2 index failed in round $i"
	mkdir -p "$d/to"; convert "$d/a" "$d/to" 2>/dev/null
	same "$d/b" "$d/to/a"
done
note "$rounds random references: same"
