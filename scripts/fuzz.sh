#!/usr/bin/env bash
# 整程序随机对拍：模拟成批的双端 reads，候选程序与基准 bwa 的输出（含 @PG）逐字节比较。
#
# 用法: scripts/fuzz.sh [选项] <候选可执行文件>[=索引目录]...
#   -r NAME   参考：$DATA_DIR/ref/NAME.fa 和 $DATA_DIR/idx/NAME（默认 chr21）
#   -n N      每批多少对（默认 20000）
#   -c N      多少批（默认 24）
#   -s SEED   第一批的种子，以后每批加一（默认 1）。一批的内容只由种子、-r、-n 和 -o 决定
#   -t N      线程数（默认 4）
#   -R FASTA  高重复的 reads 取自这个文件的小写区域（默认就是参考；人类全基因组的分析用参考全是大写，要另给）
#   -o        一部分批次用随机的打分和种子参数；默认都用默认参数
#   -g        内存纪律：同时只有一个程序在跑，可用内存低于 6 GB 就结束它（人类全基因组要用）
#   =索引目录  换一份索引给这个候选，文件名相同（例如带 .dsa 的）
# 例: scripts/fuzz.sh -s 100 -c 50 build/bwa-rattle/bwa
#     DATA_DIR=data-hg38 scripts/fuzz.sh -r hg38 -R data/ref/chr21.fa -g -n 50000 -t 8 build/bwa-rattle/bwa{,=data-hg38/idx-dsa}
#
# 每批随机取：模式 normal/chimera/rescue/bigindel/noise/detour/高重复，替换率 0.5%–3%，
# 插入和缺失各 0.05%–0.5%，读长在 70–300 之间（noise 为 250–300）。不同的批次把 reads 和两边的输出留在
# work/fuzz/<参考>.<种子>/。退出码 0 表示全部相同。
set -eu
. "$(dirname "$0")/lib.sh"

name=chr21; pairs=20000; count=24; seed=1; threads=4; options=0; guard=0 masked=
while getopts r:n:c:s:t:R:ogh opt; do
	case $opt in
		r) name=$OPTARG;; n) pairs=$OPTARG;; c) count=$OPTARG;; s) seed=$OPTARG;; t) threads=$OPTARG;; R) masked=$OPTARG;;
		o) options=1;; g) guard=1;; *) sed -n '2,23s/^# \{0,1\}//p' "$0"; exit 2;;
	esac
done
shift $((OPTIND - 1))
[ $# -gt 0 ] || { sed -n '2,23s/^# \{0,1\}//p' "$0"; exit 2; }
case $DATA_DIR in /*) ;; *) DATA_DIR=$PWD/$DATA_DIR;; esac
ref=$DATA_DIR/ref/$name.fa
[ -f "$ref" ] && [ -f "$DATA_DIR/idx/$name.bwt" ] || die "missing $ref or its index in $DATA_DIR/idx"
[ -x "$REF_BWA" ] || die "missing $REF_BWA; run scripts/build_ref_bwa.sh"
build_tools

absolute() { case $1 in /*) printf '%s\n' "$1";; *) printf '%s/%s\n' "$PWD" "$1";; esac; }
exes=() dirs=()
for x in "$@"; do
	exe=$(absolute "${x%%=*}"); dir=$DATA_DIR/idx
	case $x in *=*) dir=$(absolute "${x#*=}");; esac
	[ -x "$exe" ] || die "cannot run $exe"
	[ -f "$dir/$name.bwt" ] || die "no index $name in $dir"
	exes+=("$exe") dirs+=("$dir")
done

# 由种子定下一批的内容：模拟器的参数，以及（-o 时）bwa mem 的参数
plan() {
	awk -v seed="$1" -v n="$pairs" -v options=$options '
	# 自己的随机数，不随 awk 的版本变
	function next_rand() { x = (x * 69069 + 1) % 4294967296; return int(x / 65536) / 65536 }
	function pick(s,    a, k) { k = split(s, a, "|"); return a[1 + int(next_rand() * k)] }
	function within(lo, hi) { return lo + int(next_rand() * (hi - lo + 1)) }
	BEGIN {
		x = (seed * 7919 + 13) % 4294967296; for (i = 0; i < 10; i++) next_rand()
		mode = pick("normal|chimera|rescue|bigindel|noise|detour|repeats|chimera|rescue|detour")
		if (mode == "noise") { lo = within(250, 290); hi = within(lo, 300) }
		else if (next_rand() < 0.5) { lo = hi = pick("70|100|125|150|150|200|250|300") + 0 }
		else { lo = within(70, 280); hi = within(lo, 300) }
		printf "-M %s -S %d -p %s. -n %d -l %d-%d -s %d -i %d -D %d -m %d -d %d", mode == "repeats" ? "normal -w 95" : mode,
			seed, mode, n, lo, hi, within(50, 300), within(5, 50), within(5, 50), within(hi + 50, 700), within(20, 120)
		printf "\t"
		if (options && next_rand() < 0.6) {
			k = 1 + int(next_rand() * 3)
			while (k-- > 0) printf "%s ", pick("-L 0|-L 0,10|-L 12|-L 3,20|-A 1 -B 3|-A 2 -B 5|-A 1 -B 2 -O 4|-B 6 -O 8|-O 3|-O 6,9|-O 12,5|-E 2|-E 1,3|-E 3,1|-w 10|-w 25|-d 20|-d 50|-k 15|-k 25|-U 0|-T 15|-a|-S|-P|-Y|-D 0.2|-m 5")
		}
		printf "\n"
	}'
}

top=$WORK_DIR/fuzz; mkdir -p "$top"
top=$(cd "$top" && pwd)
limits=()
[ $guard = 0 ] || limits=(-n 20480 -m 6144 -l "$top/lock")
run() { # 工作目录 程序 输出 其余参数
	local d=$1 exe=$2 out=$3; shift 3
	"$TOOLS_BIN/runcase" ${limits[@]+"${limits[@]}"} -a bwa -C "$d" -i /dev/null -o "$out.sam" -e "$out.err" -- "$exe" mem "$@" ||
		die "$exe failed with $?; see $out.err"
}
same=0 total=0 bad=0 last=$((seed + count - 1))
for ((s = seed; s <= last; s++)); do
	d=$top/$name.$s; rm -rf "${d:?}"; mkdir -p "$d"
	IFS=$'\t' read -r how extra < <(plan $s)
	from=$ref
	case $how in *" -w "*) from=${masked:-$ref};; esac
	# shellcheck disable=SC2086
	"$TOOLS_BIN/simtool" sim $how -o "$d/r_1.fq" -O "$d/r_2.fq" "$from" || die "cannot simulate batch $s: $how"
	failed=0
	for k in ref "${!exes[@]}"; do
		w=$d/$k; mkdir "$w"; exe=$REF_BWA dir=$DATA_DIR/idx
		[ $k = ref ] || { exe=${exes[$k]} dir=${dirs[$k]}; }
		ln -s "$dir" "$w/idx"; ln -s ../r_1.fq "$w/r_1.fq"; ln -s ../r_2.fq "$w/r_2.fq"
		# shellcheck disable=SC2086
		run "$w" "$exe" "$d/$k" -t "$threads" $extra "idx/$name" r_1.fq r_2.fq
		[ $k = ref ] || cmp -s "$d/ref.sam" "$d/$k.sam" || {
			failed=1
			echo "FAIL seed $s: ${exes[$k]} differs in $(diff "$d/ref.sam" "$d/$k.sam" | grep -c '^<') lines, first read $(diff "$d/ref.sam" "$d/$k.sam" | awk '/^[<>]/ { print $2; exit }')"
		}
	done
	total=$((total + pairs)); verdict=FAIL
	if [ $failed = 0 ]; then same=$((same + pairs)); verdict=same; rm -rf "${d:?}"; else bad=$((bad + 1)); fi
	echo "$verdict $name seed $s: $how | $extra"
done
echo "$same of $total pairs identical on $name (seeds $seed-$last, ${#exes[@]} candidates, $bad bad batches)"
[ $bad = 0 ]
