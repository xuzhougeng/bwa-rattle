#!/usr/bin/env bash
# 计时：墙钟时间、CPU 时间、峰值内存。
#
# 用法: scripts/bench.sh [选项] <可执行文件[=索引目录]> [另一个...]
#   -t "1 8"   线程数列表（默认 "1 N"，N = min(CPU 数, 8)）
#   -r N       每个组合重复几次，报告墙钟最短的那一次（默认 3）
#   -c "A B"   只跑 tests/bench.tsv 里的这些用例
#   -m         输出 Markdown 表格
# 给多个可执行文件时，同一用例内交替运行，末列是第一个与当前程序的墙钟时间之比（>1 = 更快）。
# 例（Linux 上对比基准与 Rattle 版）: scripts/bench.sh build/ref-bwa/bwa ./bwa-rt
# 索引格式不同的程序写成 程序=索引目录（bwa-mem2 和 bwa-mem3 共用一份），用那里的同名索引，输出也不要求与第一个一致：
#   scripts/bench.sh build/ref-bwa/bwa build/ref-bwa-mem2/bwa-mem2.avx512bw=data/idx-mem2 build/bwa-rattle/bwa
#
# 输出写到 work/bench/ 的临时文件后丢弃；顺便核对各程序输出是否一致，不一致会标 DIFF。
# 先空跑一次把索引和 reads 读进页缓存。机器上有别的负载时数字不可信，表头会打印当时的负载。
set -eu
. "$(dirname "$0")/lib.sh"

n=$(ncpu); [ "$n" -le 8 ] || n=8
threads="1 $n"; [ "$n" -gt 1 ] || threads=1
reps=3; only=; md=0
while getopts t:r:c:mh opt; do
	case $opt in t) threads=$OPTARG;; r) reps=$OPTARG;; c) only=$OPTARG;; m) md=1;; *) sed -n '2,16s/^# \{0,1\}//p' "$0"; exit 2;; esac
done
shift $((OPTIND - 1))
[ $# -ge 1 ] || { sed -n '2,16s/^# \{0,1\}//p' "$0"; exit 2; }
build_tools
O=$WORK_DIR/bench; mkdir -p "$O"
rm -f "${O:?}"/exe.* "${O:?}"/idx.* "${O:?}"/best.* "${O:?}"/sum.*
k=0
for e in "$@"; do
	k=$((k + 1))
	case $e in
		*=*)
			i=$(cd "${e#*=}" && pwd -P) || die "no index directory: ${e#*=}"
			e=${e%%=*}; ln -s "$i" "$O/idx.$k";;
	esac
	case $e in */*) ;; *) e=$(command -v "$e") || die "not found: $e";; esac
	e=$(abspath "$e") && [ -f "$e" ] && [ -x "$e" ] || die "not executable: $e"
	echo "$e" >"$O/exe.$k"
done
for l in idx reads etc; do
	src=$DATA_DIR/$l; [ $l != etc ] || src=$TESTS_DIR/etc
	[ -L "$O/$l" ] || ln -s "$src" "$O/$l"
done

run1() { # 程序序号 参数模板 线程数 统计文件
	local exe idx=idx; exe=$(cat "$O/exe.$1")
	[ ! -e "$O/idx.$1" ] || idx=idx.$1
	set -f; eval "set -- \"$exe\" \"$4\" $(echo "$2" | sed -e "s/@T@/$3/g" -e "s/ idx\// $idx\//g")"; set +f
	local st=$2; exe=$1; shift 2
	rm -f "${O:?}/out.sam" # 否则 runcase 打开时要先清空上一次的大文件，这段时间会算进去
	"$TOOLS_BIN/runcase" -a bwa -C "$O" -i /dev/null -o "$O/out.sam" -e "$O/err" -s "$st" -- "$exe" "$@" ||
		{ tail -3 "$O/err" >&2; die "$exe failed on: $*"; }
}

echo "# $(date '+%Y-%m-%d %H:%M')  $(uname -srm)  $(ncpu) CPUs  load:$(uptime | sed 's/.*average[s]*://')  best of $reps"
k=0; for e in "$@"; do k=$((k + 1)); echo "# [$k] $e"; done
if [ $md = 1 ]; then
	echo "| case | threads | exe | wall s | cpu s | cpu/wall | peak MB | speedup |"; echo "|---|---|---|---|---|---|---|---|"
	fmt='| %s | %d | [%d] | %.2f | %.2f | %.2f | %.0f | %s |\n'
else
	printf '%-12s %7s %4s %9s %9s %9s %9s %8s\n' case threads exe 'wall(s)' 'cpu(s)' cpu/wall peak_MB speedup
	fmt='%-12s %7d  [%d] %9.2f %9.2f %9.2f %9.0f %8s\n'
fi
status=0; found=0
while IFS=$'\t' read -r id args <&3; do
	case $id in ''|'#'*) continue;; esac
	if [ -n "$only" ]; then case " $only " in *" $id "*) ;; *) continue;; esac; fi
	found=1
	run1 1 "$args" "$(ncpu)" "$O/stat" # 预热
	for t in $threads; do
		rm -f "${O:?}"/best.* "${O:?}"/sum.*
		r=0
		while [ $r -lt "$reps" ]; do
			r=$((r + 1)); k=0
			for e in "$@"; do
				k=$((k + 1))
				run1 $k "$args" "$t" "$O/stat"
				if [ ! -f "$O/best.$k" ] || awk 'NR == FNR { a = $2; next } { exit !($2 < a) }' "$O/best.$k" "$O/stat"; then cp "$O/stat" "$O/best.$k"; fi
				[ $r -gt 1 ] || sha256_file "$O/out.sam" >"$O/sum.$k"
			done
		done
		k=0
		for e in "$@"; do
			k=$((k + 1)); tagd=
			[ -e "$O/idx.$k" ] || cmp -s "$O/sum.1" "$O/sum.$k" || { tagd=' DIFF'; status=1; }
			awk -v id="$id" -v t="$t" -v k=$k -v base="$(awk '{print $2}' "$O/best.1")" -v d="$tagd" -v fmt="$fmt" \
				'{ cpu = $3 + $4; printf fmt, id, t, k, $2, cpu, ($2 > 0 ? cpu / $2 : 0), $5 / 1024, sprintf("%.2fx%s", ($2 > 0 ? base / $2 : 0), d) }' "$O/best.$k"
		done
	done
done 3<"$TESTS_DIR/bench.tsv"
rm -f "${O:?}/out.sam"
[ $found = 1 ] || die "no bench case selected"
exit $status
