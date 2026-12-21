#!/usr/bin/env bash
# 计时：墙钟时间、CPU 时间、峰值内存；可以另外分出加载索引的时间，评估准确率。
#
# 用法: scripts/bench.sh [选项] <可执行文件[=索引目录]> [另一个...]
#   -t "1 8"   线程数列表（默认 "1 N"，N = min(CPU 数, 8)）
#   -r N       每个组合重复几次，报告墙钟最短的那一次（默认 3）
#   -c "A B"   只跑用例清单里的这些用例
#   -f FILE    用例清单（默认 tests/bench.tsv）；其中的 idx/ 和 reads/ 在环境变量 DATA_DIR 指的目录下（默认 data）
#   -L         分开报告加载时间和比对时间，见下
#   -g         索引很大时用：一次只有一个程序加载索引（锁文件 $DATA_DIR/lock），启动前可用内存要比
#              估计的用量多 8 GB，运行中可用内存低于 6 GB 就结束它；同一个程序的各次连着跑
#   -e         评估准确率（reads 要由 simtool sim -T 生成），每个用例只评第一次的输出，表存到 work/bench/eval.*
#   -m         输出 Markdown 表格
# 给多个可执行文件时，同一用例内交替运行（-g 时除外），末列是第一个与当前程序的墙钟时间之比（>1 = 更快）。
# 例（Linux 上对比基准与 Rattle 版）: scripts/bench.sh build/ref-bwa/bwa ./bwa-rt
# 索引格式不同的程序写成 程序=索引目录（bwa-mem2 和 bwa-mem3 共用一份），用那里的同名索引，输出也不要求与第一个一致：
#   scripts/bench.sh build/ref-bwa/bwa build/ref-bwa-mem2/bwa-mem2.avx512bw=data/idx-mem2 build/bwa-rattle/bwa
# 写成 程序==索引目录 时输出仍要与第一个一致，例如带 .dsa 的那份索引。
# minibwa 的命令行不同，文件名是 minibwa 的程序用清单第三列的参数；那一列是 - 的用例它不跑。
#
# 加载时间对所有程序用同一种量法：同样的参数和线程数，但只给一条（对）read，取它最短的墙钟时间。里面包括启动、
# 读索引、建辅助表和退出时的释放。比对时间 = 总墙钟 - 加载时间。各家日志里也有“加载完成”，但含义不一，不采用。
# 总墙钟是真跑出来的，不是两者相加。
#
# 输出写到 work/bench/ 的临时文件后丢弃；顺便核对各程序输出是否一致，不一致会标 DIFF。
# 先空跑一次把索引和 reads 读进页缓存（-g 时每个程序各做一次，因为各家的索引不能同时都留在缓存里）。
# 机器上有别的负载时数字不可信，表头会打印当时的负载。
set -eu
. "$(dirname "$0")/lib.sh"

n=$(ncpu); [ "$n" -le 8 ] || n=8
threads="1 $n"; [ "$n" -gt 1 ] || threads=1
reps=3; only=; md=0; cases=$TESTS_DIR/bench.tsv; load=0; guard=0; accuracy=0
usage() { sed -n '2,31s/^# \{0,1\}//p' "$0"; exit 2; }
while getopts t:r:c:f:Lgemh opt; do
	case $opt in
		t) threads=$OPTARG;; r) reps=$OPTARG;; c) only=$OPTARG;; m) md=1;;
		f) cases=$OPTARG;; L) load=1;; g) guard=1;; e) accuracy=1;; *) usage;;
	esac
done
shift $((OPTIND - 1))
[ $# -ge 1 ] || usage
[ -f "$cases" ] || die "no case list: $cases"
build_tools
DATA_DIR=$(cd "$DATA_DIR" && pwd -P) || die "no data directory"
O=$WORK_DIR/bench; mkdir -p "$O"
rm -f "${O:?}"/exe.* "${O:?}"/idx.* "${O:?}"/best.* "${O:?}"/load.* "${O:?}"/sum.* "${O:?}"/eval.* "${O:?}"/same.*
rm -rf "${O:?}/one"; mkdir "$O/one"
k=0
for e in "$@"; do
	k=$((k + 1))
	case $e in
		*=*)
			i=${e#*=}; case $i in =*) i=${i#=}; : >"$O/same.$k";; esac
			i=$(cd "$i" && pwd -P) || die "no index directory: $e"
			e=${e%%=*}; ln -s "$i" "$O/idx.$k";;
	esac
	case $e in */*) ;; *) e=$(command -v "$e") || die "not found: $e";; esac
	e=$(abspath "$e") && [ -f "$e" ] && [ -x "$e" ] || die "not executable: $e"
	echo "$e" >"$O/exe.$k"
done
for l in idx reads etc; do
	src=$DATA_DIR/$l; [ $l != etc ] || src=$TESTS_DIR/etc
	rm -f "${O:?}/$l"; ln -s "$src" "$O/$l" # DATA_DIR 可能与上次不同
done

is_minibwa() { case $(cat "$O/exe.$1") in */minibwa) ;; *) return 1;; esac; }

run1() { # 程序序号 参数模板 线程数 统计文件 [reads 换成哪个目录]
	local exe idx=idx reads=${5:-reads} size need=; exe=$(cat "$O/exe.$1")
	[ ! -e "$O/idx.$1" ] || idx=idx.$1
	if [ $guard = 1 ]; then
		# 用量按索引文件的总大小加 4 GB 估计
		size=$(echo "$2" | grep -o 'idx/[^ ]*' | head -1)
		size=$(du -cLm "$O/$idx/${size#idx/}".* | awk 'END { print $1 }')
		need=$((size + 4096 + 8192))
	fi
	set -f; eval "set -- \"$exe\" \"$4\" $(echo "$2" | sed -e "s/@T@/$3/g" -e "s/ idx\// $idx\//g" -e "s/ reads\// $reads\//g")"; set +f
	local st=$2; exe=$1; shift 2
	rm -f "${O:?}/out.sam" # 否则 runcase 打开时要先清空上一次的大文件，这段时间会算进去
	"$TOOLS_BIN/runcase" ${need:+-n $need -m 6144 -l "$DATA_DIR/lock"} -a "$(basename "$exe" | sed 's/^bwa.*/bwa/')" -C "$O" -i /dev/null -o "$O/out.sam" -e "$O/err" -s "$st" -- "$exe" "$@" ||
		{ tail -3 "$O/err" >&2; die "$exe failed on: $*"; }
}
keep_best() { # 统计文件 最好的
	if [ ! -f "$2" ] || awk 'NR == FNR { a = $2; next } { exit !($2 < a) }' "$2" "$1"; then cp "$1" "$2"; fi
}
one_round() { # 程序序号 参数模板 线程数 第几次
	if [ $load = 1 ]; then run1 $1 "$2" "$3" "$O/stat" one; keep_best "$O/stat" "$O/load.$1"; fi
	run1 $1 "$2" "$3" "$O/stat"; keep_best "$O/stat" "$O/best.$1"
	if [ $4 = 1 ]; then # @PG 行里记着索引的目录名，换成一样的再比
		sed "/^@PG/s# idx\.$1/# idx/#" "$O/out.sam" | sha256_file /dev/stdin >"$O/sum.$1"
	fi
	if [ $4 = 1 ] && [ $accuracy = 1 ] && [ ! -f "$O/eval.$id.$1" ]; then "$TOOLS_BIN/simtool" eval -q "$O/out.sam" >"$O/eval.$id.$1"; fi
}

echo "# $(date '+%Y-%m-%d %H:%M')  $(uname -srm)  $(ncpu) CPUs  load:$(uptime | sed 's/.*average[s]*://')  best of $reps"
k=0; for e in "$@"; do k=$((k + 1)); echo "# [$k] $e"; done
if [ $load = 1 ]; then more="load s|align s"; else more=; fi
if [ $md = 1 ]; then
	echo "| case | threads | exe | wall s | ${more:+load s | align s | }cpu s | cpu/wall | peak MB | speedup |${more:+ align speedup |}"
	echo "|---|---|---|---|---|---|---|---|${more:+---|---|---|}"
else
	printf '%-12s %7s %4s %9s ' case threads exe 'wall(s)'
	[ $load = 0 ] || printf '%9s %9s ' 'load(s)' 'align(s)'
	printf '%9s %9s %9s %8s' 'cpu(s)' cpu/wall peak_MB speedup
	[ $load = 0 ] || printf ' %8s' align
	echo
fi
status=0; found=0
while IFS=$'\t' read -r id args other <&3; do
	case $id in ''|'#'*) continue;; esac
	if [ -n "$only" ]; then case " $only " in *" $id "*) ;; *) continue;; esac; fi
	found=1
	if [ $load = 1 ]; then
		for f in $(echo "$args" | grep -o 'reads/[^ ]*'); do head -4 "$O/$f" >"$O/one/${f#reads/}"; done
	fi
	skip=" " # 不跑这个用例的程序
	k=0
	for e in "$@"; do
		k=$((k + 1))
		if is_minibwa $k; then case ${other:--} in -) skip="$skip$k ";; esac; fi
	done
	[ $guard = 1 ] || run1 1 "$args" "$(ncpu)" "$O/stat" # 预热
	for t in $threads; do
		rm -f "${O:?}"/best.* "${O:?}"/load.* "${O:?}"/sum.*
		if [ $guard = 1 ]; then
			k=0
			for e in "$@"; do
				k=$((k + 1)); a=$args; ! is_minibwa $k || a=$other
				case $skip in *" $k "*) continue;; esac
				cat "$O"/reads/$(echo "$args" | grep -o 'reads/[^ ]*' | sed 's/reads.//' | head -1) >/dev/null
				run1 $k "$a" "$t" "$O/stat" # 预热
				r=0; while [ $r -lt "$reps" ]; do r=$((r + 1)); one_round $k "$a" "$t" $r; done
			done
		else
			r=0
			while [ $r -lt "$reps" ]; do
				r=$((r + 1)); k=0
				for e in "$@"; do
					k=$((k + 1)); a=$args; ! is_minibwa $k || a=$other
					case $skip in *" $k "*) continue;; esac
					one_round $k "$a" "$t" $r
				done
			done
		fi
		k=0
		for e in "$@"; do
			k=$((k + 1)); tagd=
			case $skip in *" $k "*) continue;; esac
			{ [ -e "$O/idx.$k" ] && [ ! -e "$O/same.$k" ]; } || cmp -s "$O/sum.1" "$O/sum.$k" || { tagd=' DIFF'; status=1; }
			[ $load = 1 ] || { : >"$O/load.1"; : >"$O/load.$k"; }
			awk -v id="$id" -v t="$t" -v k=$k -v d="$tagd" -v md=$md -v split_load=$load '
				{ n++; v[n, 0] = NF; for (i = 1; i <= NF; i++) v[n, i] = $i }
				END { # 依次是第一个程序的总计、加载，当前程序的总计、加载
					if (split_load) { base = v[1, 2]; base_load = v[2, 2]; me = 3 } else { base = v[1, 2]; me = 2 }
					wall = v[me, 2]; cpu = v[me, 3] + v[me, 4]; l = v[me + 1, 2]
					ratio = sprintf("%.2fx%s", (wall > 0 ? base / wall : 0), d)
					if (split_load) align = sprintf("%.2fx", (wall > l ? (base - base_load) / (wall - l) : 0))
					if (md) {
						printf "| %s | %d | [%d] | %.2f | ", id, t, k, wall
						if (split_load) printf "%.2f | %.2f | ", l, wall - l
						printf "%.2f | %.2f | %.0f | %s |", cpu, (wall > 0 ? cpu / wall : 0), v[me, 5] / 1024, ratio
						if (split_load) printf " %s |", align
					} else {
						printf "%-12s %7d  [%d] %9.2f ", id, t, k, wall
						if (split_load) printf "%9.2f %9.2f ", l, wall - l
						printf "%9.2f %9.2f %9.0f %8s", cpu, (wall > 0 ? cpu / wall : 0), v[me, 5] / 1024, ratio
						if (split_load) printf " %8s", align
					}
					print ""
				}' "$O/best.1" "$O/load.1" "$O/best.$k" "$O/load.$k"
		done
	done
done 3<"$cases"
rm -f "${O:?}/out.sam"
[ $found = 1 ] || die "no bench case selected"
exit $status
