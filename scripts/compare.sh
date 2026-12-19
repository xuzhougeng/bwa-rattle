#!/usr/bin/env bash
# 逐字节比较候选程序与基准 bwa 的输出。
#
# 用法: scripts/compare.sh [选项] <候选可执行文件> [用例id或通配符...]
#   -q        快速模式：只跑带 quick 标签的用例（λ 噬菌体和约 0.6 Mb 的合成参考）
#   -t TAG    只跑带某标签的用例（quick / full / mt / debug / error）
#   -x TAG    跳过带某标签的用例，例如 -x debug
#   -j N      同时运行 N 个用例（默认 CPU 数的一半）
#   -T 秒     单个用例的超时（默认 1800；超时的退出码记为 142）
#   -o 目录   失败用例的输出保存到哪里（默认 work/compare，同名用例的旧结果会被覆盖）
#   -k        通过的用例也保留输出
#   -l        只列出选中的用例，不运行
# 例: scripts/compare.sh -q ./bwa-rt            scripts/compare.sh ./bwa-rt 'opt_*' mul_pe150
#
# 比较什么：stdout 全文（含 @PG 行）、退出码，以及 -o/-f 用例写出的文件。stderr 不比较。
#
# 怎样保证 @PG 一致：@PG 的 CL: 是 argv[0] 加全部参数。基准和候选都由 tools/runcase 启动，
# 它用 execv(真实路径) 并把 argv[0] 设成字面值 "bwa"；两边又都在新建的临时目录里运行，
# 参数只用相对路径 idx/ reads/ etc/。因此候选程序叫什么、放在哪里都不影响输出。
# 候选若是 shell 脚本之类的包装，内核会丢掉 argv[0]，包装里要自己写 exec -a bwa。
# @PG 的 VN: 必须是 0.7.19-r1273。
#
# 每个用例输出一行 PASS/FAIL；FAIL 后面给出第一处不同的行号、列名和两边内容。
# 退出码：0 全部通过，1 有用例失败，2 用法或环境错误（含标准答案缺失/过期）。
set -eu
. "$(dirname "$0")/lib.sh"

# 打印两个文件第一处不同的位置（只在 cmp 已判定不同之后调用）
explain() { # 标准 候选
	awk -v fa="$1" -v fb="$2" '
	function clip(s, at,    b) { # 截取差异附近的一段，长 reads 的行可能有几十 KB
		b = at > 60 ? at - 60 : 1
		return (b > 1 ? "..." : "") substr(s, b, 200) (length(s) > b + 199 ? "..." : "")
	}
	function at_diff(x, y,    lo, hi, mid) { # 二分查找第一个不同的字符
		lo = 0; hi = length(x) < length(y) ? length(x) : length(y)
		while (lo < hi) { mid = int((lo + hi + 1) / 2); if (substr(x, 1, mid) "" == substr(y, 1, mid) "") lo = mid; else hi = mid - 1 }
		return lo + 1
	}
	BEGIN {
		split("QNAME FLAG RNAME POS MAPQ CIGAR RNEXT PNEXT TLEN SEQ QUAL", col, " ")
		while (1) {
			ra = (getline a < fa); rb = (getline b < fb)
			if (ra <= 0 && rb <= 0) break
			if (ra > 0) na++
			if (rb > 0) nb++
			if (ra > 0 && rb > 0 && (a "") == (b "")) continue
			ndiff++
			if (ndiff > 1) continue
			line = na > nb ? na : nb
			if (ra <= 0) { printf "  first difference: line %d; golden ends here, candidate has an extra line\n    candidate: %s\n", line, clip(b, 1); continue }
			if (rb <= 0) { printf "  first difference: line %d; candidate ends here, golden continues\n    golden:    %s\n", line, clip(a, 1); continue }
			n = split(a, x, "\t"); m = split(b, y, "\t")
			for (i = 1; i <= n && i <= m; i++) if ((x[i] "") != (y[i] "")) break
			k = at_diff(a, b)
			f = substr(a, 1, 1) == "@" ? "header" : (i <= 11 ? col[i] : "tag " substr(i <= n ? x[i] : y[i], 1, 4))
			printf "  first difference: line %d, char %d, field %d (%s)", line, k, i, f
			if (substr(a, 1, 1) != "@") printf ", read %s", x[1]
			printf "\n"
			if (i <= n && i <= m && length(x[i]) <= 100 && length(y[i]) <= 100) printf "    golden field:    %s\n    candidate field: %s\n", x[i], y[i]
			printf "    golden line:     %s\n    candidate line:  %s\n", clip(a, k), clip(b, k)
		}
		if (ndiff == 0) printf "  files differ only in the final newline or in NUL bytes; run cmp for the offset\n"
		else printf "  differing lines: %d (golden %d lines, candidate %d lines)%s\n", ndiff, na, nb, (na == nb ? "" : "; compared by line number, so one missing line shifts all that follow")
	}' </dev/null | cat -v
}

if [ "${1:-}" = --worker ]; then # 比较一个用例；环境变量 CAND OUT KEEP 由主进程给出
	id=$2
	run_case "$CAND" "$id" "$OUT"
	msg=
	gr=$(cat "$GOLDEN_DIR/$id.rc"); cr=$(cat "$OUT/$id.rc")
	if [ "$gr" != "$cr" ]; then
		msg="  exit code: golden $gr, candidate $cr$([ "$cr" != 142 ] || echo ' (timeout)')
    last stderr line: $(tail -n 1 "$OUT/$id.err" | cut -c 1-300 | cat -v)
"
	fi
	for x in sam file; do
		g=$GOLDEN_DIR/$id.$x; c=$OUT/$id.$x
		[ -f "$g" ] || [ -f "$c" ] || continue
		if [ ! -f "$g" ] || [ ! -f "$c" ]; then msg="$msg  only one side wrote the -o/-f output file
"
		elif ! cmp -s "$g" "$c"; then pre=; [ $x = sam ] || pre="  in the -o/-f output file:
"
			msg="$msg$pre$(explain "$g" "$c")
"
		fi
	done
	t=$(awk '{print $2}' "$OUT/$id.stat")
	if [ -z "$msg" ]; then
		printf 'PASS %-24s %ss\n' "$id" "$t"
		[ "$KEEP" = 1 ] || rm -f "${OUT:?}/${id:?}.sam" "${OUT:?}/${id:?}.file" "${OUT:?}/${id:?}.err" "${OUT:?}/${id:?}.rc"
		echo PASS >"$OUT/$id.result"
	else
		printf 'FAIL %-24s %ss  (bwa %s)\n%s\n' "$id" "$t" "$(cut -f 2- "$GOLDEN_DIR/$id.cmd")" "${msg%
}"
		echo FAIL >"$OUT/$id.result"
	fi
	exit 0
fi

quick=0; tag=; skip=; jobs=$(( ($(ncpu) + 1) / 2 )); KEEP=0; OUT=$WORK_DIR/compare; list=0
while getopts qt:x:j:T:o:klh opt; do
	case $opt in
		q) quick=1;; t) tag=$OPTARG;; x) skip=$OPTARG;; j) jobs=$OPTARG;;
		T) CASE_TIMEOUT=$OPTARG; export CASE_TIMEOUT;; o) OUT=$OPTARG;; k) KEEP=1;; l) list=1;;
		*) sed -n '2,27s/^# \{0,1\}//p' "$0"; exit 2;;
	esac
done
shift $((OPTIND - 1))
if [ $list = 1 ]; then select_cases "$quick" "$tag" "$skip" "$@"; exit; fi
[ $# -ge 1 ] || { sed -n '2,27s/^# \{0,1\}//p' "$0"; exit 2; }
CAND=$1; shift
case $CAND in */*) ;; *) CAND=$(command -v "$CAND") || die "candidate not found";; esac
CAND=$(abspath "$CAND") || die "candidate not found"
[ -f "$CAND" ] && [ -x "$CAND" ] || die "$CAND is not an executable file"
build_tools
check_cases
mkdir -p "$WORK_DIR"

sel=$(select_cases "$quick" "$tag" "$skip" "$@") || exit 2
[ -n "$sel" ] || die "no case selected"
stale=
for id in $sel; do
	get_case "$id"
	[ "$(cat "$GOLDEN_DIR/$id.cmd" 2>/dev/null)" = "$(printf '%s\t%s' "$C_STDIN" "$C_ARGS")" ] || stale="$stale $id"
done
[ -z "$stale" ] || die "golden output missing or out of date, run scripts/make_golden.sh:$stale"

# 每次运行用自己的私有目录，这样同时跑两个 compare.sh 不会互相干扰；结束时才把要保留的移到 $SAVE
SAVE=$OUT
OUT=$(mktemp -d "$WORK_DIR/compare.XXXXXX") || die "mktemp failed"
trap 'rm -rf "${OUT:?}"' EXIT
trap 'exit 130' INT TERM
export CAND OUT KEEP

n=$(echo "$sel" | wc -l | tr -d ' ')
note "candidate: $CAND; $n cases, $jobs at a time"
t0=$(date +%s)
echo "$sel" | xargs -n 1 -P "$jobs" "$0" --worker || true
t1=$(date +%s)

npass=0; failed=
for id in $sel; do
	# 没有 .result 说明 worker 自己出错了，也算失败
	save=$KEEP
	if [ "$(cat "$OUT/$id.result" 2>/dev/null)" = PASS ]; then npass=$((npass + 1)); else failed="$failed $id"; save=1; fi
	rm -f "${OUT:?}/${id:?}.result"
	if [ "$save" = 1 ]; then
		mkdir -p "$SAVE"; rm -f "${SAVE:?}/${id:?}".*
		find "$OUT" -name "$id.*" -exec mv {} "$SAVE/" \;
	fi
done
echo "----"
echo "$npass/$n passed in $((t1 - t0))s"
[ -z "$failed" ] || { echo "FAILED:$failed"; echo "candidate output kept in $SAVE"; exit 1; }
