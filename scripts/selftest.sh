#!/usr/bin/env bash
# 验收设施的自检：证明 compare.sh 既不会误报，也不会漏报。
#
# 用法: scripts/selftest.sh [-j 并行数] [-n 重复次数] [步骤...]   步骤默认全部：self repeat mutants portable
#   self      基准 bwa 自己当候选跑全部用例，必须全部 PASS
#   repeat    全部多线程用例再跑 N 遍（默认 3），必须每遍都与标准答案一致
#   mutants   编译若干“只改一个常量”的 bwa 跑 quick 用例，每个都必须被抓到
#   portable  换编译方式（允许 FMA、-O1、不用 SIMD）重编，跑全部用例；用来评估可移植性
set -eu
. "$(dirname "$0")/lib.sh"
here=$ROOT/scripts

jobs=$(( ($(ncpu) + 1) / 2 )); rep=3
while getopts j:n:h opt; do
	case $opt in j) jobs=$OPTARG;; n) rep=$OPTARG;; *) sed -n '2,8s/^# \{0,1\}//p' "$0"; exit 2;; esac
done
shift $((OPTIND - 1))
[ $# -gt 0 ] || set -- self repeat mutants portable
mkdir -p "$WORK_DIR"
bad=0
verdict() { if [ "$1" = 0 ]; then echo "SELFTEST OK   $2"; else echo "SELFTEST FAIL $2"; bad=1; fi; }

# 名字 | 文件 | sed 表达式
MUTANTS='unpaired_17to16|bwamem.c|s/pen_unpaired = 17/pen_unpaired = 16/
zdrop_100to99|bwamem.c|s/o->zdrop = 100/o->zdrop = 99/
mapq_len_50to51|bwamem.c|s/mapQ_coef_len = 50/mapQ_coef_len = 51/
mapq_4.343to4.2|bwamem.c|s/(4\.343 \* log(a->sub_n/(4.2 * log(a->sub_n/
xa_ratio_.80to.81|bwamem.c|s/XA_drop_ratio = 0\.80/XA_drop_ratio = 0.81/
tiebreak_hash|bwamem.c|s/hash = hash_64(id+i)/hash = hash_64(id+i+1)/
pair_.721to.720|bwamem_pair.c|s/+ \.721 \* log/+ .720 * log/
isize_stddev_4to3.9|bwamem_pair.c|s/^#define MAX_STDDEV .*/#define MAX_STDDEV 3.9/
matesw_50to49|bwamem.c|s/max_matesw = 50/max_matesw = 49/'

for step in "$@"; do
	log=$WORK_DIR/selftest.$step.log
	case $step in
	self)
		rc=0; "$here/compare.sh" -j "$jobs" "$REF_BWA" >"$log" 2>&1 || rc=$?
		tail -1 "$log"; verdict $rc "baseline vs its own golden output, all cases";;
	repeat)
		rc=0; i=0; : >"$log"
		while [ $i -lt "$rep" ]; do
			i=$((i + 1)); "$here/compare.sh" -j 2 -t mt "$REF_BWA" >>"$log" 2>&1 || rc=1
		done
		grep 'passed in' "$log"; verdict $rc "multi-threaded cases repeated $rep times";;
	mutants)
		: >"$log"
		while IFS='|' read -r name file expr <&4; do
			d=$BUILD_DIR/mutants/$name
			[ -x "$d/bwa" ] || "$here/build_ref_bwa.sh" -o "$d" -p "$file" -e "$expr" >/dev/null
			rc=0; "$here/compare.sh" -q -j "$jobs" -o "$WORK_DIR/mutant" "$d/bwa" >"$log.one" 2>&1 || rc=$?
			cat "$log.one" >>"$log"
			nf=$(grep -c '^FAIL' "$log.one" || true)
			printf 'mutant %-22s caught by %s quick cases\n' "$name" "$nf"
			[ $rc = 1 ] && [ "$nf" -gt 0 ] && rc=0 || rc=1
			verdict $rc "mutant $name must be caught"
		done 4<<EOF
$MUTANTS
EOF
		rm -f "${log:?}.one"; rm -rf "${WORK_DIR:?}/mutant"
		echo "example report:"; grep -A 7 '^FAIL' "$log" | head -8;;
	portable)
		: >"$log"
		mfma=; [ "$(uname -m)" != x86_64 ] || mfma=" -mfma"
		while IFS='|' read -r name flags <&4; do
			d=$BUILD_DIR/variants/$name
			[ -x "$d/bwa" ] || "$here/build_ref_bwa.sh" -o "$d" -f "$flags" >/dev/null
			rc=0; "$here/compare.sh" -j "$jobs" -o "$WORK_DIR/variant.$name" "$d/bwa" >"$log.one" 2>&1 || rc=$?
			cat "$log.one" >>"$log"; grep 'passed in' "$log.one" || tail -3 "$log.one"
			verdict $rc "build variant '$name' ($flags) gives identical output"
		done 4<<EOF
fma|-ffp-contract=fast$mfma
O1|-O1
scalar|-U__ARM_NEON -U__SSE2__
EOF
		rm -f "${log:?}.one";;
	*) die "unknown step $step";;
	esac
done
exit $bad
