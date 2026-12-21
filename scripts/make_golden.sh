#!/usr/bin/env bash
# 用基准 bwa 建索引，并为 tests/cases.tsv 的每个用例生成标准答案。
#
# 用法: scripts/make_golden.sh [-j 并行数] [-f] [用例id或通配符...]
#   -j  同时运行几个用例（默认 CPU 数的一半；多线程用例自己还会开线程）
#   -f  强制全部重做。默认只做缺失的或定义已改变的用例
#
# 产物 golden/ID.{sam,rc,file,err,stat,cmd}：
#   .sam = stdout，.rc = 退出码，.file = -o/-f 写出的文件：这三样参与比较
#   .err = stderr，.stat = 耗时：只备查，不比较；.cmd = 生成时的用例定义，用来发现过期的答案
# 基准二进制或语料一旦变化，旧答案全部作废重做。
# 结束时写 golden/SHA256SUMS 和 tests/manifests/{golden,index}.<系统>-<架构>.sha256，
# 后者提交进仓库，换平台后直接 diff 就能看出两边答案是否一致。
set -eu
. "$(dirname "$0")/lib.sh"

if [ "${1:-}" = --worker ]; then
	run_case "$REF_BWA" "$2" "$GOLDEN_DIR"
	rc=$(cat "$GOLDEN_DIR/$2.rc")
	case ",$C_TAGS," in
		*,error,*) [ "$rc" = 1 ] || { echo "$2: expected exit 1, got $rc" >&2; exit 1; };;
		*) [ "$rc" = 0 ] || { echo "$2: baseline exited with $rc: $(tail -1 "$GOLDEN_DIR/$2.err")" >&2; exit 1; };;
	esac
	printf '%s\t%s\n' "$C_STDIN" "$C_ARGS" >"$GOLDEN_DIR/$2.cmd" # 最后写：它存在就代表答案完整
	printf 'golden %-24s rc=%s %ss\n' "$2" "$rc" "$(awk '{print $2}' "$GOLDEN_DIR/$2.stat")"
	exit 0
fi

jobs=$(( ($(ncpu) + 1) / 2 )); force=0
while getopts j:fh opt; do
	case $opt in j) jobs=$OPTARG;; f) force=1;; *) sed -n '2,15s/^# \{0,1\}//p' "$0"; exit 2;; esac
done
shift $((OPTIND - 1))
[ -x "$REF_BWA" ] || die "missing $REF_BWA; run scripts/build_ref_bwa.sh"
[ -f "$DATA_DIR/corpus.sha256" ] || die "missing corpus; run scripts/make_reads.sh"
build_tools
check_cases
mkdir -p "$GOLDEN_DIR" "$WORK_DIR" "$DATA_DIR/idx" "$MANIFEST_DIR"

# ---- 索引
bwa_sum=$(sha256_file "$REF_BWA")
for r in lambda multi ecoli chr21; do
	want="$bwa_sum $(sha256_file "$DATA_DIR/ref/$r.fa")"
	if [ "$(cat "$DATA_DIR/idx/$r.done" 2>/dev/null)" != "$want" ]; then
		note "indexing $r"
		"$REF_BWA" index -p "$DATA_DIR/idx/$r" "$DATA_DIR/ref/$r.fa" 2>"$DATA_DIR/idx/$r.log" || die "index failed: $DATA_DIR/idx/$r.log"
		echo "$want" >"$DATA_DIR/idx/$r.done"
	fi
done
for x in amb ann bwt pac sa; do cp "$DATA_DIR/idx/multi.$x" "$DATA_DIR/idx/multialt.$x"; done # 同一参考，另带 .alt
cp "$TESTS_DIR/etc/multi.alt" "$DATA_DIR/idx/multialt.alt"
for f in "$DATA_DIR"/idx/*.amb "$DATA_DIR"/idx/*.ann "$DATA_DIR"/idx/*.bwt "$DATA_DIR"/idx/*.pac "$DATA_DIR"/idx/*.sa; do
	echo "$(sha256_file "$f")  $(basename "$f")"
done >"$MANIFEST_DIR/index.$(platform).sha256"

# ---- 标准答案
sig="$bwa_sum $(sha256_file "$DATA_DIR/corpus.sha256") $(sha256_file "$MANIFEST_DIR/index.$(platform).sha256")"
if [ $force = 1 ] || [ "$(cat "$GOLDEN_DIR/SIGNATURE" 2>/dev/null)" != "$sig" ]; then
	find "${GOLDEN_DIR:?}" -type f -name '*.cmd' -exec rm -f {} + # 作废所有旧答案
fi
echo "$sig" >"$GOLDEN_DIR/SIGNATURE"
cp "$(dirname "$REF_BWA")/BUILD_INFO.txt" "$GOLDEN_DIR/BUILD_INFO.txt"

todo=$WORK_DIR/golden.todo.$$
sel=$(select_cases 0 "" "" "$@")
for id in $sel; do
	get_case "$id"
	[ "$(cat "$GOLDEN_DIR/$id.cmd" 2>/dev/null)" = "$(printf '%s\t%s' "$C_STDIN" "$C_ARGS")" ] || echo "$id"
done >"$todo"
note "$(wc -l <"$todo" | tr -d ' ') cases to generate ($jobs at a time)"
rc=0
[ ! -s "$todo" ] || xargs -n 1 -P "$jobs" "$0" --worker <"$todo" || rc=1 # GNU xargs 没有输入时也会运行一次
rm -f "${todo:?}"
[ $rc = 0 ] || die "some golden cases failed"

for id in $(list_cases | cut -f 1); do
	for x in sam file rc; do
		[ ! -f "$GOLDEN_DIR/$id.cmd" ] || [ ! -f "$GOLDEN_DIR/$id.$x" ] || echo "$(sha256_file "$GOLDEN_DIR/$id.$x")  $id.$x"
	done
done >"$GOLDEN_DIR/SHA256SUMS"
cp "$GOLDEN_DIR/SHA256SUMS" "$MANIFEST_DIR/golden.$(platform).sha256"
note "done: $(ls "$GOLDEN_DIR"/*.cmd | wc -l | tr -d ' ') golden cases, $(du -sk "$GOLDEN_DIR" | awk '{printf "%d MB", $1/1024}')"
