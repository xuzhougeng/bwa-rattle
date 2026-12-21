#!/usr/bin/env bash
# 准备人类全基因组的计时和准确率数据：模拟 reads，以及除 bwa 之外各家的索引。
#
# 用法: scripts/make_hg38.sh [-d 目录] [-u] [步骤...]
#   -d   数据目录（默认 data-hg38），里面要先有 ref/hg38.fa 和 bwa 建的 idx/hg38.*：
#        GRCh38 no-alt analysis set（NCBI 的 GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz，195 条序列），
#        bwa index -p data-hg38/idx/hg38 data-hg38/ref/hg38.fa
#   -u   用本次的 reads 更新 tests/manifests/hg38.sha256；不加就与它核对，不一致则失败
# 步骤（默认全做，已有的跳过）：
#   reads     三组模拟 reads，真实位置写在名字里（simtool sim -T），模板不含 N
#   mem2      idx-mem2/，bwa-mem2 和 bwa-mem3 共用，由 bwa 的索引转换而来
#   dsa       idx-dsa/，bwa 的索引（符号链接）加上 Rattle 版可选的 .dsa
#   minibwa   idx-minibwa/，用 minibwa 的低内存算法，单线程，要一个多小时
# 每一步都看着可用内存：开始前要有富余，运行中低于 6 GB 就结束它自己（runcase 的 -n 和 -m）。
# 之后计时: DATA_DIR=data-hg38 scripts/bench.sh -f tests/hg38.tsv -g -L -e ...
set -eu
. "$(dirname "$0")/lib.sh"

D=$ROOT/data-hg38; update=0
usage() { sed -n '2,16s/^# \{0,1\}//p' "$0"; exit 2; }
while getopts d:uh opt; do
	case $opt in d) D=$OPTARG;; u) update=1;; *) usage;; esac
done
shift $((OPTIND - 1))
D=$(cd "$D" && pwd -P) || die "no data directory"
for f in ref/hg38.fa idx/hg38.bwt idx/hg38.sa idx/hg38.pac idx/hg38.ann idx/hg38.amb; do [ -s "$D/$f" ] || die "missing $D/$f"; done
build_tools
mkdir -p "$D/log"

guarded() { # 名字 大约要多少MB内存 程序 参数...
	local name=$1 mb=$2; shift 2
	note "$name"
	"$TOOLS_BIN/runcase" -n $((mb + 8192)) -m 6144 -s "$D/log/$name.stat" -o "$D/log/$name.out" -e "$D/log/$name.err" -- "$@" ||
		{ tail -3 "$D/log/$name.err" >&2; die "$name failed, see $D/log/$name.err"; }
	awk -v n="$name" '{ printf "%s: %.0f s, %.0f MB\n", n, $2, $5 / 1024 }' "$D/log/$name.stat" >&2
}
bwa_index() { # 目录：把 bwa 的索引链接过来
	local x
	mkdir -p "$1"
	for x in "$D"/idx/hg38.*; do ln -sf "../idx/$(basename "$x")" "$1/"; done
}

reads() {
	local q=$D/reads f man=$D/log/hg38.sha256
	mkdir -p "$q"
	sim() { # 名字 其余 simtool sim 参数
		local name=$1; shift
		[ -f "$q/$name.done" ] || { guarded "$name" 3500 "$TOOLS_BIN/simtool" sim -T -x 0 -p "$name." "$@" "$D/ref/hg38.fa"; : >"$q/$name.done"; }
	}
	sim hg_pe150 -S 101 -n 1000000 -l 150 -s 80 -i 3 -D 3 -m 400 -d 60 -o "$q/hg_pe150_1.fq" -O "$q/hg_pe150_2.fq"
	sim hg_se250 -S 102 -n 200000 -l 250 -s 150 -i 5 -D 5 -o "$q/hg_se250.fq"
	sim hg_ont -S 103 -n 2000 -l 2000-10000 -s 400 -i 300 -D 600 -o "$q/hg_ont.fq"
	for f in ref/hg38.fa reads/hg_pe150_1.fq reads/hg_pe150_2.fq reads/hg_se250.fq reads/hg_ont.fq; do
		echo "$(sha256_file "$D/$f")  $f"
	done >"$man"
	if [ $update = 1 ]; then cp "$man" "$MANIFEST_DIR/hg38.sha256"; note "updated tests/manifests/hg38.sha256"
	elif ! diff "$MANIFEST_DIR/hg38.sha256" "$man"; then die "reads differ from tests/manifests/hg38.sha256 (see diff above)"
	else note "reads match tests/manifests/hg38.sha256"; fi
}
mem2() {
	[ ! -f "$D/idx-mem2/hg38.done" ] || return 0
	guarded mem2 6000 "$ROOT/scripts/convert_index.sh" -t 8 -l "$D/idx/hg38" "$D/idx-mem2"
	: >"$D/idx-mem2/hg38.done"
}
dsa() {
	[ ! -f "$D/idx-dsa/hg38.dsa" ] || return 0
	[ -x "$BUILD_DIR/bwa-rattle/bwa" ] || die "run scripts/build_rattle.sh first"
	bwa_index "$D/idx-dsa"
	guarded dsa 10000 "$BUILD_DIR/bwa-rattle/bwa" dense-sa -t 8 "$D/idx-dsa/hg38"
}
minibwa() {
	[ ! -f "$D/idx-minibwa/hg38.done" ] || return 0
	mkdir -p "$D/idx-minibwa"
	guarded minibwa 10000 "$ROOT/scripts/build_ref_minibwa.sh" -l "$D/ref/hg38.fa" "$D/idx-minibwa/hg38"
	: >"$D/idx-minibwa/hg38.done"
}

[ $# -gt 0 ] || set -- reads mem2 dsa minibwa
for s in "$@"; do
	case $s in reads|mem2|dsa|minibwa) $s;; *) usage;; esac
done
