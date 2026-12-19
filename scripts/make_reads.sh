#!/usr/bin/env bash
# 生成合成参考 data/ref/multi.fa 和全部测试 reads（data/reads/）。
#
# 用法: scripts/make_reads.sh [-u]
#   -u  用本次结果更新 tests/manifests/corpus.sha256（只有改了语料定义时才用）
#
# 完全确定：固定种子 + 纯整数模拟器（tools/simtool.c），任何平台上都应得到逐字节相同的文件。
# 结束时与仓库里的 corpus.sha256 核对，不一致就失败。
# .gz 的压缩字节可能随 gzip 版本变化，所以清单里记录的是它们解压后的内容。
set -eu
. "$(dirname "$0")/lib.sh"

update=0
while getopts uh opt; do
	case $opt in u) update=1;; *) sed -n '2,9s/^# \{0,1\}//p' "$0"; exit 2;; esac
done

build_tools
R=$DATA_DIR/ref
Q=$DATA_DIR/reads
for f in lambda ecoli chr21; do [ -f "$R/$f.fa" ] || die "missing $R/$f.fa; run scripts/fetch_data.sh first"; done
mkdir -p "$Q"
T() { "$TOOLS_BIN/simtool" "$@"; }
sim() { # 参考名 其余 simtool sim 参数
	local r=$1; shift
	T sim "$@" "$R/$r.fa"
}

# ---------------------------------------------------------------- 合成的多 contig 参考
note "building multi.fa"
contig() { # 标题行；序列来自 stdin（去掉换行后按 60 列折行）
	printf '>%s\n' "$1"
	tr -d '\n' | fold -w 60
	echo
}
repeat() { # 次数 字符串
	awk -v n="$1" -v s="$2" 'BEGIN { for (i = 0; i < n; i++) printf "%s", s }'
}
H21=14000000 # chr21 上非 N 的起点附近，含较多重复
dup=$(T cut "$R/ecoli.fa" . 1000000 5000)
mono=$(T cut "$R/chr21.fa" chr21 20000000 171)
{
	T cut "$R/lambda.fa" . 0 20000        | contig 'ctgA lambda segment, first contig'
	printf 'A'                            | contig 'tiny1'                      # 1 bp
	printf 'ACGTTGCATG'                   | contig 'tiny10 ten bases'
	T cut "$R/ecoli.fa" . 3000000 30      | contig 'tiny30'
	{ repeat 500 N; T cut "$R/ecoli.fa" . 100000 3000; } | contig 'Nlead starts with	500 N (tab in comment)'
	{ T cut "$R/ecoli.fa" . 200000 2000; printf N                               # 单个 N
	  T cut "$R/ecoli.fa" . 202001 500;  repeat 50 n; repeat 50 N               # 小写 n 与大写 N 相邻 = 两个 hole
	  T cut "$R/ecoli.fa" . 202601 1000; printf 'RYKMSWBDHV'                    # IUPAC 码，每个都是单独的 hole
	  T cut "$R/ecoli.fa" . 203611 1000 | tr 'ACGT' 'acgt'; } | contig 'Nmid N runs and IUPAC codes'
	{ T cut "$R/ecoli.fa" . 300000 3000; repeat 300 N; } | contig 'Ntail'
	repeat 200 N                          | contig 'allN nothing but N'
	printf '%s' "$dup"                    | contig 'dup1 exact copy 1'
	printf '%s' "$dup"                    | contig 'dup2 exact copy 2'
	printf '%s' "$dup" | T revcomp        | contig 'dup3rc reverse complement copy'
	printf '%s' "$dup" | T mutate 11 100 10 | contig 'dup4div 1% divergent copy'
	repeat 700 "$mono" | T mutate 12 100 5  | contig 'tandem 171 bp monomer x700'
	{ T cut "$R/ecoli.fa" . 400000 1000; repeat 300 A; T cut "$R/ecoli.fa" . 401000 1000; repeat 250 AC
	  T cut "$R/ecoli.fa" . 402000 1000; repeat 200 CAG; T cut "$R/ecoli.fa" . 403000 1000; } | contig 'lowcplx homopolymer and microsatellites'
	T cut "$R/chr21.fa" chr21 $H21 300000 | contig 'chrH human segment chr21:14000001-14300000'
	T cut "$R/chr21.fa" chr21 $((H21 + 100000)) 20000 | T mutate 13 100 10 | contig 'chrH_alt1 divergent alternate haplotype'
	T cut "$R/chr21.fa" chr21 $((H21 + 110000)) 8000 | T mutate 14 200 20 | contig 'HLA-A*01:01:01:01 name with special characters'
	T cut "$R/ecoli.fa" . 500000 100000   | contig 'ctgZ ecoli segment'
	printf 'GATTACAGATTACAGATTACAGATC'    | contig 'tinylast'                   # 25 bp，最后一条
} >"$R/multi.fa.tmp"
mv "$R/multi.fa.tmp" "$R/multi.fa"

# ---------------------------------------------------------------- 常规 reads
note "simulating regular reads"
for l in 50 100 150 250; do
	sim lambda -S $((100 + l)) -p l -n 2000 -l $l -s 100 -i 5 -D 5 -o "$Q/lam_se$l.fq"
	sim lambda -S $((200 + l)) -p l -n 2000 -l $l -s 100 -i 5 -D 5 -m $((l * 2 + 150)) -o "$Q/lam_pe${l}_1.fq" -O "$Q/lam_pe${l}_2.fq"
done
sim multi -S 1 -p m -n 5000  -l 100 -s 100 -i 5 -D 5 -o "$Q/mul_se100.fq"
sim multi -S 2 -p m -n 4000  -l 150 -s 100 -i 5 -D 5 -o "$Q/mul_pe150_1.fq" -O "$Q/mul_pe150_2.fq"
sim ecoli -S 3 -p e -n 50000 -l 100 -s 100 -i 2 -D 2 -o "$Q/eco_pe100_1.fq" -O "$Q/eco_pe100_2.fq"
sim ecoli -S 4 -p e -n 200000 -l 150 -s 50 -i 1 -D 1 -m 400 -d 60 -o "$Q/eco_pe150_1.fq" -O "$Q/eco_pe150_2.fq"
sim ecoli -S 5 -p e -n 20000 -l 250 -s 150 -i 5 -D 5 -m 600 -d 80 -o "$Q/eco_pe250_1.fq" -O "$Q/eco_pe250_2.fq"
sim ecoli -S 6 -p e -n 50000 -l 50 -s 100 -i 2 -D 2 -o "$Q/eco_se50.fq"
sim chr21 -S 7 -p h -n 100000 -l 150 -s 80 -i 3 -D 3 -m 400 -d 60 -o "$Q/h21_pe150_1.fq" -O "$Q/h21_pe150_2.fq"
sim chr21 -S 8 -p h -n 50000 -l 50 -s 100 -i 2 -D 2 -o "$Q/h21_se50.fq"
sim chr21 -S 9 -p h -n 20000 -l 250 -s 150 -i 5 -D 5 -o "$Q/h21_se250.fq"
sim chr21 -S 10 -p h -n 10000 -l 100 -w 95 -s 150 -i 5 -D 5 -o "$Q/h21_rep_1.fq" -O "$Q/h21_rep_2.fq" # 只取重复区域

# ---------------------------------------------------------------- 长 reads 与 contig
sim lambda -S 20 -p pb  -n 60  -l 1000-6000  -s 200 -i 800 -D 400 -o "$Q/lam_long.fq"
sim multi  -S 21 -p pb  -n 100 -l 1000-8000  -s 200 -i 800 -D 400 -o "$Q/mul_pacbio.fq"
sim multi  -S 22 -p ont -n 100 -l 500-8000   -s 400 -i 300 -D 600 -o "$Q/mul_ont.fq"
sim multi  -S 23 -p ctg -n 40  -l 3000-20000 -s 20 -i 2 -D 2 -f   -o "$Q/mul_contig.fa"
sim ecoli  -S 24 -p pb  -n 300 -l 2000-10000 -s 200 -i 800 -D 400 -o "$Q/eco_pacbio.fq"
sim ecoli  -S 25 -p ctg -n 60  -l 5000-50000 -s 10 -i 1 -D 1 -f   -o "$Q/eco_contig.fa"
sim chr21  -S 26 -p ont -n 200 -l 2000-10000 -s 400 -i 300 -D 600 -o "$Q/h21_ont.fq"

# ---------------------------------------------------------------- 构造的边界用例
note "building edge cases"
sim multi -S 30 -p nn -n 2000 -l 100 -N 400 -x 60 -s 50 -o "$Q/mul_N.fq"                       # reads 里有 N，也跨参考的 N 区
sim multi -S 31 -p sh -n 1000 -l 1-40 -s 50 -o "$Q/mul_short.fq"                              # 含短于种子长度(19)的 reads
sim multi -S 32 -p shp -n 1000 -l 10-60 -s 50 -m 200 -o "$Q/mul_shortpe_1.fq" -O "$Q/mul_shortpe_2.fq"
sim multi -S 33 -p rd -n 1000 -l 100 -M random -o "$Q/mul_random.fq"                          # 全随机，比对不上
sim multi -S 34 -p rdp -n 500 -l 100 -M random -o "$Q/mul_randompe_1.fq" -O "$Q/mul_randompe_2.fq"
sim multi -S 35 -p ch -n 3000 -l 150-300 -M chimera -s 50 -o "$Q/mul_chimera.fq"              # supplementary
sim multi -S 36 -p chp -n 3000 -l 150 -M chimera -s 50 -o "$Q/mul_chimerape_1.fq" -O "$Q/mul_chimerape_2.fq"
sim multi -S 37 -p jn -n 2000 -l 100 -M junction -x 60 -s 50 -o "$Q/mul_junction.fq"          # 跨 contig 边界
sim multi -S 38 -p jnp -n 2000 -l 100 -M junction -x 60 -s 50 -o "$Q/mul_junctionpe_1.fq" -O "$Q/mul_junctionpe_2.fq"
sim multi -S 39 -p rs -n 4000 -l 150 -M rescue -s 50 -o "$Q/mul_rescue_1.fq" -O "$Q/mul_rescue_2.fq"       # 一端没有种子 → mate rescue
sim multi -S 40 -p hr -n 2000 -l 150 -M halfrand -s 50 -o "$Q/mul_halfrand_1.fq" -O "$Q/mul_halfrand_2.fq" # 一端完全比对不上
sim multi -S 41 -p bi -n 1000 -l 250 -M bigindel -s 50 -m 600 -o "$Q/mul_bigindel_1.fq" -O "$Q/mul_bigindel_2.fq"
sim multi -S 42 -p mx -n 5000 -l 100 -r mix -s 50 -m 600 -d 100 -o "$Q/mul_mix_1.fq" -O "$Q/mul_mix_2.fq"  # FR/RF/FF 混合
sim multi -S 43 -p rf -n 3000 -l 100 -r rf -s 50 -m 800 -d 100 -o "$Q/mul_rf_1.fq" -O "$Q/mul_rf_2.fq"
sim multi -S 44 -p vl -n 3000 -l 30-250 -s 200 -i 20 -D 20 -m 500 -o "$Q/mul_varlen_1.fq" -O "$Q/mul_varlen_2.fq"
sim multi -S 45 -p wd -n 3000 -l 100 -s 50 -m 3000 -d 1500 -o "$Q/mul_wide_1.fq" -O "$Q/mul_wide_2.fq"     # 插入片段极分散
sim multi -S 46 -p cm -n 2000 -l 100 -s 50 -c -2 -o "$Q/mul_comment_1.fq" -O "$Q/mul_comment_2.fq" -I "$Q/mul_interleaved.fq"
sim multi -S 47 -p fa -n 1000 -l 100 -s 50 -f -o "$Q/mul_se.fa"
sim ecoli -S 50 -p no -n 3000 -l 400-800 -M noise -s 50 -i 5 -D 5 -o "$Q/eco_noise.fq"                           # 中段 60–119 bp 噪声：卡在 Z-drop 边界
sim ecoli -S 48 -p ch -n 10000 -l 150 -M chimera -s 50 -o "$Q/eco_chimera_1.fq" -O "$Q/eco_chimera_2.fq"
sim chr21 -S 49 -p rs -n 10000 -l 150 -M rescue -s 50 -o "$Q/h21_rescue_1.fq" -O "$Q/h21_rescue_2.fq"
# 参数矩阵用的混合集：正常 + 嵌合 + rescue + 大 indel + 重复区域
{ for k in 1 2; do : >"$Q/h21_opt_$k.fq"; done; }
i=0
for m in "normal 3000" "chimera 2000" "rescue 1500" "bigindel 1500" "halfrand 500" "normal 1500 -w 95"; do
	i=$((i + 1)); set -- $m; mode=$1; n=$2; shift 2
	sim chr21 -S $((60 + i)) -p "o$i." -n "$n" -l 150 -M "$mode" -s 150 -i 10 -D 10 "$@" -o "$Q/tmp_1" -O "$Q/tmp_2"
	cat "$Q/tmp_1" >>"$Q/h21_opt_1.fq"; cat "$Q/tmp_2" >>"$Q/h21_opt_2.fq"
done
rm -f "${Q:?}/tmp_1" "${Q:?}/tmp_2"

# 文件格式类边界
head -4 "$Q/mul_se100.fq" >"$Q/fmt_one.fq"                                        # 只有一条 read
head -4 "$Q/mul_pe150_1.fq" >"$Q/fmt_one_1.fq"; head -4 "$Q/mul_pe150_2.fq" >"$Q/fmt_one_2.fq"
: >"$Q/fmt_empty.fq"                                                             # 空文件
head -400 "$Q/mul_pe150_1.fq" >"$Q/fmt_uneven_1.fq"                              # 两个文件条数不等：第二个少
head -300 "$Q/mul_pe150_2.fq" >"$Q/fmt_uneven_2.fq"
head -2000 "$Q/mul_se100.fq" | awk '{ printf "%s\r\n", $0 }' >"$Q/fmt_crlf.fq"    # CRLF 行尾
head -2000 "$Q/mul_se100.fq" | awk 'NR % 4 == 2 { print tolower($0); next } { print }' >"$Q/fmt_lower.fq" # 小写碱基
head -400 "$Q/mul_se100.fq" | awk 'NR % 4 == 2 || NR % 4 == 0 { print substr($0, 1, 37); print substr($0, 38, 50); print substr($0, 88); next } { print }' >"$Q/fmt_multiline.fq"
{ head -40 "$Q/mul_se100.fq"; head -42 "$Q/mul_se100.fq" | tail -2; } >"$Q/fmt_truncated.fq"  # 末尾记录缺质量行
{ head -40 "$Q/mul_se100.fq"; printf '@badqual\nACGTACGTACGTACGTACGTACGT\n+\nIIII\n'; head -80 "$Q/mul_se100.fq" | tail -40; } >"$Q/fmt_badqual.fq"
head -400 "$Q/mul_se100.fq" | awk 'NR % 4 == 2 { s = $0; n = int(NR / 4) % 11; c = substr("RYKMSWBDHV.", n + 1, 1); print substr(s, 1, 20 + n * 5) c substr(s, 22 + n * 5); next } { print }' >"$Q/fmt_iupac.fq"
{ head -8 "$Q/mul_se100.fq"; printf '@emptyseq\n\n+\n\n'; head -16 "$Q/mul_se100.fq" | tail -8; } >"$Q/fmt_zerolen.fq"  # 长度为 0 的 read
head -800 "$Q/mul_pe150_2.fq" | awk 'NR % 4 == 1 { print "@other" NR; next } { print }' >"$Q/fmt_mismatch_2.fq" # pair 名字不一致 → bwa 报错退出
# -p 智能配对：成对与落单的 reads 交错
awk 'NR % 8 == 1 { k++ } !(k % 5 == 0 && (NR - 1) % 8 >= 4) { print }' "$Q/mul_interleaved.fq" >"$Q/mul_smartpair.fq"
# 质量值全是边界字符 '!' 与 '~'
head -400 "$Q/mul_se100.fq" | awk 'NR % 4 == 0 { s = ""; for (i = 0; i < length($0); i++) s = s (i % 2 ? "!" : "~"); print s; next } { print }' >"$Q/fmt_quals.fq"

# gzip：单成员与多成员（bgzip/拼接产生的那种）
gzip -nc <"$Q/mul_pe150_1.fq" >"$Q/mul_pe150_1.fq.gz"
gzip -nc <"$Q/mul_pe150_2.fq" >"$Q/mul_pe150_2.fq.gz"
{ head -8000 "$Q/mul_se100.fq" | gzip -nc; tail -n +8001 "$Q/mul_se100.fq" | gzip -nc; } >"$Q/mul_se100.multi.fq.gz"

# ---------------------------------------------------------------- 清单
man=$DATA_DIR/corpus.sha256
{
	for f in "$R"/*.fa; do echo "$(sha256_file "$f")  ref/$(basename "$f")"; done
	for f in "$Q"/*; do
		case $f in
			*.gz) gzip -dc <"$f" >"$DATA_DIR/gunzip.tmp"; echo "$(sha256_file "$DATA_DIR/gunzip.tmp")  reads/$(basename "$f") (decompressed)";;
			*) echo "$(sha256_file "$f")  reads/$(basename "$f")";;
		esac
	done
} >"$man"
rm -f "${DATA_DIR:?}/gunzip.tmp"
note "$(wc -l <"$man" | tr -d ' ') files, $(du -sk "$Q" | awk '{printf "%d MB", $1/1024}') of reads"
if [ $update = 1 ]; then
	mkdir -p "$MANIFEST_DIR"; cp "$man" "$MANIFEST_DIR/corpus.sha256"; note "updated tests/manifests/corpus.sha256"
elif [ ! -f "$MANIFEST_DIR/corpus.sha256" ]; then
	die "tests/manifests/corpus.sha256 is missing; run with -u to create it"
elif ! diff "$MANIFEST_DIR/corpus.sha256" "$man"; then
	die "corpus differs from tests/manifests/corpus.sha256 (see diff above)"
else
	note "corpus matches tests/manifests/corpus.sha256"
fi
