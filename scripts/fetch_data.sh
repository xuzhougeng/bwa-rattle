#!/usr/bin/env bash
# 下载三档真实参考序列，校验 sha256 后解压到 data/ref/。
#
# 用法: scripts/fetch_data.sh [-n]
#   -n  不联网：只使用 data/download/ 里已有的文件（离线机器可先把该目录拷过去）
#
# 每个下载放进自己的目录 data/download/<名字>/；压缩包校验通过之后才解压，
# 解压出的 FASTA 再校验一次。已存在且校验正确的文件不会重复下载。
set -eu
. "$(dirname "$0")/lib.sh"

offline=0
while getopts nh opt; do
	case $opt in n) offline=1;; *) sed -n '2,8s/^# \{0,1\}//p' "$0"; exit 2;; esac
done

download() { # URL 输出文件
	if command -v curl >/dev/null 2>&1; then curl -fsSL --retry 3 -o "$2" "$1"
	elif command -v wget >/dev/null 2>&1; then wget -q -O "$2" "$1"
	else die "need curl or wget"; fi
}

fetch() { # 名字 URL 压缩包sha256 FASTA的sha256
	local name=$1 url=$2 gzsum=$3 fasum=$4 dir gz fa got
	dir=$DATA_DIR/download/$name; gz=$dir/$(basename "$url"); fa=$DATA_DIR/ref/$name.fa
	if [ -f "$fa" ] && [ "$(sha256_file "$fa")" = "$fasum" ]; then note "$name: ok (cached)"; return; fi
	mkdir -p "$dir" "$DATA_DIR/ref"
	if [ ! -f "$gz" ] || [ "$(sha256_file "$gz")" != "$gzsum" ]; then
		[ $offline = 0 ] || die "$gz missing or corrupt, and -n given"
		note "$name: downloading $url"
		download "$url" "$gz.part"
		got=$(sha256_file "$gz.part")
		[ "$got" = "$gzsum" ] || die "$name: sha256 mismatch for $url
  expected $gzsum
  got      $got"
		mv "$gz.part" "$gz"
	fi
	gzip -dc <"$gz" >"$fa.tmp"
	got=$(sha256_file "$fa.tmp")
	[ "$got" = "$fasum" ] || die "$name: FASTA sha256 mismatch: expected $fasum, got $got"
	mv "$fa.tmp" "$fa"
	note "$name: ok ($(grep -v '^>' "$fa" | tr -d '\n' | wc -c | tr -d ' ') bp)"
}

# λ 噬菌体 NC_001416.1，48.5 kb
fetch lambda \
	https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/840/245/GCF_000840245.1_ViralProj14204/GCF_000840245.1_ViralProj14204_genomic.fna.gz \
	da2b4c4a97678538ea8afb90c9129ad232aa1cd1d30b72d8f32c440433f99e2a \
	50d75cf675b80162058ee3f740545fae7b58ab37520800476b02283ca635d3a4

# 大肠杆菌 K-12 MG1655 NC_000913.3，4.64 Mb
fetch ecoli \
	https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz \
	a96d3cfa58c88d477013c768f90a11d2386d42a70d566abfb6d9013dcbd24255 \
	53bb6a51b6e92139ced1e38f74b7938781027c52200922ff03718c2237d23bb4

# 人 hg38 chr21 整条，46.7 Mb（含 6.6 Mb N；小写 = 重复序列，原样保留）
fetch chr21 \
	https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz \
	c979ca1e5065c2521a50773473e0d0cc018fd6f3e9bb3aa90493fe7b45d57d1b \
	35c71b68436d1a278ecb6a1e875af3ba4020738a028a7feac769a6d62790ae1f
