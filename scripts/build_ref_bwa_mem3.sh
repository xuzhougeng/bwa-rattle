#!/usr/bin/env bash
# 编译 bwa-mem3，给计时当对照。只用于比速度，它的输出不参与逐字节验收。
#
# 用法: scripts/build_ref_bwa_mem3.sh [-t TAG] [-o 输出目录] [-T 工具链目录]
#   默认 TAG=v0.19.0（2026-12-14，写脚本时的最新正式发布），输出 build/ref-bwa-mem3/：
#     bwa-mem3            上游默认构建，运行时按 CPU 选计算内核（其余代码按 AVX2 编译）
#     bwa-mem3.avx512bw   `make arch=avx512bw`，全部代码按 AVX-512BW 编译
#     BUILD_INFO.txt      版本、编译器、选项、sha256
#   -T   默认 toolchain/clang19。没有就按 scripts/bwa-mem3-toolchain.lock 装一套，
#        需要 micromamba（PATH 里的，或 toolchain/micromamba；测试用的是 2.10.0）；约 1.6 GB，不需要 root。
#
# 需要 x86-64 Linux 和 ref/bwa-mem3：
#   git clone --recursive https://github.com/fg-labs/bwa-mem3 ref/bwa-mem3
# 上游要求 clang >= 19 或 gcc >= 15，并声明旧编译器的构建不能拿来计时，所以不用系统的 gcc。
# 它发布的性能数字用 clang 19 加链接时优化，这里相同；没有做它可选的 PGO（默认不做）。
# 它直接用 bwa-mem2 的索引，见 build_ref_bwa_mem2.sh -i。
set -eu
. "$(dirname "$0")/lib.sh"

tag=v0.19.0; out=$BUILD_DIR/ref-bwa-mem3; tc=$ROOT/toolchain/clang19
while getopts t:o:T:h opt; do
	case $opt in
		t) tag=$OPTARG;; o) out=$OPTARG;; T) tc=$OPTARG;;
		*) sed -n '2,17s/^# \{0,1\}//p' "$0"; exit 2;;
	esac
done
repo=$ROOT/ref/bwa-mem3
[ -d "$repo/.git" ] && [ -e "$repo/ext/htslib/htscodecs/.git" ] ||
	die "missing $repo (git clone --recursive https://github.com/fg-labs/bwa-mem3 ref/bwa-mem3)"
commit=$(git -C "$repo" rev-parse "refs/tags/$tag^{commit}") || die "no tag $tag in ref/bwa-mem3"
case $tag in v0.19.0) want=616bcb13100e1c5a85499a9ffbfb7241c6864b82;; *) want=$commit;; esac
[ "$commit" = "$want" ] || die "tag $tag resolves to $commit, expected $want"

if [ ! -x "$tc/bin/clang++" ]; then
	mm=$(command -v micromamba || echo "$ROOT/toolchain/micromamba")
	[ -x "$mm" ] || die "no toolchain at $tc and no micromamba to install it"
	note "installing the toolchain into $tc"
	home=$(dirname "$tc")/home; mkdir -p "$home/tmp"
	HOME=$home TMPDIR=$home/tmp MAMBA_ROOT_PREFIX=$home/mamba \
		"$mm" create -y -q --no-rc -p "$tc" --file "$(dirname "$0")/bwa-mem3-toolchain.lock" >&2
fi
cxx=x86_64-conda-linux-gnu-clang++; cc=x86_64-conda-linux-gnu-clang
jobs=$(ncpu); [ "$jobs" -le 8 ] || jobs=8

rm -rf "${out:?}/src"; rm -f "${out:?}"/bwa-mem3* "${out:?}"/*.log "${out:?}/BUILD_INFO.txt"
mkdir -p "$out/src"
extract() { # 仓库 提交 目标目录：连同子模块
	local path sub
	mkdir -p "$3"; git -C "$1" archive --format=tar "$2" | tar -xf - -C "$3"
	git -C "$1" ls-tree -r "$2" | awk '$2 == "commit" { print $3, $4 }' | while read -r sub path; do
		echo "submodule: ${3#"$out/src"}/$path $sub" | sed 's#: /#: #' >>"$out/submodules"
		extract "$1/$path" "$sub" "$3/$path"
	done
}
rm -f "$out/submodules"; extract "$repo" "$commit" "$out/src"
# htscodecs 的版本号平时从 git 取，导出的源码里没有 .git
echo "#define HTSCODECS_VERSION_TEXT \"$(git -C "$repo/ext/htslib/htscodecs" describe --always)\"" \
	>"$out/src/ext/htslib/htscodecs/htscodecs/version.h"

# 工具链自带的 glibc 版本旧，shm_open 还在 librt 里，所以加 -lrt
build() { # 成品名 make 的参数
	local name=$1; shift
	if ! env -u CPPFLAGS -u CFLAGS -u CXXFLAGS -u LDFLAGS PATH="$tc/bin:$PATH" CPATH="$tc/include" LIBRARY_PATH="$tc/lib" \
		PKG_CONFIG_PATH="$tc/lib/pkgconfig" GIT_CEILING_DIRECTORIES="$out" \
		make -C "$out/src" -j "$jobs" CXX=$cxx CC=$cc LDFLAGS="-L$tc/lib -Wl,-rpath,$tc/lib -lrt" "$@" >"$out/$name.log" 2>&1; then
		tail -30 "$out/$name.log" >&2; die "build failed, see $out/$name.log"
	fi
	cp "$out/src/bwa-mem3" "$out/$name"
}
build bwa-mem3
build bwa-mem3.avx512bw arch=avx512bw
{
	echo "tag:       $tag"
	echo "commit:    $commit"
	cat "$out/submodules"
	echo "platform:  $(uname -srm)"
	echo "compiler:  $("$tc/bin/$cxx" --version | head -1)"
	for f in bwa-mem3 bwa-mem3.avx512bw; do
		echo "== $f"
		echo "flags:     $(grep -e 'src/bwamem\.cpp' "$out/$f.log" | head -1 | sed -e 's/^[^ ]* -c //' -e 's/ src\/bwamem\.cpp.*//')"
		echo "lto:       $(grep -o -e '-flto=[a-z]*' "$out/$f.log" | sort | uniq -c | awk '{ print $2 " x" $1 }' | tr '\n' ' ')"
		"$out/$f" version 2>&1 | sed 's/^/version:   /'
		echo "sha256:    $(sha256_file "$out/$f")"
	done
} >"$out/BUILD_INFO.txt"
rm -f "$out/submodules"
cat "$out/BUILD_INFO.txt"
