#!/usr/bin/env bash
# 构建 Rattle 版 bwa → build/bwa-rattle/bwa。需在 x86-64 Linux 上运行。
#
# 用法: scripts/build_rattle.sh [--dev | --kernel-test]
#   --dev           不优化，产物放在 build/bwa-rattle-dev/bwa
#   --kernel-test   内核对拍程序 build/kernel-test/kernel-test（由 test_kernels.sh 运行）
# 环境变量:
#   RATTLE_HOME   Rattle 工具链所在目录（默认 /data/bwa-rattle），里面要有
#                 rattle/rattle/build/rattle（编译器）和 lib/<crate>/<crate>.rt*（标准库）
#   RATTLE        编译器的路径（默认按 RATTLE_HOME 推出）
#   RATTLE_LIB    标准库的路径（默认按 RATTLE_HOME 推出）
#   CC            C 编译器，只用来链接 libc（默认 cc）
#
# 分步编译而不用一条 `rattle build`，是因为 src/popen.rs 和 src/hugepage.rs 调用了 libc：
# 这样的程序要先让 cc 把 libc 链成一个映像（image），再由 `rattle link` 与 Rattle 的代码合并。
set -eu
. "$(dirname "$0")/lib.sh"

opt=-O3; name=bwa-rattle; crate=bwa; root=main.rs
case ${1:-} in
	'') ;;
	--dev) opt=; name=bwa-rattle-dev;;
	--kernel-test) name=kernel-test; crate=kernel-test; root=kernel_test.rs;;
	*) sed -n '2,16s/^# \{0,1\}//p' "$0"; exit 2;;
esac

absolute() { case $1 in /*) printf '%s\n' "$1";; *) printf '%s/%s\n' "$PWD" "$1";; esac; }
home=${RATTLE_HOME:-/data/bwa-rattle}
rattle=$(absolute "${RATTLE:-$home/rattle/rattle/build/rattle}")
lib=$(absolute "${RATTLE_LIB:-$home/lib}")
out=$(absolute "$BUILD_DIR/$name")
[ -x "$rattle" ] || die "no Rattle compiler at $rattle (set RATTLE_HOME or RATTLE)"

interfaces=(); exports=(); objects=()
for c in core os access heap global alloc std; do
	[ -f "$lib/$c/$c.rti" ] || die "no standard library at $lib/$c (set RATTLE_HOME or RATTLE_LIB)"
	interfaces+=(--interface "$lib/$c/$c.rti" --codegen-interface "$lib/$c/$c.rtc")
	exports+=("$lib/$c/$c.rtg")
	objects+=("$lib/$c/$c.rto")
done

t=$out/obj
mkdir -p "$t"
# 源码的路径会写进程序（panic 的位置），所以用相对路径：在哪个目录构建，得到的程序都一样
cd "$ROOT"
step() { # 子命令 产物 参数...
	local what=$1 to=$2
	shift 2
	"$rattle" "$what" --crate-name "${crate//-/_}" --output "$to" "$@" || die "rattle $what failed"
}
step bodies "$t/bwa.rtb" "${interfaces[@]}" --export-output "$t/bwa.rtg" "src/$root"
step object "$t/bwa.rto" $opt "${interfaces[@]}" "$t/bwa.rtb" "${exports[@]}"
image=()
if [ $crate = bwa ]; then
	step imports "$t/imports.o" "$t/bwa.rto"
	"${CC:-cc}" -static -pthread -o "$t/image" "$t/imports.o" || die "cannot link libc"
	image=(--image "$t/image")
fi
step link "$out/$crate" --unproved ${image[@]+"${image[@]}"} "${objects[@]}" "$t/bwa.rto"
note "built $out/$crate"
