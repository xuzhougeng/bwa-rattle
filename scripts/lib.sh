# 公共函数；由其它脚本 source，不单独运行。
# 约束：只用 bash 3.2（macOS 自带）也支持的语法 + POSIX 工具。
# 所有 rm 的变量都写成 ${var:?}，变量为空时脚本直接报错停止。

LC_ALL=C; export LC_ALL

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
DATA_DIR=${DATA_DIR:-$ROOT/data}
BUILD_DIR=${BUILD_DIR:-$ROOT/build}
GOLDEN_DIR=${GOLDEN_DIR:-$ROOT/golden}
WORK_DIR=${WORK_DIR:-$ROOT/work}
TESTS_DIR=$ROOT/tests
MANIFEST_DIR=$TESTS_DIR/manifests
CASES_FILE=${CASES_FILE:-$TESTS_DIR/cases.tsv}
REF_BWA=${REF_BWA:-$BUILD_DIR/ref-bwa/bwa}
TOOLS_BIN=$BUILD_DIR/tools
export DATA_DIR BUILD_DIR GOLDEN_DIR WORK_DIR CASES_FILE REF_BWA

# 本项目的固定对齐目标
BWA_TAG=v0.7.19
BWA_COMMIT=b92993c1161e73167181558856567ef2f367e3f0

die()  { printf 'error: %s\n' "$*" >&2; exit 2; }
note() { printf '[%s] %s\n' "$(basename "$0")" "$*" >&2; }

sha256_file() {
	if command -v sha256sum >/dev/null 2>&1; then sha256sum <"$1" | awk '{print $1}'
	elif command -v shasum >/dev/null 2>&1; then shasum -a 256 <"$1" | awk '{print $1}'
	elif command -v openssl >/dev/null 2>&1; then openssl dgst -sha256 <"$1" | awk '{print $NF}'
	else die "need sha256sum, shasum or openssl"; fi
}

ncpu() { getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1; }

platform() { echo "$(uname -s)-$(uname -m)"; }

abspath() { # 已存在文件的绝对路径（不解析最后一级符号链接）
	local d
	d=$(cd "$(dirname "$1")" 2>/dev/null && pwd -P) || return 1
	echo "$d/$(basename "$1")"
}

# 编译 tools/*.c（源码比二进制新时才重编）
build_tools() {
	local t cc=${CC:-cc}
	mkdir -p "$TOOLS_BIN"
	for t in runcase simtool bwt2mem2; do
		if [ ! -x "$TOOLS_BIN/$t" ] || [ "$ROOT/tools/$t.c" -nt "$TOOLS_BIN/$t" ]; then
			"$cc" -O2 -Wall -pthread -o "$TOOLS_BIN/$t.tmp.$$" "$ROOT/tools/$t.c" || die "cannot compile tools/$t.c"
			mv "$TOOLS_BIN/$t.tmp.$$" "$TOOLS_BIN/$t"
		fi
	done
}

# 用例清单：id <TAB> 标签(逗号分隔) <TAB> stdin(. 表示无) <TAB> bwa 之后的全部参数(shell 引号语法)
list_cases() { grep -v -e '^#' -e '^[[:space:]]*$' "$CASES_FILE"; }

# 清单自检：id 只含 [A-Za-z0-9_]，忽略大小写后仍唯一
check_cases() {
	list_cases | awk -F '\t' '
		NF < 4 { print "bad line: " $0; bad = 1 }
		$1 !~ /^[A-Za-z0-9_]+$/ { print "bad id: " $1; bad = 1 }
		seen[tolower($1)]++ { print "duplicate id (ignoring case): " $1; bad = 1 }
		END { exit bad }' >&2 || die "invalid $CASES_FILE"
}

# get_case ID → 设置 C_TAGS C_STDIN C_ARGS
get_case() {
	local line
	line=$(list_cases | awk -F '\t' -v id="$1" '$1 == id')
	[ -n "$line" ] || return 1
	IFS=$'\t' read -r _ C_TAGS C_STDIN C_ARGS <<EOF
$line
EOF
}

# select_cases QUICK TAG SKIPTAG [ID或通配符...] → 打印选中的 id
# 每个模式都必须至少命中一个用例，防止手误变成“0 个用例全部通过”。
select_cases() {
	local quick=$1 tag=$2 skip=$3 id t rest pat ok hit
	shift 3
	for pat in "$@"; do
		hit=0
		while IFS=$'\t' read -r id rest; do
			case $id in $pat) hit=1; break;; esac
		done <<EOF
$(list_cases)
EOF
		[ $hit = 1 ] || { echo "error: no case matches '$pat'" >&2; return 2; }
	done
	while IFS=$'\t' read -r id t rest; do
		ok=1
		if [ "$quick" = 1 ]; then case ",$t," in *,quick,*) ;; *) ok=0;; esac; fi
		if [ -n "$tag" ]; then case ",$t," in *,"$tag",*) ;; *) ok=0;; esac; fi
		if [ -n "$skip" ]; then case ",$t," in *,"$skip",*) ok=0;; esac; fi
		if [ $# -gt 0 ]; then
			hit=0
			for pat in "$@"; do case $id in $pat) hit=1; break;; esac; done
			[ $hit = 1 ] || ok=0
		fi
		[ $ok = 0 ] || echo "$id"
	done <<EOF
$(list_cases)
EOF
}

# run_case EXE ID OUTDIR
# 在一个全新的临时目录里运行一个用例。目录里只有三个符号链接：
#   idx/ → data/idx     reads/ → data/reads     etc/ → tests/etc
# 用例参数只使用这些相对路径，所以 @PG 的 CL: 与机器、仓库位置无关。
# argv[0] 由 runcase 统一设成字面值 "bwa"，与可执行文件的真实路径和文件名无关。
# 产物：ID.sam(stdout) ID.err(stderr) ID.rc(退出码) ID.stat(耗时) ID.file(仅 -o/-f 用例)
run_case() {
	local exe=$1 id=$2 out=$3 d in rc
	get_case "$id" || die "unknown case $id"
	d=$(mktemp -d "$WORK_DIR/run.XXXXXX") || die "mktemp failed"
	ln -s "$DATA_DIR/idx" "$d/idx"
	ln -s "$DATA_DIR/reads" "$d/reads"
	ln -s "$TESTS_DIR/etc" "$d/etc"
	in=/dev/null
	[ "$C_STDIN" = . ] || in=$d/$C_STDIN
	rm -f "${out:?}/${id:?}.sam" "${out:?}/${id:?}.err" "${out:?}/${id:?}.rc" \
		"${out:?}/${id:?}.stat" "${out:?}/${id:?}.file"
	set -f
	eval "set -- $C_ARGS"
	set +f
	rc=0
	"$TOOLS_BIN/runcase" -a bwa -C "$d" -T "${CASE_TIMEOUT:-1800}" -i "$in" \
		-o "$out/$id.sam" -e "$out/$id.err" -s "$out/$id.stat" -- "$exe" "$@" || rc=$?
	echo "$rc" >"$out/$id.rc"
	if [ -f "$d/out.sam" ]; then mv "$d/out.sam" "$out/$id.file"; fi
	rm -rf "${d:?}"
}
