/* simtool: 确定性的 reads 模拟器和小型 FASTA 工具。
 *
 * 只用整数运算和自带的 splitmix64 随机数，不用浮点、libm、rand()/drand48()，
 * 所以同样的输入和种子在任何平台上都产生逐字节相同的输出。
 *
 * simtool cut IN.fa CONTIG BEG LEN          取一段序列（0 起始；CONTIG 可写 "." 表示第一条），不换行
 * simtool mutate SEED SUB INDEL             stdin 裸序列 → stdout，SUB/INDEL 为每万碱基的概率
 * simtool revcomp                           stdin 裸序列 → stdout
 * simtool sim [选项] REF.fa                 模拟 reads，见 usage()
 * simtool eval [-r 比例] IN.sam             用 sim -T 写在名字里的真实位置评估准确率，见 main_eval()
 */
#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static uint64_t rng;

static uint64_t rnd(void)
{
	uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
	z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
	return z ^ (z >> 31);
}
static int64_t rndn(int64_t n) { return n <= 1? 0 : (int64_t)(rnd() % (uint64_t)n); }
static int chance(int per10k) { return per10k > 0 && rndn(10000) < per10k; }
static int64_t gauss(int64_t mean, int64_t sd) /* 12 个均匀分布之和近似正态 */
{
	int64_t i, x = 0;
	for (i = 0; i < 12; ++i) x += rndn(10000);
	return mean + (x - 59994) * sd / 10000;
}

static void die(const char *msg) { fprintf(stderr, "simtool: %s\n", msg); exit(1); }

static void *xrealloc(void *p, size_t n)
{
	if ((p = realloc(p, n)) == 0) die("out of memory");
	return p;
}

static char rand_base(void) { return "ACGT"[rndn(4)]; }

static char comp(char c)
{
	switch (c) {
		case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
		case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a';
		default: return c;
	}
}
static char clean(char c) /* reads 里只出现 ACGTN */
{
	c = toupper((unsigned char)c);
	return c == 'A' || c == 'C' || c == 'G' || c == 'T'? c : 'N';
}
static char other_base(char c)
{
	char d;
	do d = rand_base(); while (d == c);
	return d;
}

/* ---- 参考序列 ---- */
typedef struct { char *name; int64_t off, len; } ctg_t;
static ctg_t *ctg;
static int n_ctg;
static char *ref;
static int64_t l_ref;

static void load_fasta(const char *fn)
{
	FILE *fp = fopen(fn, "r");
	int64_t m = 1 << 20;
	int c, bol = 1;
	if (fp == 0) die("cannot open reference");
	ref = xrealloc(0, m);
	while ((c = getc(fp)) != EOF) {
		if (bol && c == '>') {
			char name[1024];
			int l = 0, in_name = 1;
			while ((c = getc(fp)) != EOF && c != '\n') {
				if (isspace(c)) in_name = 0;
				if (in_name && l < 1023) name[l++] = c;
			}
			name[l] = 0;
			ctg = xrealloc(ctg, (n_ctg + 1) * sizeof(ctg_t));
			ctg[n_ctg].name = strcpy(xrealloc(0, l + 1), name);
			ctg[n_ctg].off = l_ref; ctg[n_ctg].len = 0;
			++n_ctg;
			bol = 1;
			continue;
		}
		bol = c == '\n';
		if (isspace(c)) continue;
		if (n_ctg == 0) die("not a FASTA file");
		if (l_ref == m) ref = xrealloc(ref, m <<= 1);
		ref[l_ref++] = c;
		++ctg[n_ctg-1].len;
	}
	fclose(fp);
}

static char *slurp(int64_t *len)
{
	int64_t n = 0, m = 1 << 16;
	int c;
	char *s = xrealloc(0, m);
	while ((c = getchar()) != EOF) {
		if (isspace(c)) continue;
		if (n == m) s = xrealloc(s, m <<= 1);
		s[n++] = c;
	}
	*len = n;
	return s;
}

/* ---- 模拟 ---- */
enum { M_NORMAL, M_CHIMERA, M_RANDOM, M_JUNCTION, M_RESCUE, M_HALFRAND, M_BIGINDEL, M_NOISE, M_DETOUR };
static const char *mode_name[] = { "normal", "chimera", "random", "junction", "rescue", "halfrand", "bigindel", "noise", "detour", 0 };
enum { O_FR, O_RF, O_FF, O_MIX };
static const char *ori_name[] = { "fr", "rf", "ff", "mix", 0 };

typedef struct {
	int mode, ori, n, sub, ins, del, nrate, max_n, min_lower;
	int lmin[2], lmax[2];
	int64_t isize, isd;
	int comment, fasta, suffix, truth;
	const char *prefix;
} opt_t;

typedef struct { char *s; int l, m; } str_t;
static void push(str_t *s, char c)
{
	if (s->l == s->m) s->s = xrealloc(s->s, s->m = s->m? s->m << 1 : 256);
	s->s[s->l++] = c;
}

static int lookup(const char **names, const char *s)
{
	int i;
	for (i = 0; names[i]; ++i) if (strcmp(names[i], s) == 0) return i;
	die("bad option value");
	return 0;
}

static int64_t tmpl_end; /* 最近一次 read_tmpl 停在哪里（不含） */

/* 从绝对坐标 pos 起沿 dir(+1/-1) 读模板，带误差地追加 len 个碱基；
 * [lo,hi) 是允许的模板范围，越界返回 0。 */
static int read_tmpl(const opt_t *o, str_t *out, int64_t pos, int dir, int len, int64_t lo, int64_t hi)
{
	int k = 0;
	while (k < len) {
		char c;
		if (chance(o->ins)) { push(out, rand_base()); ++k; continue; }
		if (pos < lo || pos >= hi) return 0;
		c = clean(dir > 0? ref[pos] : comp(ref[pos]));
		pos += dir;
		if (chance(o->del)) continue;
		if (chance(o->sub)) c = other_base(c);
		push(out, c); ++k;
	}
	tmpl_end = pos;
	return 1;
}

static int window_ok(const opt_t *o, int64_t beg, int64_t len)
{
	int64_t i, n = 0, lower = 0;
	if (beg < 0 || beg + len > l_ref) return 0;
	for (i = beg; i < beg + len; ++i) {
		if (clean(ref[i]) == 'N') ++n;
		if (islower((unsigned char)ref[i])) ++lower;
	}
	return n * 100 <= len * o->max_n && lower * 100 >= len * o->min_lower;
}

/* 随机取一段完全落在某个 contig 内的窗口；contig 太短就重抽 */
static int64_t pick_window(const opt_t *o, int64_t len, int *rid)
{
	int tries;
	for (tries = 0; tries < 1000000; ++tries) {
		int64_t p = rndn(l_ref);
		int lo = 0, hi = n_ctg - 1;
		while (lo < hi) { /* 最后一个 off <= p 的 contig */
			int mid = (lo + hi + 1) >> 1;
			if (ctg[mid].off <= p) lo = mid; else hi = mid - 1;
		}
		if (p + len > ctg[lo].off + ctg[lo].len) continue;
		if (!window_ok(o, p, len)) continue;
		*rid = lo;
		return p;
	}
	die("cannot place a read; reference too short or filters too strict");
	return 0;
}

static void random_read(str_t *r, int len) { while (len-- > 0) push(r, rand_base()); }

/* 嵌合：2 或 3 段，每段来自独立的随机位置和方向 */
static void chimera_read(const opt_t *o, str_t *r, int len)
{
	int n_seg = chance(2500)? 3 : 2, i, rest = len;
	for (i = 0; i < n_seg; ++i) {
		int l = i == n_seg - 1? rest : (int)(len * (30 + rndn(30)) / 100 / (n_seg - 1));
		int64_t w, p;
		int rid, start = r->l, rev = rndn(2);
		if (l > rest) l = rest;
		w = l + l / 4 + 20;
		do {
			r->l = start;
			p = pick_window(o, w, &rid);
		} while (!read_tmpl(o, r, rev? p + w - 1 : p, rev? -1 : 1, l, p, p + w));
		rest -= l;
	}
}

/* 中间带一个 20–150 bp 的大缺失或大插入 */
static int bigindel_read(const opt_t *o, str_t *r, int64_t pos, int dir, int len, int64_t lo, int64_t hi)
{
	int size = 20 + rndn(131), l1 = len * (35 + rndn(30)) / 100;
	if (!read_tmpl(o, r, pos, dir, l1, lo, hi)) return 0;
	pos += dir * l1;
	if (rndn(2)) return read_tmpl(o, r, pos + dir * size, dir, len - l1, lo, hi);
	if (size > (len - l1) / 2) size = (len - l1) / 2;
	random_read(r, size);
	return read_tmpl(o, r, pos, dir, len - l1 - size, lo, hi);
}

/* 一到三处“一插一缺”，多数在两端 45 bp 以内、相隔 3–18 bp：路径离开对角线一小段又回来，
 * 绕与不绕、到头与切除的得分相差很小。长度不变。 */
static void detour_read(str_t *r)
{
	int i, n = 1 + rndn(3);
	for (i = 0; i < n; ++i) {
		int size = chance(7500)? 1 : 2 + rndn(3), gap = size + 3 + rndn(16), room, x;
		if (gap + 2 > r->l) return;
		room = chance(8000) && r->l > 45? 45 : r->l;
		if (room <= gap) room = r->l;
		x = rndn(room - gap);
		if (rndn(2)) x = r->l - gap - x;
		if (rndn(2)) { /* 先插入后缺失 */
			memmove(r->s + x + size, r->s + x, gap - size);
			while (size > 0) r->s[x + --size] = rand_base();
		} else {
			memmove(r->s + x, r->s + x + size, gap - size);
			while (size > 0) r->s[x + gap - size--] = rand_base();
		}
	}
}

static void emit(const opt_t *o, FILE *fp, int64_t id, int mate, const char *tag, const str_t *r)
{
	int i;
	if (fp == 0) return;
	fprintf(fp, "%c%s%lld:%s", o->fasta? '>' : '@', o->prefix, (long long)id, tag);
	if (o->suffix) fprintf(fp, "/%d", mate + 1);
	if (o->comment) { /* 三种：无注释、一个标签、两个制表符分隔的标签 */
		uint64_t h = (uint64_t)id * 2654435761u >> 7;
		if (id % 3 == 1) fprintf(fp, " BC:Z:%c%c%c%c", "ACGT"[h&3], "ACGT"[h>>2&3], "ACGT"[h>>4&3], "ACGT"[h>>6&3]);
		else if (id % 3 == 2) fprintf(fp, "\tBC:Z:%c%c-%d\tXN:i:%d", "ACGT"[h&3], "ACGT"[h>>2&3], mate + 1, (int)(h % 1000));
	}
	fputc('\n', fp);
	fwrite(r->s, 1, r->l, fp);
	if (!o->fasta) {
		fputs("\n+\n", fp);
		for (i = 0; i < r->l; ++i) fputc(33 + 2 + (int)rndn(40), fp); /* 随机质量值，能暴露翻转/截断错误 */
	}
	fputc('\n', fp);
}

static int usage(void)
{
	fprintf(stderr,
"simtool sim [options] REF.fa\n"
"  -o FILE   read 1 (or single-end) output       -O FILE  read 2 output (makes it paired-end)\n"
"  -I FILE   interleaved paired-end output        -n INT   number of reads/pairs\n"
"  -l A[-B]  read 1 length (uniform)              -L A[-B] read 2 length [same as -l]\n"
"  -m INT    outer insert size mean [350]         -d INT   insert size s.d. [50]\n"
"  -s/-i/-D INT  substitution/insertion/deletion rate per 10000 bases\n"
"  -N INT    per-10000 rate of turning a base to N\n"
"  -x INT    max %% of N in a template window [5] -w INT   min %% of lower-case (repeat) bases [0]\n"
"  -M STR    normal|chimera|random|junction|rescue|halfrand|bigindel|noise|detour\n"
"  -r STR    fr|rf|ff|mix                         -S INT   seed     -p STR   name prefix\n"
"  -c        add FASTQ comments   -f  FASTA output   -2  add /1 /2 name suffixes\n"
"  -T        name reads PREFIXid:CONTIG:BEG:END:STRAND[:BEG2:END2:STRAND2] (1-based, for simtool eval)\n");
	return 1;
}

static int main_sim(int argc, char *argv[])
{
	opt_t o;
	int c, i, has_l2 = 0, pe;
	const char *fo[3] = {0, 0, 0};
	FILE *fp[3] = {0, 0, 0};
	str_t r[2];

	memset(&o, 0, sizeof o); memset(r, 0, sizeof r);
	o.n = 1; o.lmin[0] = o.lmax[0] = 100; o.isize = 350; o.isd = 50; o.max_n = 5; o.prefix = "r";
	while ((c = getopt(argc, argv, "o:O:I:n:l:L:m:d:s:i:D:N:x:w:M:r:S:p:cf2T")) >= 0) {
		if (c == 'o') fo[0] = optarg;
		else if (c == 'O') fo[1] = optarg;
		else if (c == 'I') fo[2] = optarg;
		else if (c == 'n') o.n = atoi(optarg);
		else if (c == 'l' || c == 'L') {
			char *p;
			int k = c == 'L';
			o.lmin[k] = o.lmax[k] = strtol(optarg, &p, 10);
			if (*p == '-') o.lmax[k] = atoi(p + 1);
			if (k) has_l2 = 1;
		}
		else if (c == 'm') o.isize = atoi(optarg);
		else if (c == 'd') o.isd = atoi(optarg);
		else if (c == 's') o.sub = atoi(optarg);
		else if (c == 'i') o.ins = atoi(optarg);
		else if (c == 'D') o.del = atoi(optarg);
		else if (c == 'N') o.nrate = atoi(optarg);
		else if (c == 'x') o.max_n = atoi(optarg);
		else if (c == 'w') o.min_lower = atoi(optarg);
		else if (c == 'M') o.mode = lookup(mode_name, optarg);
		else if (c == 'r') o.ori = lookup(ori_name, optarg);
		else if (c == 'S') rng = strtoull(optarg, 0, 10) * 0xD1342543DE82EF95ULL + 1;
		else if (c == 'p') o.prefix = optarg;
		else if (c == 'c') o.comment = 1;
		else if (c == 'f') o.fasta = 1;
		else if (c == '2') o.suffix = 1;
		else if (c == 'T') o.truth = 1;
		else return usage();
	}
	if (optind != argc - 1) return usage();
	if (o.truth && o.mode != M_NORMAL) die("-T needs normal mode");
	if (!has_l2) o.lmin[1] = o.lmin[0], o.lmax[1] = o.lmax[0];
	load_fasta(argv[optind]);
	for (i = 0; i < 3; ++i)
		if (fo[i] && (fp[i] = fopen(fo[i], "w")) == 0) die("cannot write output");
	pe = fp[1] || fp[2];

	for (i = 0; i < o.n; ++i) {
		int l[2], rid = 0, k, flip, done = 0, weird;
		int64_t p = 0, isize = 0;
		int64_t from[2], to[2];
		int rev[2];
		char tag[1200];
		for (k = 0; k < 2; ++k) l[k] = o.lmin[k] + rndn(o.lmax[k] - o.lmin[k] + 1);
		flip = rndn(2);      /* 片段来自哪条链 */
		weird = rndn(2);     /* rescue/halfrand 模式下哪一端是坏的 */
		while (!done) {
			int64_t lo, hi, pad = 0;
			int lmax = pe && l[1] > l[0]? l[1] : l[0];
			r[0].l = r[1].l = 0;
			if (o.mode == M_RANDOM) {
				random_read(&r[0], l[0]); random_read(&r[1], l[1]);
				break;
			}
			isize = pe? gauss(o.isize, o.isd) : l[0];
			if (isize < lmax) isize = lmax;
			if (o.del || o.mode == M_BIGINDEL) pad = lmax / 4 + 10;
			if (o.mode == M_BIGINDEL) pad += 170;
			if (o.mode == M_JUNCTION) { /* 片段跨过一个 contig 边界；模板取自首尾相连的整个参考 */
				int64_t b;
				if (n_ctg < 2) die("junction mode needs at least two contigs");
				b = ctg[1 + rndn(n_ctg - 1)].off;
				p = b - 1 - rndn(isize - 1);
				if (p < 0 || p + isize + pad > l_ref || !window_ok(&o, p, isize)) continue;
				lo = 0; hi = l_ref;
			} else {
				p = pick_window(&o, isize + pad, &rid);
				lo = p; hi = p + isize + pad;
			}
			if (o.mode == M_CHIMERA && !pe) {
				chimera_read(&o, &r[0], l[0]);
				break;
			}
			done = 1;
			for (k = 0; k < (pe? 2 : 1); ++k) {
				/* right: 这一端是否从片段右端往左读 */
				int right = k ^ flip, ori = o.ori, dir;
				int64_t beg;
				if (ori == O_MIX) { /* 每个 pair 只定一次方向 */
					uint64_t h = ((uint64_t)i * 0x9E3779B97F4A7C15ULL) >> 40;
					h %= 100;
					ori = h < 60? O_FR : h < 85? O_RF : O_FF;
				}
				if (!pe) right = flip;
				beg = right? (pe? p + isize : hi) - 1 : p; /* 单端没有片段约束，余量两个方向都可用 */
				dir = right? -1 : 1;
				if (pe && ori == O_RF) { dir = -dir; beg = right? p + isize - l[k] - pad : p + l[k] + pad - 1; }
				else if (pe && ori == O_FF && k == 1) { dir = -dir; beg = right? p + isize - l[k] - pad : p + l[k] + pad - 1; }
				if (beg < lo) beg = lo;
				if (beg >= hi) beg = hi - 1;
				if (o.mode == M_CHIMERA && chance(4000)) chimera_read(&o, &r[k], l[k]);
				else if (o.mode == M_HALFRAND && k == weird) random_read(&r[k], l[k]);
				else if (o.mode == M_BIGINDEL && chance(5000)) done &= bigindel_read(&o, &r[k], beg, dir, l[k], lo, hi);
				else {
					done &= read_tmpl(&o, &r[k], beg, dir, l[k], lo, hi);
					rev[k] = dir < 0;
					from[k] = rev[k]? tmpl_end + 1 : beg;
					to[k] = rev[k]? beg + 1 : tmpl_end;
				}
				if (o.mode == M_NOISE && r[k].l >= 100) { /* 中段 60–119 bp 换成随机序列：得分回落正好在 Z-drop(100) 上下 */
					int j, n = 60 + rndn(60), b = r[k].l / 4 + rndn(r[k].l / 2 - n);
					for (j = b; j < b + n; ++j) r[k].s[j] = rand_base();
				}
				if (o.mode == M_DETOUR) detour_read(&r[k]);
				if (o.mode == M_RESCUE && k == weird) { /* 每 12–17 bp 一个错配：没有 19-mer 种子，只能靠 mate rescue */
					int j;
					for (j = 5 + rndn(8); j < r[k].l; j += 12 + rndn(6)) r[k].s[j] = other_base(r[k].s[j]);
				}
			}
		}
		for (k = 0; k < 2; ++k) {
			int j;
			if (o.nrate) for (j = 0; j < r[k].l; ++j) if (chance(o.nrate)) r[k].s[j] = 'N';
		}
		if (o.truth) {
			int n = snprintf(tag, sizeof tag, "%s", ctg[rid].name);
			for (k = 0; k < (pe? 2 : 1); ++k)
				n += snprintf(tag + n, sizeof tag - n, ":%lld:%lld:%c", (long long)(from[k] - ctg[rid].off + 1),
						(long long)(to[k] - ctg[rid].off), "+-"[rev[k]]);
		} else if (o.mode == M_RANDOM || (o.mode == M_CHIMERA && !pe)) snprintf(tag, sizeof tag, "%s", mode_name[o.mode]);
		else snprintf(tag, sizeof tag, "%d:%lld:%lld:%c", o.mode == M_JUNCTION? -1 : rid,
				(long long)(o.mode == M_JUNCTION? p : p - ctg[rid].off), (long long)isize, "+-"[flip]);
		emit(&o, fp[0], i, 0, tag, &r[0]);
		emit(&o, fp[1], i, 1, tag, &r[1]);
		emit(&o, fp[2], i, 0, tag, &r[0]);
		emit(&o, fp[2], i, 1, tag, &r[1]);
	}
	for (i = 0; i < 3; ++i)
		if (fp[i] && (ferror(fp[i]) || fclose(fp[i]) != 0)) die("write error");
	return 0;
}

/* ---- 准确率 ---- */

/* 取 s 里从右数第 n 个冒号，没有则返回 0 */
static char *colon(char *s, char *end, int n)
{
	while (end > s) if (*--end == ':' && --n == 0) return end;
	return 0;
}

/* 判定标准（对所有程序相同，与 paftools.js mapeval 的默认标准一致）：
 *   每一端只看它的主记录（FLAG 没有 0x100 和 0x800）。
 *   contig 和链都对，并且比对到的参考区间与真实区间的交集超过并集的 10%（-r 可改），算正确，否则算错误。
 *   比对区间由 POS 和 CIGAR 里的 M/D/N/=/X 得出，不含剪掉的部分。
 *   没有比对上的（0x4）不算错误，只算没有比对。
 * 输出按 MAPQ 从高到低累计。每行：MAPQ 下限、上一行以来的条数和错误数、累计的条数、错误数、
 * 累计错误数/累计条数、累计条数/总条数。-q 把下一档没有错误的行并到下面去，免得表太长。 */
static int main_eval(int argc, char *argv[])
{
	static int64_t n_q[256], bad_q[256];
	int64_t total = 0, unmapped = 0, n = 0, bad = 0, tier = 0, tier_bad = 0;
	int c, brief = 0, q;
	double ratio = 0.1;
	char *line = 0;
	size_t cap = 0;
	FILE *fp;

	while ((c = getopt(argc, argv, "r:q")) >= 0) {
		if (c == 'r') ratio = atof(optarg);
		else if (c == 'q') brief = 1;
		else return usage();
	}
	if (optind != argc - 1) return usage();
	fp = strcmp(argv[optind], "-") == 0? stdin : fopen(argv[optind], "r");
	if (fp == 0) die("cannot open SAM");
	while (getline(&line, &cap, fp) > 0) {
		char *f[6], *p = line, *name, *contig, *t, *end;
		int i, flag, pe, strand;
		int64_t beg, len = 0, tb, te, inter, uni;
		if (*p == '@') continue;
		for (i = 0; i < 6; ++i) {
			f[i] = p;
			if ((p = strchr(p, '\t')) == 0) die("bad SAM line");
			*p++ = 0;
		}
		flag = atoi(f[1]);
		if (flag & 0x900) continue;
		++total;
		if (flag & 4) { ++unmapped; continue; }
		name = f[0]; end = name + strlen(name);
		if (end - name > 2 && end[-2] == '/') end -= 2;
		*end = 0;
		pe = flag & 1;
		/* 从右往左拆，contig 的名字里可以有冒号 */
		t = colon(name, end, pe? 6 : 3);
		contig = strchr(name, ':');
		if (t == 0 || contig == 0 || contig >= t) die("read names were not written by simtool sim -T");
		++contig;
		*t++ = 0;
		if (pe && (flag & 0x80)) t = colon(t, end, 3) + 1;
		if (sscanf(t, "%lld:%lld:%c", (long long *)&tb, (long long *)&te, &(char){0}) != 3) die("bad true position");
		strand = strchr(strchr(t, ':') + 1, ':')[1] == '-';
		--tb;
		beg = atoll(f[3]) - 1;
		for (p = f[5]; *p && *p != '*'; ++p) {
			int64_t l = strtoll(p, &p, 10);
			if (*p == 'M' || *p == 'D' || *p == 'N' || *p == '=' || *p == 'X') len += l;
		}
		inter = (beg + len < te? beg + len : te) - (beg > tb? beg : tb);
		uni = (beg + len > te? beg + len : te) - (beg < tb? beg : tb);
		q = atoi(f[4]) & 255;
		++n_q[q];
		if (strcmp(f[2], contig) != 0 || strand != !!(flag & 16) || inter <= 0 || inter <= ratio * uni) ++bad_q[q];
	}
	if (ferror(fp)) die("read error");
	printf("# reads %lld  unmapped %lld  (correct: same contig and strand, overlap/union > %g)\n", (long long)total, (long long)unmapped, ratio);
	printf("mapq\tmapped\twrong\tcum_mapped\tcum_wrong\terror_rate\tmapped_fraction\n");
	for (q = 255; q >= 0; --q) {
		int lower;
		if (n_q[q] == 0) continue;
		n += n_q[q]; bad += bad_q[q];
		tier += n_q[q]; tier_bad += bad_q[q];
		for (lower = q - 1; lower >= 0 && n_q[lower] == 0; --lower) {}
		if (brief && lower >= 0 && bad_q[lower] == 0) continue;
		printf("%d\t%lld\t%lld\t%lld\t%lld\t%.3e\t%.6f\n", q, (long long)tier, (long long)tier_bad, (long long)n, (long long)bad,
				(double)bad / n, (double)n / total);
		tier = tier_bad = 0;
	}
	return 0;
}

static int main_cut(int argc, char *argv[])
{
	int i;
	int64_t beg, len;
	if (argc != 5) die("usage: simtool cut IN.fa CONTIG BEG LEN");
	load_fasta(argv[1]);
	beg = atoll(argv[3]); len = atoll(argv[4]);
	for (i = 0; i < n_ctg; ++i)
		if (strcmp(argv[2], ".") == 0 || strcmp(argv[2], ctg[i].name) == 0) break;
	if (i == n_ctg || beg < 0 || len < 0 || beg + len > ctg[i].len) die("bad region");
	fwrite(ref + ctg[i].off + beg, 1, len, stdout);
	return 0;
}

static int main_mutate(int argc, char *argv[])
{
	int64_t i, len;
	int sub, indel;
	char *s;
	if (argc != 4) die("usage: simtool mutate SEED SUB INDEL");
	rng = strtoull(argv[1], 0, 10) * 0xD1342543DE82EF95ULL + 1;
	sub = atoi(argv[2]); indel = atoi(argv[3]);
	s = slurp(&len);
	for (i = 0; i < len; ++i) {
		if (chance(indel)) {
			if (rndn(2)) { i += rndn(6); continue; }
			else { int k = 1 + rndn(6); while (k--) putchar(rand_base()); }
		}
		putchar(chance(sub)? other_base(clean(s[i])) : s[i]);
	}
	return 0;
}

static int main_revcomp(void)
{
	int64_t i, len;
	char *s = slurp(&len);
	for (i = len - 1; i >= 0; --i) putchar(comp(s[i]));
	return 0;
}

int main(int argc, char *argv[])
{
	int ret;
	if (argc < 2) return usage();
	if (strcmp(argv[1], "sim") == 0) ret = main_sim(argc - 1, argv + 1);
	else if (strcmp(argv[1], "eval") == 0) ret = main_eval(argc - 1, argv + 1);
	else if (strcmp(argv[1], "cut") == 0) ret = main_cut(argc - 1, argv + 1);
	else if (strcmp(argv[1], "mutate") == 0) ret = main_mutate(argc - 1, argv + 1);
	else if (strcmp(argv[1], "revcomp") == 0) ret = main_revcomp();
	else return usage();
	if (fflush(stdout) != 0) die("write error");
	return ret;
}
